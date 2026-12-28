//
//  PatternOrientationTests.swift
//  Role: `PatternOrientation.index` (S6) on aluminium patterns planted with the kit's own `SpotPattern` (positions and
//        intensities): a tilted zone axis comes back to its full orientation, the [001] and [011] zone axes of DiffractoKit #65
//        come back exact when the spots stop at the detector edge (0.75 Å⁻¹) while the templates reach 1.5 Å⁻¹, a pattern the
//        detector stretches comes back with its stretch, and the refusals.
//        The py4DSTEM-planted sets are in DiffractoKitParityTests/Orientation/PatternOrientationPlantedTests.swift.
//

import Foundation
import Testing
import simd
import DiffractoCore
import DiffractoScattering
import DiffractoGeometry
import DiffractoOrientation

@Suite struct PatternOrientationTests {

    private static let aluminium: CrystalStructure = {
        let fcc = [SIMD3(0.0, 0, 0), SIMD3(0, 0.5, 0.5), SIMD3(0.5, 0, 0.5), SIMD3(0.5, 0.5, 0)]
        return CrystalStructure.detectingSymmetry(cell: .cubic(a: 4.0495), sites: fcc.map { AtomSite(z: 13, fractional: $0) },
                                                  conventional: false)
    }()
    private static let degree = Double.pi / 180
    private static let indexer: PatternOrientation = {
        do { return try PatternOrientation(structure: aluminium, volts: 200_000) } catch { fatalError("\(error)") }
    }()

    /// The strongest 40 spots of the kit's pattern at `orientation` (200 kV, |q| ≤ 1.5 Å⁻¹, or ≤ `cut`), with intensities.
    private static func planted(_ orientation: CrystalOrientation, cut: Double = .infinity)
        throws -> (spots: [SIMD2<Double>], intensities: [Double]) {
        let p = try SpotPattern.simulate(aluminium, orientation: orientation, volts: 200_000, kMax: 1.5)
        let kept = p.spots.filter { simd_length($0.position) <= cut }.sorted { $0.intensity > $1.intensity }.prefix(40)
        return (kept.map(\.position), kept.map(\.intensity))
    }

    /// The smallest angle from the truth over the best and its alternatives (radians; the half turn about the beam counts).
    private static func error(_ r: PatternOrientationResult, _ truth: CrystalOrientation) -> (best: Double, any: Double) {
        let solver = indexer.solver
        let best = solver.angle(between: r.best.orientation, and: truth, includingHalfTurn: false)
        let any = ([r.best] + r.alternatives).map { solver.angle(between: $0.orientation, and: truth, includingHalfTurn: false) }
            .min() ?? .infinity
        return (best, any)
    }

    @Test func aTiltedZoneAxisComesBackToItsFullOrientation() throws {
        let truth = try CrystalOrientation(zoneAxis: SIMD3(0, 1, 1), inPlaneAngle: 0.4, cell: Self.aluminium.cell)
            .tilted(by: SIMD2(1.2, -0.7) * Self.degree)
        let (spots, intensities) = try Self.planted(truth)
        let r = try #require(Self.indexer.index(spots: spots, intensities: intensities))
        let e = Self.error(r, truth)
        #expect(e.any <= 0.3 * Self.degree, "best \(e.best / Self.degree)°, any \(e.any / Self.degree)°")
        #expect(r.best.agreement > 0.98)
        #expect(r.best.positions.matched == spots.count)
        #expect(abs(r.best.scale - 1) <= 5e-4)
    }

    /// DiffractoKit #65: the template library reaches 1.5 Å⁻¹, the pattern stops at the detector edge (0.75 Å⁻¹), and the
    /// template step alone answers a beam direction a few degrees off [001] and [011]. The full route comes back to the zone axis.
    @Test(arguments: [(SIMD3(0, 0, 1), 0.3), (SIMD3(0, 1, 1), 1.1)])
    func zoneAxesCutAtTheDetectorEdgeComeBackExact(_ zone: SIMD3<Int>, _ inPlane: Double) throws {
        let truth = try CrystalOrientation(zoneAxis: zone, inPlaneAngle: inPlane, cell: Self.aluminium.cell)
        let (spots, intensities) = try Self.planted(truth, cut: 0.75)
        let r = try #require(Self.indexer.index(spots: spots, intensities: intensities))
        let e = Self.error(r, truth)
        #expect(e.any <= 0.5 * Self.degree, "\(zone): best \(e.best / Self.degree)°, any \(e.any / Self.degree)°")
        #expect(r.best.positions.matched == spots.count)
    }

    /// A pattern the detector stretches by 5 % along one axis matches at no scale: the plain call explains a few of its spots, the one that
    /// measures the stretch gives the orientation and the stretch back.
    @Test(arguments: [(SIMD3(0, 0, 1), 0.3, 0.7), (SIMD3(0, 1, 1), 1.1, 2.9), (SIMD3(1, 1, 2), 2.0, 1.6)])
    func aStretchedPatternComesBackWithItsStretch(_ zone: SIMD3<Int>, _ inPlane: Double, _ axis: Double) throws {
        let truth = try CrystalOrientation(zoneAxis: zone, inPlaneAngle: inPlane, cell: Self.aluminium.cell)
            .tilted(by: SIMD2(0.6, -0.4) * Self.degree)
        let (spots, intensities) = try Self.planted(truth)
        let stretch = PatternStretch(ratio: 1.05, axisRad: axis)
        let measured = spots.map { stretch.applying * $0 }
        let plain = Self.indexer.index(spots: measured, intensities: intensities)
        #expect((plain?.best.positions.matched ?? 0) * 2 < spots.count)
        #expect(plain?.stretch == nil)
        let r = try #require(Self.indexer.index(spots: measured, intensities: intensities, stretchLimit: 0.08))
        let e = Self.error(r, truth), found = try #require(r.stretch)
        #expect(e.any <= 0.3 * Self.degree, "\(zone): best \(e.best / Self.degree)°, any \(e.any / Self.degree)°")
        #expect(r.best.positions.matched == spots.count)
        #expect(abs(found.ratio - 1.05) <= 1e-3, "ratio \(found.ratio)")
        #expect(abs(remainder(found.axisRad - axis, .pi)) <= 1 * Self.degree, "axis \(found.axisRad)")
    }

    /// Spots that fit as measured keep the plain answer, and so do a limit that allows none and one under the pattern's stretch.
    @Test func theAnswerAsMeasuredStandsWithoutAStretch() throws {
        let truth = try CrystalOrientation(zoneAxis: SIMD3(0, 1, 1), inPlaneAngle: 0.4, cell: Self.aluminium.cell)
        let (spots, intensities) = try Self.planted(truth)
        #expect(Self.indexer.index(spots: spots, intensities: intensities, stretchLimit: 0.08)
                == Self.indexer.index(spots: spots, intensities: intensities))
        let measured = spots.map { PatternStretch(ratio: 1.05, axisRad: 0.7).applying * $0 }
        let plain = Self.indexer.index(spots: measured, intensities: intensities)
        for limit in [0, -0.1, .nan, .infinity] {
            #expect(Self.indexer.index(spots: measured, intensities: intensities, stretchLimit: limit) == plain, "\(limit)")
        }
        #expect(Self.indexer.index(spots: measured, intensities: intensities, stretchLimit: 0.02) == plain)
    }

    /// The rules a stretch must pass, each at its edge: the gain in agreement, the solver's own least agreement, and more spots explained.
    @Test func aStretchThatGainsTooLittleIsNotTaken() throws {
        let truth = try CrystalOrientation(zoneAxis: SIMD3(0, 1, 1), inPlaneAngle: 0.4, cell: Self.aluminium.cell)
        let (spots, intensities) = try Self.planted(truth)
        let measured = spots.map { PatternStretch(ratio: 1.03, axisRad: 0.7).applying * $0 }
        let plain = try #require(Self.indexer.index(spots: measured, intensities: intensities))
        let gain = 1 - plain.best.positions.agreement
        #expect(gain > 0.1)
        for (asked, taken) in [(gain - 0.02, true), (gain + 0.02, false)] {
            let indexer = try PatternOrientation(structure: Self.aluminium, volts: 200_000, settings: .init(stretchGain: asked))
            let r = try #require(indexer.index(spots: measured, intensities: intensities, stretchLimit: 0.08))
            #expect((r.stretch != nil) == taken, "gain \(gain), asked \(asked)")
            if !taken { #expect(r == plain) }
        }
        // Half the spots of the pattern, half of nothing (farther out than its first rows): the stretch explains more than the plain call, but
        // less than the solver's least agreement.
        let junk = (0..<spots.count).map { i -> SIMD2<Double> in
            let angle = 2.4 * Double(i), length = 0.7 + 0.6 * Double(i) / Double(spots.count)
            return length * SIMD2(cos(angle), sin(angle))
        }
        let weakest = intensities.min() ?? 0
        let mixed = measured + junk, weights = intensities + [Double](repeating: weakest, count: junk.count)
        let r = Self.indexer.index(spots: mixed, intensities: weights, stretchLimit: 0.08)
        #expect(r?.stretch == nil)
        let loose = try PatternOrientation(structure: Self.aluminium, volts: 200_000, solverSettings: .init(minimumAgreement: 0.3))
        #expect(loose.index(spots: mixed, intensities: weights, stretchLimit: 0.08)?.stretch != nil)
    }

    /// A tetragonal cell near cubic (indium, c/a 1.076): under a stretch of a few percent its [100] and [001] patterns lie on each other to
    /// the last spot, so the positions cannot choose. The answer is right, or names the other zone axis beside it with its own stretch.
    @Test(arguments: [(SIMD3(1, 0, 0), 1.03, 0.5), (SIMD3(0, 0, 1), 1.05, 1.9), (SIMD3(1, 0, 1), 1.02, 2.7), (SIMD3(1, 1, 1), 1.03, 0.35)])
    func aZoneAxisTheStretchCanHideIsRightOrNamed(_ zone: SIMD3<Int>, _ ratio: Double, _ axis: Double) throws {
        let fcc = [SIMD3(0.0, 0, 0), SIMD3(0, 0.5, 0.5), SIMD3(0.5, 0, 0.5), SIMD3(0.5, 0.5, 0)]
        let indium = CrystalStructure.detectingSymmetry(cell: UnitCell(a: 4.599, b: 4.599, c: 4.947, alphaDeg: 90, betaDeg: 90, gammaDeg: 90),
                                                        sites: fcc.map { AtomSite(z: 49, fractional: $0) }, conventional: false)
        let indexer = try PatternOrientation(structure: indium, volts: 200_000)
        for tilt in [0.0, 1.0] {
            let truth = try CrystalOrientation(zoneAxis: zone, inPlaneAngle: 0.8, cell: indium.cell).tilted(by: SIMD2(0.6, -0.4) * tilt * Self.degree)
            let p = try SpotPattern.simulate(indium, orientation: truth, volts: 200_000, kMax: 1.2).spots.sorted { $0.intensity > $1.intensity }.prefix(40)
            let stretch = PatternStretch(ratio: ratio, axisRad: axis)
            let r = try #require(indexer.index(spots: p.map { stretch.applying * $0.position }, intensities: p.map(\.intensity), stretchLimit: 0.08))
            let near = try #require(([r.best] + r.alternatives).first {
                indexer.solver.angle(between: $0.orientation, and: truth, includingHalfTurn: false) <= 2 * Self.degree
            }, "\(zone) tilt \(tilt): best \(r.best.positions.zoneAxis), \(r.alternatives.count) alternatives")
            #expect(abs((near.stretch?.ratio ?? 1) - ratio) <= 5e-3)
        }
    }

    @Test func refusals() throws {
        let truth = try CrystalOrientation(zoneAxis: SIMD3(0, 0, 1), cell: Self.aluminium.cell)
        let (spots, intensities) = try Self.planted(truth)
        #expect(Self.indexer.index(spots: spots, intensities: Array(intensities.dropLast())) == nil)
        #expect(Self.indexer.index(spots: [spots[0], SIMD2(.nan, 0)], intensities: [1, 1]) == nil)
        for bad in [PatternOrientation.Settings(templateMatches: 0, solverCandidates: 0),
                    .init(templateMatches: -1), .init(tilt: .init(step: 0)), .init(lookAlikeMargin: .nan),
                    .init(stretchBelow: .nan), .init(stretchGain: -0.1), .init(stretchMargin: .nan)] {
            #expect(throws: PatternOrientationError.self) {
                try PatternOrientation(structure: Self.aluminium, volts: 200_000, settings: bad)
            }
        }
        #expect(throws: PatternOrientationError.self) { try PatternOrientation(structure: Self.aluminium, volts: -1) }
    }
}
