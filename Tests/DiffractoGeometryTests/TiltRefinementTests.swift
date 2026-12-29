//
//  TiltRefinementTests.swift
//  Role: the tilt refinement on spot intensities (S5b) on patterns planted with the kit's own `SpotPattern`: a tilted aluminium
//        pattern is refined from the solver's zone-axis start to the planted orientation (or a look-alike flagged as an
//        alternative), the agreement rises, the closed form of the tilt, and the refusals. The planted set of Al and Si at
//        tilts of 0 to 3° is in DiffractoKitParityTests/Geometry/TiltRefinementPlantedTests.swift.
//

import Foundation
import Testing
import simd
import DiffractoCore
@testable import DiffractoGeometry
import DiffractoScattering

@Suite struct TiltRefinementTests {

    private static let fcc = [SIMD3(0.0, 0, 0), SIMD3(0, 0.5, 0.5), SIMD3(0.5, 0, 0.5), SIMD3(0.5, 0.5, 0)]
    private static let aluminium = CrystalStructure.detectingSymmetry(
        cell: .cubic(a: 4.0495), sites: fcc.map { AtomSite(z: 13, fractional: $0) }, conventional: false)
    private static let galliumArsenide = CrystalStructure.detectingSymmetry(
        cell: .cubic(a: 5.6533), sites: fcc.flatMap { [AtomSite(z: 31, fractional: $0), AtomSite(z: 33, fractional: $0 + SIMD3(0.25, 0.25, 0.25))] },
        conventional: false)
    private static let degree = Double.pi / 180

    @Test(arguments: [(SIMD3(0, 1, 1), 1.5, 0.4), (SIMD3(1, 1, 2), 2.0, 2.2), (SIMD3(0, 1, 3), 1.0, 4.0)])
    func aTiltedPatternIsRefinedToThePlantedOrientation(_ zone: SIMD3<Int>, _ tiltDegrees: Double, _ phi: Double) throws {
        let onZone = try CrystalOrientation(zoneAxis: zone, inPlaneAngle: 0.9, cell: Self.aluminium.cell)
        let t = tiltDegrees * Self.degree
        let truth = onZone.tilted(by: SIMD2(t * cos(phi), t * sin(phi)))
        let pattern = try SpotPattern.simulate(Self.aluminium, orientation: truth, volts: 200_000, kMax: 1.5)
        let strongest = pattern.spots.sorted { $0.intensity > $1.intensity }.prefix(40)
        let spots = strongest.map(\.position), intensities = strongest.map(\.intensity)
        let solver = try ZoneAxisSolver(structure: Self.aluminium, volts: 200_000, kMax: 1.6)
        let solution = solver.solve(spots)
        let result = try #require(solver.refineTilts(of: solution, spots: spots, intensities: intensities))
        let found = ([result.best] + result.alternatives).map {
            solver.angle(between: $0.orientation, and: truth, includingHalfTurn: false)
        }
        #expect(found.min()! <= 0.3 * Self.degree, "\(found.map { $0 / Self.degree })")
        #expect(result.best.agreement > result.best.startAgreement)
        #expect(result.best.agreement > 0.98 && result.best.agreement <= 1 + 1e-12)
        // The agreement of the planted orientation itself is as good as the refined one, within the grid's last step.
        let planted = solver.intensityAgreement(of: truth, scale: 1, spots: spots, intensities: intensities)
        #expect(planted >= result.best.agreement - 1e-3)
    }

    /// A predicted spot too weak to have been measured is no evidence against an orientation; a strong one that is missing is.
    /// Gallium arsenide down [1 1 0], whose weak 002 lies among strong spots.
    @Test func onlyAPredictedSpotThatWouldHaveBeenSeenCountsAsMissing() throws {
        let truth = try CrystalOrientation(zoneAxis: SIMD3(1, 1, 0), inPlaneAngle: 0.3, cell: Self.galliumArsenide.cell)
        let pattern = try SpotPattern.simulate(Self.galliumArsenide, orientation: truth, volts: 200_000, kMax: 1.5)
        let solver = try ZoneAxisSolver(structure: Self.galliumArsenide, volts: 200_000, kMax: 1.6)
        func agreement(_ kept: [SimulatedSpot], _ margin: Double) -> Double {
            solver.intensityAgreement(of: truth, scale: 1, spots: kept.map(\.position), intensities: kept.map(\.intensity),
                                      detectionMargin: margin)
        }
        let ranked = pattern.spots.sorted { $0.intensity > $1.intensity }
        let strong = Array(ranked.prefix(ranked.count / 2))
        #expect(agreement(strong, 0) < 0.995, "every prediction counts: the weak half lowers C")
        #expect(agreement(strong, 1) > 1 - 1e-9, "what lies below the weakest measured spot does not")
        let withoutThird = strong.enumerated().filter { $0.offset != 2 }.map(\.element)
        #expect(agreement(withoutThird, 1) < 0.99, "a strong missing spot counts")
        #expect(!ZoneAxisSolver.TiltSettings(detectionMargin: -1).isValid)
        #expect(!ZoneAxisSolver.TiltSettings(detectionMargin: .nan).isValid)
    }

    /// The default margin, 16: a missing spot counts when it is over 16 times the weakest measured one. Spots of one
    /// brightness span less than that, so there no missing spot counts (the known limit in TiltRefinement.swift).
    /// Mutation: the default `TiltSettings.detectionMargin` 0 lowers C to 0.996 where the spot 8 times the weakest is missing.
    @Test func atTheDefaultMarginAMissingSpotCountsFromSixteenTimesTheWeakest() throws {
        let truth = try CrystalOrientation(zoneAxis: SIMD3(1, 1, 0), inPlaneAngle: 0.3, cell: Self.aluminium.cell)
            .tilted(by: SIMD2(0.02, -0.01))
        let pattern = try SpotPattern.simulate(Self.aluminium, orientation: truth, volts: 200_000, kMax: 1.5)
        let solver = try ZoneAxisSolver(structure: Self.aluminium, volts: 200_000, kMax: 1.6)
        func agreement(_ kept: [SimulatedSpot], _ intensity: (SimulatedSpot) -> Double) -> Double {
            solver.intensityAgreement(of: truth, scale: 1, spots: kept.map(\.position), intensities: kept.map(intensity))
        }
        let ranked = pattern.spots.sorted { $0.intensity > $1.intensity }
        let measured = ranked.filter { $0.intensity > ranked[0].intensity / 1000 }
        let weakest = try #require(measured.last).intensity
        func without(_ i: Int) -> [SimulatedSpot] { measured.indices.filter { $0 != i }.map { measured[$0] } }
        // only a spot inside the outline of the others can count as missing
        func inside(_ i: Int) -> Bool { RecordedArea(without(i).map(\.position)).contains(measured[i].position) }
        let above = try #require(measured.indices.last { measured[$0].intensity > 20 * weakest && inside($0) })
        let below = try #require(measured.indices.first { measured[$0].intensity < 12 * weakest && inside($0) })
        try #require(above > 0 && below < measured.count - 1)
        #expect(agreement(without(above), \.intensity) < 1 - 1e-4, "\(measured[above].intensity / weakest) times the weakest")
        #expect(agreement(without(below), \.intensity) > 1 - 1e-9, "\(measured[below].intensity / weakest) times the weakest")
        let few = Array(measured.prefix(4))
        #expect(few.count == 4 && agreement(few) { _ in 1 } > 0.95, "four equal spots: the missing rest does not count")
    }

    /// Gallium arsenide 1.3° off [1 1 0] on a square frame whose centre is not the beam: what lies beyond the edge is not missing, and the tilt is the
    /// planted one; inside, a missing spot counts. Red when a prediction counts up to the |q| of the longest spot: C at the truth is 0.85 and the
    /// tilt comes out 4.7° off.
    @Test func whatLiesBeyondTheFrameIsNotMissing() throws {
        let onZone = try CrystalOrientation(zoneAxis: SIMD3(1, 1, 0), inPlaneAngle: 0.3, cell: Self.galliumArsenide.cell)
        let truth = onZone.tilted(by: SIMD2(0.02, -0.01))
        let solver = try ZoneAxisSolver(structure: Self.galliumArsenide, volts: 200_000, kMax: 1.6)
        let seen = try SpotPattern.simulate(Self.galliumArsenide, orientation: truth, volts: 200_000, kMax: 1.5).spots
            .filter { abs($0.position.x - 0.2) <= 0.8 && abs($0.position.y + 0.1) <= 0.8 }
        func agreement(_ kept: [SimulatedSpot]) -> Double {
            solver.intensityAgreement(of: truth, scale: 1, spots: kept.map(\.position), intensities: kept.map(\.intensity))
        }
        #expect(agreement(seen) > 1 - 1e-9, "\(agreement(seen))")
        let refined = try #require(solver.refineTilt(onZone, scale: 1, spots: seen.map(\.position), intensities: seen.map(\.intensity)))
        let off = solver.angle(between: refined.orientation, and: truth, includingHalfTurn: false) / Self.degree
        #expect(off <= 0.02, "\(off)°")
        let lowest = seen.indices.map { left in agreement(seen.indices.filter { $0 != left }.map { seen[$0] }) }.min() ?? 1
        #expect(lowest < 0.99, "one spot inside left out: \(lowest)")
    }

    /// Aluminium's row of 111 spots recorded on one side of the beam only: the same spots on the other side lie beyond the ends of the row, so they are
    /// not missing. Red with the row's two long edges alone, which go on for ever: C is 0.78.
    @Test func aRowOnOneSideOfTheBeamMissesNothing() throws {
        let truth = try CrystalOrientation(zoneAxis: SIMD3(0, 1, 1), inPlaneAngle: 0.3, cell: Self.aluminium.cell)
        let solver = try ZoneAxisSolver(structure: Self.aluminium, volts: 200_000, kMax: 1.6)
        let row = try SpotPattern.simulate(Self.aluminium, orientation: truth, volts: 200_000, kMax: 1.5).spots
            .filter { abs($0.hkl.h) == abs($0.hkl.k) && abs($0.hkl.k) == abs($0.hkl.l) }
        let first = try #require(row.min { simd_length($0.position) < simd_length($1.position) }).position
        let side = row.filter { abs($0.position.x * first.y - $0.position.y * first.x) < 1e-9 && simd_dot($0.position, first) > 0 }
        #expect(side.count == 3, "\(side.map(\.hkl))")
        let c = solver.intensityAgreement(of: truth, scale: 1, spots: side.map(\.position), intensities: side.map(\.intensity))
        #expect(c > 1 - 1e-9, "\(c)")
    }

    /// Where two Laue zones meet, a perfect pattern has two spots on one place but for rounding. The line through such a pair points anywhere, so it is no
    /// edge of the recorded area: every measured spot stays inside. Red when only spots on exactly one place are skipped.
    @Test func twoSpotsOnOnePlaceDrawNoEdge() {
        for turn in 0..<20 {
            let t = 0.1 * Double(turn), x = SIMD2<Double>(cos(t), sin(t)), y = SIMD2<Double>(-sin(t), cos(t))
            var grid: [SIMD2<Double>] = []
            for i in -3...3 {
                for j in -3...3 { grid.append((0.37 * Double(i) + 0.11 * Double(j)) * x + 0.41 * Double(j) * y) }
            }
            for k in 0..<63 {
                let angle = 0.1 * Double(k), offset = SIMD2<Double>(2e-16 * cos(angle), 2e-16 * sin(angle))
                let spots = grid + grid.map { $0 + offset }, area = RecordedArea(spots)
                #expect(spots.allSatisfy { area.contains($0) }, "\(turn) \(k)")
                #expect(!area.contains(1.01 * spots[0]))
            }
        }
    }

    @Test func refusals() throws {
        let solver = try ZoneAxisSolver(structure: Self.aluminium, volts: 200_000, kMax: 1.6)
        let o = try CrystalOrientation(zoneAxis: SIMD3(0, 0, 1), cell: Self.aluminium.cell)
        let spots = [SIMD2(0.49, 0.0), SIMD2(0.0, 0.49)]
        #expect(solver.refineTilt(o, scale: 1, spots: spots, intensities: [1]) == nil)
        #expect(solver.refineTilt(o, scale: 0, spots: spots, intensities: [1, 1]) == nil)
        #expect(solver.refineTilt(o, scale: 1, spots: spots, intensities: [1, 1], settings: .init(step: 0)) == nil)
        #expect(solver.refineTilt(o, scale: 1, spots: [], intensities: []) == nil)
        #expect(solver.intensityAgreement(of: o, scale: 1, spots: spots, intensities: [1]) == -1)
        // Nothing to refine: a refused solution without candidates.
        #expect(solver.refineTilts(of: solver.solve([spots[0]]), spots: [spots[0]], intensities: [1]) == nil)
    }
}
