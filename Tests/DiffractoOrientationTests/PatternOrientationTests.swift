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

    private static let indium: PatternOrientation = {
        let sites = [SIMD3(0.0, 0, 0), SIMD3(0, 0.5, 0.5), SIMD3(0.5, 0, 0.5), SIMD3(0.5, 0.5, 0)].map { AtomSite(z: 49, fractional: $0) }
        let crystal = CrystalStructure.detectingSymmetry(cell: UnitCell(a: 4.599, b: 4.599, c: 4.947, alphaDeg: 90, betaDeg: 90, gammaDeg: 90),
                                                         sites: sites, conventional: false)
        return try! PatternOrientation(structure: crystal, volts: 200_000)
    }()

    /// Alpha-quartz: trigonal, two elements, nine atoms.
    private static let quartz: PatternOrientation = {
        let silicon = [SIMD3(0.47, 0, 1.0 / 3), SIMD3(0, 0.47, 2.0 / 3), SIMD3(0.53, 0.53, 0)]
        let oxygen = [SIMD3(0.4133, 0.2672, 0.4521), SIMD3(0.7328, 0.1461, 0.7854), SIMD3(0.8539, 0.5867, 0.1188),
                      SIMD3(0.2672, 0.4133, 0.5479), SIMD3(0.1461, 0.7328, 0.2146), SIMD3(0.5867, 0.8539, 0.8812)]
        let sites = silicon.map { AtomSite(z: 14, fractional: $0) } + oxygen.map { AtomSite(z: 8, fractional: $0) }
        let crystal = CrystalStructure.detectingSymmetry(cell: UnitCell(a: 4.913, b: 4.913, c: 5.405, alphaDeg: 90, betaDeg: 90, gammaDeg: 120),
                                                         sites: sites, conventional: false)
        return try! PatternOrientation(structure: crystal, volts: 200_000)
    }()

    private static let rutile: PatternOrientation = {
        let u = 0.3053
        let oxygen = [SIMD3(u, u, 0), SIMD3(1 - u, 1 - u, 0), SIMD3(0.5 + u, 0.5 - u, 0.5), SIMD3(0.5 - u, 0.5 + u, 0.5)]
        let sites = [SIMD3(0.0, 0, 0), SIMD3(0.5, 0.5, 0.5)].map { AtomSite(z: 22, fractional: $0) } + oxygen.map { AtomSite(z: 8, fractional: $0) }
        let crystal = CrystalStructure.detectingSymmetry(cell: UnitCell(a: 4.594, b: 4.594, c: 2.959, alphaDeg: 90, betaDeg: 90, gammaDeg: 90),
                                                         sites: sites, conventional: false)
        return try! PatternOrientation(structure: crystal, volts: 200_000)
    }()

    private static let zirconium: PatternOrientation = {
        let crystal = CrystalStructure.detectingSymmetry(cell: UnitCell(a: 3.232, b: 3.232, c: 5.147, alphaDeg: 90, betaDeg: 90, gammaDeg: 120),
                                                         sites: [SIMD3(1.0 / 3, 2.0 / 3, 0.25), SIMD3(2.0 / 3, 1.0 / 3, 0.75)].map { AtomSite(z: 40, fractional: $0) },
                                                         conventional: false)
        return try! PatternOrientation(structure: crystal, volts: 200_000)
    }()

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

    /// The rules a stretch must pass, each at its edge: the gain in agreement and the solver's own least agreement.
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

    /// A grain whose spots a few of a second grain join. The grain is found, as measured without a stretch and under one of 5 % with it. Compared
    /// as amplitudes (I^0.5 with every missing spot counted, the tilt up to 0.30.0) the intensities alone prefer an orientation that explains
    /// fewer spots; the share of the spots explained decides against it (#312).
    /// Red before, ranked on the intensities alone: with amplitudes the plain answer is the other orientation.
    @Test(arguments: [(16, 6), (24, 10), (40, 10)], [false, true])
    func aSecondGrainHidesNothing(_ grains: (Int, Int), _ amplitudes: Bool) throws {
        let (count, added) = grains
        let indexer = amplitudes ? try PatternOrientation(structure: Self.aluminium, volts: 200_000, settings: .init(tilt: .init(intensityPower: 0.5, detectionMargin: 0)))
            : Self.indexer
        let truth = try CrystalOrientation(zoneAxis: SIMD3(0, 0, 1), inPlaneAngle: 0.3, cell: Self.aluminium.cell).tilted(by: SIMD2(1.4, -0.4) * Self.degree)
        let second = try CrystalOrientation(zoneAxis: SIMD3(0, 1, 1), inPlaneAngle: 1.0, cell: Self.aluminium.cell).tilted(by: SIMD2(-0.5, 0.9) * Self.degree)
        let one = try Self.planted(truth), other = try Self.planted(second)
        let spots = Array(one.spots.prefix(count) + other.spots.prefix(added))
        let intensities = Array(one.intensities.prefix(count) + other.intensities.prefix(added))
        let plain = try #require(indexer.index(spots: spots, intensities: intensities))
        #expect(Self.error(plain, truth).best <= 1 * Self.degree)
        #expect(indexer.index(spots: spots, intensities: intensities, stretchLimit: 0.08) == plain)

        let stretch = PatternStretch(ratio: 1.05, axisRad: 0.7)
        let r = try #require(indexer.index(spots: spots.map { stretch.applying * $0 }, intensities: intensities, stretchLimit: 0.08))
        #expect(abs(try #require(r.stretch).ratio - 1.05) <= 1e-3)
        #expect(Self.error(r, truth).best <= 1 * Self.degree)
    }

    /// Two orientations that explain a pattern equally come in the same order on every machine. A crystal turned half about the beam, its tilt reversed, gives
    /// the same zero-order spots and intensities; which of the two came first, and with which equivalent indices, was rounding (the Mac and Linux
    /// disagreed on indium [1 1 1]). Changes of 1e-12 Å⁻¹ stand for the other machine. Red before: all 8 cases.
    @Test(arguments: [1.0, 1.03], [SIMD3(1, 1, 1), SIMD3(1, 1, 2), SIMD3(0, 1, 1), SIMD3(1, 0, 1)])
    func equalOrientationsComeInOneOrder(_ ratio: Double, _ zone: SIMD3<Int>) throws {
        let truth = try CrystalOrientation(zoneAxis: zone, inPlaneAngle: 0.8, cell: Self.indium.solver.structure.cell).tilted(by: SIMD2(0.6, -0.4) * Self.degree)
        let p = try SpotPattern.simulate(Self.indium.solver.structure, orientation: truth, volts: 200_000, kMax: 1.2).spots.sorted { $0.intensity > $1.intensity }.prefix(40)
        let stretch = PatternStretch(ratio: ratio, axisRad: 0.35).applying
        func index(_ change: Double) throws -> PatternOrientationResult {
            let spots = p.enumerated().map { stretch * $0.element.position + change * SIMD2(sin(Double($0.offset + 1)), cos(3 * Double($0.offset))) }
            return try #require(Self.indium.index(spots: spots, intensities: p.map(\.intensity), stretchLimit: 0.08))
        }
        let first = try index(0), all = [first.best] + first.alternatives
        #expect(all.contains { Self.indium.solver.angle(between: $0.orientation, and: truth, includingHalfTurn: false) <= 0.5 * Self.degree })
        for change in [1e-12, -1e-12, 2e-12, 3e-12, -3e-12] {
            let again = try index(change), other = [again.best] + again.alternatives
            try #require(other.count == all.count)
            for (a, b) in zip(all, other) {
                let (m, n) = (a.orientation.matrix, b.orientation.matrix)
                #expect(simd_distance(m.columns.0, n.columns.0) + simd_distance(m.columns.2, n.columns.2) <= 1e-3, "the same orientation, described the same way")
                #expect(a.positions.assignments == b.positions.assignments)
            }
        }
    }

    /// The same on an exact zone axis with few spots, where a tilt and its opposite agree to the last digits: the best orientation and the number of
    /// alternatives do not depend on rounding (alpha-quartz, zirconium, rutile). The spots move by up to 1e-7 Å⁻¹, about what the templates' Float
    /// angle carries.
    @Test(arguments: [("quartz", SIMD3(0, 1, 1), 26), ("quartz", SIMD3(1, 1, 0), 20), ("quartz", SIMD3(1, 1, 0), 40), ("zirconium", SIMD3(1, 1, 2), 10),
                      ("rutile", SIMD3(0, 1, 1), 40)])
    func anExactZoneAxisGivesOneAnswer(_ name: String, _ zone: SIMD3<Int>, _ count: Int) throws {
        let indexer = name == "quartz" ? Self.quartz : name == "rutile" ? Self.rutile : Self.zirconium
        let solver = indexer.solver
        let truth = try CrystalOrientation(zoneAxis: zone, inPlaneAngle: 0, cell: solver.structure.cell)
        let p = try SpotPattern.simulate(solver.structure, orientation: truth, volts: 200_000, kMax: 1.2).spots.sorted { $0.intensity > $1.intensity }.prefix(count)
        func index(_ change: Double) throws -> PatternOrientationResult {
            let spots = p.enumerated().map { $0.element.position + change * SIMD2(sin(Double($0.offset + 1)), cos(3 * Double($0.offset))) }
            return try #require(indexer.index(spots: spots, intensities: p.map(\.intensity)))
        }
        let first = try index(0)
        for change in [1e-12, -1e-12, 3e-12, -3e-12, 1e-10, 1e-8, 1e-7] {
            let again = try index(change)
            #expect(solver.angle(between: first.best.orientation, and: again.best.orientation, includingHalfTurn: false) <= 0.1 * Self.degree)
            #expect(again.alternatives.count == first.alternatives.count)
        }
    }

    /// A foil bent to both sides of a zone axis shows a tilt and its opposite in one pattern, so opposite spots are equally strong and both tilts agree
    /// equally: alpha-quartz down [0 0 1], 1.5° to each side, the strongest 20 spots. Every orientation named has its opposite named too, to the 1° that
    /// alternatives are apart. Red with the refinement's own answer alone: three of the four.
    @Test func theOppositeTiltIsNamed() throws {
        let solver = Self.quartz.solver
        let onAxis = try CrystalOrientation(zoneAxis: SIMD3(0, 0, 1), inPlaneAngle: 0, cell: solver.structure.cell)
        let tilt = SIMD2(0.8, 0.6) * 1.5 * Self.degree
        var spots: [SimulatedSpot] = [], intensities: [Double] = []
        for side in [tilt, -tilt] {
            for s in try SpotPattern.simulate(solver.structure, orientation: onAxis.tilted(by: side), volts: 200_000, kMax: 1.2).spots {
                if let i = spots.firstIndex(where: { $0.hkl == s.hkl }) { intensities[i] += s.intensity } else { spots.append(s); intensities.append(s.intensity) }
            }
        }
        let order = spots.indices.sorted { intensities[$0] > intensities[$1] }.prefix(20)
        let r = try #require(Self.quartz.index(spots: order.map { spots[$0].position }, intensities: order.map { intensities[$0] }))
        let named = ([r.best] + r.alternatives).map(\.orientation)
        let axes = solver.rotations.flatMap { [$0 * onAxis.matrix.columns.2, -1 * ($0 * onAxis.matrix.columns.2)] }
        for o in named {
            let beam = o.matrix.columns.2
            let axis = axes.max { simd_dot($0, beam) < simd_dot($1, beam) } ?? beam
            #expect(acos(min(1, simd_dot(axis, beam))) > 1 * Self.degree, "the best agreement is at a tilt")
            // half a turn about the crystal's axis and half a turn back about the beam: the same lattice in the pattern, the tilt reversed
            let half = simd_double3x3(simd_quatd(angle: .pi, axis: axis))
            let opposite = try CrystalOrientation(matrix: half * o.matrix).rotatedInPlane(by: .pi)
            #expect(named.contains { solver.angle(between: $0, and: opposite, includingHalfTurn: false) <= 1 * Self.degree })
        }
    }

    /// An orientation comes back in the description whose beam is nearest [1 2 3], with the spots' indices in the same one: [1 1 0], [0 -1 1] and [0 1 1]
    /// of a cubic crystal all read [0 1 1].
    @Test(arguments: [SIMD3(1, 1, 0), SIMD3(0, -1, 1), SIMD3(0, 1, 1)])
    func oneOrientationHasOneDescription(_ zone: SIMD3<Int>) throws {
        let truth = try CrystalOrientation(zoneAxis: zone, inPlaneAngle: 0.4, cell: Self.aluminium.cell).tilted(by: SIMD2(1.2, -0.7) * Self.degree)
        let (spots, intensities) = try Self.planted(truth)
        let r = try #require(Self.indexer.index(spots: spots, intensities: intensities))
        #expect(simd_dot(r.best.orientation.matrix.columns.2, simd_normalize(SIMD3(0, 1, 1))) >= cos(2 * Self.degree))
        for (q, hkl) in zip(spots, r.best.positions.assignments) {
            let h = try #require(hkl)
            let g = r.best.orientation.matrix.transpose * SIMD3(Double(h.h), Double(h.k), Double(h.l)) / Self.aluminium.cell.a
            #expect(simd_distance(SIMD2(g.x, g.y), q) <= 0.02 * simd_length(q), "\(h)")
        }
    }

    /// The beam alone decides the description, and the in-plane turn only between equal beams. Red with the two in one sum: [1 1 2] read [1 2 1] at
    /// four of these turns.
    @Test(arguments: 0..<8)
    func theDescriptionsBeamIsNearest123(_ turn: Int) throws {
        let solver = Self.indexer.solver, target = simd_normalize(SIMD3(1.0, 2, 3))
        let truth = try CrystalOrientation(zoneAxis: SIMD3(1, 1, 2), inPlaneAngle: 0.1 + Double(turn) * .pi / 4, cell: Self.aluminium.cell)
        let (spots, intensities) = try Self.planted(truth)
        let r = try #require(Self.indexer.index(spots: spots, intensities: intensities))
        for o in [r.best] + r.alternatives {
            let beam = o.orientation.matrix.columns.2
            let nearest = solver.rotations.map { simd_dot($0 * beam, target) }.max() ?? 1
            #expect(simd_dot(beam, target) >= nearest - 1e-6, "\(o.positions.zoneAxis)")
        }
    }

    /// Tetragonal cells near cubic: under a stretch of a few percent their [100] and [001] patterns lie on each other to the last spot, so
    /// the positions cannot choose and the intensities must. On iron (martensite, c/a 1.046) the first zone the positions give is the
    /// wrong one; on indium (c/a 1.076) the right one. Where the intensities are close too, the other zone is named with the stretch it needs.
    @Test(arguments: [(26, SIMD3(1, 0, 0), 1.02, 0.0), (26, SIMD3(1, 0, 0), 1.02, 0.39), (26, SIMD3(0, 0, 1), 1.02, 0.0), (26, SIMD3(0, 0, 1), 1.02, 0.39),
                      (49, SIMD3(1, 0, 0), 1.03, 0.5), (49, SIMD3(0, 0, 1), 1.05, 1.9), (49, SIMD3(1, 1, 1), 1.03, 0.35)])
    func aZoneAxisTheStretchCanHideIsRightOrNamed(_ z: Int, _ zone: SIMD3<Int>, _ ratio: Double, _ axis: Double) throws {
        let fcc = [SIMD3(0.0, 0, 0), SIMD3(0, 0.5, 0.5), SIMD3(0.5, 0, 0.5), SIMD3(0.5, 0.5, 0)], bcc = [SIMD3(0.0, 0, 0), SIMD3(0.5, 0.5, 0.5)]
        let (a, c, atoms) = z == 26 ? (2.85, 2.98, bcc) : (4.599, 4.947, fcc)
        let crystal = CrystalStructure.detectingSymmetry(cell: UnitCell(a: a, b: a, c: c, alphaDeg: 90, betaDeg: 90, gammaDeg: 90),
                                                         sites: atoms.map { AtomSite(z: z, fractional: $0) }, conventional: false)
        let indexer = try PatternOrientation(structure: crystal, volts: 200_000)
        let truth = try CrystalOrientation(zoneAxis: zone, inPlaneAngle: 0.8, cell: crystal.cell).tilted(by: SIMD2(0.6, -0.4) * Self.degree)
        let p = try SpotPattern.simulate(crystal, orientation: truth, volts: 200_000, kMax: 1.2).spots.sorted { $0.intensity > $1.intensity }.prefix(40)
        let stretch = PatternStretch(ratio: ratio, axisRad: axis).applying
        let r = try #require(indexer.index(spots: p.map { stretch * $0.position }, intensities: p.map(\.intensity), stretchLimit: 0.08))
        // On [1 1 1] the crystal turned half about the beam, its tilt reversed, gives the same pattern, and no symmetry of the crystal relates the
        // two (74.5° for indium). On iron stretched by 2 % along the axis that hides it, [1 0 0] and [0 0 1] differ by less than 1e-4 too. Which comes
        // first is a convention, not the truth.
        let equal = [r.best] + r.alternatives.filter { $0.evidence >= r.best.evidence - 1e-4 }
        func off(_ o: IndexedOrientation) -> Double { indexer.solver.angle(between: o.orientation, and: truth, includingHalfTurn: false) / Self.degree }
        let found = try #require(equal.first { off($0) <= 2 }, "\(zone): best \(r.best.positions.zoneAxis), \(off(r.best))° off, \(r.alternatives.count) alternatives")
        #expect(abs((found.stretch?.ratio ?? 1) - ratio) <= 5e-3)
        if z == 26, zone.x == 1 {
            let other = try #require(([r.best] + r.alternatives).first { abs($0.positions.zoneAxis.w) == 1 && $0.positions.zoneAxis.u == 0 && $0.positions.zoneAxis.v == 0 })
            #expect(try #require(other.stretch).ratio > ratio + 0.01, "[001] needs a stretch of its own")
        }
    }

    /// Intensities that say nothing (all zero) rank no orientation above another and fix no tilt: the positions choose, so the answer explains
    /// every spot, and it is flagged.
    /// Red with the agreement of −1 multiplied by the share of the spots, and red with the crystal's axes alone ordering equal evidence:
    /// an orientation that explains 2 of the 28 spots of [001] came first.
    @Test(arguments: [SIMD3(0, 0, 1), SIMD3(0, 1, 1), SIMD3(1, 1, 2)]) func zeroIntensitiesRankNothing(zone: SIMD3<Int>) throws {
        let truth = try CrystalOrientation(zoneAxis: zone, inPlaneAngle: 0.3, cell: Self.aluminium.cell)
        let (spots, _) = try Self.planted(truth)
        let r = try #require(Self.indexer.index(spots: spots, intensities: spots.map { _ in 0 }))
        #expect(r.best.positions.matched == spots.count)
        #expect(r.isFlagged())
        #expect(Self.error(r, truth).any <= 5 * Self.degree)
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
