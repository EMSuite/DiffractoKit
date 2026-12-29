//
//  IndexDynamicalTests.swift
//  Role: `PatternOrientation.index` and `PhaseFinder.rank(spots:)` on spot patterns with dynamical intensities, beside
//        py4DSTEM's own answers, read from Tests/DiffractoOrientationTests/Fixtures/index-dynamical-planted.json
//        (tools/pins/index-dynamical/planted.py: py4DSTEM f050d207's Bloch waves at 300 Å, a parallel beam and a 1° precession
//        cone, ten crystals, 6 zone axes at 0, 1, 2 and 3 degrees; `match_orientations` with `zone_axis_range='auto'` and
//        `CrystalPhase.quantify_single_pattern(single_phase=True)` at their defaults).
//  Done when (docs/parity.md P65): kinematic intensities only roughly describe a real foil, so no fixed error is asked for:
//  the kit's beam direction is no further from the truth than py4DSTEM's, in the median of each condition and of the tilted
//  patterns, and no more often over 5° off; the kit names the true phase at least as often as py4DSTEM, which takes the
//  scale as calibrated, also with the scale free by 3 % (the default); the true phase is always in the first tie, and no wrong
//  phase stands alone.
//

import DiffractoKitTestSupport
import Foundation
import Testing
import simd
import DiffractoCore
import DiffractoGeometry
import DiffractoOrientation

private struct DynamicalCase: Decodable {
    let phase: Int
    let condition: String
    let zone: [Int]
    let tilt: Double
    let matrix: [Double]
    /// qx, qy, intensity per spot
    let spots: [Double]
    let py4dstem: [Double]
    /// py4DSTEM's phase, on the patterns at 1° only
    let py4dstem_phase: Int?

    var positions: [SIMD2<Double>] { stride(from: 0, to: spots.count, by: 3).map { SIMD2(spots[$0], spots[$0 + 1]) } }
    var intensities: [Double] { stride(from: 2, to: spots.count, by: 3).map { spots[$0] } }
}
private struct DynamicalPhase: Decodable { let name: String; let cell: [Double]; let z: [Int]; let frac: [[Double]] }
private struct DynamicalFile: Decodable {
    let versions: [String: String]
    let volts: Double
    let phases: [DynamicalPhase]
    let cases: [DynamicalCase]
}

private enum Dynamical {
    static let file: DynamicalFile = {
        let url = FixtureDirs.fixtures(of: "DiffractoOrientationTests").appendingPathComponent("index-dynamical-planted.json")
        do { return try JSONDecoder().decode(DynamicalFile.self, from: Data(contentsOf: url)) } catch { fatalError("\(error)") }
    }()
    static let conditions = ["parallel", "precession"]

    static let structures: [CrystalStructure] = file.phases.map { p in
        let c = p.cell
        let cell = UnitCell(a: c[0], b: c[1], c: c[2], alphaDeg: c[3], betaDeg: c[4], gammaDeg: c[5])
        let sites = zip(p.z, p.frac).map { AtomSite(z: $0.0, fractional: SIMD3($0.1[0], $0.1[1], $0.1[2])) }
        return CrystalStructure.detectingSymmetry(cell: cell, sites: sites, conventional: false)
    }

    /// The beam direction in the crystal's frame: the third column of the row-major matrix.
    static func beam(_ m: [Double]) -> SIMD3<Double> { simd_normalize(SIMD3(m[2], m[5], m[8])) }

    /// Degrees between two beam directions of one crystal, over its proper rotations and the sign.
    static func apart(_ a: SIMD3<Double>, _ b: SIMD3<Double>, _ rotations: [simd_double3x3]) -> Double {
        let cosine = rotations.map { abs(simd_dot(a, $0 * b)) }.max() ?? 0
        return acos(min(1, cosine)) * 180 / .pi
    }

    static func median(_ x: [Double]) -> Double {
        let s = x.sorted()
        return s.isEmpty ? .nan : s[s.count / 2]
    }
}

@Suite("Index and Find Phases on dynamical intensities, py4DSTEM's (f050d207) answers alongside")
struct IndexDynamicalTests {

    @Test func fixtureCoversTheSet() {
        let file = Dynamical.file
        #expect(file.versions["py4DSTEM"] == "0.14.19" && file.phases.count == 10)
        for i in file.phases.indices {
            for c in Dynamical.conditions {
                let n = file.cases.filter { $0.phase == i && $0.condition == c }.count
                #expect(n >= 22, "\(file.phases[i].name) \(c): \(n) of 24 patterns")
            }
        }
    }

    /// Mutation: `TiltSettings.intensityPower` 0.5 (amplitudes) puts the tilted patterns' median past py4DSTEM's;
    /// `detectionMargin` 0 fails `atTheDefaultMarginAMissingSpotCountsFromSixteenTimesTheWeakest` instead.
    @Test(arguments: Dynamical.conditions)
    func theBeamDirectionIsNoFurtherOffThanPy4DSTEMs(_ condition: String) throws {
        let file = Dynamical.file
        var kit: [(tilt: Double, error: Double)] = [], py: [(tilt: Double, error: Double)] = []
        var unflagged = (count: 0, over2: 0, over5: 0)
        for (i, structure) in Dynamical.structures.enumerated() {
            let indexer = try PatternOrientation(structure: structure, volts: file.volts)
            let rotations = DoubleTiltHolder.properRotations(of: structure)
            for p in file.cases where p.phase == i && p.condition == condition {
                let truth = Dynamical.beam(p.matrix)
                let r = try #require(indexer.index(spots: p.positions, intensities: p.intensities),
                                     "\(file.phases[i].name) \(p.zone) tilt \(p.tilt): no answer")
                let error = Dynamical.apart(simd_normalize(r.best.orientation.matrix.columns.2), truth, rotations)
                kit.append((p.tilt, error))
                py.append((p.tilt, Dynamical.apart(Dynamical.beam(p.py4dstem), truth, rotations)))
                if !r.isFlagged() {
                    unflagged.count += 1
                    if error > 2 { unflagged.over2 += 1 }
                    if error > 5 { unflagged.over5 += 1 }
                }
            }
        }
        func summary(_ x: [(tilt: Double, error: Double)]) -> (median: Double, tilted: Double, over5: Int) {
            (Dynamical.median(x.map(\.error)), Dynamical.median(x.filter { $0.tilt >= 2 }.map(\.error)),
             x.filter { $0.error > 5 }.count)
        }
        let k = summary(kit), y = summary(py)
        print("Index dynamical \(condition): \(kit.count) patterns, kit median \(k.median)°, tilted \(k.tilted)°, over 5° \(k.over5); "
              + "py4DSTEM \(y.median)°, \(y.tilted)°, \(y.over5); unflagged \(unflagged)")
        for t in [0.0, 1, 2, 3] {
            print("  tilt \(t): kit \(Dynamical.median(kit.filter { $0.tilt == t }.map(\.error)))°, "
                  + "py4DSTEM \(Dynamical.median(py.filter { $0.tilt == t }.map(\.error)))°")
        }
        #expect(k.median <= y.median, "median \(k.median)° against py4DSTEM's \(y.median)°")
        #expect(k.tilted <= y.tilted, "tilted 2° and 3°: median \(k.tilted)° against py4DSTEM's \(y.tilted)°")
        #expect(k.over5 <= y.over5, "\(k.over5) over 5° off against py4DSTEM's \(y.over5)")
    }

    /// The same pattern with its spots in another order, its intensities in another unit and its lengths off by 1e-10 has the same first answer.
    /// Red without the rule for equal evidence: in nine of the ten crystals, up to 78° apart. In part: 69 of the patterns, all tilts and zones of
    /// each crystal and both beams.
    @Test(arguments: Dynamical.structures.indices)
    func theOrderOfTheSpotsChoosesNothing(_ i: Int) throws {
        let file = Dynamical.file, indexer = try PatternOrientation(structure: Dynamical.structures[i], volts: file.volts)
        let own = file.cases.enumerated().filter { $0.element.phase == i }
        for (n, p) in PlantedSets.areWhole ? own.filter({ $0.offset % 3 == 2 }) : PlantedSets.part(own.count, every: 7, turn: i).map({ own[$0] }) {
            let r = try #require(indexer.index(spots: p.positions, intensities: p.intensities))
            let again = try #require(indexer.index(spots: p.positions.reversed().map { $0 * (1 + 1e-10) }, intensities: p.intensities.reversed().map { 3.7 * $0 }))
            let off = indexer.solver.angle(between: r.best.orientation, and: again.best.orientation, includingHalfTurn: false) * 180 / .pi
            #expect(off <= 1, "\(file.phases[i].name) \(n) \(p.zone) tilt \(p.tilt): \(off)° apart")
        }
    }

    /// Magnesium with the ten strongest spots of a second grain, stretched by 5 %. With the stretch taken out the last pass alone prefers an
    /// orientation that explains 18 of the 30 spots; the zone that needed the stretch explains 20 and stays the answer, not the 6 spots of the
    /// answer without a stretch. One of 903 stretched patterns of two grains (P59's and these) needed that rule when they were counted, on 28 Dec 2026.
    @Test func theZoneThatNeedsTheStretchStays() throws {
        let file = Dynamical.file, mg = try #require(file.phases.firstIndex { $0.name == "Mg" })
        let cases = file.cases.filter { $0.phase == mg }, first = cases[14], second = cases[21]
        func strongest(_ p: DynamicalCase, _ count: Int) -> (spots: [SIMD2<Double>], intensities: [Double]) {
            let spots = p.positions, intensities = p.intensities, top = intensities.max() ?? 1
            let order = intensities.indices.sorted { intensities[$0] > intensities[$1] }.prefix(count)
            return (order.map { spots[$0] }, order.map { intensities[$0] / top })
        }
        let one = strongest(first, 40), two = strongest(second, 10)
        let stretch = PatternStretch(ratio: 1.05, axisRad: (0.37 * 14).truncatingRemainder(dividingBy: .pi)).applying
        let indexer = try PatternOrientation(structure: Dynamical.structures[mg], volts: file.volts)
        let r = try #require(indexer.index(spots: (one.spots + two.spots).map { stretch * $0 }, intensities: one.intensities + two.intensities, stretchLimit: 0.08))
        let truth = Dynamical.beam(first.matrix), rotations = DoubleTiltHolder.properRotations(of: Dynamical.structures[mg])
        let error = Dynamical.apart(simd_normalize(r.best.orientation.matrix.columns.2), truth, rotations)
        #expect(abs(try #require(r.stretch).ratio - 1.05) <= 0.01)
        #expect(r.best.positions.matched == 20)
        #expect(error <= 2, "\(error)° off")
    }

    /// The crystal of each pattern among the ten: the kit's first, or its first tie, against py4DSTEM's `CrystalPhase`.
    /// In part: 24 of the 120 patterns, of all ten crystals and both beams (all 120 are tilted by 1°).
    @Test(arguments: [0, 0.03])
    func theTruePhaseIsNamedAsOftenAsByPy4DSTEM(_ scaleWindow: Double) throws {
        let file = Dynamical.file
        var counts = (first: 0, firstTie: 0, aloneAndWrong: 0, py4DSTEM: 0, cases: 0)
        let named = file.cases.filter { $0.py4dstem_phase != nil }
        for p in PlantedSets.areWhole ? named : PlantedSets.part(named.count, every: 5).map({ named[$0] }) {
            let ranked = try PhaseFinder.rank(spots: p.positions, candidates: Dynamical.structures, volts: file.volts,
                                              solverSettings: .init(scaleWindow: scaleWindow))
            let tie = ranked.filter { $0.tie == 0 }.map(\.candidate)
            counts.cases += 1
            if ranked[0].candidate == p.phase { counts.first += 1 }
            if tie.contains(p.phase) { counts.firstTie += 1 }
            if tie.count == 1, tie[0] != p.phase {
                counts.aloneAndWrong += 1
                print("  \(file.phases[p.phase].name) \(p.condition) \(p.zone) named \(file.phases[tie[0]].name), "
                      + "scale \(ranked[0].scale)")
            }
            if p.py4dstem_phase == p.phase { counts.py4DSTEM += 1 }
        }
        print("Find Phases dynamical, scale window \(scaleWindow): \(counts)")
        #expect(named.count == 120)
        // Up to 0.30.0 the free scale gave 108 first, 115 in the first tie and 5 named alone and wrong (#308).
        #expect(counts.first >= counts.py4DSTEM && counts.firstTie == counts.cases && counts.aloneAndWrong == 0)
    }
}
