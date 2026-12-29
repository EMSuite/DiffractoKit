//
//  IndexMatrixTests.swift
//  Role: the Index reference matrix. `PatternOrientation.index` on py4DSTEM-planted spot patterns of eight crystals of
//        five systems (fcc Au, rock-salt MgO, bcc Fe, perovskite SrTiO3, hcp Mg and Zr, rutile TiO2, 2H-WS2), read from
//        Tests/DiffractoOrientationTests/Fixtures/index-matrix-planted.json (tools/pins/index-matrix/planted.py: py4DSTEM
//        f050d207 `generate_diffraction_pattern` at known orientations, `orientation_plan(zone_axis_range='auto')` and
//        `match_single_pattern(num_matches_return=5)`). Per crystal 8 zone-axis classes at 0, 1 and 2 degrees of tilt (48
//        cases) and 10 random orientations.
//  Done when (the rule of PatternOrientationPlantedTests, docs/parity.md P45): wherever py4DSTEM's answer is within its 2°
//  step of the truth, the kit's is too (the best, or a flagged alternative); no answer more than 2° off goes unflagged; and
//  the truth is the best or an alternative on every pattern. How often it is the best is no measure: where it is an
//  alternative the two agree but for rounding (the largest gap is 3e-6), and a convention orders them.
//  The same patterns stretched by a known 3.5 and 7 % (docs/parity.md P62) come back through `index(…, stretchLimit:)`.
//  Four of the tests read a part of the patterns on a pull request into another branch than main (`PlantedSets`).
//

import DiffractoKitTestSupport
import Foundation
import Testing
import simd
import DiffractoCore
import DiffractoGeometry
import DiffractoOrientation

private struct MatrixCase: Decodable {
    let set: String
    let zone: [Int]?
    let tilt: Double?
    let matrix: [Double]
    /// qx, qy, intensity per spot
    let spots: [Double]
    let py4dstem: [[Double]]
}
private struct MatrixPhase: Decodable { let name: String; let cell: [Double]; let z: [Int]; let frac: [[Double]]; let cases: [MatrixCase] }
private struct MatrixFile: Decodable { let versions: [String: String]; let volts: Double; let phases: [MatrixPhase] }

private enum IndexMatrix {
    static let file: MatrixFile = {
        let url = FixtureDirs.fixtures(of: "DiffractoOrientationTests").appendingPathComponent("index-matrix-planted.json")
        do { return try JSONDecoder().decode(MatrixFile.self, from: Data(contentsOf: url)) } catch { fatalError("\(error)") }
    }()
    static let phases = ["Au", "MgO", "Fe", "SrTiO3", "Mg", "Zr", "TiO2", "WS2"]

    /// The crystal's place among them: where a part of its patterns starts (`PlantedSets.part`).
    static func turn(_ name: String) -> Int { phases.firstIndex(of: name) ?? 0 }

    static func structure(_ phase: MatrixPhase) -> CrystalStructure {
        let c = phase.cell
        let cell = UnitCell(a: c[0], b: c[1], c: c[2], alphaDeg: c[3], betaDeg: c[4], gammaDeg: c[5])
        let sites = zip(phase.z, phase.frac).map { AtomSite(z: $0.0, fractional: SIMD3($0.1[0], $0.1[1], $0.1[2])) }
        return CrystalStructure.detectingSymmetry(cell: cell, sites: sites, conventional: false)
    }
    static func spots(_ p: MatrixCase) -> (spots: [SIMD2<Double>], intensities: [Double]) {
        let xyI = stride(from: 0, to: p.spots.count, by: 3)
        return (xyI.map { SIMD2(p.spots[$0], p.spots[$0 + 1]) }, xyI.map { p.spots[$0 + 2] })
    }
    static func matrix(_ m: [Double]) -> simd_double3x3 {
        simd_double3x3(rows: [SIMD3(m[0], m[1], m[2]), SIMD3(m[3], m[4], m[5]), SIMD3(m[6], m[7], m[8])])
    }
}

@Suite("Index matrix: PatternOrientation on eight crystals planted by py4DSTEM (f050d207), its match_single_pattern alongside")
struct IndexMatrixTests {

    @Test func fixtureCoversTheMatrix() {
        #expect(IndexMatrix.file.versions["py4DSTEM"] == "0.14.19")
        #expect(IndexMatrix.file.phases.map(\.name) == IndexMatrix.phases)
        for p in IndexMatrix.file.phases {
            #expect(p.cases.filter { $0.set == "zones" }.count == 48, "\(p.name) zones")
            #expect(p.cases.filter { $0.set == "random" }.count == 10, "\(p.name) random")
        }
    }

    @Test(arguments: IndexMatrix.phases)
    func rightWherePy4DSTEMIsRightAndNeverWrongUnflagged(_ name: String) throws {
        let phase = try #require(IndexMatrix.file.phases.first { $0.name == name })
        let indexer = try PatternOrientation(structure: IndexMatrix.structure(phase), volts: IndexMatrix.file.volts)
        let solver = indexer.solver
        let degree = Double.pi / 180, right = 2 * degree
        var errors: [Double] = []
        var counts = (right: 0, named: 0, alone: 0, flagged: 0, py4DSTEMRight: 0, cases: 0)
        for p in phase.cases {
            counts.cases += 1
            let truth = try CrystalOrientation(matrix: IndexMatrix.matrix(p.matrix))
            let (spots, intensities) = IndexMatrix.spots(p)
            let label = "\(name) \(p.zone.map { "\($0)" } ?? "random") tilt \(p.tilt ?? .nan)"
            guard let r = indexer.index(spots: spots, intensities: intensities) else {
                Issue.record("\(label): no answer")
                continue
            }
            func off(_ o: CrystalOrientation) -> Double { solver.angle(between: o, and: truth, includingHalfTurn: false) }
            let best = off(r.best.orientation)
            let anyRight = ([r.best] + r.alternatives).contains { off($0.orientation) <= right }
            let flagged = r.isFlagged()
            let py = try off(CrystalOrientation(matrix: IndexMatrix.matrix(p.py4dstem[0])))
            // Orientations of equal evidence come in a fixed order that says nothing about the truth: any of them right is right.
            let equal = ([r.best] + r.alternatives.filter { $0.evidence >= r.best.evidence - 1e-4 }).map { off($0.orientation) }.min() ?? best
            if equal <= right { counts.right += 1; errors.append(equal) }
            if anyRight { counts.named += 1 }
            if best <= right && !flagged { counts.alone += 1 }
            if flagged { counts.flagged += 1 }
            if py <= right { counts.py4DSTEMRight += 1 }
            let message = "\(label): best \(best / degree)°, py4DSTEM \(py / degree)°, \(r.alternatives.count) alternatives, spread \(r.best.tiltSpread / degree)°"
            if py <= right { #expect(best <= right || (anyRight && flagged), "\(message)") }
            #expect(best <= right || flagged, "\(message)")
        }
        errors.sort()
        let median = errors.isEmpty ? .nan : errors[errors.count / 2] / degree
        print("Index matrix \(name): \(counts.cases) cases, right \(counts.right) (unflagged \(counts.alone)) named \(counts.named) flagged \(counts.flagged), py4DSTEM right \(counts.py4DSTEMRight); median \(median)°, worst right \((errors.last ?? .nan) / degree)°")
        // the best, or an alternative that agrees as well, on every pattern
        #expect(counts.named == counts.cases)
    }

    /// The same pattern with its spots in another order and its intensities in another unit has the same first answer (within the 1° that makes two
    /// orientations one), also where two fit equally (a zero layer and its half turn about the beam, whose evidence differs by rounding alone).
    /// Red before: 92 of the 464 patterns gave another first answer, flagged, for one of three orders. In part: 67 patterns, all tilts of each crystal.
    @Test(arguments: IndexMatrix.phases)
    func theOrderOfTheSpotsChoosesNothing(_ name: String) throws {
        let phase = try #require(IndexMatrix.file.phases.first { $0.name == name })
        let indexer = try PatternOrientation(structure: IndexMatrix.structure(phase), volts: IndexMatrix.file.volts)
        let count = phase.cases.count, read = PlantedSets.areWhole ? Array(0 ..< count) : PlantedSets.part(count, every: 7, turn: IndexMatrix.turn(name))
        for (place, n) in read.enumerated() {
            let (spots, intensities) = IndexMatrix.spots(phase.cases[n]), stretch = PatternStretch(ratio: 1.05, axisRad: 0.37 * Double(n)).applying
            let r = try #require(indexer.index(spots: spots, intensities: intensities))
            let again = try #require(indexer.index(spots: spots.reversed(), intensities: intensities.reversed().map { 3.7 * $0 }))
            let off = indexer.solver.angle(between: r.best.orientation, and: again.best.orientation, includingHalfTurn: false) * 180 / .pi
            #expect(off <= 1, "\(name) \(n): \(off)° apart")
            guard place % 9 == 0, let s = indexer.index(spots: spots.map { stretch * $0 }, intensities: intensities, stretchLimit: 0.08) else { continue }
            let t = try #require(indexer.index(spots: spots.reversed().map { stretch * $0 }, intensities: intensities.reversed(), stretchLimit: 0.08))
            let apart = indexer.solver.angle(between: s.best.orientation, and: t.best.orientation, includingHalfTurn: false) * 180 / .pi
            #expect(apart <= 1, "\(name) \(n) stretched: \(apart)° apart")
        }
    }

    /// The patterns as a square camera frame records them, 0.8 Å⁻¹ to each side of a point 0.24 Å⁻¹ off the beam: the spots beyond its edge are not
    /// missing (`TiltRefinement.swift`). The planted orientation is named on 320 of the 321 patterns with 8 spots or more on the frame, and no wrong one
    /// stands without a flag. Red when a prediction counts up to the |q| of the longest spot: 251, and 20 wrong ones without a flag.
    /// In part: 67 patterns, all tilts of each crystal but 1° of gold.
    @Test(arguments: IndexMatrix.phases)
    func aFrameOffTheBeamsCentreMovesNothing(_ name: String) throws {
        let phase = try #require(IndexMatrix.file.phases.first { $0.name == name })
        let indexer = try PatternOrientation(structure: IndexMatrix.structure(phase), volts: IndexMatrix.file.volts)
        let limit = 2 * Double.pi / 180
        var cases = 0, named = 0
        let count = phase.cases.count
        for n in PlantedSets.areWhole ? Array(0 ..< count) : PlantedSets.part(count, every: 5, turn: IndexMatrix.turn(name)) {
            let p = phase.cases[n], (spots, intensities) = IndexMatrix.spots(p)
            let seen = spots.indices.filter { abs(spots[$0].x - 0.2) <= 0.8 && abs(spots[$0].y + 0.13) <= 0.8 }
            guard seen.count >= 8 else { continue }
            cases += 1
            let r = try #require(indexer.index(spots: seen.map { spots[$0] }, intensities: seen.map { intensities[$0] }))
            let truth = try CrystalOrientation(matrix: IndexMatrix.matrix(p.matrix))
            func isRight(_ o: IndexedOrientation) -> Bool { indexer.solver.angle(between: o.orientation, and: truth, includingHalfTurn: false) <= limit }
            if ([r.best] + r.alternatives).contains(where: isRight) { named += 1 }
            #expect(isRight(r.best) || r.isFlagged(), "\(name) \(n): wrong and not flagged")
        }
        print("Index matrix, frame off centre \(name): named in \(named) of \(cases)")
        #expect(cases - named <= max(1, cases / 20), "\(name): \(named) of \(cases)")
    }

    /// Two grains in one pattern (#312): the strongest 16, 24 or 40 spots of one with the strongest 6, 10 or 10 of another. The grain with more spots is
    /// the best answer or an alternative in all but one, or one in twenty, of a crystal's patterns, and an answer that is neither is flagged.
    /// Red before, ranked on the intensities alone: Au, MgO and Fe (108 of 135 named), Zr (55 of 58) and an unflagged answer on TiO2.
    /// In part: 85 pairs, all tilts of each crystal.
    @Test(arguments: IndexMatrix.phases)
    func aSecondGrainDoesNotHideTheFirst(_ name: String) throws {
        let phase = try #require(IndexMatrix.file.phases.first { $0.name == name })
        let indexer = try PatternOrientation(structure: IndexMatrix.structure(phase), volts: IndexMatrix.file.volts)
        let limit = 2 * Double.pi / 180, sizes = [(16, 6), (24, 10), (40, 10)]
        func strongest(_ p: MatrixCase, _ count: Int) -> (spots: [SIMD2<Double>], intensities: [Double]) {
            let (spots, intensities) = IndexMatrix.spots(p)
            let order = intensities.indices.sorted { intensities[$0] > intensities[$1] }.prefix(count), top = intensities.max() ?? 1
            return (order.map { spots[$0] }, order.map { intensities[$0] / top })
        }
        let cases = phase.cases.filter { $0.spots.count >= 3 * 12 }
        var named = 0, count = 0
        for n in PlantedSets.areWhole ? Array(0 ..< cases.count) : PlantedSets.part(cases.count, every: 5, turn: IndexMatrix.turn(name)) {
            count += 1
            let p = cases[n], size = sizes[n % 3], other = cases[(n + 7) % cases.count]
            let one = strongest(p, size.0), two = strongest(other, size.1)
            let r = try #require(indexer.index(spots: one.spots + two.spots, intensities: one.intensities + two.intensities))
            func isWithin(_ o: IndexedOrientation, _ q: MatrixCase) throws -> Bool {
                let truth = try CrystalOrientation(matrix: IndexMatrix.matrix(q.matrix))
                return indexer.solver.angle(between: o.orientation, and: truth, includingHalfTurn: false) <= limit
            }
            if try ([r.best] + r.alternatives).contains(where: { try isWithin($0, p) }) { named += 1 }
            #expect(try r.isFlagged() || isWithin(r.best, p) || isWithin(r.best, other), "\(name) \(n): neither grain and not flagged")
        }
        print("Index matrix, two grains \(name): the first named in \(named) of \(count)")
        #expect(count - named <= max(1, count / 20), "\(name): \(named) of \(count)")
    }

    /// Every fourth pattern of the matrix with 12 spots or more (two fix any stretch; in part 39 patterns, at least two tilts of each crystal and all of
    /// them together), stretched by a known ratio along an axis that turns from pattern to pattern: the orientation is among
    /// the answers and the stretch is measured, where the plain call finds almost none; unstretched, the answer is the plain one.
    /// The patterns of the other crystals, indexed as this one, show what the extra freedom costs.
    @Test(arguments: IndexMatrix.phases)
    func aKnownStretchComesBack(_ name: String) throws {
        let phase = try #require(IndexMatrix.file.phases.first { $0.name == name })
        let indexer = try PatternOrientation(structure: IndexMatrix.structure(phase), volts: IndexMatrix.file.volts)
        let degree = Double.pi / 180, limit = 0.08
        func isRight(_ r: PatternOrientationResult?, _ truth: CrystalOrientation) -> Bool {
            guard let r else { return false }
            return ([r.best] + r.alternatives).contains { indexer.solver.angle(between: $0.orientation, and: truth, includingHalfTurn: false) <= 2 * degree }
        }
        let count = phase.cases.count, turn = IndexMatrix.turn(name)
        let read = PlantedSets.areWhole ? PlantedSets.part(count, every: 4) : PlantedSets.part(count, every: 11, turn: turn)
        let cases = read.map { phase.cases[$0] }.filter { $0.spots.count >= 3 * 12 }
        var lines: [String] = []
        for ratio in [1.035, 1.07] {
            var plain = 0, right = 0, ratioOff = 0.0
            for (n, p) in cases.enumerated() {
                let truth = try CrystalOrientation(matrix: IndexMatrix.matrix(p.matrix))
                let stretch = PatternStretch(ratio: ratio, axisRad: (0.37 * Double(n)).truncatingRemainder(dividingBy: .pi))
                let (spots, intensities) = IndexMatrix.spots(p)
                let measured = spots.map { stretch.applying * $0 }
                if isRight(indexer.index(spots: measured, intensities: intensities), truth) { plain += 1 }
                let r = indexer.index(spots: measured, intensities: intensities, stretchLimit: limit)
                if isRight(r, truth) { right += 1; ratioOff = max(ratioOff, abs((r?.stretch?.ratio ?? 1) - ratio)) } else if let r {
                    // A wrong answer with a stretch is flagged; without one it stays under the solver's least agreement, so it reads as poor.
                    let isPoor = r.stretch == nil && r.best.positions.agreement < indexer.solver.settings.minimumAgreement
                    #expect(r.isFlagged() || isPoor, "\(name) \(p.zone.map { "\($0)" } ?? "random") at \(ratio): wrong and not flagged")
                }
            }
            lines.append("\(ratio): right \(right) (plain \(plain)) of \(cases.count), ratio off \(ratioOff)")
            #expect(right >= cases.count - 1, "\(name) at \(ratio): \(right) of \(cases.count)")
            // the control: without a stretch most patterns stay unfound (at most 2 of a crystal's 8 to 15 come out, MgO at 1.035)
            #expect(plain <= min(2, cases.count / 3), "\(name) at \(ratio): the plain call has \(plain) right")
            #expect(ratioOff <= 0.01, "\(name) at \(ratio): the stretch is off by \(ratioOff)")
        }
        for p in cases {
            let (spots, intensities) = IndexMatrix.spots(p)
            let plain = indexer.index(spots: spots, intensities: intensities)
            #expect(indexer.index(spots: spots, intensities: intensities, stretchLimit: limit) == plain)
        }
        // Wrong crystals: an answer that explains most of the pattern (agreement 0.85 on 12 spots), before and after.
        var wrong = (cases: 0, plain: 0, stretched: 0)
        for other in IndexMatrix.file.phases where other.name != name {
            // Three patterns of each, at 0, 1 and 2 degrees; in part one of them, the tilt in turn.
            let three = [1, 21, 41]
            for p in (PlantedSets.areWhole ? three : [three[(turn + IndexMatrix.turn(other.name)) % 3]]).map({ other.cases[$0] }) {
                let (spots, intensities) = IndexMatrix.spots(p)
                func explains(_ r: PatternOrientationResult?) -> Bool { r.map { $0.best.positions.agreement >= 0.85 && $0.best.positions.matched >= 12 } ?? false }
                wrong.cases += 1
                if explains(indexer.index(spots: spots, intensities: intensities)) { wrong.plain += 1 }
                if explains(indexer.index(spots: spots, intensities: intensities, stretchLimit: limit)) { wrong.stretched += 1 }
            }
        }
        lines.append("other crystals: \(wrong.plain) explained, \(wrong.stretched) with a stretch, of \(wrong.cases)")
        print("Index matrix stretched \(name): " + lines.joined(separator: "; "))
        #expect(wrong.stretched - wrong.plain <= wrong.cases / 5)
    }
}
