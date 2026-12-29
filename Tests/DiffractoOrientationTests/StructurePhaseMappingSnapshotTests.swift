//
//  StructurePhaseMappingSnapshotTests.swift
//  4DSTEM-Studio#576: a finished phase run stored and rebuilt. The run of `StructurePhaseMappingTests` (Al + beta'' planted in
//  detector pixels) goes to a snapshot, its header through JSON as a consumer stores it, and back; every public value and
//  every later question about a position must come back the same, because a saved session offers the restored run as the run.
//

import Testing
import Foundation
import simd
import DiffractoCore
import DiffractoScattering
import DiffractoOrientation

@Suite struct StructurePhaseMappingSnapshotTests {
    typealias Base = StructurePhaseMappingTests
    static let matrix = StructurePhase(name: "Al", crystal: CrystalPresets.aluminum)
    static let beta = StructurePhase(name: "beta''", crystal: CrystalPresets.betaDoublePrime, excitationSlabInvAngstrom: 0.04)
    static let copper = StructurePhase(name: "Cu", crystal: CrystalPresets.copper)

    static func run(_ scan: [[SIMD2<Double>]], candidates: [StructurePhase], positions: [Bool]? = nil,
                    fitsDistortion: Bool = false) throws -> StructurePhaseMapping {
        var settings = StructurePhaseMappingSettings(reachInvAngstrom: Base.reach)
        settings.minimumPositions = 10
        settings.usesFittedMatrixDistortion = fitsDistortion
        return try #require(try PhaseVectorMatcher.mapFromStructures(
            scan: scan, scanWidth: Base.side, scanHeight: Base.side, matrix: matrix, candidates: candidates, settings: settings,
            originX: Base.origin, originY: Base.origin, invAngstromPerPixel: Base.q, positions: positions))
    }

    /// The planted scan, and its run with the one candidate that is there: made once for the tests that only read it.
    static let planted = Result { try Base.planted().scan }
    static let single = Result { try run(planted.get(), candidates: [beta]) }

    /// The snapshot as it comes back from a file: the header through JSON, the columns as they are.
    static func stored(_ snapshot: StructurePhaseMapping.Snapshot) throws -> StructurePhaseMapping.Snapshot {
        let json = try JSONEncoder().encode(snapshot.header)
        return .init(header: try JSONDecoder().decode(StructurePhaseMapping.Snapshot.Header.self, from: json), columns: snapshot.columns)
    }

    static func same(_ a: Double, _ b: Double) -> Bool { a == b || (a.isNaN && b.isNaN) }

    /// Every public value of the rebuilt run is the original's, and so is every answer about a position.
    /// Mutations: the residual's positions read from offset 0 at every position (claims change); the relationships of the
    /// second candidate given to the first; the distortion left out of the rebuilt run (claims and matches of the stretched
    /// scan change); a chosen region read as the whole scan.
    static func expectSame(_ run: StructurePhaseMapping, _ back: StructurePhaseMapping, scan: [[SIMD2<Double>]]) {
        #expect(back.map.width == run.map.width && back.map.height == run.map.height && back.map.phaseNames == run.map.phaseNames)
        #expect(back.map.matrixPhaseIndex == run.map.matrixPhaseIndex && back.map.matrixEntryIndex == run.map.matrixEntryIndex)
        #expect(back.wasRun == run.wasRun && back.noPhaseReasons == run.noPhaseReasons)
        #expect(back.matrixField == run.matrixField && back.regularizedPositionCount == run.regularizedPositionCount)
        #expect(back.matrixOrientations == run.matrixOrientations)
        #expect(back.residual == run.residual && back.matrixDistortion == run.matrixDistortion)
        #expect(back.classification.verdicts == run.classification.verdicts && back.classification.freeSearch == run.classification.freeSearch)
        #expect(back.classification.neighbourSupported == run.classification.neighbourSupported)
        #expect(back.classification.noBetterThanChance == run.classification.noBetterThanChance)
        #expect(zip(back.classification.relationAnglesRad, run.classification.relationAnglesRad).allSatisfy { same($0, $1) })
        #expect(back.classification.relationships.map { $0.map(\.relation) } == run.classification.relationships.map { $0.map(\.relation) })
        #expect(back.classification.relationships.map { $0.map(\.variants) } == run.classification.relationships.map { $0.map(\.variants) })
        #expect(back.classification.relationships.map { $0.map(\.positionCount) } == run.classification.relationships.map { $0.map(\.positionCount) })
        #expect(back.classification.relationships.map { $0.map(\.spreadRad) } == run.classification.relationships.map { $0.map(\.spreadRad) })
        #expect(back.matrixSymmetry.operators == run.matrixSymmetry.operators)
        #expect(back.candidateSymmetries.map(\.operators) == run.candidateSymmetries.map(\.operators))
        for i in scan.indices {
            let (a, b) = (back.map.results[i], run.map.results[i])
            #expect(a.verdict == b.verdict && a.phaseIndex == b.phaseIndex && a.matchedCount == b.matchedCount && a.survivingCount == b.survivingCount
                    && a.removedCount == b.removedCount && a.runnerUpPhaseIndex == b.runnerUpPhaseIndex && a.score.bitPattern == b.score.bitPattern
                    && a.runnerUpScore.bitPattern == b.runnerUpScore.bitPattern, "position \(i)")
            #expect(back.claims(at: i, peaks: scan[i]) == run.claims(at: i, peaks: scan[i]), "claims at \(i)")
            #expect(back.match(at: i, peaks: scan[i]) == run.match(at: i, peaks: scan[i]), "match at \(i)")
        }
        #expect(run.classification.relationships.contains { !$0.isEmpty }, "the planted scan teaches a relationship")
    }

    /// Two candidates, the second the one that is there, over the whole scan.
    @Test func aStoredRunComesBackAsTheRun() throws {
        let scan = try Self.planted.get()
        let run = try Self.run(scan, candidates: [Self.copper, Self.beta])
        let back = try StructurePhaseMapping(snapshot: Self.stored(run.snapshot), matrix: Self.matrix, candidates: [Self.copper, Self.beta])
        Self.expectSame(run, back, scan: scan)
        // Stored again it is the same data, so a session saved twice does not drift.
        #expect(back.snapshot == run.snapshot)
    }

    /// Positions refused as no better than chance (DiffractoKit#301) come back refused, without the refused phase's numbers in the map.
    /// Mutations: the flags rebuilt as false; the map rebuilt without them.
    @Test func aStoredRunKeepsWhatChanceRefused() throws {
        let scan = ChanceMatchRuleTests.withFalseDisks(try Self.planted.get(), count: 2, seed: 1)
        let run = try Self.run(scan, candidates: [Self.beta])
        #expect(run.noPhaseReasons.contains(.noBetterThanChance) && run.snapshot.header.settings.falseDiscoveryRate == 0.05)
        let back = try StructurePhaseMapping(snapshot: Self.stored(run.snapshot), matrix: Self.matrix, candidates: [Self.beta])
        Self.expectSame(run, back, scan: scan)
        #expect(back.snapshot == run.snapshot)
    }

    /// The fitted distortion and a chosen region, at `Float` pixel positions as an application holds them.
    @Test func aStoredRunKeepsItsDistortionAndItsRegion() throws {
        let stretch = MatrixSpotDistortionTests.stretch(ratio: 1.05, axisDeg: 166.3, scale: 1)
        let centre = SIMD2(Double(Base.origin), Double(Base.origin))
        let scan = try Self.planted.get().map { peaks in
            peaks.map { p -> SIMD2<Double> in
                let q = centre + stretch * (p - centre)
                return SIMD2(Double(Float(q.x)), Double(Float(q.y)))
            }
        }
        let region = scan.indices.map { $0 % Base.side < 11 && $0 / Base.side < 9 }
        let run = try Self.run(scan, candidates: [Self.beta], positions: region, fitsDistortion: true)
        #expect(run.matrixDistortion != nil && run.wasRun == region)
        let snapshot = run.snapshot
        guard case .float32 = snapshot.columns["residual.position"] else { Issue.record("Float positions are stored as float32"); return }
        Self.expectSame(run, try StructurePhaseMapping(snapshot: Self.stored(snapshot), matrix: Self.matrix, candidates: [Self.beta]), scan: scan)
    }

    /// A stored run is never read as another: another structure, a missing candidate, a later schema, a reflection list that
    /// is no longer computed alike, a column that is missing, too short, of another type, or out of range.
    @Test func aRunThatCannotBeRebuiltIsRefusedByName() throws {
        let run = try Self.single.get()
        let good = run.snapshot
        func refusal(_ matrix: StructurePhase = Self.matrix, _ candidates: [StructurePhase] = [Self.beta],
                     _ change: (inout StructurePhaseMapping.Snapshot) -> Void = { _ in }) -> StructurePhaseMapping.Snapshot.RestoreError? {
            var snapshot = good
            change(&snapshot)
            do { _ = try StructurePhaseMapping(snapshot: snapshot, matrix: matrix, candidates: candidates); return nil } catch { return error }
        }
        #expect(refusal() == nil)
        #expect(refusal(Self.copper) == .otherStructure("Cu"))
        #expect(refusal(Self.matrix, [Self.copper]) == .otherStructure("Cu"))
        #expect(refusal(Self.matrix, []) == .otherCandidateCount(expected: 1, given: 0))
        #expect(refusal { $0.header.schemaVersion = 3 } == .newerSchema(3))
        #expect(refusal { $0.header.schemaVersion = 0 } == .malformed("the schema version"))
        #expect(refusal { $0.header.fingerprintVersion += 1 } == .otherFingerprintVersion(good.header.fingerprintVersion + 1))
        #expect(refusal { $0.header.reflectionCounts[1] += 1 } == .otherReflections("beta''"))
        #expect(refusal { $0.header.width = 0 } == .malformed("the scan size"))
        #expect(refusal { $0.header.width += 1 } != nil)
        for name in good.columns.keys.sorted() {
            #expect(refusal { $0.columns[name] = nil } == .malformed("\(name) is missing"))
            #expect(refusal { $0.columns[name] = .uint8([1, 2, 3]) } != nil, "\(name) of another length")
        }
        #expect(refusal { $0.columns["matrix.score"] = .int32([Int32](repeating: 0, count: run.wasRun.count)) } == .malformed("the type of matrix.score"))
        #expect(refusal { $0.columns["verdict.phase"] = .int32([Int32](repeating: 7, count: run.wasRun.count)) } == .malformed("verdict.phase at position 0"))
        #expect(refusal { $0.columns["verdict.verdict"] = .uint8([UInt8](repeating: 9, count: run.wasRun.count)) } == .malformed("verdict.verdict 9"))
        #expect(refusal { $0.columns["residual.count"] = .int32([Int32](repeating: -1, count: run.wasRun.count)) } == .malformed("a negative number in residual.count"))
        #expect(refusal { $0.columns["was_run"] = .uint8([UInt8](repeating: 2, count: run.wasRun.count)) } == .malformed("was_run holds more than yes and no"))
        #expect(refusal { $0.header.invAngstromPerPixel = 0 } == .malformed("the calibration"))
        #expect(refusal { $0.header.originX = .nan } == .malformed("the calibration"))
        #expect(refusal { $0.header.originY = .infinity } == .malformed("the calibration"))
        for scale in [-0.01, .nan, .infinity] { #expect(refusal { $0.header.invAngstromPerPixel = scale } == .malformed("the calibration")) }
        // The structures would refuse these too, in words that blame the structure.
        for reach in [0, -1, 4.001, .nan, .infinity] { #expect(refusal { $0.header.settings.reachInvAngstrom = reach } == .malformed("the reach")) }
        let indexed = try #require(run.classification.verdicts.firstIndex { $0.verdict == .indexed })
        #expect(refusal {
            $0.columns["verdict.orientation_present"] = .uint8([UInt8](repeating: 0, count: run.wasRun.count))
            $0.columns["verdict.orientation"] = .float64([])
        } == .malformed("verdict.orientation is missing at position \(indexed)"))

        // A run without a fitted distortion says so; a header that says nothing has lost it.
        let json = try #require(try JSONSerialization.jsonObject(with: JSONEncoder().encode(good.header)) as? [String: Any])
        #expect(json["matrixDistortion"] is NSNull)
        var short = json
        short["matrixDistortion"] = nil
        let data = try JSONSerialization.data(withJSONObject: short)
        #expect(throws: DecodingError.self) { try JSONDecoder().decode(StructurePhaseMapping.Snapshot.Header.self, from: data) }
    }

    /// What could not be a run is refused, on the pinned run: a header whose parts do not fit together, arrays that were made and never filled, numbers that are none, a mirrored
    /// crystal, doubles that went through single precision, and a position that says two things. Mutations: each check taken out.
    @Test func whatNoRunHoldsIsRefused() throws {
        let header = try JSONDecoder().decode(StructurePhaseMapping.Snapshot.Header.self, from: Data(Self.header1.utf8))
        func refusal(_ change: (inout StructurePhaseMapping.Snapshot) -> Void) -> StructurePhaseMapping.Snapshot.RestoreError? {
            var snapshot = StructurePhaseMapping.Snapshot(header: header, columns: Self.columns1)
            change(&snapshot)
            do { _ = try StructurePhaseMapping(snapshot: snapshot, matrix: Self.matrix, candidates: [Self.copper, Self.beta]) } catch { return error }
            return nil
        }
        func refusal(_ name: String, _ column: StructurePhaseMapping.Snapshot.Column) -> StructurePhaseMapping.Snapshot.RestoreError? {
            refusal { $0.columns[name] = column }
        }
        // A header whose lists do not fit together would be read past their end.
        #expect(refusal { _ in } == nil)
        #expect(refusal { $0.header.structureFingerprints.removeLast() } == .malformed("the phase list"))
        #expect(refusal { $0.header.reflectionCounts.removeLast() } == .malformed("the phase list"))
        #expect(refusal { $0.header.excitationSlabsInvAngstrom.removeLast() } == .malformed("the phase list"))
        #expect(refusal { $0.header.relationshipCounts.removeLast() } == .malformed("the phase list"))
        #expect(refusal { $0.header.relationshipCounts[0] = -1 } == .malformed("the phase list"))
        #expect(refusal { $0.header.phaseNames = ["Al"] } == .malformed("the phase list"))
        #expect(refusal { $0.header.regularizedPositionCount = -1 } == .malformed("the number of regularized positions"))
        #expect(refusal { ($0.header.width, $0.header.height) = (.max, 2) } == .malformed("the scan size"))
        #expect(refusal { $0.header.matrixDistortion?.affine = [1, 0] } == .malformed("the matrix distortion"))
        #expect(refusal { $0.header.matrixDistortion?.affine = [1, 2, 2, 4] } == .malformed("the matrix distortion"))
        #expect(refusal { $0.header.matrixDistortion?.pairCount = -1 } == .malformed("the matrix distortion"))
        // Without the setting no run has a distortion; without a distortion the setting is no fault: nothing could be fitted.
        #expect(refusal { $0.header.settings.usesFittedMatrixDistortion = false } == .malformed("the matrix distortion"))
        #expect(refusal { $0.header.matrixDistortion = nil } == nil)
        for name in ["matrix.orientation", "verdict.orientation", "free_search.orientation", "relationship.relation", "relationship.variant"] {
            guard case .float64(let good)? = Self.columns1[name] else { Issue.record("\(name)"); continue }
            #expect(refusal(name, .float64(good)) == nil)
            let mirrored = good.enumerated().map { $0 % 9 < 3 ? -$1 : $1 }
            for bad in [good.map { _ in 0 }, good.map { _ in Double.nan }, mirrored] {
                #expect(refusal(name, .float64(bad)) == .malformed("\(name) holds a matrix that is no rotation"))
            }
        }
        for (name, column) in Self.columns1 where name != "residual.position" {
            guard case .float64(let good) = column else { continue }
            #expect(refusal(name, .float32(good.map(Float.init))) == .malformed("the type of \(name)"))
        }
        // Phases and codes that are not there. Without the first check the phase map is asked for a third candidate.
        for bad: Int32 in [2, -2] {
            #expect(refusal("verdict.runner_up_phase", .int32([-1, 0, bad, 0])) == .malformed("verdict.runner_up_phase at position 2"))
            #expect(refusal("free_search.runner_up_phase", .int32([0, bad, 0, -1])) == .malformed("free_search.runner_up_phase at position 1"))
        }
        #expect(refusal("verdict.phase", .int32([-1, -1, -1, -1])) == .malformed("verdict.phase at position 1"))
        #expect(refusal("free_search.phase", .int32([-1, 0, -1, -1])) == .malformed("free_search.phase at position 2"))
        #expect(refusal("no_phase_reason", .uint8([7, 255, 0, 255])) == .malformed("no_phase_reason 7"))
        let apart = StructurePhaseMapping.Snapshot.RestoreError.malformed("the verdict and the reason at position 1 do not go together")
        #expect(refusal("no_phase_reason", .uint8([1, 2, 0, 255])) == apart)
        #expect(refusal("no_phase_reason", .uint8([1, 255, 255, 255])) != nil)
        // Without the rule (a run of schema 1, or a rate of 1) nothing is refused as chance; with it the same column is read.
        let chance = StructurePhaseMapping.Snapshot.RestoreError.malformed("a match refused as chance in a run without that rule")
        #expect(refusal("no_phase_reason", .uint8([3, 255, 0, 255])) == chance)
        #expect(refusal {
            $0.columns["no_phase_reason"] = .uint8([3, 255, 0, 255])
            $0.header.settings.falseDiscoveryRate = 0.05
        } == nil)
        // Position 3 was not run.
        let ghost = StructurePhaseMapping.Snapshot.RestoreError.malformed("position 3 was not run and has a result")
        #expect(refusal("no_phase_reason", .uint8([1, 255, 0, 0])) == ghost)
        #expect(refusal("verdict.verdict", .uint8([0, 1, 2, 2])) == ghost)
        #expect(refusal("free_search.verdict", .uint8([2, 1, 1, 2])) == ghost)
        #expect(refusal("matrix.orientation_present", .uint8([1, 0, 0, 1])) == ghost)
        #expect(refusal("residual.count", .int32([1, 1, 0, 1])) == ghost)
        #expect(refusal("residual.removed", .int32([8, 9, 10, 11])) == ghost)
    }

    /// The names of the columns are names in an HDF5 group, and a header of a later kit, whose fields this kit does not know,
    /// is refused as later and not as damaged.
    @Test func theStoredFormIsReadableAcrossVersions() throws {
        let allowed = Set("abcdefghijklmnopqrstuvwxyz0123456789_.")
        #expect(Self.columns1.keys.allSatisfy { $0.allSatisfy(allowed.contains) })
        #expect { try JSONDecoder().decode(StructurePhaseMapping.Snapshot.Header.self, from: Data(#"{"schemaVersion": 3}"#.utf8)) } throws: {
            $0 as? StructurePhaseMapping.Snapshot.RestoreError == .newerSchema(3)
        }
        // From schema 2 on the rate is part of the run: a header that lost it is not read as a run without the rule.
        let withoutRate = Self.header1.replacingOccurrences(of: #""schemaVersion": 1"#, with: #""schemaVersion": 2"#)
        #expect(throws: DecodingError.self) {
            try JSONDecoder().decode(StructurePhaseMapping.Snapshot.Header.self, from: Data(withoutRate.utf8))
        }
    }

    /// A run of schema 1 written out by hand, four positions, one of each verdict: the names, types, order and meaning of what a
    /// file holds. A run stored by an earlier kit has to be read as it was written, so a failure here is a change of the file
    /// format: raise the schema version and keep this test. No two columns of one type, settings or matrix elements hold the same
    /// values, no setting is at its default (the two flags in turn, by a second header), and every one is asserted after reading,
    /// so that none can trade places with another or go unread unseen. The numbers are made up for that: no run gives them.
    /// Mutations: a column or a JSON key renamed, a setting not read, two columns or two settings swapped in writer and reader, the
    /// raw values of two verdicts or two reasons swapped, the matrices stored row by row, the Euler angles in another order.
    static let header1 = #"""
        {"schemaVersion": 1, "width": 4, "height": 1, "phaseNames": ["Al", "Cu", "beta''"],
         "structureFingerprints": ["9d87e887dad054754984b9c651d6343077fba3219ecb764ee49c39d7b84280e5",
                                   "37b379acd011daaa6d8728e89cfbf247c6da67e95f1614bb24fb43555fc531b1",
                                   "bd6db934091b36c3c618848dd048632adfb2c242706cf37354c865ddee52b8eb"],
         "fingerprintVersion": 2, "reflectionCounts": [26, 14, 342], "excitationSlabsInvAngstrom": [0.05, 0.04],
         "settings": {"reachInvAngstrom": 0.75, "maximumVectorInvAngstrom": 0.7, "matrixToleranceInvAngstrom": 0.021,
                      "pairRadiusInvAngstrom": 0.022, "residualCutoffInvAngstrom": 0.06, "directBeamRadiusInvAngstrom": 0.14,
                      "neighbourhoodRadius": 3, "usesNeighbourSupport": false, "minimumPositions": 11, "usesFittedMatrixDistortion": true},
         "originX": 63.5, "originY": 62.25, "invAngstromPerPixel": 0.012, "regularizedPositionCount": 3,
         "matrixDistortion": {"affine": [1.01, 0.002, -0.003, 0.99], "pairCount": 77, "residualInvAngstrom": 0.004,
                              "residualWithoutStretchInvAngstrom": 0.009},
         "relationshipCounts": [1, 2]}
        """#

    /// The nine numbers of a rotation, column by column, from a quaternion of whole numbers: no two of them alike.
    static func nine(_ a: Double) -> [Double] {
        let w = a, x = a + 1, y = a + 3, z = a + 7, n = w * w + x * x + y * y + z * z
        return [1 - 2 * (y * y + z * z) / n, 2 * (x * y + w * z) / n, 2 * (x * z - w * y) / n,
                2 * (x * y - w * z) / n, 1 - 2 * (x * x + z * z) / n, 2 * (y * z + w * x) / n,
                2 * (x * z + w * y) / n, 2 * (y * z - w * x) / n, 1 - 2 * (x * x + y * y) / n]
    }
    static func columnwise(_ a: Double) -> simd_double3x3 {
        let v = nine(a)
        return simd_double3x3(columns: (SIMD3(v[0], v[1], v[2]), SIMD3(v[3], v[4], v[5]), SIMD3(v[6], v[7], v[8])))
    }

    static let columns1: [String: StructurePhaseMapping.Snapshot.Column] = [
        "was_run": .uint8([1, 1, 1, 0]), "no_phase_reason": .uint8([1, 255, 0, 255]),
        "matrix.template": .int32([3, 4, 5, -1]), "matrix.euler": .float32([0.5, 0.25, 0.125, 1.5, 1.25, 1.125, 2.5, 2.25, 2.125, 0, 0, 0]),
        "matrix.in_plane_angle": .float32([0.0625, 0.1875, 0.3125, 0]), "matrix.score": .float32([0.875, 0.75, 0.625, 0]),
        "matrix.second_score": .float32([0.8125, 0.6875, 0.5625, 0]), "matrix.phase_id": .int32([0, 1, 2, -1]),
        "matrix.symmetry_disorientation": .float32([0.03125, 0.09375, 0.15625, 0]), "matrix.mirrored": .uint8([1, 0, 1, 0]),
        "matrix.orientation_present": .uint8([1, 1, 0, 0]), "matrix.orientation": .float64(nine(10) + nine(11)),
        "residual.count": .int32([1, 2, 0, 0]), "residual.position": .float32([1, 2, 3, 4, 5, 6]),
        "residual.removed": .int32([8, 9, 10, 0]), "residual.in_plane_correction": .float64([0.001, 0.002, 0.003, 0]),
        "verdict.verdict": .uint8([0, 1, 2, 3]), "verdict.phase": .int32([-1, 1, -1, -1]), "verdict.score": .float64([0.1, 0.2, 0.3, 0.4]),
        "verdict.matched": .int32([0, 12, 1, 2]), "verdict.surviving": .int32([1, 13, 2, 3]),
        "verdict.template_score": .float32([0, 0.375, 0.5, 0.625]), "verdict.orientations_tried": .int32([24, 25, 26, 27]),
        "verdict.required_matches": .int32([5, 6, 7, 8]), "verdict.runner_up_phase": .int32([-1, 0, 1, 0]),
        "verdict.runner_up_score": .float64([0.31, 0.41, 0.51, 0.61]), "verdict.orientation_present": .uint8([0, 1, 0, 0]),
        "verdict.orientation": .float64(nine(20)),
        "free_search.verdict": .uint8([2, 1, 1, 3]), "free_search.phase": .int32([-1, 0, 1, -1]), "free_search.score": .float64([0.5, 0.6, 0.7, 0.8]),
        "free_search.matched": .int32([2, 14, 15, 3]), "free_search.surviving": .int32([3, 16, 17, 4]),
        "free_search.template_score": .float32([0.4375, 0.6875, 0.75, 0.875]), "free_search.orientations_tried": .int32([28, 29, 30, 31]),
        "free_search.required_matches": .int32([9, 10, 11, 12]), "free_search.runner_up_phase": .int32([0, -1, 0, -1]),
        "free_search.runner_up_score": .float64([0.71, 0.81, 0.91, 1.01]), "free_search.orientation_present": .uint8([0, 1, 1, 0]),
        "free_search.orientation": .float64(nine(30) + nine(31)),
        "relation_angle": .float64([0.01, 0.02, 0.03, 0.04]), "neighbour_supported": .uint8([0, 0, 1, 0]),
        "relationship.relation": .float64(nine(40) + nine(41) + nine(42)), "relationship.positions": .int32([36, 37, 38]),
        "relationship.spread": .float64([0.005, 0.006, 0.007]),
        "relationship.variant_count": .int32([2, 1, 3]),
        "relationship.variant": .float64(nine(50) + nine(51) + nine(60) + nine(70) + nine(71) + nine(72)),
    ]

    @Test func theStoredFormIsPinned() throws {
        let header = try JSONDecoder().decode(StructurePhaseMapping.Snapshot.Header.self, from: Data(Self.header1.utf8))
        let stored = StructurePhaseMapping.Snapshot(header: header, columns: Self.columns1)
        let run = try StructurePhaseMapping(snapshot: stored, matrix: Self.matrix, candidates: [Self.copper, Self.beta])

        // The header, read as written.
        var settings = StructurePhaseMappingSettings(reachInvAngstrom: 0.75)
        settings.maximumVectorInvAngstrom = 0.7
        settings.matrixToleranceInvAngstrom = 0.021
        settings.pairRadiusInvAngstrom = 0.022
        settings.residualCutoffInvAngstrom = 0.06
        settings.directBeamRadiusInvAngstrom = 0.14
        settings.neighbourhoodRadius = 3
        settings.usesNeighbourSupport = false
        settings.minimumPositions = 11
        settings.usesFittedMatrixDistortion = true
        settings.falseDiscoveryRate = 1  // Schema 1 knew no rule against chance matches: read as switched off.
        #expect(header.settings == settings)
        // Both flags are off by default, so each has to be read once as on: here the other one.
        let flags = Self.header1.replacingOccurrences(of: #""usesNeighbourSupport": false"#, with: #""usesNeighbourSupport": true"#)
            .replacingOccurrences(of: #""usesFittedMatrixDistortion": true"#, with: #""usesFittedMatrixDistortion": false"#)
        settings.usesNeighbourSupport = true
        settings.usesFittedMatrixDistortion = false
        #expect(try JSONDecoder().decode(StructurePhaseMapping.Snapshot.Header.self, from: Data(flags.utf8)).settings == settings)
        #expect(header.originX == 63.5 && header.originY == 62.25 && header.invAngstromPerPixel == 0.012)
        #expect(run.map.width == 4 && run.map.height == 1 && run.map.phaseNames == ["Al", "Cu", "beta''"] && run.regularizedPositionCount == 3)
        let distortion = try #require(run.matrixDistortion)
        #expect(distortion.affine.columns.0 == SIMD2(1.01, 0.002) && distortion.affine.columns.1 == SIMD2(-0.003, 0.99) && distortion.pairCount == 77)
        #expect(distortion.residualInvAngstrom == 0.004 && distortion.residualWithoutStretchInvAngstrom == 0.009)

        // The matrix and what its removal left.
        #expect(run.wasRun == [true, true, true, false])
        #expect(run.noPhaseReasons == [.matrixRemovalLeftTooFew, nil, .tooFewDisks, nil])
        let matches = run.matrixField.results
        #expect(matches.map(\.templateIndex) == [3, 4, 5, -1] && matches.map(\.phaseID) == [0, 1, 2, -1])
        #expect(matches.map(\.euler.phi1) == [0.5, 1.5, 2.5, 0] && matches.map(\.euler.Phi) == [0.25, 1.25, 2.25, 0])
        #expect(matches.map(\.euler.phi2) == [0.125, 1.125, 2.125, 0] && matches.map(\.inPlaneAngle) == [0.0625, 0.1875, 0.3125, 0])
        #expect(matches.map(\.score) == [0.875, 0.75, 0.625, 0] && matches.map(\.secondScore) == [0.8125, 0.6875, 0.5625, 0])
        #expect(matches.map(\.symmetryDisorientationRad) == [0.03125, 0.09375, 0.15625, 0])
        #expect(matches.map(\.mirrored) == [true, false, true, false])
        #expect(run.matrixField.orientations == [Self.columnwise(10), Self.columnwise(11), nil, nil])
        #expect(run.residual.scan == [[SIMD2(1, 2)], [SIMD2(3, 4), SIMD2(5, 6)], [], []] && run.residual.removedCounts == [8, 9, 10, 0])
        #expect(run.residual.inPlaneCorrectionsRad == [0.001, 0.002, 0.003, 0])

        // The two passes.
        let final = run.classification.verdicts, free = run.classification.freeSearch
        #expect(final.map(\.verdict) == [.matrix, .indexed, .notIndexed, .noData] && final.map(\.phaseIndex) == [-1, 1, -1, -1])
        #expect(final.map(\.score) == [0.1, 0.2, 0.3, 0.4] && final.map(\.matchedCount) == [0, 12, 1, 2])
        #expect(final.map(\.survivingCount) == [1, 13, 2, 3] && final.map(\.templateScore) == [0, 0.375, 0.5, 0.625])
        #expect(final.map(\.orientationsTried) == [24, 25, 26, 27] && final.map(\.requiredMatches) == [5, 6, 7, 8])
        #expect(final.map(\.runnerUpPhaseIndex) == [-1, 0, 1, 0] && final.map(\.runnerUpScore) == [0.31, 0.41, 0.51, 0.61])
        #expect(final.map(\.orientation) == [nil, Self.columnwise(20), nil, nil])
        #expect(free.map(\.verdict) == [.notIndexed, .indexed, .indexed, .noData] && free.map(\.phaseIndex) == [-1, 0, 1, -1])
        #expect(free.map(\.score) == [0.5, 0.6, 0.7, 0.8] && free.map(\.matchedCount) == [2, 14, 15, 3])
        #expect(free.map(\.survivingCount) == [3, 16, 17, 4] && free.map(\.templateScore) == [0.4375, 0.6875, 0.75, 0.875])
        #expect(free.map(\.orientationsTried) == [28, 29, 30, 31] && free.map(\.requiredMatches) == [9, 10, 11, 12])
        #expect(free.map(\.runnerUpPhaseIndex) == [0, -1, 0, -1] && free.map(\.runnerUpScore) == [0.71, 0.81, 0.91, 1.01])
        #expect(free.map(\.orientation) == [nil, Self.columnwise(30), Self.columnwise(31), nil])
        #expect(run.classification.relationAnglesRad == [0.01, 0.02, 0.03, 0.04])
        #expect(run.classification.neighbourSupported == [false, false, true, false])
        let taught = run.classification.relationships
        #expect(taught.map { $0.map(\.relation) } == [[Self.columnwise(40)], [Self.columnwise(41), Self.columnwise(42)]])
        #expect(taught.map { $0.map(\.positionCount) } == [[36], [37, 38]] && taught.map { $0.map(\.spreadRad) } == [[0.005], [0.006, 0.007]])
        #expect(taught[0][0].variants == [50, 51].map(Self.columnwise))
        #expect(taught[1].map(\.variants) == [[60], [70, 71, 72]].map { $0.map(Self.columnwise) })

        // Written as read: the same names, types and keys, none more and none less but for what schema 2 added.
        let again = run.snapshot
        #expect(again.columns == Self.columns1)
        func object(_ data: Data) throws -> NSDictionary { try #require(try JSONSerialization.jsonObject(with: data) as? NSDictionary) }
        func header2(rate: String) -> Data {
            Data(Self.header1.replacingOccurrences(of: #""schemaVersion": 1"#, with: #""schemaVersion": 2"#)
                .replacingOccurrences(of: #""minimumPositions": 11"#, with: #""minimumPositions": 11, "falseDiscoveryRate": \#(rate)"#).utf8)
        }
        #expect(try object(JSONEncoder().encode(again.header)) == object(header2(rate: "1")))
        #expect(try JSONDecoder().decode(StructurePhaseMapping.Snapshot.Header.self, from: header2(rate: "0.03")).settings.falseDiscoveryRate == 0.03)
    }

    /// The numbers the codes are stored as.
    @Test func theStoredCodesAreFixed() {
        #expect(PhaseVerdict.allCases.map(\.rawValue) == [0, 1, 2, 3])
        #expect([PhaseVerdict.matrix, .indexed, .notIndexed, .noData].map(\.rawValue) == [0, 1, 2, 3])
        #expect(NoPhaseReason.allCases.count == 4)
        #expect([NoPhaseReason.tooFewDisks, .matrixRemovalLeftTooFew, .noAcceptedMatch, .noBetterThanChance].map(\.rawValue) == [0, 1, 2, 3])
    }

    /// The structures' slabs are the run's, whatever the caller's candidate says, and a column a later kit added does no harm.
    @Test func theRunsOwnSlabIsUsedAndAnUnknownColumnIsIgnored() throws {
        let scan = try Self.planted.get(), run = try Self.single.get()
        var snapshot = run.snapshot
        snapshot.columns["later.addition"] = .float32([1])
        let wide = StructurePhase(name: "beta''", crystal: CrystalPresets.betaDoublePrime, excitationSlabInvAngstrom: 0.4)
        let back = try StructurePhaseMapping(snapshot: snapshot, matrix: Self.matrix, candidates: [wide])
        Self.expectSame(run, back, scan: scan)
    }
}
