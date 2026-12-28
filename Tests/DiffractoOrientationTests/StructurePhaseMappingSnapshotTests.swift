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
        let scan = try Base.planted().scan
        let run = try Self.run(scan, candidates: [Self.copper, Self.beta])
        let back = try StructurePhaseMapping(snapshot: Self.stored(run.snapshot), matrix: Self.matrix, candidates: [Self.copper, Self.beta])
        Self.expectSame(run, back, scan: scan)
        // Stored again it is the same data, so a session saved twice does not drift.
        #expect(back.snapshot == run.snapshot)
    }

    /// The fitted distortion and a chosen region, at `Float` pixel positions as an application holds them.
    @Test func aStoredRunKeepsItsDistortionAndItsRegion() throws {
        let stretch = MatrixSpotDistortionTests.stretch(ratio: 1.05, axisDeg: 166.3, scale: 1)
        let centre = SIMD2(Double(Base.origin), Double(Base.origin))
        let scan = try Base.planted().scan.map { peaks in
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
        let run = try Self.run(try Base.planted().scan, candidates: [Self.beta])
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
        #expect(refusal { $0.header.schemaVersion = 2 } == .newerSchema(2))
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
    }

    /// The names of the columns are names in an HDF5 group, and a header of a later kit, whose fields this kit does not know,
    /// is refused as later and not as damaged.
    @Test func theStoredFormIsReadableAcrossVersions() throws {
        let run = try Self.run(try Base.planted().scan, candidates: [Self.beta])
        let snapshot = run.snapshot
        let allowed = Set("abcdefghijklmnopqrstuvwxyz0123456789_.")
        #expect(snapshot.columns.keys.allSatisfy { $0.allSatisfy(allowed.contains) })
        #expect { try JSONDecoder().decode(StructurePhaseMapping.Snapshot.Header.self, from: Data(#"{"schemaVersion": 2}"#.utf8)) } throws: {
            $0 as? StructurePhaseMapping.Snapshot.RestoreError == .newerSchema(2)
        }
    }
}
