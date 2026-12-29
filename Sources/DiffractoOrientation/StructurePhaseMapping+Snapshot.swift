//
//  StructurePhaseMapping+Snapshot.swift
//  Role: a finished run of `mapFromStructures` as stored data, and the run rebuilt from it (4DSTEM-Studio#576: a saved session
//        kept a picture of the phase map, and `claims(at:peaks:)`, `match(at:peaks:)`, the orientation field and the learned
//        relationships were gone after a reopen, although a full map takes hours).
//
//  What is stored is what cannot be computed again without the run: every verdict, the matrix orientation field, what the
//  removal left, the relationships. What follows from the structures (reflections, symmetries) is computed again from them, and
//  the snapshot carries each structure's fingerprint, so a run is never rebuilt on another structure than it was made with.
//
//  The per-position data are plain columns, one array per quantity, because a 512 x 512 scan as JSON is hundreds of megabytes:
//  a consumer writes each column as a dataset of its own (HDF5, NumPy) without knowing what it holds, and the small rest (the
//  header) as JSON.
//

import Foundation
import simd
import DiffractoCore

extension StructurePhaseMapping {

    /// A run as stored data. Store ``header`` as JSON and every entry of ``columns`` as an array under its name, and hand both
    /// back to ``StructurePhaseMapping/init(snapshot:matrix:candidates:)``. The names and the number of columns are the kit's: a
    /// consumer stores what is there. They hold no "/", so that they are names in an HDF5 group.
    ///
    /// JSON has no infinity: a run with a setting that is not finite needs a coder that writes such numbers as text.
    public struct Snapshot: Sendable, Equatable {
        /// The schema this kit writes. A snapshot of a newer schema is refused.
        ///
        /// A stored run outlives the kit that wrote it, in both directions. An addition is read as absent from an older file
        /// (`decodeIfPresent`, a column asked for only when it is there). An older kit ignores what it does not know, so the
        /// version rises whenever ignoring the addition would change an answer of the rebuilt run, and with every change of
        /// what a stored name means. `StructurePhaseMappingSnapshotTests.theStoredFormIsPinned` holds the names, types and order.
        ///
        /// 2 (DiffractoKit#301): the setting `falseDiscoveryRate`, and the reason ``NoPhaseReason/noBetterThanChance``.
        public static let currentSchemaVersion = 2

        public var header: Header
        public var columns: [String: Column]

        public init(header: Header, columns: [String: Column]) {
            self.header = header
            self.columns = columns
        }

        /// One array, in one of the element types every array file format has.
        public enum Column: Sendable, Equatable {
            case uint8([UInt8])
            case int32([Int32])
            case float32([Float])
            case float64([Double])

            public var count: Int {
                switch self {
                case .uint8(let v): v.count
                case .int32(let v): v.count
                case .float32(let v): v.count
                case .float64(let v): v.count
                }
            }

            /// Equal bit for bit, so a column with NaN equals its own copy.
            public static func == (a: Self, b: Self) -> Bool {
                switch (a, b) {
                case (.uint8(let x), .uint8(let y)): x == y
                case (.int32(let x), .int32(let y)): x == y
                case (.float32(let x), .float32(let y)): x.count == y.count && zip(x, y).allSatisfy { $0.bitPattern == $1.bitPattern }
                case (.float64(let x), .float64(let y)): x.count == y.count && zip(x, y).allSatisfy { $0.bitPattern == $1.bitPattern }
                default: false
                }
            }

            /// The values as float32 where every one of them is a float32 already (an application's `Float` peak positions), as
            /// float64 otherwise: nothing is rounded.
            static func lossless(_ values: [Double]) -> Column {
                values.allSatisfy { $0.isNaN || Double(Float($0)) == $0 } ? .float32(values.map { Float($0) }) : .float64(values)
            }
        }

        /// Why a run cannot be rebuilt from a snapshot.
        public enum RestoreError: Error, Sendable, Equatable, CustomStringConvertible {
            /// Written by a later kit.
            case newerSchema(Int)
            /// Not the structure the run was made with.
            case otherStructure(String)
            /// Not as many candidate phases as the run was made with.
            case otherCandidateCount(expected: Int, given: Int)
            /// The structures' fingerprints were made by another version of the hash, so they cannot be compared.
            case otherFingerprintVersion(Int)
            /// This kit computes another number of reflections from the structure than the kit that made the run. Only the
            /// number is compared: a kit that lists as many in another order or frame has to raise the schema version.
            case otherReflections(String)
            /// The header states what no run has (a scan or a phase list that does not fit together, a scale that is not a positive
            /// number, an origin that is none, a reach no list of reflections is built to, a distortion that cannot be undone or that
            /// the settings had left out), or a column is missing, has another length or type, or holds what no run writes: an
            /// unknown code, a negative count, a phase that is not there, an indexed position without an orientation, an orientation
            /// or relation that is no rotation, a verdict and a reason that do not go together, a match refused as chance in a run
            /// with that rule off, or a result at a position that was not run. Checked at such a position are the two verdicts, the
            /// reason, the matrix orientation, the disks left and the count of those removed, and as everywhere that no count is
            /// negative and no phase is one that is not there. Any other damaged number (a score, a runner-up that is another phase
            /// of the run, another count of tries) is not noticed, there or elsewhere: a file that can be damaged needs a checksum of
            /// its own.
            case malformed(String)
            /// A structure is refused, as `mapFromStructures` would refuse it.
            case structure(ACOMError)

            public var description: String {
                switch self {
                case .newerSchema(let version): "the phase run was stored by a later version (schema \(version))"
                case .otherStructure(let name): "\(name) is not the structure the phase run was made with"
                case .otherCandidateCount(let expected, let given): "the phase run was made with \(expected) candidate phases, not \(given)"
                case .otherFingerprintVersion: "this version identifies structures in another way than the one that stored the phase run"
                case .otherReflections(let name): "the reflections of \(name) are computed differently now than when the phase run was made"
                case .malformed(let what): "the stored phase run is damaged: \(what)"
                case .structure(let error): "\(error)"
                }
            }
        }

        /// The part of a run that does not grow with the scan.
        public struct Header: Sendable, Equatable, Codable {
            public var schemaVersion: Int
            public var width: Int
            public var height: Int
            /// The matrix's name, then each candidate's.
            public var phaseNames: [String]
            /// `CrystalStructure.fingerprint` of the matrix, then of each candidate, and the version of that hash.
            public var structureFingerprints: [String]
            public var fingerprintVersion: Int
            /// How many reflections the run held of the matrix, then of each candidate: a kit that computes another list from the
            /// same structure cannot replay the run.
            public var reflectionCounts: [Int]
            public var excitationSlabsInvAngstrom: [Double]
            public var settings: StructurePhaseMappingSettings
            public var originX: Float
            public var originY: Float
            public var invAngstromPerPixel: Double
            public var regularizedPositionCount: Int
            public var matrixDistortion: Distortion?
            /// How many relationships each candidate taught, in the order of the relationship columns.
            public var relationshipCounts: [Int]

            /// The names stored runs hold: they stay when a property is renamed.
            private enum CodingKeys: String, CodingKey {
                case schemaVersion, width, height, phaseNames, structureFingerprints, fingerprintVersion, reflectionCounts
                case excitationSlabsInvAngstrom, settings, originX, originY, invAngstromPerPixel, regularizedPositionCount
                case matrixDistortion, relationshipCounts
            }

            init(schemaVersion: Int, width: Int, height: Int, phaseNames: [String], structureFingerprints: [String],
                 reflectionCounts: [Int], excitationSlabsInvAngstrom: [Double], settings: StructurePhaseMappingSettings,
                 originX: Float, originY: Float, invAngstromPerPixel: Double, regularizedPositionCount: Int,
                 matrixDistortion: Distortion?, relationshipCounts: [Int]) {
                self.schemaVersion = schemaVersion
                self.width = width
                self.height = height
                self.phaseNames = phaseNames
                self.structureFingerprints = structureFingerprints
                self.fingerprintVersion = CrystalStructure.fingerprintVersion
                self.reflectionCounts = reflectionCounts
                self.excitationSlabsInvAngstrom = excitationSlabsInvAngstrom
                self.settings = settings
                self.originX = originX
                self.originY = originY
                self.invAngstromPerPixel = invAngstromPerPixel
                self.regularizedPositionCount = regularizedPositionCount
                self.matrixDistortion = matrixDistortion
                self.relationshipCounts = relationshipCounts
            }

            /// Every key is written, also for a run without a fitted distortion (null), so that a missing one is noticed.
            public func encode(to encoder: any Encoder) throws {
                var container = encoder.container(keyedBy: CodingKeys.self)
                try container.encode(schemaVersion, forKey: .schemaVersion)
                try container.encode(width, forKey: .width)
                try container.encode(height, forKey: .height)
                try container.encode(phaseNames, forKey: .phaseNames)
                try container.encode(structureFingerprints, forKey: .structureFingerprints)
                try container.encode(fingerprintVersion, forKey: .fingerprintVersion)
                try container.encode(reflectionCounts, forKey: .reflectionCounts)
                try container.encode(excitationSlabsInvAngstrom, forKey: .excitationSlabsInvAngstrom)
                try container.encode(settings, forKey: .settings)
                try container.encode(originX, forKey: .originX)
                try container.encode(originY, forKey: .originY)
                try container.encode(invAngstromPerPixel, forKey: .invAngstromPerPixel)
                try container.encode(regularizedPositionCount, forKey: .regularizedPositionCount)
                try container.encode(matrixDistortion, forKey: .matrixDistortion)
                try container.encode(relationshipCounts, forKey: .relationshipCounts)
            }

            /// Reads the schema first, so that a header of a later kit is refused as that (``RestoreError/newerSchema(_:)``)
            /// and not for a field this kit does not find.
            public init(from decoder: any Decoder) throws {
                let container = try decoder.container(keyedBy: CodingKeys.self)
                schemaVersion = try container.decode(Int.self, forKey: .schemaVersion)
                guard schemaVersion <= Snapshot.currentSchemaVersion else { throw RestoreError.newerSchema(schemaVersion) }
                width = try container.decode(Int.self, forKey: .width)
                height = try container.decode(Int.self, forKey: .height)
                phaseNames = try container.decode([String].self, forKey: .phaseNames)
                structureFingerprints = try container.decode([String].self, forKey: .structureFingerprints)
                fingerprintVersion = try container.decode(Int.self, forKey: .fingerprintVersion)
                reflectionCounts = try container.decode([Int].self, forKey: .reflectionCounts)
                excitationSlabsInvAngstrom = try container.decode([Double].self, forKey: .excitationSlabsInvAngstrom)
                settings = try container.decode(StructurePhaseMappingSettings.self, forKey: .settings)
                if schemaVersion >= 2 {  // Read as "no rule" only where a kit without the rule wrote the run.
                    _ = try container.nestedContainer(keyedBy: StructurePhaseMappingSettings.CodingKeys.self, forKey: .settings)
                        .decode(Double.self, forKey: .falseDiscoveryRate)
                }
                originX = try container.decode(Float.self, forKey: .originX)
                originY = try container.decode(Float.self, forKey: .originY)
                invAngstromPerPixel = try container.decode(Double.self, forKey: .invAngstromPerPixel)
                regularizedPositionCount = try container.decode(Int.self, forKey: .regularizedPositionCount)
                matrixDistortion = try container.decode(Distortion?.self, forKey: .matrixDistortion)
                relationshipCounts = try container.decode([Int].self, forKey: .relationshipCounts)
            }

            /// A ``MatrixSpotDistortion``: `affine` column by column.
            public struct Distortion: Sendable, Equatable, Codable {
                public var affine: [Double]
                public var pairCount: Int
                public var residualInvAngstrom: Double
                public var residualWithoutStretchInvAngstrom: Double

                private enum CodingKeys: String, CodingKey { case affine, pairCount, residualInvAngstrom, residualWithoutStretchInvAngstrom }
            }
        }
    }

    // MARK: Writing

    /// The run as stored data. A run made at a scale that is not a positive finite number, or about an origin that is not
    /// finite, indexes nothing and is not read back (``Snapshot/RestoreError/malformed(_:)``).
    public var snapshot: Snapshot {
        guard case .detectorPixels(let originX, let originY, let scale) = coordinates else {
            preconditionFailure("mapFromStructures reads detector pixels")
        }
        let header = Snapshot.Header(
            schemaVersion: Snapshot.currentSchemaVersion, width: map.width, height: map.height, phaseNames: map.phaseNames,
            structureFingerprints: structureFingerprints,
            reflectionCounts: [matrixReflections.count] + candidateReflections.map(\.count),
            excitationSlabsInvAngstrom: candidateSlabsInvAngstrom, settings: settings, originX: originX, originY: originY,
            invAngstromPerPixel: scale, regularizedPositionCount: regularizedPositionCount,
            matrixDistortion: matrixDistortion.map {
                .init(affine: [$0.affine[0][0], $0.affine[0][1], $0.affine[1][0], $0.affine[1][1]], pairCount: $0.pairCount,
                      residualInvAngstrom: $0.residualInvAngstrom,
                      residualWithoutStretchInvAngstrom: $0.residualWithoutStretchInvAngstrom)
            },
            relationshipCounts: classification.relationships.map(\.count))

        var columns: [String: Snapshot.Column] = [:]
        columns["was_run"] = .uint8(wasRun.map { $0 ? 1 : 0 })
        columns["no_phase_reason"] = .uint8(noPhaseReasons.map { $0?.rawValue ?? Self.noReason })

        let matches = matrixField.results
        columns["matrix.template"] = .int32(matches.map { Int32(clamping: $0.templateIndex) })
        columns["matrix.euler"] = .float32(matches.flatMap { [$0.euler.phi1, $0.euler.Phi, $0.euler.phi2] })
        columns["matrix.in_plane_angle"] = .float32(matches.map(\.inPlaneAngle))
        columns["matrix.score"] = .float32(matches.map(\.score))
        columns["matrix.second_score"] = .float32(matches.map(\.secondScore))
        columns["matrix.phase_id"] = .int32(matches.map { Int32(clamping: $0.phaseID) })
        columns["matrix.symmetry_disorientation"] = .float32(matches.map(\.symmetryDisorientationRad))
        columns["matrix.mirrored"] = .uint8(matches.map { $0.mirrored ? 1 : 0 })
        Self.write(matrixField.orientations, as: "matrix.orientation", into: &columns)

        columns["residual.count"] = .int32(residual.scan.map { Int32(clamping: $0.count) })
        columns["residual.position"] = .lossless(residual.scan.flatMap { $0.flatMap { [$0.x, $0.y] } })
        columns["residual.removed"] = .int32(residual.removedCounts.map { Int32(clamping: $0) })
        columns["residual.in_plane_correction"] = .float64(residual.inPlaneCorrectionsRad)

        Self.write(classification.verdicts, as: "verdict", into: &columns)
        Self.write(classification.freeSearch, as: "free_search", into: &columns)
        columns["relation_angle"] = .float64(classification.relationAnglesRad)
        columns["neighbour_supported"] = .uint8(classification.neighbourSupported.map { $0 ? 1 : 0 })

        let relationships = classification.relationships.flatMap { $0 }
        columns["relationship.relation"] = .float64(relationships.flatMap { Self.elements($0.relation) })
        columns["relationship.positions"] = .int32(relationships.map { Int32(clamping: $0.positionCount) })
        columns["relationship.spread"] = .float64(relationships.map(\.spreadRad))
        columns["relationship.variant_count"] = .int32(relationships.map { Int32(clamping: $0.variants.count) })
        columns["relationship.variant"] = .float64(relationships.flatMap { $0.variants.flatMap(Self.elements) })
        return Snapshot(header: header, columns: columns)
    }

    private static let noReason: UInt8 = 255

    /// Column by column, as `simd_double3x3` holds them.
    private static func elements(_ m: simd_double3x3) -> [Double] {
        [m[0][0], m[0][1], m[0][2], m[1][0], m[1][1], m[1][2], m[2][0], m[2][1], m[2][2]]
    }

    /// Which positions have a matrix, and the matrices of those alone: most verdicts of a precipitate scan have none.
    private static func write(_ matrices: [simd_double3x3?], as name: String, into columns: inout [String: Snapshot.Column]) {
        columns[name + "_present"] = .uint8(matrices.map { $0 == nil ? 0 : 1 })
        columns[name] = .float64(matrices.flatMap { $0.map(elements) ?? [] })
    }

    private static func write(_ verdicts: [PhaseOrientationVerdict], as name: String, into columns: inout [String: Snapshot.Column]) {
        columns[name + ".verdict"] = .uint8(verdicts.map(\.verdict.rawValue))
        columns[name + ".phase"] = .int32(verdicts.map { Int32(clamping: $0.phaseIndex) })
        columns[name + ".score"] = .float64(verdicts.map(\.score))
        columns[name + ".matched"] = .int32(verdicts.map { Int32(clamping: $0.matchedCount) })
        columns[name + ".surviving"] = .int32(verdicts.map { Int32(clamping: $0.survivingCount) })
        columns[name + ".template_score"] = .float32(verdicts.map(\.templateScore))
        columns[name + ".orientations_tried"] = .int32(verdicts.map { Int32(clamping: $0.orientationsTried) })
        columns[name + ".required_matches"] = .int32(verdicts.map { Int32(clamping: $0.requiredMatches) })
        columns[name + ".runner_up_phase"] = .int32(verdicts.map { Int32(clamping: $0.runnerUpPhaseIndex) })
        columns[name + ".runner_up_score"] = .float64(verdicts.map(\.runnerUpScore))
        write(verdicts.map(\.orientation), as: name + ".orientation", into: &columns)
    }

    // MARK: Reading

    /// The run a snapshot was made of: every public value equal to the original's, and ``claims(at:peaks:)`` and
    /// ``match(at:peaks:)`` answering as the original did. No matching is done; the cost is the structures' reflections.
    ///
    /// - Parameters:
    ///   - matrix: the matrix phase of the run.
    ///   - candidates: its candidates, in the run's order. Their names and excitation slabs are the snapshot's; the structures
    ///     are checked against its fingerprints.
    public init(snapshot: Snapshot, matrix: StructurePhase, candidates: [StructurePhase]) throws(Snapshot.RestoreError) {
        let header = snapshot.header
        guard header.schemaVersion <= Snapshot.currentSchemaVersion else { throw .newerSchema(header.schemaVersion) }
        guard header.schemaVersion >= 1 else { throw .malformed("the schema version") }
        guard header.fingerprintVersion == CrystalStructure.fingerprintVersion else {
            throw .otherFingerprintVersion(header.fingerprintVersion)
        }
        let (n, overflow) = header.width.multipliedReportingOverflow(by: header.height)
        guard header.width > 0, header.height > 0, !overflow else { throw .malformed("the scan size") }
        let phaseCount = header.phaseNames.count
        guard phaseCount >= 2, header.structureFingerprints.count == phaseCount, header.reflectionCounts.count == phaseCount,
              header.excitationSlabsInvAngstrom.count == phaseCount - 1, header.relationshipCounts.count == phaseCount - 1,
              header.relationshipCounts.allSatisfy({ (0...1_000_000).contains($0) }) else { throw .malformed("the phase list") }
        guard header.regularizedPositionCount >= 0 else { throw .malformed("the number of regularized positions") }
        guard header.invAngstromPerPixel.isFinite, header.invAngstromPerPixel > 0, header.originX.isFinite, header.originY.isFinite else {
            throw .malformed("the calibration")
        }
        // A reach no run is made with, named here as the header's fault: from the structures it would read as theirs.
        let reach = header.settings.reachInvAngstrom
        guard reach > 0, reach <= ReflectionList.maximumKMax else { throw .malformed("the reach") }
        guard candidates.count == phaseCount - 1 else {
            throw .otherCandidateCount(expected: phaseCount - 1, given: candidates.count)
        }

        // What follows from the structures, as `mapFromStructures` computes it.
        var reflections: [[ACOMReflection]] = []
        var symmetries: [CrystalOrientationSymmetry] = []
        for (k, phase) in ([matrix] + candidates).enumerated() {
            guard phase.crystal.fingerprint == header.structureFingerprints[k] else { throw .otherStructure(phase.name) }
            do {
                reflections.append(try PhaseOrientationCandidate.reflections(of: phase.crystal, kMax: header.settings.reflectionReachInvAngstrom))
            } catch { throw .structure(error) }
            guard reflections[k].count == header.reflectionCounts[k] else { throw .otherReflections(phase.name) }
            guard let symmetry = ACOMTemplateLibrary.orientationSymmetry(of: phase.crystal) else { throw .structure(.noLaueClass) }
            symmetries.append(symmetry)
        }

        let read = ColumnReader(columns: snapshot.columns)
        let wasRun = try read.flags("was_run", n)
        var reasons: [NoPhaseReason?] = []
        reasons.reserveCapacity(n)
        for raw in try read.bytes("no_phase_reason", n) {
            let reason = NoPhaseReason(rawValue: raw)
            guard reason != nil || raw == Self.noReason else { throw .malformed("no_phase_reason \(raw)") }
            reasons.append(reason)
        }
        guard !(header.settings.falseDiscoveryRate >= 1) || !reasons.contains(.noBetterThanChance) else {
            throw .malformed("a match refused as chance in a run without that rule")
        }

        let template = try read.integers("matrix.template", n), euler = try read.floats("matrix.euler", 3 * n)
        let angle = try read.floats("matrix.in_plane_angle", n), score = try read.floats("matrix.score", n)
        let second = try read.floats("matrix.second_score", n), phaseID = try read.integers("matrix.phase_id", n)
        let disorientation = try read.floats("matrix.symmetry_disorientation", n), mirrored = try read.flags("matrix.mirrored", n)
        let matches = (0..<n).map { i in
            OrientationResult(templateIndex: template[i],
                              euler: EulerAngles(phi1: euler[3 * i], Phi: euler[3 * i + 1], phi2: euler[3 * i + 2]),
                              inPlaneAngle: angle[i], score: score[i], secondScore: second[i], phaseID: phaseID[i],
                              symmetryDisorientationRad: disorientation[i], mirrored: mirrored[i])
        }
        let field = MatrixOrientationField(width: header.width, height: header.height, results: matches,
                                           orientations: try read.matrices("matrix.orientation", n))

        let counts = try read.counts("residual.count", n)
        let positions = try read.positions("residual.position", counts.reduce(0, +))
        var left: [[SIMD2<Double>]] = []
        left.reserveCapacity(n)
        var next = 0
        for count in counts {
            left.append(Array(positions[next..<(next + count)]))
            next += count
        }
        let residual = MatrixResidualScan(scan: left, removedCounts: try read.counts("residual.removed", n),
                                          inPlaneCorrectionsRad: try read.doubles("residual.in_plane_correction", n))

        let relationshipTotal = header.relationshipCounts.reduce(0, +)
        let relations = try read.turns("relationship.relation", relationshipTotal)
        let taught = try read.counts("relationship.positions", relationshipTotal)
        let spread = try read.doubles("relationship.spread", relationshipTotal)
        let variantCounts = try read.counts("relationship.variant_count", relationshipTotal)
        let variants = try read.turns("relationship.variant", variantCounts.reduce(0, +))
        var relationships: [[LearnedOrientationRelationship]] = []
        var r = 0, v = 0
        for count in header.relationshipCounts {
            var list: [LearnedOrientationRelationship] = []
            for _ in 0..<count {
                list.append(LearnedOrientationRelationship(
                    relation: relations[r], positionCount: taught[r], spreadRad: spread[r], variants: Array(variants[v..<(v + variantCounts[r])])))
                v += variantCounts[r]
                r += 1
            }
            relationships.append(list)
        }
        let two = TwoPassClassification(verdicts: try read.verdicts("verdict", n, candidates: phaseCount - 1),
                                        freeSearch: try read.verdicts("free_search", n, candidates: phaseCount - 1),
                                        relationships: relationships, relationAnglesRad: try read.doubles("relation_angle", n),
                                        neighbourSupported: try read.flags("neighbour_supported", n),
                                        noBetterThanChance: reasons.map { $0 == .noBetterThanChance })
        // What `wasRun` and `noPhaseReasons` say of every run.
        for i in 0..<n where wasRun[i] {
            guard (reasons[i] == nil) == (two.verdicts[i].verdict == .indexed) else {
                throw .malformed("the verdict and the reason at position \(i) do not go together")
            }
        }
        for i in 0..<n where !wasRun[i] {
            guard reasons[i] == nil, two.verdicts[i].verdict == .noData, two.freeSearch[i].verdict == .noData,
                  field.orientations[i] == nil, left[i].isEmpty, residual.removedCounts[i] == 0 else {
                throw .malformed("position \(i) was not run and has a result")
            }
        }

        var distortion: MatrixSpotDistortion?, correction: PeakCorrection?
        if let d = header.matrixDistortion {
            // Without the setting no distortion is fitted, and the rebuilt run would apply this one.
            guard header.settings.usesFittedMatrixDistortion, d.affine.count == 4, d.pairCount >= 0 else {
                throw .malformed("the matrix distortion")
            }
            let stored = MatrixSpotDistortion(affine: simd_double2x2(columns: (SIMD2(d.affine[0], d.affine[1]), SIMD2(d.affine[2], d.affine[3]))),
                                              pairCount: d.pairCount, residualInvAngstrom: d.residualInvAngstrom,
                                              residualWithoutStretchInvAngstrom: d.residualWithoutStretchInvAngstrom)
            guard let c = PeakCorrection(stored, originX: header.originX, originY: header.originY) else { throw .malformed("the matrix distortion") }
            distortion = stored
            correction = c
        }

        self.init(map: Self.phaseMap(width: header.width, height: header.height, phaseNames: header.phaseNames,
                                     verdicts: two.verdicts, noBetterThanChance: two.noBetterThanChance,
                                     removedCounts: residual.removedCounts),
                  wasRun: wasRun, noPhaseReasons: reasons, matrixField: field, regularizedPositionCount: header.regularizedPositionCount,
                  matrixOrientations: field.correctedOrientations(inPlaneCorrectionsRad: residual.inPlaneCorrectionsRad),
                  residual: residual, matrixDistortion: distortion, classification: two,
                  matrixSymmetry: symmetries[0], candidateSymmetries: Array(symmetries.dropFirst()), settings: header.settings,
                  coordinates: .detectorPixels(originX: header.originX, originY: header.originY, invAngstromPerPixel: header.invAngstromPerPixel),
                  correction: correction, matrixReflections: reflections[0], candidateReflections: Array(reflections.dropFirst()),
                  candidateSlabsInvAngstrom: header.excitationSlabsInvAngstrom, structureFingerprints: header.structureFingerprints)
    }

    /// Columns of a stated length and kind.
    private struct ColumnReader {
        typealias RestoreError = StructurePhaseMapping.Snapshot.RestoreError
        let columns: [String: Snapshot.Column]

        private func column(_ name: String, _ count: Int) throws(RestoreError) -> Snapshot.Column {
            guard let found = columns[name] else { throw .malformed("\(name) is missing") }
            guard found.count == count else { throw .malformed("\(name) has \(found.count) values instead of \(count)") }
            return found
        }

        func bytes(_ name: String, _ count: Int) throws(RestoreError) -> [UInt8] {
            guard case .uint8(let v) = try column(name, count) else { throw .malformed("the type of \(name)") }
            return v
        }

        func flags(_ name: String, _ count: Int) throws(RestoreError) -> [Bool] {
            let values = try bytes(name, count)
            guard values.allSatisfy({ $0 <= 1 }) else { throw .malformed("\(name) holds more than yes and no") }
            return values.map { $0 == 1 }
        }

        func integers(_ name: String, _ count: Int) throws(RestoreError) -> [Int] {
            guard case .int32(let v) = try column(name, count) else { throw .malformed("the type of \(name)") }
            return v.map(Int.init)
        }

        /// Integers that count something.
        func counts(_ name: String, _ count: Int) throws(RestoreError) -> [Int] {
            let values = try integers(name, count)
            guard values.allSatisfy({ $0 >= 0 }) else { throw .malformed("a negative number in \(name)") }
            return values
        }

        func floats(_ name: String, _ count: Int) throws(RestoreError) -> [Float] {
            guard case .float32(let v) = try column(name, count) else { throw .malformed("the type of \(name)") }
            return v
        }

        func doubles(_ name: String, _ count: Int) throws(RestoreError) -> [Double] {
            guard case .float64(let v) = try column(name, count) else { throw .malformed("the type of \(name)") }
            return v
        }

        /// Detector positions, x and y in turn: the one column whose type the values choose (``StructurePhaseMapping/Snapshot/Column/lossless(_:)``).
        func positions(_ name: String, _ count: Int) throws(RestoreError) -> [SIMD2<Double>] {
            switch try column(name, 2 * count) {
            case .float64(let v): return (0..<count).map { SIMD2(v[2 * $0], v[2 * $0 + 1]) }
            case .float32(let v): return (0..<count).map { SIMD2(Double(v[2 * $0]), Double(v[2 * $0 + 1])) }
            default: throw .malformed("the type of \(name)")
            }
        }

        /// Orientations and relations: every matrix a run holds is a rotation.
        func turns(_ name: String, _ count: Int) throws(RestoreError) -> [simd_double3x3] {
            let v = try doubles(name, 9 * count)
            var out: [simd_double3x3] = []
            out.reserveCapacity(count)
            for i in stride(from: 0, to: v.count, by: 9) {
                let m = simd_double3x3(columns: (SIMD3(v[i], v[i + 1], v[i + 2]), SIMD3(v[i + 3], v[i + 4], v[i + 5]),
                                                 SIMD3(v[i + 6], v[i + 7], v[i + 8])))
                guard Misorientation.isRotation(m) else { throw .malformed("\(name) holds a matrix that is no rotation") }
                out.append(m)
            }
            return out
        }

        func matrices(_ name: String, _ count: Int) throws(RestoreError) -> [simd_double3x3?] {
            let present = try flags(name + "_present", count)
            let values = try turns(name, present.count { $0 })
            var next = 0
            return present.map { there in
                guard there else { return nil }
                defer { next += 1 }
                return values[next]
            }
        }

        func verdicts(_ name: String, _ count: Int, candidates: Int) throws(RestoreError) -> [PhaseOrientationVerdict] {
            let kinds = try bytes(name + ".verdict", count), phase = try integers(name + ".phase", count)
            let score = try doubles(name + ".score", count), matched = try counts(name + ".matched", count)
            let surviving = try counts(name + ".surviving", count), template = try floats(name + ".template_score", count)
            let tried = try counts(name + ".orientations_tried", count), required = try counts(name + ".required_matches", count)
            let other = try integers(name + ".runner_up_phase", count), otherScore = try doubles(name + ".runner_up_score", count)
            let orientation = try matrices(name + ".orientation", count)
            var out: [PhaseOrientationVerdict] = []
            out.reserveCapacity(count)
            for i in 0..<count {
                guard let kind = PhaseVerdict(rawValue: kinds[i]) else { throw .malformed("\(name).verdict \(kinds[i])") }
                guard (-1..<candidates).contains(phase[i]), kind != .indexed || phase[i] >= 0 else {
                    throw .malformed("\(name).phase at position \(i)")
                }
                guard kind != .indexed || orientation[i] != nil else { throw .malformed("\(name).orientation is missing at position \(i)") }
                guard (-1..<candidates).contains(other[i]) else { throw .malformed("\(name).runner_up_phase at position \(i)") }
                var v = PhaseOrientationVerdict()
                v.verdict = kind
                v.phaseIndex = phase[i]
                v.orientation = orientation[i]
                v.score = score[i]
                v.matchedCount = matched[i]
                v.survivingCount = surviving[i]
                v.templateScore = template[i]
                v.orientationsTried = tried[i]
                v.requiredMatches = required[i]
                v.runnerUpPhaseIndex = other[i]
                v.runnerUpScore = otherScore[i]
                out.append(v)
            }
            return out
        }
    }
}
