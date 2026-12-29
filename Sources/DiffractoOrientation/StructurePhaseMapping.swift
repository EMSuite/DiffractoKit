//
//  StructurePhaseMapping.swift
//  Role: a scan's phases mapped from the structures alone, as one call (DiffractoKit#99). Nothing here is a new method: it is
//        the order of the steps of DiffractoKit#81 and the values they share, in one place.
//
//    1. the matrix orientation of every position, by template matching (`matrixOrientations`);
//    2. the grain rule, with the spot test (`regularizingMatrixOrientations(…explainedBy:)`);
//    3. the matrix's spots removed, a neighbouring grain's too (`removingMatrixSpots(…neighbouringGrains:)`);
//    4. the two passes on the whole pattern (`classifyInTwoPasses`): the guarded free search, the relationships learned
//       from its strong positions, every position classified against the variants, and the matches that random disks would give
//       as well refused (ChanceMatchRule.swift, `falseDiscoveryRate`).
//
//  The reach is one number for all of it: no disk beyond it is used, and it is the radius the chance guard counts stray vectors in.
//  The reflections and the matrix's templates go a tolerance past the last disk used (`reflectionReachInvAngstrom`): a disk that
//  no reflection can explain would be read as another phase's, or turn the matrix. The candidates' templates end at the reach.
//  They only propose orientations, which are judged by the reflections.
//
//  Checked against planted truth (`StructurePhaseMappingTests`); the measurements on real data are in docs/parity.md under
//  `classifyInTwoPasses`, made with these steps in this order.
//

import Foundation
import simd
import DiffractoCore

/// The settings of ``PhaseVectorMatcher/mapFromStructures(scan:scanWidth:scanHeight:matrix:candidates:settings:originX:originY:invAngstromPerPixel:positions:maximumWorkers:isCancelled:progress:)``.
/// The tolerances mean what they mean in `PhaseVectorSettings` and `PhaseOrientationSearchSettings`, with the same defaults.
public struct StructurePhaseMappingSettings: Sendable, Equatable, Codable {
    /// How far from the origin the detector records, Å⁻¹. No vector beyond it is used.
    public var reachInvAngstrom: Double
    /// Vectors longer than this are not used, Å⁻¹. 0, or a value beyond the reach, uses every vector up to the reach.
    public var maximumVectorInvAngstrom: Double
    /// A vector within this distance of a predicted matrix spot is the matrix's, Å⁻¹ (the removal and the grain rule's
    /// spot test).
    public var matrixToleranceInvAngstrom: Double
    /// A vector within this distance of a predicted spot of a phase is matched, Å⁻¹.
    public var pairRadiusInvAngstrom: Double
    /// A winner whose score is above this is not indexed, Å⁻¹.
    public var residualCutoffInvAngstrom: Double
    /// Vectors inside it are the direct beam, Å⁻¹.
    public var directBeamRadiusInvAngstrom: Double
    /// The grain rule's and the removal's neighbourhood, in scan positions to each side.
    public var neighbourhoodRadius: Int
    /// The neighbour rule of the two passes (off by default, as there). It calls positions with one disk of their own; one with two or
    /// more that `falseDiscoveryRate` refused stays refused, whatever its neighbours are.
    public var usesNeighbourSupport: Bool
    /// How many of the positions called a phase may be the work of random disks: 0.05 is one in twenty, among the positions with as many
    /// disks of their own and for each phase. A position whose own disks match a phase no better than random disks do is the
    /// matrix (``NoPhaseReason/noBetterThanChance``): not shown to be anything else, which is not the same as shown to hold nothing. Weak
    /// precipitates go with the false ones, so phase fractions come out low where the disks are few or noisy.
    ///
    /// It is no promise about the map as a whole: a precipitate given another phase's name, and disks that are false in the same
    /// place at many positions, are not random disks. On two published scans 0 to 13 % of the called positions lay on the matrix
    /// (docs/parity.md, "False precipitates"). 1 switches the rule off: every match within the cut-off then counts, as up to
    /// DiffractoKit 0.30. 0 does the opposite, as does a value that is no positive number: it refuses every match it judges. A
    /// rate under 0.01 cannot call a few positions among very many.
    public var falseDiscoveryRate: Double
    /// The fewest strong positions a relationship is learned from.
    public var minimumPositions: Int
    /// The matrix removal takes the detector's distortion into account (off by default): the stretch and the scale error are
    /// fitted on the matrix's spots over the scan (``PhaseVectorMatcher/matrixSpotDistortion(scan:field:reflections:originX:originY:invAngstromPerPixel:pairRadiusInvAngstrom:excitationSlabInvAngstrom:directBeamRadiusInvAngstrom:maximumVectorInvAngstrom:minimumPairs:)``,
    /// at its defaults) and taken out of the disk positions before the removal, so that a matrix disk far from the centre is
    /// not left behind because the stretch moved it past `matrixToleranceInvAngstrom`. The two passes read the same corrected
    /// positions: they compare the same disks with the same matrix spots. The matrix match and the grain rule come before the
    /// fit and read the positions as measured. Without a fit (too few pairs, one row of spots) the run is the one with the
    /// option off. What it does to planted scans is in docs/parity.md.
    public var usesFittedMatrixDistortion: Bool

    public init(reachInvAngstrom: Double, maximumVectorInvAngstrom: Double = 0, matrixToleranceInvAngstrom: Double = 0.02,
                pairRadiusInvAngstrom: Double = 0.02, residualCutoffInvAngstrom: Double = 0.07,
                directBeamRadiusInvAngstrom: Double = 0.15, neighbourhoodRadius: Int = 2, usesNeighbourSupport: Bool = false,
                falseDiscoveryRate: Double = 0.05, minimumPositions: Int = 20, usesFittedMatrixDistortion: Bool = false) {
        self.reachInvAngstrom = reachInvAngstrom
        self.maximumVectorInvAngstrom = maximumVectorInvAngstrom
        self.matrixToleranceInvAngstrom = matrixToleranceInvAngstrom
        self.pairRadiusInvAngstrom = pairRadiusInvAngstrom
        self.residualCutoffInvAngstrom = residualCutoffInvAngstrom
        self.directBeamRadiusInvAngstrom = directBeamRadiusInvAngstrom
        self.neighbourhoodRadius = neighbourhoodRadius
        self.usesNeighbourSupport = usesNeighbourSupport
        self.falseDiscoveryRate = falseDiscoveryRate
        self.minimumPositions = minimumPositions
        self.usesFittedMatrixDistortion = usesFittedMatrixDistortion
    }

    /// The longest vector a run uses, Å⁻¹: `maximumVectorInvAngstrom`, and never more than the reach. A square detector records past
    /// the reach in its corners; nothing is predicted there, so a matrix disk out there would count as another phase's.
    var longestVectorInvAngstrom: Double {
        maximumVectorInvAngstrom > 0 ? min(maximumVectorInvAngstrom, reachInvAngstrom) : reachInvAngstrom
    }

    /// How far the reflections and the matrix's templates go, Å⁻¹: a tolerance past the longest vector used, and at least to the reach.
    /// A disk is measured to within the tolerances, so one just inside the longest vector can be a reflection's that lies just
    /// outside it. Without that reflection the matrix's own ring there is left over at every position and read as a precipitate
    /// (Thronsen et al. 2024 cut their vectors at 0.68 Å⁻¹ against templates to 0.70).
    public var reflectionReachInvAngstrom: Double {
        guard reachInvAngstrom > 0 else { return reachInvAngstrom }     // no reach at all: refused as such
        let covered = longestVectorInvAngstrom + max(0, matrixToleranceInvAngstrom, pairRadiusInvAngstrom)
        // Not past what a reflection list accepts: a reach at its limit stays a valid one.
        return max(reachInvAngstrom, min(covered, ReflectionList.maximumKMax))
    }

    /// The names stored runs hold (``StructurePhaseMapping/Snapshot``): they stay when a property is renamed.
    enum CodingKeys: String, CodingKey {
        case reachInvAngstrom, maximumVectorInvAngstrom, matrixToleranceInvAngstrom, pairRadiusInvAngstrom, residualCutoffInvAngstrom
        case directBeamRadiusInvAngstrom, neighbourhoodRadius, usesNeighbourSupport, minimumPositions, usesFittedMatrixDistortion
        case falseDiscoveryRate
    }

    /// Reads settings stored by this kit or an earlier one. A setting added after schema 1 of the snapshot is read with
    /// `decodeIfPresent` and the value that means "as before it existed", so that earlier runs stay readable; it also raises
    /// ``StructurePhaseMapping/Snapshot/currentSchemaVersion`` when a run made with it is answered differently without it.
    public init(from decoder: any Decoder) throws {
        let container = try decoder.container(keyedBy: CodingKeys.self)
        reachInvAngstrom = try container.decode(Double.self, forKey: .reachInvAngstrom)
        maximumVectorInvAngstrom = try container.decode(Double.self, forKey: .maximumVectorInvAngstrom)
        matrixToleranceInvAngstrom = try container.decode(Double.self, forKey: .matrixToleranceInvAngstrom)
        pairRadiusInvAngstrom = try container.decode(Double.self, forKey: .pairRadiusInvAngstrom)
        residualCutoffInvAngstrom = try container.decode(Double.self, forKey: .residualCutoffInvAngstrom)
        directBeamRadiusInvAngstrom = try container.decode(Double.self, forKey: .directBeamRadiusInvAngstrom)
        neighbourhoodRadius = try container.decode(Int.self, forKey: .neighbourhoodRadius)
        usesNeighbourSupport = try container.decode(Bool.self, forKey: .usesNeighbourSupport)
        minimumPositions = try container.decode(Int.self, forKey: .minimumPositions)
        usesFittedMatrixDistortion = try container.decode(Bool.self, forKey: .usesFittedMatrixDistortion)
        // Schema 2. Before it there was no rule, which is what 1 means.
        falseDiscoveryRate = try container.decodeIfPresent(Double.self, forKey: .falseDiscoveryRate) ?? 1
    }
}

/// A phase given by its structure, for ``PhaseVectorMatcher/mapFromStructures(scan:scanWidth:scanHeight:matrix:candidates:settings:originX:originY:invAngstromPerPixel:positions:maximumWorkers:isCancelled:progress:)``.
public struct StructurePhase: Sendable {
    public let name: String
    public let crystal: CrystalStructure
    /// Half the thickness of the slab of reciprocal space an orientation brings into the pattern, Å⁻¹ (a candidate's;
    /// the matrix uses the removal's own slab).
    public var excitationSlabInvAngstrom: Double

    public init(name: String, crystal: CrystalStructure, excitationSlabInvAngstrom: Double = 0.05) {
        self.name = name
        self.crystal = crystal
        self.excitationSlabInvAngstrom = excitationSlabInvAngstrom
    }
}

/// Why ``PhaseVectorMatcher/mapFromStructures(scan:scanWidth:scanHeight:matrix:candidates:settings:originX:originY:invAngstromPerPixel:positions:maximumWorkers:isCancelled:progress:)``
/// called no candidate phase at a position that it ran (``StructurePhaseMapping/noPhaseReasons``).
public enum NoPhaseReason: UInt8, Sendable, CaseIterable {
    /// Fewer than ``ACOMMatcher/minimumPeakCount`` (two) usable disks: neither the matrix nor a phase can be matched. The
    /// direct beam, a disk past the longest vector in use and a non-finite position are not usable.
    case tooFewDisks = 0
    /// The matrix took the position's disks and left none, or one: too few to search. The verdict is the matrix by exclusion
    /// (`.matrix`), except where the disks as a whole fit badly.
    case matrixRemovalLeftTooFew = 1
    /// Two disks or more were left and no candidate was accepted on them: the best score is past the cut-off; for a phase that
    /// taught no relationship, fewer disks matched than the free search's chance guard asks for; the matched disks are the
    /// matrix's as well (the verdict is then `.matrix`); the disks are the matrix's pattern displaced as a whole; or the
    /// position has no matrix orientation, without which no variant can be placed.
    case noAcceptedMatch = 2
    /// A phase matched within the cut-off, and random disks in place of the position's own match as well: with this many
    /// disks beside the matrix's, such a match is expected by chance (``StructurePhaseMappingSettings/falseDiscoveryRate``). The
    /// verdict is the matrix, or `.notIndexed` where the pattern shows no matrix disk.
    case noBetterThanChance = 3

    public var displayName: String {
        switch self {
        case .tooFewDisks: "Too few disks"
        case .matrixRemovalLeftTooFew: "Nothing left after the matrix"
        case .noAcceptedMatch: "No match good enough"
        case .noBetterThanChance: "No better than chance"
        }
    }
}

/// What ``PhaseVectorMatcher/mapFromStructures(scan:scanWidth:scanHeight:matrix:candidates:settings:originX:originY:invAngstromPerPixel:positions:maximumWorkers:isCancelled:progress:)`` returns.
public struct StructurePhaseMapping: Sendable {
    /// The verdict of every position. Phase 0 is the matrix, phase k + 1 the k-th candidate. No verdict comes from a
    /// reference-library entry, so every `entryIndex` and the map's `matrixEntryIndex` are −1; `score`, `matchedCount`
    /// and `survivingCount` are the final verdict's, `removedCount` the removal's. Where a match was refused
    /// (``NoPhaseReason/noBetterThanChance``) the position has no score, match or runner-up here; what the refused phase had is
    /// in `classification`.
    ///
    /// A position that was not run (`wasRun`) keeps the default result, whose verdict is `.noData`: read `wasRun` before
    /// counting that verdict as a pattern without disks.
    public let map: PhaseMap
    /// Which positions were run, row-major: the choice the run was given, all true without one. A position that was not run has
    /// no matrix orientation, an empty `residual` and no reason.
    public let wasRun: [Bool]
    /// Why no candidate phase was called, row-major; nil where one was (`.indexed`) and where the position was not run. A
    /// position that reads as the matrix has a reason too, usually ``NoPhaseReason/matrixRemovalLeftTooFew``: read it with
    /// `map`'s verdict, which says whether the position is the matrix, not indexed or without disks.
    public let noPhaseReasons: [NoPhaseReason?]
    /// The matrix orientation field after the grain rule.
    public let matrixField: MatrixOrientationField
    /// How many positions the grain rule changed.
    public let regularizedPositionCount: Int
    /// The matrix orientation of every position with the removal's in-plane correction applied: the one the
    /// relationships and the variants are built on.
    public let matrixOrientations: [simd_double3x3?]
    /// The scan after the matrix removal, in the input's detector positions.
    public let residual: MatrixResidualScan
    /// The distortion the removal and the two passes took out of the disk positions; nil with
    /// ``StructurePhaseMappingSettings/usesFittedMatrixDistortion`` off or where nothing could be fitted. The orientations
    /// then predict the pattern without the stretch and the scale error.
    public let matrixDistortion: MatrixSpotDistortion?
    /// The two passes: final and free-search verdicts (their `phaseIndex` counts the candidates from 0), the learned
    /// relationships, the angles to them.
    public let classification: TwoPassClassification
    /// The symmetries the relationships were clustered by.
    public let matrixSymmetry: CrystalOrientationSymmetry
    public let candidateSymmetries: [CrystalOrientationSymmetry]

    /// What the run matched with, kept for ``claims(at:peaks:)``: the settings, the frame of the peaks, the matrix's and each
    /// candidate's reflections and each candidate's excitation slab, as the run used them.
    let settings: StructurePhaseMappingSettings
    let coordinates: PeakCoordinates
    let correction: PeakCorrection?
    let matrixReflections: [ACOMReflection]
    let candidateReflections: [[ACOMReflection]]
    let candidateSlabsInvAngstrom: [Double]
    /// `CrystalStructure.fingerprint` of the matrix, then of each candidate, for ``snapshot``.
    let structureFingerprints: [String]

    /// Which disk the matrix and the called phase claimed at one position (DiffractoKit#130): a map from the structures records
    /// no library entry, so the replay of ``PhaseVectorMatcher/claims(peaks:originX:originY:invAngstromPerPixel:settings:matrixEntry:result:library:)``
    /// has nothing to read; this replays the run from what it kept.
    ///
    /// - A peak the run could not use (inside the direct beam, past the cut or the reach) is `.notMatched`, and so is every peak of a position
    ///   that was not run.
    /// - A peak the removal took is `.matrix`: the position's own matrix spots and, where two grains overlap along the beam, a
    ///   neighbouring grain's (`residual`), so the count is `removedCounts`.
    /// - Otherwise a peak within the pair radius of a spot the called phase predicts at the orientation the classification
    ///   found (`classification.verdicts`, its variant's in-plane fit applied, the phase's own slab) is `.phase(k)`, k the
    ///   map's phase index (0 the matrix, k + 1 the k-th candidate).
    /// - Every other peak is `.unexplained`.
    ///
    /// LIMIT: where a phase taught no relationship the run keeps the free search's verdict, whose matched count is taken on
    /// the residual by the search's own rule; the phase claims there are the spots of its orientation all the same.
    ///
    /// - Parameter peaks: the position's peaks exactly as the run was handed them (detector pixels).
    /// - Returns: one claim per peak, in `peaks` order; empty when `position` is outside the scan.
    public func claims(at position: Int, peaks: [SIMD2<Double>]) -> [PhaseDiskClaim] {
        guard map.results.indices.contains(position), residual.scan.indices.contains(position),
              classification.verdicts.indices.contains(position) else { return [] }
        guard wasRun[position] else { return peaks.map { _ in .notMatched } }
        // What the removal left, as a multiset of the same pixel positions.
        var left: [SIMD2<Double>: Int] = [:]
        for p in residual.scan[position] { left[p, default: 0] += 1 }
        let result = map.results[position], verdict = classification.verdicts[position]
        var own: [SIMD2<Double>] = []
        if result.verdict == .indexed, let orientation = verdict.orientation {
            let k = Int(result.phaseIndex) - 1
            if candidateReflections.indices.contains(k), candidateSlabsInvAngstrom.indices.contains(k) {
                own = PhaseVectorMatcher.matrixSpots(reflections: candidateReflections[k], orientation: orientation,
                                                     excitationSlabInvAngstrom: candidateSlabsInvAngstrom[k])
            }
        }
        return peaks.map { peak in
            let kept = (left[peak] ?? 0) > 0
            if kept { left[peak]! -= 1 }
            guard let u = PhaseVectorMatcher.experimentalVector(
                peak: correction?.corrected(peak) ?? peak, coordinates: coordinates, directBeamRadiusInvAngstrom: settings.directBeamRadiusInvAngstrom,
                maximumVectorInvAngstrom: settings.longestVectorInvAngstrom)
            else { return .notMatched }
            if !kept { return .matrix }
            if own.contains(where: { simd_length($0 - u) <= settings.pairRadiusInvAngstrom }) {
                return .phase(Int(result.phaseIndex))
            }
            return .unexplained
        }
    }
}

extension StructurePhaseMapping {
    /// The map of the final verdicts: phase 0 the matrix, phase k + 1 the k-th candidate (``map``).
    static func phaseMap(width: Int, height: Int, phaseNames: [String], verdicts: [PhaseOrientationVerdict],
                         noBetterThanChance: [Bool], removedCounts: [Int]) -> PhaseMap {
        var map = PhaseMap(width: width, height: height, matrixEntryIndex: -1, phaseNames: phaseNames, matrixPhaseIndex: 0)
        for (i, v) in verdicts.enumerated() {
            var r = PhaseVectorResult()
            r.verdict = v.verdict
            switch v.verdict {
            case .indexed: r.phaseIndex = Int32(v.phaseIndex + 1)
            case .matrix: r.phaseIndex = 0
            case .notIndexed, .noData: r.phaseIndex = -1
            }
            r.survivingCount = Int32(v.survivingCount)
            r.removedCount = Int32(removedCounts[i])
            // Beside the matrix's index the numbers of a refused phase would read as the matrix's own.
            if noBetterThanChance[i] { map.results[i] = r; continue }
            r.score = Float(v.score)
            r.matchedCount = Int32(v.matchedCount)
            if v.runnerUpPhaseIndex >= 0 {
                r.runnerUpPhaseIndex = Int32(v.runnerUpPhaseIndex + 1)
                r.runnerUpScore = Float(v.runnerUpScore)
            }
            map.results[i] = r
        }
        return map
    }
}

extension PhaseVectorMatcher {

    /// A scan's phases from the structures alone: the matrix orientation of every position, the grain rule, the matrix
    /// removal and the two passes (see the file header).
    ///
    /// - Parameters:
    ///   - scan: every position's peaks, row-major, in detector pixels.
    ///   - matrix: the matrix phase.
    ///   - candidates: the phases to look for, each structure once.
    ///   - positions: the positions to run, row-major, one value per position (a rectangle is such a choice); nil (the default)
    ///     runs every position. The others are treated as if they lay outside the scan: they cost no matching, and
    ///     ``StructurePhaseMapping/wasRun`` says which they are. The template match of a position reads that
    ///     position alone, so it does not depend on the choice. What reads other positions does: the grain rule and the
    ///     neighbouring grains of the removal (within `neighbourhoodRadius`), the neighbour rule, the distortion fit when it is
    ///     on (it pools the matrix disks of the chosen positions and needs 50 of them, else the run is the one without it),
    ///     and the relationships, which are learned from the chosen positions only (a choice with fewer than `minimumPositions` strong positions of a
    ///     phase teaches none, and that phase keeps its free-search verdicts), and the false discovery rate, which judges a
    ///     position with the chosen ones that have as many disks of their own. A choice that is a rectangle gives the
    ///     numbers of the scan cut to that rectangle.
    ///   - progress: 0 to 1; the matrix step reports up to 0.6, the regularization and the removal at 0.7 and 0.75, and the two
    ///     passes from 0.75 to 1 as they go (their search about every 1 % of the scan), so a long search is never shown as stalled.
    /// - Returns: nil when the scan's size or that of `positions` does not fit, there is no candidate, or the run was cancelled.
    /// - Throws: ``ACOMError`` when a structure is refused or its Laue class cannot be determined.
    public static func mapFromStructures(scan: [[SIMD2<Double>]], scanWidth: Int, scanHeight: Int,
                                         matrix: StructurePhase, candidates: [StructurePhase],
                                         settings: StructurePhaseMappingSettings,
                                         originX: Float, originY: Float, invAngstromPerPixel: Double,
                                         positions chosen: [Bool]? = nil,
                                         maximumWorkers: Int? = nil,
                                         isCancelled: (@Sendable () -> Bool)? = nil,
                                         progress: (@Sendable (Double) -> Void)? = nil) throws(ACOMError) -> StructurePhaseMapping? {
        let (positions, overflow) = scanWidth.multipliedReportingOverflow(by: scanHeight)
        guard scanWidth > 0, scanHeight > 0, !overflow, scan.count == positions, !candidates.isEmpty else { return nil }
        if let chosen, chosen.count != positions { return nil }
        // A position that is not chosen is handed on without a peak: every step then has nothing to do there.
        var run = scan
        if let chosen { for i in run.indices where !chosen[i] { run[i] = [] } }
        let reach = settings.reachInvAngstrom, cut = settings.longestVectorInvAngstrom
        let reflectionReach = settings.reflectionReachInvAngstrom
        let beam = settings.directBeamRadiusInvAngstrom

        let matrixCandidate = try PhaseOrientationCandidate(name: matrix.name, crystal: matrix.crystal, kMax: reflectionReach)
        let matrixSymmetry = matrixCandidate.matcher.library.orientationSymmetry
        var phases: [TwoPassPhase] = []
        for c in candidates {
            let candidate = try PhaseOrientationCandidate(name: c.name, crystal: c.crystal, kMax: reach, reflectionKMax: reflectionReach,
                                                          excitationSlabInvAngstrom: c.excitationSlabInvAngstrom)
            phases.append(TwoPassPhase(candidate: candidate,
                                       symmetry: candidate.matcher.library.orientationSymmetry))
        }
        if isCancelled?() == true { return nil }

        // 1. the matrix of every position.
        let matrixProgress: (@Sendable (Double) -> Void)?
        if let progress { matrixProgress = { fraction in progress(0.6 * fraction) } } else { matrixProgress = nil }
        guard let raw = matrixOrientations(scan: run, scanWidth: scanWidth, scanHeight: scanHeight, matcher: matrixCandidate.matcher,
                                           originX: originX, originY: originY, invAngstromPerPixel: invAngstromPerPixel,
                                           directBeamRadiusInvAngstrom: beam, maximumVectorInvAngstrom: cut,
                                           maximumWorkers: maximumWorkers, isCancelled: isCancelled,
                                           progress: matrixProgress) else { return nil }
        // 2. the grain rule with the spot test.
        guard let regular = regularizingMatrixOrientations(raw, scan: run, matcher: matrixCandidate.matcher,
                                                           originX: originX, originY: originY, invAngstromPerPixel: invAngstromPerPixel,
                                                           directBeamRadiusInvAngstrom: beam, maximumVectorInvAngstrom: cut,
                                                           neighbourhoodRadius: settings.neighbourhoodRadius, keepFraction: 0.9,
                                                           explainedBy: matrixCandidate.reflections,
                                                           toleranceInvAngstrom: settings.matrixToleranceInvAngstrom,
                                                           excitationSlabInvAngstrom: matrixRemovalSlabInvAngstrom,
                                                           chosen: chosen, maximumWorkers: maximumWorkers) else { return nil }
        if isCancelled?() == true { return nil }
        progress?(0.7)
        // 3. the removal, on the disk positions without the detector's distortion when that is asked for.
        var distortion: MatrixSpotDistortion?
        if settings.usesFittedMatrixDistortion {
            distortion = matrixSpotDistortion(scan: run, field: regular.field, reflections: matrixCandidate.reflections,
                                              originX: originX, originY: originY, invAngstromPerPixel: invAngstromPerPixel,
                                              directBeamRadiusInvAngstrom: beam, maximumVectorInvAngstrom: cut)
        }
        let correction = distortion.flatMap { PeakCorrection($0, originX: originX, originY: originY) }
        let used = correction.map { c in run.map { $0.map(c.corrected) } } ?? run
        if isCancelled?() == true { return nil }
        guard let residual = removingMatrixSpots(scan: used, field: regular.field, reflections: matrixCandidate.reflections,
                                                 originX: originX, originY: originY, invAngstromPerPixel: invAngstromPerPixel,
                                                 toleranceInvAngstrom: settings.matrixToleranceInvAngstrom,
                                                 excitationSlabInvAngstrom: matrixRemovalSlabInvAngstrom,
                                                 directBeamRadiusInvAngstrom: beam, maximumVectorInvAngstrom: cut,
                                                 neighbouringGrains: MatrixNeighbourhood(radius: settings.neighbourhoodRadius,
                                                                                         symmetry: matrixSymmetry),
                                                 maximumWorkers: maximumWorkers) else { return nil }
        if isCancelled?() == true { return nil }
        progress?(0.75)
        // 4. the two passes on the whole pattern.
        let corrected = regular.field.correctedOrientations(inPlaneCorrectionsRad: residual.inPlaneCorrectionsRad)
        let search = PhaseOrientationSearchSettings(reachInvAngstrom: reach, pairRadiusInvAngstrom: settings.pairRadiusInvAngstrom,
                                                    residualCutoffInvAngstrom: settings.residualCutoffInvAngstrom,
                                                    directBeamRadiusInvAngstrom: beam, maximumVectorInvAngstrom: cut)
        var passesProgress: (@Sendable (Double) -> Void)?
        if let progress { passesProgress = { @Sendable fraction in progress(0.75 + 0.25 * fraction) } }
        guard let two = classifyInTwoPasses(residual: residual, matrixOrientations: corrected, phases: phases,
                                            matrixSymmetry: matrixSymmetry, settings: search,
                                            originX: originX, originY: originY, invAngstromPerPixel: invAngstromPerPixel,
                                            matrixReflections: matrixCandidate.reflections, scan: used, scanWidth: scanWidth,
                                            usesNeighbourSupport: settings.usesNeighbourSupport,
                                            falseDiscoveryRate: settings.falseDiscoveryRate,
                                            minimumPositions: settings.minimumPositions,
                                            matrixToleranceInvAngstrom: settings.matrixToleranceInvAngstrom,
                                            maximumWorkers: maximumWorkers, isCancelled: isCancelled,
                                            progress: passesProgress) else { return nil }

        let wasRun = chosen ?? [Bool](repeating: true, count: positions)
        let coordinates = PeakCoordinates.detectorPixels(originX: originX, originY: originY, invAngstromPerPixel: invAngstromPerPixel)
        func usableCount(_ peaks: [SIMD2<Double>]) -> Int {
            experimentalVectors(peaks: peaks, coordinates: coordinates, directBeamRadiusInvAngstrom: beam, maximumVectorInvAngstrom: cut).count
        }
        let reasons: [NoPhaseReason?] = two.verdicts.enumerated().map { i, v -> NoPhaseReason? in
            guard wasRun[i], v.verdict != .indexed else { return nil }
            if two.noBetterThanChance[i] { return .noBetterThanChance }
            if usableCount(used[i]) < ACOMMatcher.minimumPeakCount { return .tooFewDisks }
            return usableCount(residual.scan[i]) <= search.directMatrixMaximumVectors ? .matrixRemovalLeftTooFew : .noAcceptedMatch
        }

        let map = StructurePhaseMapping.phaseMap(width: scanWidth, height: scanHeight, phaseNames: [matrix.name] + candidates.map(\.name),
                                                 verdicts: two.verdicts, noBetterThanChance: two.noBetterThanChance,
                                                 removedCounts: residual.removedCounts)
        // The residual in the input's positions: the removal keeps the order, so what it left is a subsequence of the peaks.
        let measuredResidual = correction == nil ? residual : MatrixResidualScan(
            scan: run.indices.map { measuredPeaks(run[$0], corrected: used[$0], left: residual.scan[$0]) },
            removedCounts: residual.removedCounts, inPlaneCorrectionsRad: residual.inPlaneCorrectionsRad)
        progress?(1)
        return StructurePhaseMapping(map: map, wasRun: wasRun, noPhaseReasons: reasons, matrixField: regular.field,
                                     regularizedPositionCount: regular.changedPositions.count,
                                     matrixOrientations: corrected, residual: measuredResidual,
                                     matrixDistortion: correction == nil ? nil : distortion, classification: two,
                                     matrixSymmetry: matrixSymmetry, candidateSymmetries: phases.map(\.symmetry),
                                     settings: settings,
                                     coordinates: coordinates, correction: correction,
                                     matrixReflections: matrixCandidate.reflections,
                                     candidateReflections: phases.map(\.candidate.reflections),
                                     candidateSlabsInvAngstrom: phases.map(\.candidate.excitationSlabInvAngstrom),
                                     structureFingerprints: [matrix.crystal.fingerprint] + candidates.map(\.crystal.fingerprint))
    }

    /// The measured peaks whose corrected positions are in `left`, a subsequence of `corrected` (one entry per measured peak).
    /// Compared by bits, so a position that is not a number, which no removal takes, is found again.
    private static func measuredPeaks(_ measured: [SIMD2<Double>], corrected: [SIMD2<Double>], left: [SIMD2<Double>]) -> [SIMD2<Double>] {
        var out: [SIMD2<Double>] = []
        out.reserveCapacity(left.count)
        for (peak, c) in zip(measured, corrected) where out.count < left.count {
            let next = left[out.count]
            if c.x.bitPattern == next.x.bitPattern, c.y.bitPattern == next.y.bitPattern { out.append(peak) }
        }
        return out
    }
}
