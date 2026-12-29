//
//  PhaseVariantMatching.swift
//  Role: one pattern (a position, or the disks of a region's mean pattern) against every variant of the given phases, with
//        the score the second pass of a map decides on (DiffractoKit#289): why a position was called what it was, and by how
//        much. `classifyAgainstVariants` keeps the best variant of the best phase; this keeps them all.
//
//  ONE CODE PATH. `VariantScorer` holds the arithmetic of a variant's score, and `classifyAgainstVariants` (so
//  `classifyInTwoPasses` and `mapFromStructures`) and the match here both call it. The best candidate's score is therefore
//  the map's, to the bit.
//
//  WHAT PYTHON DOES (read at py4DSTEM 0.14.18 and pyxem 0.21.0): py4DSTEM `Crystal.match_single_pattern(num_matches_return:)`
//  returns the n best template correlations and no margin; py4DSTEM `CrystalPhase.quantify_single_pattern` reports as
//  `phase_reliability` the second-best fit's residual minus the best one's; pyxem `signals.indexation_results
//  ._get_phase_reliability` is the ratio of the best score to the best score of another phase. The margin here has the form
//  of py4DSTEM's, a difference of residuals, and like an orientation's reliability it leaves out what the pattern cannot tell
//  apart. The score turned away from the fit is the kit's own: no Python function returns one. Nothing here is a threshold.
//

import Foundation
import simd

/// The measured side of one position, and the score of a predicted pattern against it: the known-variants score.
struct VariantScorer {
    /// The vectors the in-plane fit reads (what the matrix removal left).
    let vectors: [SIMD2<Double>]
    /// The vectors scored: the whole pattern's when `onAllSpots`, else `vectors`.
    let scoring: [SIMD2<Double>]
    /// The matrix's spots here; nil when they are not known.
    let matrixSpots: [SIMD2<Double>]?
    /// Whether a variant is scored together with the matrix's spots on the whole pattern.
    let onAllSpots: Bool
    let pairRadiusInvAngstrom: Double
    let matrixToleranceInvAngstrom: Double

    /// One variant at a position's matrix orientation, before the in-plane fit: what does not depend on the disks.
    struct Placed {
        let orientation: simd_double3x3
        /// Its predicted spots, at least one.
        let spots: [SIMD2<Double>]

        /// The variant `relation` (precipitate to matrix) at `matrixOrientation`; nil when it predicts no spot.
        init?(relation: simd_double3x3, matrixOrientation: simd_double3x3, reflections: [ACOMReflection], excitationSlabInvAngstrom: Double) {
            orientation = relation.transpose * matrixOrientation
            spots = PhaseVectorMatcher.matrixSpots(reflections: reflections, orientation: orientation,
                                                   excitationSlabInvAngstrom: excitationSlabInvAngstrom)
            if spots.isEmpty { return nil }
        }
    }

    /// One variant laid on the pattern.
    struct Trial {
        /// The variant's predicted spots with the in-plane fit applied.
        let spots: [SIMD2<Double>]
        /// Its orientation with the in-plane fit applied.
        let orientation: simd_double3x3
        /// Å⁻¹, lower is better.
        let score: Double
        /// The scored vectors within the pair radius of a spot, the matrix's spots included on the whole pattern.
        let matched: Int
    }

    /// What of the pattern is the phase's own.
    struct Evidence {
        /// The distinct predicted spots hit within the pair radius that are not on a matrix spot.
        var specific = 0
        /// The vectors on no matrix spot (every vector when only the residual is scored).
        var ownVectors = 0
        /// Those of them within the pair radius of a spot of the phase.
        var ownMatched = 0
        /// The mean distance of those to their spots, Å⁻¹; 0 when there is none.
        var meanMatchedDistance = 0.0
    }

    /// The variant fitted in the plane and scored.
    func trial(_ variant: Placed) -> Trial {
        let m = variant.orientation
        let fitted = PhaseVectorMatcher.fittingInPlane(spots: variant.spots, vectors: vectors, toleranceInvAngstrom: pairRadiusInvAngstrom)
        let (value, matched) = score(of: fitted.spots)
        let c = cos(fitted.rotationRad), s = sin(fitted.rotationRad)
        let turned = simd_double3x3(columns: (c * m.columns.0 - s * m.columns.1, s * m.columns.0 + c * m.columns.1, m.columns.2))
        return Trial(spots: fitted.spots, orientation: turned, score: value, matched: matched)
    }

    /// The sum of every scored vector's distance to its nearest spot over the number of distinct spots hit, on `spots`
    /// (with the matrix's on the whole pattern). At least one spot and one scored vector are needed.
    func score(of spots: [SIMD2<Double>]) -> (score: Double, matched: Int) {
        var sum = 0.0, matched = 0
        var hits = Set<Int>()
        let together = spots + (onAllSpots ? (matrixSpots ?? []) : [])
        for u in scoring {
            var nearest = 0, distance = Double.infinity
            for (k, s) in together.enumerated() { let d = simd_length(u - s); if d < distance { distance = d; nearest = k } }
            sum += distance
            hits.insert(nearest)
            if distance <= pairRadiusInvAngstrom { matched += 1 }
        }
        return (score: sum / Double(hits.count), matched: matched)
    }

    /// What `spots` (a trial's) explain that the matrix does not; zeros when the matrix's spots are not known.
    func evidence(for spots: [SIMD2<Double>]) -> Evidence {
        var out = Evidence()
        guard let matrixSpots else { return out }
        var own = Set<Int>()
        // On the whole pattern a vector on a matrix spot is the matrix's, never the phase's own.
        for u in scoring where !(onAllSpots && matrixSpots.contains(where: { simd_length($0 - u) <= matrixToleranceInvAngstrom })) {
            out.ownVectors += 1
            var nearest = 0, distance = Double.infinity
            for (k, sp) in spots.enumerated() { let d = simd_length(u - sp); if d < distance { distance = d; nearest = k } }
            guard distance.isFinite, distance <= pairRadiusInvAngstrom else { continue }   // infinite: no spot to pair with
            out.ownMatched += 1
            out.meanMatchedDistance += distance
            if !matrixSpots.contains(where: { simd_length($0 - spots[nearest]) <= matrixToleranceInvAngstrom }) { own.insert(nearest) }
        }
        out.specific = own.count
        out.meanMatchedDistance /= Double(max(1, out.ownMatched))
        return out
    }

    /// The median score of `spots` turned in the plane, the matrix's spots held, over the turns of a full circle in steps of
    /// `stepDeg` that do not lay `spots` on themselves again (each spot of either within the pair radius of one of the other;
    /// a zero-order pattern repeats after half a turn, a symmetric one sooner). nil when every turn does.
    func scoreTurnedAway(_ spots: [SIMD2<Double>], stepDeg: Double) -> Double? {
        let steps = Int((360 / stepDeg).rounded())
        guard steps > 1 else { return nil }
        var scores: [Double] = []
        for k in 1 ..< steps {
            let angle = 2 * Double.pi * Double(k) / Double(steps)
            let c = cos(angle), s = sin(angle)
            let turned: [SIMD2<Double>] = spots.map { p in SIMD2<Double>(c * p.x - s * p.y, s * p.x + c * p.y) }
            if VariantSpotGrouping.areOnePattern(spots, turned, toleranceInvAngstrom: pairRadiusInvAngstrom) { continue }
            scores.append(score(of: turned).score)
        }
        guard !scores.isEmpty else { return nil }
        scores.sort()
        let middle = scores.count / 2
        return scores.count.isMultiple(of: 2) ? (scores[middle - 1] + scores[middle]) / 2 : scores[middle]
    }
}

/// One pattern against every variant of the given phases, the best first: what
/// ``PhaseVectorMatcher/matchVariants(peaks:matrixOrientation:matrixReflections:phases:settings:originX:originY:invAngstromPerPixel:matrixToleranceInvAngstrom:)``
/// and ``StructurePhaseMapping/match(at:peaks:)`` return.
///
/// It ranks, it does not decide: the best of several wrong candidates is first too, and the matrix alone scores well with any
/// variant beside it. Read the score against the map's cut-off (`residualCutoffInvAngstrom`) and against
/// ``Candidate/rotatedAwayScore``, and ``Candidate/matchedOwnCount`` for what the matrix does not explain. A match within the
/// cut-off can still have been refused by the map, which judges it with the rest of the scan
/// (``NoPhaseReason/noBetterThanChance``).
public struct PhaseVariantMatch: Sendable, Equatable {

    /// One variant of one relationship of one phase.
    public struct Candidate: Sendable, Equatable {
        /// Index into the phases given (of a ``StructurePhaseMapping``: the candidates from 0, the map's phase index less one).
        public let phaseIndex: Int
        /// Index into the phase's relationships.
        public let relationshipIndex: Int
        /// Index into the relationship's `variants`.
        public let variantIndex: Int
        /// The variant's orientation here with the in-plane fit applied (columns lab x, y, z in crystal coordinates).
        public let orientation: simd_double3x3
        /// The score the map decides on, Å⁻¹, lower is better: the distances of all the pattern's vectors to the nearest spot
        /// of the variant or the matrix, summed, over the number of distinct spots hit.
        public let score: Double
        /// The same spots scored after turning them in the plane, away from their fit: the median over a full turn (steps of
        /// the pair radius over the reach), without the turns that lay the spots on themselves. The matrix's spots stay, and
        /// nothing is fitted again. A score that is not well below it owes nothing to the orientation. nil when every turn
        /// gives the same spots.
        public let rotatedAwayScore: Double?
        /// The score of the next candidate down the list that is not one of `equivalents`, less this one's, Å⁻¹. nil when
        /// there is none. The first candidate's is the answer's margin over its nearest rival.
        public let margin: Double?
        /// The other candidates (indices into ``PhaseVariantMatch/candidates``, ascending) of the same phase that predict the
        /// same spots here: each spot of either within the pair radius of one of the other, inside the reach
        /// (the rule of ``PhaseVectorMatcher/indistinguishableVariants(_:matrixOrientation:reflections:excitationSlabInvAngstrom:reachInvAngstrom:toleranceInvAngstrom:directBeamRadiusInvAngstrom:)``,
        /// on the fitted spots). The pattern cannot tell them apart, so they are no rivals.
        public let equivalents: [Int]
        /// The vectors within the pair radius of a spot of the variant or of the matrix, of `vectorCount`.
        public let matchedCount: Int
        /// Those on no matrix spot, of `ownVectorCount`: what speaks for the phase.
        public let matchedOwnCount: Int
        /// The distinct predicted spots measured that are not on a matrix spot.
        public let specificReflectionCount: Int
    }

    /// Every variant that predicts a spot, by score; equal scores in the order of the phases, relationships and variants.
    /// Empty when no phase has a relationship or the pattern has no usable vector.
    public let candidates: [Candidate]
    /// The usable vectors of the pattern.
    public let vectorCount: Int
    /// Those on no spot of the matrix.
    public let ownVectorCount: Int
}

/// A phase as the match needs it: no templates.
struct VariantMatchPhase {
    let reflections: [ACOMReflection]
    let excitationSlabInvAngstrom: Double
    let relationships: [LearnedOrientationRelationship]
}

extension PhaseVectorMatcher {

    /// One pattern against every variant of `phases`, scored as ``mapFromStructures(scan:scanWidth:scanHeight:matrix:candidates:settings:originX:originY:invAngstromPerPixel:positions:maximumWorkers:isCancelled:progress:)``
    /// scores a position: the matrix's spots are found and removed (its own orientation's; a neighbouring grain is not
    /// known here), each variant is fitted in the plane to what is left, and scored together with the matrix on the whole
    /// pattern. For a position of a finished map use ``StructurePhaseMapping/match(at:peaks:)``, which also has the neighbours.
    ///
    /// For a region's mean, hand in the disks detected on the mean pattern: every peak counts once, so the peaks of many
    /// positions put together are not a mean.
    ///
    /// - Parameters:
    ///   - peaks: every disk of the pattern, the matrix's included, in detector pixels.
    ///   - matrixOrientation: the matrix orientation of the pattern (columns lab x, y, z in crystal coordinates); its in-plane
    ///     angle is fitted to the pattern first, by at most ``matrixInPlaneCorrectionLimitRad``.
    ///   - matrixReflections: the matrix crystal's reflections (``PhaseOrientationCandidate/reflections(of:kMax:)``). Like the
    ///     phases' reflections they should go a tolerance past the longest vector
    ///     (``StructurePhaseMappingSettings/reflectionReachInvAngstrom``); otherwise the disks of a ring just past it are left over.
    ///   - phases: the phases with the relationships to try. A relationship known beforehand is a
    ///     ``LearnedOrientationRelationship`` made from its relation. A phase without one has no candidate.
    ///   - settings: the pair radius, the direct beam, the longest vector and the reach are used; nothing is decided, so the
    ///     cut-off and the chance level are not.
    public static func matchVariants(peaks: [SIMD2<Double>], matrixOrientation: simd_double3x3, matrixReflections: [ACOMReflection],
                                     phases: [PhaseVariantSet], settings: PhaseOrientationSearchSettings,
                                     originX: Float, originY: Float, invAngstromPerPixel: Double,
                                     matrixToleranceInvAngstrom: Double = 0.02) -> PhaseVariantMatch {
        let sets = phases.map {
            VariantMatchPhase(reflections: $0.candidate.reflections, excitationSlabInvAngstrom: $0.candidate.excitationSlabInvAngstrom,
                              relationships: $0.relationships)
        }
        return matchVariants(peaks: peaks, startingAt: matrixOrientation, matrixReflections: matrixReflections, phases: sets,
                             settings: settings, originX: originX, originY: originY, invAngstromPerPixel: invAngstromPerPixel,
                             matrixToleranceInvAngstrom: matrixToleranceInvAngstrom)
    }

    /// The match of one pattern whose matrix spots are still to be removed: the map's removal, on a scan of one position.
    static func matchVariants(peaks: [SIMD2<Double>], startingAt orientation: simd_double3x3, matrixReflections: [ACOMReflection],
                              phases: [VariantMatchPhase], settings: PhaseOrientationSearchSettings,
                              originX: Float, originY: Float, invAngstromPerPixel: Double,
                              matrixToleranceInvAngstrom: Double) -> PhaseVariantMatch {
        let field = MatrixOrientationField(width: 1, height: 1, results: [.empty], orientations: [orientation])
        var left = peaks
        var corrected = orientation
        if let residual = removingMatrixSpots(scan: [peaks], field: field, reflections: matrixReflections, originX: originX, originY: originY,
                                              invAngstromPerPixel: invAngstromPerPixel, toleranceInvAngstrom: matrixToleranceInvAngstrom,
                                              directBeamRadiusInvAngstrom: settings.directBeamRadiusInvAngstrom,
                                              maximumVectorInvAngstrom: settings.maximumVectorInvAngstrom) {
            left = residual.scan[0]
            let turned = field.correctedOrientations(inPlaneCorrectionsRad: residual.inPlaneCorrectionsRad)
            if let first = turned.first ?? nil { corrected = first }
        }
        return matchVariants(all: peaks, left: left, matrixOrientation: corrected, matrixReflections: matrixReflections, phases: phases,
                             settings: settings, originX: originX, originY: originY, invAngstromPerPixel: invAngstromPerPixel,
                             matrixToleranceInvAngstrom: matrixToleranceInvAngstrom)
    }

    /// The match of one pattern after the removal: `all` its peaks, `left` what the removal left of them, `matrixOrientation`
    /// with the removal's in-plane correction applied. The inputs of the second pass, position by position.
    static func matchVariants(all: [SIMD2<Double>], left: [SIMD2<Double>], matrixOrientation: simd_double3x3,
                              matrixReflections: [ACOMReflection], phases: [VariantMatchPhase], settings: PhaseOrientationSearchSettings,
                              originX: Float, originY: Float, invAngstromPerPixel: Double,
                              matrixToleranceInvAngstrom: Double) -> PhaseVariantMatch {
        let whole = patternWithoutNeighbouringGrainSpots(
            all: all, left: left, matrixOrientation: matrixOrientation, matrixReflections: matrixReflections,
            originX: originX, originY: originY, invAngstromPerPixel: invAngstromPerPixel,
            matrixToleranceInvAngstrom: matrixToleranceInvAngstrom, directBeamRadiusInvAngstrom: settings.directBeamRadiusInvAngstrom)
        func usable(_ peaks: [SIMD2<Double>]) -> [SIMD2<Double>] {
            experimentalVectors(peaks: peaks, originX: originX, originY: originY, invAngstromPerPixel: invAngstromPerPixel,
                                directBeamRadiusInvAngstrom: settings.directBeamRadiusInvAngstrom,
                                maximumVectorInvAngstrom: settings.maximumVectorInvAngstrom)
        }
        let scorer = VariantScorer(
            vectors: usable(left), scoring: usable(whole),
            matrixSpots: matrixSpots(reflections: matrixReflections, orientation: matrixOrientation,
                                     excitationSlabInvAngstrom: matrixRemovalSlabInvAngstrom),
            onAllSpots: true, pairRadiusInvAngstrom: settings.pairRadiusInvAngstrom,
            matrixToleranceInvAngstrom: matrixToleranceInvAngstrom)
        let ownVectors = scorer.evidence(for: []).ownVectors
        guard !scorer.scoring.isEmpty else { return PhaseVariantMatch(candidates: [], vectorCount: 0, ownVectorCount: 0) }

        struct Entry {
            let phase: Int, relationship: Int, variant: Int
            let trial: VariantScorer.Trial
            /// Which candidates of this phase it cannot be told from.
            var group: Int
        }
        var entries: [Entry] = []
        var groupCount = 0
        for (p, phase) in phases.enumerated() {
            var own: [Entry] = []
            for (r, relationship) in phase.relationships.enumerated() {
                for (v, relation) in relationship.variants.enumerated() {
                    guard let placed = VariantScorer.Placed(relation: relation, matrixOrientation: matrixOrientation, reflections: phase.reflections,
                                                            excitationSlabInvAngstrom: phase.excitationSlabInvAngstrom) else { continue }
                    own.append(Entry(phase: p, relationship: r, variant: v, trial: scorer.trial(placed), group: 0))
                }
            }
            let seen: [[SIMD2<Double>]] = own.map { entry in
                entry.trial.spots.filter { spot in
                    let radius = simd_length(spot)
                    return radius > settings.directBeamRadiusInvAngstrom && radius <= settings.reachInvAngstrom
                }
            }
            for members in VariantSpotGrouping.groups(seen, toleranceInvAngstrom: settings.pairRadiusInvAngstrom) {
                for i in members { own[i].group = groupCount }
                groupCount += 1
            }
            entries += own
        }
        // By score; equal scores keep the order they were made in.
        let order = entries.indices.sorted { a, b in
            entries[a].trial.score != entries[b].trial.score ? entries[a].trial.score < entries[b].trial.score : a < b
        }
        let ranked = order.map { entries[$0] }
        let step = inPlaneStep(tolerance: settings.pairRadiusInvAngstrom, reach: settings.reachInvAngstrom)
        var candidates: [PhaseVariantMatch.Candidate] = []
        candidates.reserveCapacity(ranked.count)
        for (rank, entry) in ranked.enumerated() {
            let next = ranked[(rank + 1)...].first { $0.group != entry.group }
            let equivalents = ranked.indices.filter { $0 != rank && ranked[$0].group == entry.group }
            let evidence = scorer.evidence(for: entry.trial.spots)
            candidates.append(PhaseVariantMatch.Candidate(
                phaseIndex: entry.phase, relationshipIndex: entry.relationship, variantIndex: entry.variant,
                orientation: entry.trial.orientation, score: entry.trial.score,
                rotatedAwayScore: scorer.scoreTurnedAway(entry.trial.spots, stepDeg: step),
                margin: next.map { $0.trial.score - entry.trial.score }, equivalents: equivalents,
                matchedCount: entry.trial.matched, matchedOwnCount: evidence.ownMatched, specificReflectionCount: evidence.specific))
        }
        return PhaseVariantMatch(candidates: candidates, vectorCount: scorer.scoring.count, ownVectorCount: ownVectors)
    }
}

extension StructurePhaseMapping {

    /// One position of this map against every variant the run looked for: the run replayed from what it kept (its residual,
    /// matrix orientation, distortion and settings), so the first candidate's score is `map`'s score there.
    ///
    /// LIMIT: a phase that taught no relationship has no variants, so no candidate; where the run kept the free search's
    /// verdict for it, `map`'s score is that search's and not in this list.
    ///
    /// - Parameters:
    ///   - position: row-major.
    ///   - peaks: the position's peaks exactly as the run was handed them (detector pixels), as for ``claims(at:peaks:)``.
    /// - Returns: nil for a position outside the scan, not run, or without a matrix orientation.
    public func match(at position: Int, peaks: [SIMD2<Double>]) -> PhaseVariantMatch? {
        guard matrixOrientations.indices.contains(position), residual.scan.indices.contains(position), wasRun[position],
              let orientation = matrixOrientations[position] else { return nil }
        guard case .detectorPixels(let originX, let originY, let scale) = coordinates else { return nil }
        return PhaseVectorMatcher.matchVariants(
            all: peaks.map(corrected), left: residual.scan[position].map(corrected), matrixOrientation: orientation,
            matrixReflections: matrixReflections, phases: matchPhases, settings: matchSettings, originX: originX, originY: originY,
            invAngstromPerPixel: scale, matrixToleranceInvAngstrom: settings.matrixToleranceInvAngstrom)
    }

    /// Another pattern, such as the disks of a region's mean, against the variants this run looked for, with the matrix
    /// orientation of `position` (one inside the region) as the start. See
    /// ``PhaseVectorMatcher/matchVariants(peaks:matrixOrientation:matrixReflections:phases:settings:originX:originY:invAngstromPerPixel:matrixToleranceInvAngstrom:)``.
    ///
    /// - Returns: nil for a position outside the scan, not run, or without a matrix orientation.
    public func match(pattern peaks: [SIMD2<Double>], matrixOrientationOf position: Int) -> PhaseVariantMatch? {
        guard matrixOrientations.indices.contains(position), let orientation = matrixOrientations[position] else { return nil }
        guard case .detectorPixels(let originX, let originY, let scale) = coordinates else { return nil }
        return PhaseVectorMatcher.matchVariants(
            peaks: peaks.map(corrected), startingAt: orientation, matrixReflections: matrixReflections, phases: matchPhases,
            settings: matchSettings, originX: originX, originY: originY, invAngstromPerPixel: scale,
            matrixToleranceInvAngstrom: settings.matrixToleranceInvAngstrom)
    }

    private func corrected(_ peak: SIMD2<Double>) -> SIMD2<Double> { correction?.corrected(peak) ?? peak }

    /// The candidates as the second pass had them.
    private var matchPhases: [VariantMatchPhase] {
        classification.relationships.indices.map { k in
            VariantMatchPhase(reflections: candidateReflections[k], excitationSlabInvAngstrom: candidateSlabsInvAngstrom[k],
                              relationships: classification.relationships[k])
        }
    }

    private var matchSettings: PhaseOrientationSearchSettings {
        PhaseOrientationSearchSettings(reachInvAngstrom: settings.reachInvAngstrom, pairRadiusInvAngstrom: settings.pairRadiusInvAngstrom,
                                       residualCutoffInvAngstrom: settings.residualCutoffInvAngstrom,
                                       directBeamRadiusInvAngstrom: settings.directBeamRadiusInvAngstrom,
                                       maximumVectorInvAngstrom: settings.longestVectorInvAngstrom)
    }
}
