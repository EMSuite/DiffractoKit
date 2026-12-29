//
//  PatternOrientation.swift
//  Role: the full orientation of one measured spot pattern of a known structure (DiffractoKit S6, Electron Microscopy
//        Studio's Index). Three steps, each a method the kit already holds:
//          1. the template match (`ACOMMatcher.matches`, py4DSTEM's polar-correlation method: Rauch & Dupuy, Arch. Metall.
//             Mater. 50 (2005) 87; Ophus et al., Microsc. Microanal. 28 (2022) 390) gives its best `templateMatches`
//             orientations at distinct beam directions;
//          2. the zone-axis solver (`ZoneAxisSolver.solve`, indexing by lattice-vector pairs) gives its best
//             `solverCandidates`, with hkl, scale and ties;
//          3. every one of those starts, and its half turn about the beam, gets its in-plane turn and scale fitted to the spot
//             positions (`ZoneAxisSolver.fit`), its tilt refined on the spot intensities (`ZoneAxisSolver.refineTilt`, S5b) and
//             its positions fitted again. The best intensity agreement C, times the share of the measured spots the orientation
//             explains, wins: with the spots of a second grain among them, C alone can prefer an orientation that explains fewer.
//             Within 1e-4 two are equal and come in a fixed order, so that rounding does not choose.
//        Look-alikes: a pattern can be its own mirror image where the crystal has no such mirror (the zero layer of a
//        low-symmetry zone axis). The mirror is a half turn about an in-plane axis, a proper rotation, so the winner turned
//        about each of the pattern's candidate mirror lines (along and across its innermost spots) is fitted and refined too.
//        Every refined orientation within `ambiguityMargin` of the best and more than 1° from it and from each other is an
//        alternative: the pattern cannot tell them apart. The spread of the tilt is how far from the best tilt the agreement
//        stays within `spreadMargin` (0.005): a pattern of few spots fixes its tilt poorly. An answer with an alternative or
//        a spread over 1° is flagged.
//
//        A pattern stretched by the detector (a few percent, the projector's elliptical distortion) matches at no scale:
//        `index(spots:intensities:stretchLimit:)` measures the stretch on the spots and takes it out where that explains more.
//
//  No Python function does this; py4DSTEM's `match_single_pattern` is the template step alone (a 2° grid). The pins are
//  py4DSTEM-planted patterns with py4DSTEM's own answer (docs/parity.md P45).
//

import Foundation
import simd
import DiffractoCore
import DiffractoScattering
import DiffractoGeometry

/// Why a ``PatternOrientation`` could not be built.
public enum PatternOrientationError: Error, Sendable, Equatable, CustomStringConvertible {
    case solver(ZoneAxisSolverError)
    case templates(ACOMError)
    case invalidSettings(String)

    public var description: String {
        switch self {
        case .solver(let e): "zone-axis solver: \(e)"
        case .templates(let e): "template library: \(e)"
        case .invalidSettings(let s): "invalid settings: \(s)"
        }
    }
}

/// One orientation of a pattern after the three steps.
public struct IndexedOrientation: Sendable, Equatable {
    /// Which step proposed the start.
    public enum Source: Sendable, Equatable {
        /// The n-th best template match (0 = the best).
        case template(Int)
        /// The n-th candidate of the zone-axis solver (`PatternOrientationResult.solution`). With a stretch it can also be the n-th zone axis
        /// of the search for one, a list the answer does not carry: n then says only how well the positions fitted among those.
        case solver(Int)
        /// A look-alike of the winner: the winner turned half about an in-plane axis of the pattern.
        case lookAlike
    }

    /// The full orientation (py4DSTEM's convention, ``CrystalOrientation``). Of the descriptions the crystal's Laue group makes equivalent it is the one
    /// whose beam direction lies nearest [1 2 3] of the crystal frame, so a cubic zone axis reads [0 0 1], [0 1 1], [1 1 1] or [1 1 2].
    public let orientation: CrystalOrientation
    /// The measured |q| over the predicted |g| (1 = the calibration is exact).
    public let scale: Double
    /// The intensity agreement C (0 to 1, `ZoneAxisSolver.intensityAgreement`). The orientations are ranked by `evidence`.
    public let agreement: Double
    /// The positions' fit at this orientation: zone axis, F_β, matched spots, rms distance and each spot's hkl.
    public let positions: ZoneAxisCandidate
    /// How far (radians) from this tilt the agreement stays within the spread margin, on the tilt grid about it.
    public let tiltSpread: Double
    public let source: Source
    /// The detector's stretch taken out of the spots for this orientation (`PatternOrientation.index(spots:intensities:stretchLimit:)`); nil for
    /// the spots as measured. `positions` are those of the spots without it: on the detector a spot lies at `stretch.applying` times it.
    public internal(set) var stretch: PatternStretch? = nil

    /// What ranks the orientations of one pattern (0 to 1): the intensity agreement times the share of the measured spots explained. The
    /// intensities of a few spots can agree by chance, and a spot the orientation does not reach speaks against it. 0 where the intensities say
    /// nothing (an agreement of −1: every one zero, or no predicted spot counts), so such orientations stay tied.
    public var evidence: Double { max(agreement, 0) * positions.recall }
}

/// The answer for one pattern.
public struct PatternOrientationResult: Sendable, Equatable {
    /// The orientation of the most evidence (`IndexedOrientation.evidence`). Where several have equal evidence (within 1e-4) the first in a fixed
    /// order, which is a convention: the others are `alternatives` and just as likely. With a stretch, of those whose positions gain enough by it.
    public let best: IndexedOrientation
    /// Orientations more than 1° from `best` and from each other whose evidence is within the margin of the best (`TiltSettings.ambiguityMargin`,
    /// and `Settings.stretchMargin` for a zone axis under another stretch), or above it (by at most 1e-4, or more with a stretch): the pattern cannot tell them apart.
    /// Empty where nothing else fits as well.
    public let alternatives: [IndexedOrientation]
    /// The zone-axis solver's own answer (verdict, ties, refusal) for the same spots, `best`'s stretch taken out of them where it has one.
    public let solution: ZoneAxisSolution
    /// The stretch of `best`; an alternative can need another one (`IndexedOrientation.stretch`).
    public var stretch: PatternStretch? { best.stretch }

    /// The answer is flagged: an alternative exists (the pattern cannot tell orientations apart), or the tilt is spread wider
    /// than the limit (the intensities fix it poorly). On the kinematic planted sets of one crystal no answer more than 2° off is
    /// unflagged (P45, P59), and none with a stretch taken out (P62). A foil's dynamical intensities are harder: of the unflagged
    /// answers on simulated 300 Å foils (P65) about one in five is more than 2° off with a parallel beam, one in forty with
    /// 1° of precession. The spots of a second grain can make an unflagged answer wrong as well (P59, P65).
    public func isFlagged(tiltSpreadLimit: Double = PatternOrientation.Settings.defaultTiltSpreadLimit) -> Bool {
        !alternatives.isEmpty || !(best.tiltSpread <= tiltSpreadLimit)
    }
}

/// Indexes one spot pattern of a known structure to its full orientation. Build it once per structure and voltage (the
/// template library is the costly part).
public struct PatternOrientation: Sendable {

    public struct Settings: Sendable, Equatable {
        /// Template matches refined (py4DSTEM's `num_matches_return`). Default 5.
        public var templateMatches: Int
        /// Zone-axis solver candidates refined, and those that score the same as the last of them. Default 5.
        public var solverCandidates: Int
        /// The tilt search of each start (`ZoneAxisSolver.TiltSettings`; its `ambiguityMargin` is the margin here too).
        public var tilt: ZoneAxisSolver.TiltSettings
        /// The template library: py4DSTEM's excitation error, σ = 0.02 Å⁻¹ (width σ√2), `corr_kernel_size` 0.08 and
        /// `power_intensity` 0.25 by default; the wavelength is set from the voltage.
        public var templates: ACOMTemplateSettings
        /// A look-alike start is refined when its position F_β is within this of the winner's. Default 0.05.
        public var lookAlikeMargin: Double
        /// The tilt spread counts the tilts whose agreement is within this of the orientation's own. Default 0.005.
        public var spreadMargin: Double
        /// `index(spots:intensities:stretchLimit:)` looks for a stretch when the spots as measured agree less than this. Default 0.95:
        /// at the default `stretchGain` no stretch could pass above 0.9, so this only saves the search.
        public var stretchBelow: Double
        /// ... and takes it when the agreement rises by at least this. Default 0.1.
        public var stretchGain: Double
        /// A zone axis that fits under another stretch is an alternative when its evidence is within this of the best. Default 0.05:
        /// the positions leave the choice open and measured intensities differ from the kinematic ones by more than the tilt's margin.
        public var stretchMargin: Double
        /// `PatternOrientationResult.isFlagged`'s default limit on the tilt spread: 1°.
        public static let defaultTiltSpreadLimit = 1 * Double.pi / 180

        public init(templateMatches: Int = 5, solverCandidates: Int = 5, tilt: ZoneAxisSolver.TiltSettings = .init(),
                    templates: ACOMTemplateSettings = ACOMTemplateSettings(sgWidth: 0.02 * 2.0.squareRoot()),
                    lookAlikeMargin: Double = 0.05, spreadMargin: Double = 0.005, stretchBelow: Double = 0.95, stretchGain: Double = 0.1,
                    stretchMargin: Double = 0.05) {
            self.templateMatches = templateMatches
            self.solverCandidates = solverCandidates
            self.tilt = tilt
            self.templates = templates
            self.lookAlikeMargin = lookAlikeMargin
            self.spreadMargin = spreadMargin
            self.stretchBelow = stretchBelow
            self.stretchGain = stretchGain
            self.stretchMargin = stretchMargin
        }
    }

    public let solver: ZoneAxisSolver
    public let matcher: ACOMMatcher
    public let settings: Settings

    /// - Parameters:
    ///   - kMax: the reflections' reach, Å⁻¹, of the template library (py4DSTEM's `k_max`); the solver reaches 0.1 Å⁻¹
    ///     further. Default 1.5.
    ///   - solverSettings: the zone-axis solver's settings (tolerance, scale window, excitation error).
    public init(structure: CrystalStructure, volts: Double, kMax: Double = 1.5,
                solverSettings: ZoneAxisSolver.Settings = .init(), settings: Settings = .init())
        throws(PatternOrientationError) {
        guard settings.templateMatches >= 0, settings.solverCandidates >= 0,
              settings.templateMatches + settings.solverCandidates > 0 else {
            throw .invalidSettings("templateMatches and solverCandidates must be non-negative, one of them positive")
        }
        guard settings.tilt.isValid, settings.lookAlikeMargin.isFinite, settings.lookAlikeMargin >= 0,
              settings.spreadMargin.isFinite, settings.spreadMargin >= 0, settings.stretchBelow.isFinite, settings.stretchGain.isFinite,
              settings.stretchGain >= 0, settings.stretchMargin.isFinite, settings.stretchMargin >= 0 else {
            throw .invalidSettings("tilt settings, lookAlikeMargin, spreadMargin, stretchBelow, stretchGain and stretchMargin must be finite and in range")
        }
        // the solver's reflections reach past the longest spot at the largest scale it fits
        do { solver = try ZoneAxisSolver(structure: structure, volts: volts, kMax: kMax + 0.1, settings: solverSettings) }
        catch { throw .solver(error) }
        var templates = settings.templates
        templates.excitation = .py4DSTEM(wavelengthAngstrom: ElectronWavelength.angstroms(volts: volts))
        let library: ACOMTemplateLibrary
        do { library = try ACOMTemplateLibrary.generate(crystal: structure, kMax: kMax, settings: templates) }
        catch { throw .templates(error) }
        guard let m = ACOMMatcher(library: library, refinesInPlaneAngle: true) else {
            throw .invalidSettings("the template library's azimuthal length has no FFT plan")
        }
        matcher = m
        self.settings = settings
    }

    /// The full orientation of `spots` (Å⁻¹ in the pattern plane, direct beam removed) with their `intensities` (one per spot,
    /// any unit). Nil when no start explains two or more spots, or the input does not fit (counts differ, fewer than two
    /// finite spots).
    public func index(spots: [SIMD2<Double>], intensities: [Double]) -> PatternOrientationResult? {
        guard spots.count == intensities.count else { return nil }
        let kept = spots.indices.filter {
            spots[$0].x.isFinite && spots[$0].y.isFinite && simd_length(spots[$0]) > 0 && intensities[$0].isFinite
        }
        let q = kept.map { spots[$0] }, intensity = kept.map { max(intensities[$0], 0) }
        guard q.count >= 2 else { return nil }

        var starts: [(CrystalOrientation, Double, IndexedOrientation.Source)] = []
        // 1. templates, in Å⁻¹ as pixels of 1e-3 Å⁻¹ about the origin
        let pixel = 1e-3
        let peaks = zip(q, intensity).map { ACOMPeak(x: Float($0.0.x / pixel), y: Float($0.0.y / pixel), intensity: Float($0.1)) }
        if settings.templateMatches > 0 {
            for (n, r) in matcher.matches(peaks: peaks, originX: 0, originY: 0, invAngstromPerPixel: pixel,
                                          count: settings.templateMatches).enumerated() {
                let m = matcher.library.orientationMatrix(templateIndex: r.templateIndex, inPlaneAngle: r.inPlaneAngle,
                                                          mirrored: r.mirrored)
                guard let o = try? CrystalOrientation(matrix: Self.orthonormalized(m)) else { continue }
                // the template's in-plane angle is an azimuthal bin (2.8° at 128); the position fit only pulls in turns of
                // about 0.6° (the 1 % tolerance on the innermost spots), so the start is the best of turns ±1.5° in 0.5°
                let turns = stride(from: -1.5, through: 1.5, by: 0.5).map { $0 * Double.pi / 180 }
                let fitted = turns.compactMap { solver.fit(o.rotatedInPlane(by: $0), spots: q) }
                    .max { $0.agreement < $1.agreement }
                starts.append((fitted?.orientation ?? o, fitted?.scale ?? 1, .template(n)))
            }
        }
        // 2. the zone-axis solver
        let solution = solver.solve(q, top: max(settings.solverCandidates, 1))
        for (n, c) in ZoneAxisSolver.first(settings.solverCandidates, of: solution.candidates).enumerated() {
            starts.append((c.orientation, c.scale, .solver(n)))
        }
        // 3. each start and its half turn: positions, tilt, positions
        var refined = starts.flatMap { refine($0.0, scale: $0.1, source: $0.2, q: q, intensity: intensity) }
        guard let first = ranked(refined).first else { return nil }
        for start in lookAlikeStarts(of: first, q: q) {
            refined += refine(start.orientation, scale: start.scale, source: .lookAlike, q: q, intensity: intensity)
        }
        refined = ranked(refined)
        let best = withSpread(refined[0], q: q, intensity: intensity)
        let distinct = 1 * Double.pi / 180
        var alternatives: [IndexedOrientation] = []
        for r in refined.dropFirst() where r.evidence >= best.evidence - settings.tilt.ambiguityMargin {
            let others = [best] + alternatives
            if others.allSatisfy({ solver.angle(between: $0.orientation, and: r.orientation, includingHalfTurn: false) > distinct }) {
                alternatives.append(withSpread(r, q: q, intensity: intensity))
            }
        }
        return PatternOrientationResult(best: best, alternatives: alternatives, solution: solution)
    }

    /// `index(spots:intensities:)`, with a stretch of the pattern by the detector (its elliptical distortion) of at most `stretchLimit` (0.08: 8 %,
    /// at most 20 %) measured on the spots and taken out where that explains the pattern much better. The spots as measured stand when they already
    /// agree (F_β ≥ `Settings.stretchBelow`); a stretch replaces them only when it explains more spots, at an agreement at least
    /// `Settings.stretchGain` higher and no lower than the solver's `minimumAgreement`. Where several zone axes explain the positions, each under
    /// a stretch of its own, they are ranked by `IndexedOrientation.evidence`, and the close ones are `alternatives`.
    ///
    /// The scale (Å⁻¹ per pixel) must be right within the solver's scale window first. A stretch is one more freedom, and more spots of the same
    /// plane do not take it away (docs/parity.md P62): it can bring a zone axis or a crystal with a nearly equal plane lattice onto the
    /// pattern, so show it with the answer. It can also make one zone axis look like another that is not stretched ([100] and [001] of a
    /// tetragonal cell near cubic): the plain answer then stands, without a stretch and possibly not flagged. A ring standard tells.
    public func index(spots: [SIMD2<Double>], intensities: [Double], stretchLimit: Double) -> PatternOrientationResult? {
        guard let plain = index(spots: spots, intensities: intensities) else { return stretched(spots, intensities, limit: stretchLimit, over: nil) }
        guard plain.best.positions.agreement < settings.stretchBelow else { return plain }
        return stretched(spots, intensities, limit: stretchLimit, over: plain) ?? plain
    }

    /// The answer with a stretch taken out, nil when none beats `plain` by the rules above.
    private func stretched(_ spots: [SIMD2<Double>], _ intensities: [Double], limit: Double, over plain: PatternOrientationResult?) -> PatternOrientationResult? {
        guard spots.count == intensities.count else { return nil }
        let kept = spots.indices.filter { intensities[$0].isFinite && spots[$0].x.isFinite && spots[$0].y.isFinite && simd_length(spots[$0]) > 0 }
        let q = kept.map { spots[$0] }, intensity = kept.map { max(intensities[$0], 0) }
        let floor = max((plain?.best.positions.agreement ?? 0) + settings.stretchGain, solver.settings.minimumAgreement)
        func isBetter(_ r: IndexedOrientation) -> Bool {
            r.positions.agreement >= floor && r.positions.matched > (plain?.best.positions.matched ?? 0)
        }
        // Each zone and its half turn refined, the most evidence first.
        let refined = ranked(solver.stretchedZones(of: q, limit: limit).enumerated().flatMap { n, zone in
            let undo = zone.stretch.removing
            return refine(zone.orientation, scale: zone.scale, source: .solver(n), q: q.map { undo * $0 }, intensity: intensity)
                .map { with(zone.stretch, $0) }.filter(isBetter)
        })
        guard let first = refined.first, let stretch = first.stretch else { return nil }
        // The winner's stretch once through every step, for the starts and look-alikes the zone alone does not have.
        let undo = stretch.removing, flat = q.map { undo * $0 }
        guard let round = index(spots: flat, intensities: intensity) else { return nil }
        var others = ([round.best] + round.alternatives).map { with(stretch, $0) }
        // That pass has starts of its own: with a second grain its best can fall under the rules above. It is then named beside the zone
        // that keeps them, unless that zone fits the spots as measured about as well: then nothing says the detector stretches the pattern.
        let best: IndexedOrientation
        if isBetter(round.best) {
            best = others.removeFirst()
        } else {
            let asMeasured = solver.fit(first.orientation, scale: first.scale, spots: q)?.agreement ?? 0
            guard first.positions.agreement >= asMeasured + settings.stretchGain else { return nil }
            best = withSpread(first, q: flat, intensity: intensity)
        }
        others += refined.filter { $0.evidence >= best.evidence - settings.stretchMargin }
        var alternatives: [IndexedOrientation] = []
        for r in others {
            guard let own = r.stretch?.removing, ([best] + alternatives).allSatisfy({
                solver.angle(between: $0.orientation, and: r.orientation, includingHalfTurn: false) > Double.pi / 180
            }) else { continue }
            alternatives.append(r.tiltSpread.isNaN ? withSpread(r, q: q.map { own * $0 }, intensity: intensity) : r)
        }
        return PatternOrientationResult(best: best, alternatives: alternatives, solution: round.solution)
    }

    private func with(_ stretch: PatternStretch, _ r: IndexedOrientation) -> IndexedOrientation {
        var out = r
        out.stretch = stretch
        return out
    }

    // MARK: - order

    /// Evidence closer than this is equal: the refinement repeats to about 1e-5, and no measured intensity decides less.
    static let equalEvidence = 1e-4

    /// The most evidence first. Orientations of equal evidence (`equalEvidence`) come in a fixed order, so that rounding, which differs between
    /// machines, does not choose: the ones that explain more spots first (intensities of zero give every orientation the evidence 0), then by
    /// `standard`. Such ties are common: a crystal turned half about the beam, its tilt reversed, gives the same zero-order Laue zone spots with
    /// the same kinematic intensities. The same orientation from several starts stays together, the best first.
    private func ranked(_ list: [IndexedOrientation]) -> [IndexedOrientation] {
        var rest = list.enumerated().sorted { a, b in
            a.element.evidence != b.element.evidence ? a.element.evidence > b.element.evidence : a.offset < b.offset
        }.map(\.element)[...]
        var out: [IndexedOrientation] = []
        while let top = rest.first {
            var groups: [[IndexedOrientation]] = []
            while let r = rest.first, r.evidence >= top.evidence - Self.equalEvidence {
                rest.removeFirst()
                if let i = groups.firstIndex(where: { solver.angle(between: $0[0].orientation, and: r.orientation, includingHalfTurn: false) <= Double.pi / 180 }) {
                    groups[i].append(r)
                } else {
                    groups.append([r])
                }
            }
            // Within a group too: two tilts less than 1° apart can agree to the last digits.
            let ordered = groups.map { group in
                let same = group.prefix { $0.evidence >= group[0].evidence - 1e-9 }.map { (score: standard($0.orientation).score, element: $0) }
                    .sorted { $0.score > $1.score }
                return (matched: group[0].positions.matched, score: same[0].score, group: same.map(\.element) + group.dropFirst(same.count))
            }
            out += ordered.sorted { ($0.matched, $0.score) > ($1.matched, $1.score) }.flatMap(\.group)
        }
        return out
    }

    /// Of the descriptions of one orientation that the crystal's Laue group makes equivalent (a kinematic pattern shows no more), the one whose beam
    /// direction lies nearest [1 2 3] of the Cartesian crystal frame, so a cubic zone axis reads [0 0 1], [0 1 1], [1 1 1] or [1 1 2]; only where
    /// several share that beam (within 1e-6) the lab x direction decides. The higher `score` comes first in a tie.
    /// It is a convention: the pattern does not tell these apart.
    private func standard(_ orientation: CrystalOrientation) -> (orientation: CrystalOrientation, score: Double) {
        let beam = simd_normalize(SIMD3(1.0, 2, 3)), across = simd_normalize(SIMD3(3.0, -1.4, 0.6))
        let all = solver.rotations.map { turn in
            let m = turn * orientation.matrix
            return (matrix: m, beam: simd_dot(m.columns.2, beam), across: simd_dot(m.columns.0, across))
        }
        // Equal within 1e-6: on an exact zone axis the beams of several descriptions differ by rounding alone.
        let nearest = all.map(\.beam).max() ?? 0
        guard let best = all.filter({ $0.beam >= nearest - 1e-6 }).max(by: { $0.across < $1.across }),
              let o = try? CrystalOrientation(matrix: best.matrix) else { return (orientation, 0) }
        return (o, 10 * best.beam + best.across)
    }

    // MARK: - steps

    /// One start and its half turn about the beam, each: positions fitted, tilt refined, positions fitted again (kept when C
    /// does not drop). Both are returned: a start and its half turn can agree equally (a look-alike), and only the
    /// alternatives can show that. So is the opposite tilt where it agrees equally, as on the pattern of an exact zone axis, whose opposite
    /// spots are equally strong: the refinement keeps one of the two.
    private func refine(_ start: CrystalOrientation, scale: Double, source: IndexedOrientation.Source,
                        q: [SIMD2<Double>], intensity: [Double]) -> [IndexedOrientation] {
        func agreement(_ o: CrystalOrientation, _ scale: Double) -> Double {
            solver.intensityAgreement(of: o, scale: scale, spots: q, intensities: intensity,
                                      intensityPower: settings.tilt.intensityPower, detectionMargin: settings.tilt.detectionMargin)
        }
        var out: [IndexedOrientation] = []
        for s in [start, start.rotatedInPlane(by: .pi)] {
            let fitted = solver.fit(s, scale: scale, spots: q)
            let o1 = fitted?.orientation ?? s, s1 = fitted?.scale ?? scale
            guard let tilted = solver.refineTilt(o1, scale: s1, spots: q, intensities: intensity, settings: settings.tilt)
            else { continue }
            var tilts = [(orientation: tilted.orientation, agreement: tilted.agreement)]
            if simd_length(tilted.tilt) > 0, let opposite = try? CrystalOrientation(matrix: ZoneAxisSolver.tilting(o1.matrix, by: -tilted.tilt)) {
                let c = agreement(opposite, s1)
                if c >= tilted.agreement - Self.equalEvidence { tilts.append((opposite, c)) }
            }
            for tilt in tilts {
                var o = tilt.orientation, sc = s1, c = tilt.agreement
                if let again = solver.fit(o, scale: s1, spots: q) {
                    let c3 = agreement(again.orientation, again.scale)
                    if c3 >= c { o = again.orientation; sc = again.scale; c = c3 }
                }
                o = standard(o).orientation
                guard let positions = solver.fit(o, scale: sc, spots: q) else { continue }
                out.append(IndexedOrientation(orientation: o, scale: sc, agreement: c, positions: positions, tiltSpread: .nan,
                                              source: source))
            }
        }
        return out
    }

    private func withSpread(_ r: IndexedOrientation, q: [SIMD2<Double>], intensity: [Double]) -> IndexedOrientation {
        var tilt = settings.tilt
        tilt.ambiguityMargin = settings.spreadMargin
        return IndexedOrientation(orientation: r.orientation, scale: r.scale, agreement: r.agreement, positions: r.positions,
                           tiltSpread: solver.tiltSpread(of: r.orientation, scale: r.scale, spots: q, intensities: intensity,
                                                         settings: tilt),
                           source: r.source, stretch: r.stretch)
    }

    /// The winner turned half about each candidate mirror line of the pattern (along and across its 8 innermost spots), kept
    /// where the positions still fit within `lookAlikeMargin` of the winner's F_β.
    private func lookAlikeStarts(of winner: IndexedOrientation, q: [SIMD2<Double>]) -> [ZoneAxisCandidate] {
        let order = ZoneAxisSolver.shortestFirst(q).prefix(8)
        var lines: [Double] = []
        let halfDegree = 0.5 * Double.pi / 180
        for i in order {
            let a = atan2(q[i].y, q[i].x)
            for x in [a, a + .pi / 2] {
                let line = x - .pi * (x / .pi).rounded(.down)       // in [0, π)
                if lines.allSatisfy({ abs(remainder(line - $0, .pi)) > halfDegree }) { lines.append(line) }
            }
        }
        var out: [ZoneAxisCandidate] = []
        for line in lines {
            // the half turn about the lab axis (cos α, sin α, 0): a mirror of the pattern across that line, z to −z
            let c = cos(2 * line), s = sin(2 * line)
            let turn = simd_double3x3(rows: [SIMD3(c, s, 0), SIMD3(s, -c, 0), SIMD3(0, 0, -1)])
            guard let start = try? CrystalOrientation(matrix: winner.orientation.matrix * turn.transpose),
                  let f = solver.fit(start, scale: winner.scale, spots: q),
                  f.agreement >= winner.positions.agreement - settings.lookAlikeMargin else { continue }
            out.append(f)
        }
        return out
    }

    /// The library's matrix (built from a Float in-plane angle) made orthonormal again (Gram-Schmidt on the columns, the third the cross product).
    static func orthonormalized(_ m: simd_double3x3) -> simd_double3x3 {
        let x = simd_normalize(m.columns.0)
        let y = simd_normalize(m.columns.1 - simd_dot(m.columns.1, x) * x)
        return simd_double3x3(columns: (x, y, simd_cross(x, y)))
    }
}
