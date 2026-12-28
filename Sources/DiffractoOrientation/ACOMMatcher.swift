//
//  ACOMMatcher.swift
//  Role: ACOM orientation matching on the CPU (the numbers of the apps' `OrientationMatcher`): a pattern's detected Bragg peaks
//        become a polar image that is correlated with every template of an `ACOMTemplateLibrary`, which gives the best beam
//        direction, its in-plane rotation, the score and the runner-up.
//
//          corr(Δφ) = IFFT_φ( Σ_ring conj(FFT(exp_ring)) · FFT(template_ring) )
//
//  The peak of corr over Δφ is the in-plane angle, its height the score. A second pass on the unconjugated product correlates
//  the azimuth-reversed image, covering the mirror half of the proper-rotation zone that the sampled zone does not reach
//  (py4DSTEM `inversion_symmetry`, `Orientation.mirror`). Only the templates that can still win are computed (`ACOMScreen`,
//  ACOMScreening.swift); the numbers are those of computing them all. The scan loop, selection, progress and cancellation are in ACOMScan.swift; the
//  Metal option (`ACOMBackend.metal`) is in ACOMMetal.swift; the CPU path in this file is the reference.
//

import Foundation
import simd
import ImagoFFT

/// Matches measured peaks against an ``ACOMTemplateLibrary``. A value: it holds the library and an immutable FFT plan, and
/// every call owns its scratch, so one matcher can serve many threads.
public struct ACOMMatcher: Sendable {
    public let library: ACOMTemplateLibrary
    private let fft: FFT1D
    private let symmetry: CrystalOrientationSymmetry
    /// Which templates a match has to compute; nil when all of them.
    private let screen: ACOMScreen?
    /// Whether ``match(peaks:originX:originY:invAngstromPerPixel:)`` places the in-plane angle between the azimuthal bins
    /// (see ``init(library:refinesInPlaneAngle:)``).
    public let refinesInPlaneAngle: Bool

    /// - Parameter refinesInPlaneAngle: place the winner's in-plane angle at the vertex of the parabola through its
    ///   correlation peak and the two neighbouring azimuthal bins, instead of at the bin. Default false: the angle is the
    ///   bin (360°/nAzimuthal apart, the reference's own resolution), so an orientation is off the truth by up to half a bin
    ///   (1.4° at 128 bins) before the beam direction is considered. The refinement is the CPU path's: the Metal option and
    ///   ``result(scores:bins:mirrored:)`` carry the bin only.
    /// - Returns: nil when the library's azimuthal length has no FFT plan (it cannot happen for a library `generate` made).
    public init?(library: ACOMTemplateLibrary, refinesInPlaneAngle: Bool = false) {
        guard let fft = FFT1D(n: library.geometry.nAzimuthal) else { return nil }
        self.refinesInPlaneAngle = refinesInPlaneAngle
        self.library = library
        self.fft = fft
        self.symmetry = library.orientationSymmetry
        self.screen = ACOMScreen(library: library)
    }

    /// The matcher that computes every template for every pattern: what the screened one is tested against.
    package func withoutScreening() -> ACOMMatcher { ACOMMatcher(computingEveryTemplateOf: self) }

    private init(computingEveryTemplateOf other: ACOMMatcher) {
        library = other.library
        fft = other.fft
        symmetry = other.symmetry
        refinesInPlaneAngle = other.refinesInPlaneAngle
        screen = nil
    }

    /// The least number of peaks a pattern needs.
    public static let minimumPeakCount = 2

    /// Matches one pattern.
    ///
    /// - Parameters:
    ///   - peaks: detected peaks in detector pixels.
    ///   - originX: the pattern centre, pixels (the unscattered beam).
    ///   - originY: likewise.
    ///   - invAngstromPerPixel: the Q pixel size; the peak radii are converted with it to the library's Å⁻¹.
    /// - Returns: `OrientationResult.empty` for fewer than two peaks or an empty library; for an origin or a pixel size that
    ///   is not finite, or a pixel size that is not positive; and when the symmetry reduction refuses the orientation
    ///   (DiffractoKit#123). A peak that is not finite is left out. Otherwise `score` is the best
    ///   normalised correlation (clamped at 0), `secondScore` the best score among templates farther than the library's
    ///   distinct angle from the winner (0 when there is none), `euler` the symmetry-reduced orientation, `inPlaneAngle` the
    ///   rotation before reduction and `mirrored` whether the conjugated pass won.
    public func match<Peaks: Collection>(peaks: Peaks, originX: Float, originY: Float, invAngstromPerPixel: Double = 1)
        -> OrientationResult where Peaks.Element == ACOMPeak {
        guard let experimental = experimentalFFT(peaks: peaks, originX: originX, originY: originY,
                                                 invAngstromPerPixel: invAngstromPerPixel) else { return .empty }
        let zoneAxes = library.zoneAxes
        var scores = TemplateScores(matcher: self, experimentalRe: experimental.re, experimentalIm: experimental.im)
        // A score that is not a number wins nothing.
        guard let winner = scores.best(where: { _ in true }), winner.score > -.greatestFiniteMagnitude else { return .empty }
        // The best distinct runner-up: the rule of `selectOrientation`.
        let axis = zoneAxes[winner.template], cosLimit = cos(library.distinctOrientationRadians)
        let second = scores.best(where: { $0 != winner.template && !(simd_dot(zoneAxes[$0], axis) > cosLimit) })
        let offset = refinesInPlaneAngle
            ? binOffset(template: winner.template, bin: winner.bin, mirrored: winner.mirrored,
                        experimentalRe: experimental.re, experimentalIm: experimental.im)
            : 0
        return makeResult(bestTemplate: winner.template, bestBin: winner.bin, bestScore: winner.score,
                          secondScore: second?.score ?? 0, mirrored: winner.mirrored, binOffset: offset)
    }

    /// The best match among the templates whose beam direction is within `withinRadians` of `zoneAxis` (a unit vector in
    /// the library's fundamental zone, as ``ACOMTemplateLibrary/zoneAxes`` holds them): what this pattern looks like to ONE
    /// orientation's neighbourhood, for a caller that has a reason to ask about it (a neighbouring position's orientation).
    /// `secondScore` is 0. `.empty` for too few peaks or when no template lies within the angle.
    public func match<Peaks: Collection>(peaks: Peaks, originX: Float, originY: Float, invAngstromPerPixel: Double = 1,
                                         near zoneAxis: SIMD3<Double>, withinRadians: Double)
        -> OrientationResult where Peaks.Element == ACOMPeak {
        guard let experimental = experimentalFFT(peaks: peaks, originX: originX, originY: originY,
                                                 invAngstromPerPixel: invAngstromPerPixel) else { return .empty }
        let zoneAxes = library.zoneAxes, cosLimit = cos(withinRadians)
        var scores = TemplateScores(matcher: self, experimentalRe: experimental.re, experimentalIm: experimental.im)
        guard let best = scores.best(where: { simd_dot(zoneAxes[$0], zoneAxis) >= cosLimit }) else { return .empty }
        return makeResult(bestTemplate: best.template, bestBin: best.bin, bestScore: best.score, secondScore: 0, mirrored: best.mirrored)
    }

    /// The `count` best matches at distinct orientations, best first: the winner, then the best template farther than the
    /// library's distinct angle from every match already taken, and so on (py4DSTEM's `num_matches_return` with
    /// `min_angle_between_matches_deg`). Each result's `secondScore` is 0. Fewer than `count` when the library runs out of
    /// distinct templates; empty for too few peaks.
    public func matches<Peaks: Collection>(peaks: Peaks, originX: Float, originY: Float, invAngstromPerPixel: Double = 1,
                                           count: Int) -> [OrientationResult] where Peaks.Element == ACOMPeak {
        guard count > 0, let experimental = experimentalFFT(peaks: peaks, originX: originX, originY: originY,
                                                             invAngstromPerPixel: invAngstromPerPixel) else { return [] }
        let zoneAxes = library.zoneAxes, cosLimit = cos(library.distinctOrientationRadians)
        var scores = TemplateScores(matcher: self, experimentalRe: experimental.re, experimentalIm: experimental.im)
        var taken: [TemplateScore] = []
        while taken.count < count {
            guard let best = scores.best(where: { t in
                !taken.contains { $0.template == t || simd_dot(zoneAxes[$0.template], zoneAxes[t]) > cosLimit }
            }) else { break }
            taken.append(best)
        }
        return taken.map {
            makeResult(bestTemplate: $0.template, bestBin: $0.bin, bestScore: $0.score, secondScore: 0, mirrored: $0.mirrored)
        }
    }

    /// The vertex of the parabola through the correlation at `bin - 1`, `bin`, `bin + 1` of one template and pass, in bins
    /// (|offset| ≤ 0.5; 0 when the three are not a strict local maximum).
    private func binOffset(template t: Int, bin: Int, mirrored: Bool, experimentalRe: [Float], experimentalIm: [Float]) -> Double {
        let na = library.geometry.nAzimuthal, nr = library.geometry.nRadial
        var sumRe = [Float](repeating: 0, count: na), sumIm = [Float](repeating: 0, count: na)
        let imaginarySign: Float = mirrored ? 1 : -1
        let offset = t * nr * na
        for r in 0..<nr {
            let base = r * na
            for a in 0..<na {
                let er = experimentalRe[base + a], eIm = imaginarySign * experimentalIm[base + a]
                let tr = library.templateFFTRe[offset + base + a], ti = library.templateFFTIm[offset + base + a]
                sumRe[a] += er * tr - eIm * ti
                sumIm[a] += er * ti + eIm * tr
            }
        }
        fft.transform(re: &sumRe, im: &sumIm, forward: false)
        let y0 = Double(sumRe[bin]), ym = Double(sumRe[(bin + na - 1) % na]), yp = Double(sumRe[(bin + 1) % na])
        let curvature = ym - 2 * y0 + yp
        guard curvature < 0, y0 >= ym, y0 >= yp else { return 0 }
        return max(-0.5, min(0.5, 0.5 * (ym - yp) / curvature))
    }

    /// Every template's best score for one pattern, in library order: the larger of the forward and the mirrored pass.
    /// Empty when `match` would return `.empty` for lack of peaks or for an origin or pixel size that is not finite.
    public func templateScores<Peaks: Collection>(peaks: Peaks, originX: Float, originY: Float, invAngstromPerPixel: Double = 1)
        -> [Float] where Peaks.Element == ACOMPeak {
        guard let experimental = experimentalFFT(peaks: peaks, originX: originX, originY: originY,
                                                 invAngstromPerPixel: invAngstromPerPixel) else { return [] }
        var sumRe = [Float](repeating: 0, count: library.geometry.nAzimuthal), sumIm = sumRe
        return (0..<library.count).map {
            correlate(template: $0, experimentalRe: experimental.re, experimentalIm: experimental.im, sumRe: &sumRe, sumIm: &sumIm).score
        }
    }

    /// The measured pattern's polar image after the deposition, blur, per-ring mean subtraction and unit normalisation of the
    /// templates (the same exponent, kernel and grid): the image whose ring FFTs are correlated. nil for no peak; one peak is
    /// enough to draw it (a diagnostic), although `match` needs ``minimumPeakCount``. nil as well, so that `match` returns
    /// `.empty`, when the origin or the pixel size is not finite or the pixel size is not positive: every radius would be NaN
    /// (DiffractoKit#123). A peak whose own position or intensity is not finite is left out (below).
    public func experimentalPolarImage<Peaks: Collection>(peaks: Peaks, originX: Float, originY: Float,
                                                          invAngstromPerPixel: Double = 1) -> [Float]?
    where Peaks.Element == ACOMPeak {
        guard !peaks.isEmpty, originX.isFinite, originY.isFinite, invAngstromPerPixel.isFinite, invAngstromPerPixel > 0
        else { return nil }
        let power = library.settings.intensityPower
        var spots: [ACOMTemplateLibrary.Spot] = []
        spots.reserveCapacity(peaks.count)
        // A peak that is not finite has no place in the polar image (as in `PhaseVectorMatcher`): it is left out, never
        // binned (Int(NaN) traps in the worker pool). The pattern of its finite peaks is matched.
        for p in peaks where p.x.isFinite && p.y.isFinite && p.intensity.isFinite {
            let dx = Double(p.x - originX), dy = Double(p.y - originY)
            let r = (dx * dx + dy * dy).squareRoot() * invAngstromPerPixel
            let intensity = Double(max(p.intensity, 0))
            spots.append((r: r, azimuth: atan2(dy, dx), weight: power == 1 ? intensity : pow(intensity, power)))
        }
        var polar = ACOMTemplateLibrary.buildPolar(spots: spots, geometry: library.geometry, azimuthalBlurBins: 1.5,
                                                   radialKernel: library.settings.radialKernel)
        ACOMTemplateLibrary.normalizeUnit(&polar)
        return polar
    }

    /// The forward ring FFTs of the measured pattern's polar image (ring major), what the correlation multiplies the templates by.
    public func experimentalFFT<Peaks: Collection>(peaks: Peaks, originX: Float, originY: Float, invAngstromPerPixel: Double = 1)
        -> (re: [Float], im: [Float])? where Peaks.Element == ACOMPeak {
        guard peaks.count >= Self.minimumPeakCount, let polar = experimentalPolarImage(peaks: peaks, originX: originX, originY: originY,
                                                 invAngstromPerPixel: invAngstromPerPixel), library.count > 0
        else { return nil }
        return ACOMTemplateLibrary.ringFFTs(polar, geometry: library.geometry, fft: fft)
    }

    /// One template's match with one pattern: the larger score of the two passes, its azimuthal bin and which pass won.
    fileprivate struct TemplateScore {
        var template: Int
        var score: Float
        var bin: Int
        var mirrored: Bool
    }

    /// The scores of one pattern's templates, computed when they are asked for and only where the screen leaves a template a
    /// chance. The answers are those of computing every template.
    fileprivate struct TemplateScores {
        private let matcher: ACOMMatcher
        private let experimentalRe: [Float], experimentalIm: [Float]
        private let screened: (values: [Float], margin: Float)?
        private var computed: [Int: TemplateScore] = [:]
        private var sumRe: [Float], sumIm: [Float]

        init(matcher: ACOMMatcher, experimentalRe: [Float], experimentalIm: [Float]) {
            self.matcher = matcher
            self.experimentalRe = experimentalRe
            self.experimentalIm = experimentalIm
            screened = matcher.screen?.scores(experimentalRe: experimentalRe, experimentalIm: experimentalIm)
            sumRe = [Float](repeating: 0, count: matcher.library.geometry.nAzimuthal)
            sumIm = sumRe
        }

        private mutating func score(_ t: Int) -> TemplateScore {
            if let known = computed[t] { return known }
            let score = matcher.correlate(template: t, experimentalRe: experimentalRe, experimentalIm: experimentalIm,
                                          sumRe: &sumRe, sumIm: &sumIm)
            computed[t] = score
            return score
        }

        /// The best template among those `eligible` names, the first in library order of equal ones; nil when it names none.
        mutating func best(where eligible: (Int) -> Bool) -> TemplateScore? {
            // The best template's screened score is at least the highest screened score less two margins.
            var floor = -Float.infinity
            if let screened {
                var highest = -Float.infinity
                for t in screened.values.indices where screened.values[t] > highest && eligible(t) { highest = screened.values[t] }
                floor = highest - 2 * screened.margin
            }
            var best: TemplateScore?
            for t in 0..<matcher.library.count {
                if let screened, screened.values[t] < floor { continue }
                guard eligible(t) else { continue }
                let candidate = score(t)
                if best == nil || candidate.score > best!.score { best = candidate }
            }
            return best
        }
    }

    /// Both passes for one template: the larger score (the mirrored pass only when strictly larger), its azimuthal bin and which
    /// pass won. This is the reference arithmetic: every score a match reports comes from here.
    private func correlate(template t: Int, experimentalRe: [Float], experimentalIm: [Float], sumRe: inout [Float], sumIm: inout [Float])
        -> TemplateScore {
        let na = library.geometry.nAzimuthal, nr = library.geometry.nRadial
        let invScale = 1 / Float(na)    // the FFT's inverse is unnormalised
        let offset = t * nr * na
        var out = TemplateScore(template: t, score: 0, bin: 0, mirrored: false)
        for pass in 0..<2 {
            // pass 0: conj(E)·T, the forward correlation; pass 1: E·T, the correlation of the azimuth-reversed image.
            let imaginarySign: Float = pass == 0 ? -1 : 1
            for a in 0..<na { sumRe[a] = 0; sumIm[a] = 0 }
            for r in 0..<nr {
                let base = r * na
                for a in 0..<na {
                    let er = experimentalRe[base + a], eIm = imaginarySign * experimentalIm[base + a]
                    let tr = library.templateFFTRe[offset + base + a], ti = library.templateFFTIm[offset + base + a]
                    sumRe[a] += er * tr - eIm * ti
                    sumIm[a] += er * ti + eIm * tr
                }
            }
            fft.transform(re: &sumRe, im: &sumIm, forward: false)
            var best: Float = -.greatestFiniteMagnitude
            var bestBin = 0
            for a in 0..<na where sumRe[a] > best { best = sumRe[a]; bestBin = a }
            best *= invScale
            if pass == 0 || best > out.score { out = TemplateScore(template: t, score: best, bin: bestBin, mirrored: pass == 1) }
        }
        return out
    }

    /// The winner and the best *distinct* runner-up. `1 − second/best` is a confidence only if "second" is a different
    /// orientation: on a dense library the runner-up over all templates is the neighbouring beam direction, whose image is
    /// near-identical to the winner's. Templates within the distinct angle of the winner are therefore skipped. (py4DSTEM's
    /// `match_single_pattern` zeroes the correlation near each taken match, `min_angle_between_matches_deg`, and repeats; this
    /// is the same rule applied once, for one runner-up.)
    package static func selectOrientation(zoneAxes: [SIMD3<Double>], scores: [Float], bins: [UInt32],
                                          distinctOrientationRadians: Double)
        -> (template: Int, bin: Int, score: Float, secondScore: Float) {
        var best: Float = -.greatestFiniteMagnitude
        var bestTemplate = -1
        for t in 0..<scores.count where scores[t] > best { best = scores[t]; bestTemplate = t }
        guard bestTemplate >= 0 else { return (-1, 0, 0, 0) }
        let winner = zoneAxes[bestTemplate]
        let cosLimit = cos(distinctOrientationRadians)
        var second: Float = -.greatestFiniteMagnitude
        for t in 0..<scores.count where t != bestTemplate {
            if simd_dot(zoneAxes[t], winner) > cosLimit { continue }
            if scores[t] > second { second = scores[t] }
        }
        if second == -.greatestFiniteMagnitude { second = 0 }
        return (bestTemplate, Int(bins[bestTemplate]), best, second)
    }

    /// The result of one pattern from its per-template scores, for a caller that ran the correlation itself (the GPU path of an
    /// app): the winner, the best distinct runner-up and the symmetry-reduced orientation, as `match` does.
    ///
    /// - Parameters:
    ///   - scores: each template's best score (the larger of the forward and the mirrored pass), in library order.
    ///   - bins: each template's winning azimuthal bin of that pass, `0..<nAzimuthal`.
    ///   - mirrored: whether the mirrored pass won, per template.
    /// - Returns: `.empty` for empty input or arrays whose length is not the library's template count.
    public func result(scores: [Float], bins: [UInt32], mirrored: [Bool]) -> OrientationResult {
        guard scores.count == library.count, bins.count == scores.count, mirrored.count == scores.count,
              !scores.isEmpty else { return .empty }
        let na = UInt32(library.geometry.nAzimuthal)
        guard bins.allSatisfy({ $0 < na }) else { return .empty }
        let selected = Self.selectOrientation(zoneAxes: library.zoneAxes, scores: scores, bins: bins,
                                              distinctOrientationRadians: library.distinctOrientationRadians)
        guard selected.template >= 0 else { return .empty }
        return makeResult(bestTemplate: selected.template, bestBin: selected.bin, bestScore: selected.score,
                          secondScore: selected.secondScore, mirrored: mirrored[selected.template])
    }

    /// As ``result(scores:bins:mirrored:)`` from the two passes separately: the mirrored pass wins a template only when its
    /// score is strictly larger, the rule of `match`.
    public func result(forwardScores: [Float], forwardBins: [UInt32], mirrorScores: [Float], mirrorBins: [UInt32])
        -> OrientationResult {
        guard forwardScores.count == mirrorScores.count, forwardBins.count == forwardScores.count,
              mirrorBins.count == forwardScores.count else { return .empty }
        var scores = forwardScores, bins = forwardBins
        var mirrored = [Bool](repeating: false, count: scores.count)
        for t in 0..<scores.count where mirrorScores[t] > scores[t] {
            scores[t] = mirrorScores[t]; bins[t] = mirrorBins[t]; mirrored[t] = true
        }
        return result(scores: scores, bins: bins, mirrored: mirrored)
    }

    func makeResult(bestTemplate: Int, bestBin: Int, bestScore: Float, secondScore: Float, mirrored: Bool,
                    binOffset: Double = 0) -> OrientationResult {
        let na = library.geometry.nAzimuthal
        // The correlation peaks at −θ; negate to report the pattern rotation. A mirrored match carries py4DSTEM's extra half
        // turn (crystal_ACOM.py: `+ np.pi`) and the beam flip of `orientationMatrix(...mirrored:)`.
        let bin = binOffset == 0 ? Double((na - bestBin) % na)
            : (Double(na) - (Double(bestBin) + binOffset)).truncatingRemainder(dividingBy: Double(na))
        var angle = Float((bin < 0 ? bin + Double(na) : bin) / Double(na) * 2 * Double.pi)
        if mirrored { angle = (angle + .pi).truncatingRemainder(dividingBy: 2 * .pi) }
        let matrix = library.orientationMatrix(templateIndex: bestTemplate, inPlaneAngle: angle, mirrored: mirrored)
        // The matrix is a proper rotation by construction. If the reduction refuses it anyway (a non-finite angle), the match is
        // refused: an unreduced matrix with disorientation 0 would read as a plausible answer (DiffractoKit#123).
        guard let reduced = try? symmetry.reduce(matrix) else { return .empty }
        return OrientationResult(templateIndex: bestTemplate,
                                 euler: EulerAngles(py4DSTEMOrientationMatrix: reduced.matrix),
                                 inPlaneAngle: angle, score: max(bestScore, 0), secondScore: max(secondScore, 0), phaseID: 0,
                                 symmetryDisorientationRad: reduced.disorientationRad, mirrored: mirrored)
    }
}
