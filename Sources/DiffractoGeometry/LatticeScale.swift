//
//  LatticeScale.swift
//  Role: the linear reciprocal scale Δq (Å⁻¹ per pixel) from the spots of one crystal on a zone axis the user states
//        (DiffractoKit#289). `LinearScale.assign` reads the ring radii alone and cannot tell {200} from {220} on one [001]
//        crystal; with the zone axis known, the two-dimensional net of spots decides, or says that it cannot.
//
//  WHAT PYTHON DOES (read at py4DSTEM 0.14.18 and pyxem 0.21.0): py4DSTEM `process.calibration.qpixelsize
//  .get_dq_from_indexed_peaks(qs, hkl, a)` is the least-squares pixel size of peaks the caller has ALREADY indexed (cubic
//  cells); py4DSTEM `Crystal.calibrate_pixel_size` and pyxem `utils.calibration.find_diffraction_calibration` (deprecated)
//  refine a scale from the caller's first guess, on a radial histogram and by template correlation. None of them finds the
//  indexing, and none says when two indexings fit. The scale here is the first one's least squares (measured = c · known,
//  Δq = 1/c) on the spots' vectors instead of their lengths, for any cell; the assignment before it is the kit's own.
//
//  THE METHOD.
//    1. The net: the peaks of up to 400 positions, clustered; a spot counts when 20 % of the positions with a peak have it
//       (`LinearScale.assign`'s share and cluster width).
//    2. The reflections of the zero layer (hu + kv + lw = 0) up to `kMax`: the kinematic ones, and those the structure
//       forbids that the sum of two kinematic ones of this layer reaches (double diffraction). The second kind may explain a
//       spot; its absence counts against nothing.
//    3. A hypothesis lays one of the shortest measured spots (at most 8, one per direction) on one kinematic reflection.
//       That fixes the scale and the in-plane turn, which are then fitted to the whole net. The pattern may be seen from
//       either side of the crystal, so the mirrored net is tried too.
//    4. Each hypothesis has the agreement of `ZoneAxisSolver`: F_β of recall R (the share of measured spots explained) and
//       precision P (the share of the predicted |F|², over the reflections at least as strong as the weakest one matched,
//       that a measured spot sits on; a reflection with a measured symmetry equivalent is not counted as missing), β = 1.5.
//       Its β, its tie margin (0.05) and its lowest agreement (0.7) are used as they are (set there on the planted set P43);
//       there is no threshold of this file's own.
//    5. Hypotheses of one scale (within 1 %) are one answer. Another scale within the tie margin of the best is a tie: only
//       a prior scale can decide it, otherwise it is refused.
//
//  THE AMBIGUITY. A net and its every-second-point net have the same shape: for a cubic crystal on [001] the {220} net is the
//  {200} net, √2 larger and turned by 45°. A pattern that shows {200} and {220} is therefore also {220} and {400} at another
//  scale, with the {200} not there. What tells the two apart is only what is NOT measured, so the answer names it
//  (`LatticeScaleEvidence`), and a place counts as empty only where a peak could have been recorded: outside
//  `unobservedRadiusPixels`, which the caller has to state.
//

import Foundation
import simd
import DiffractoCore
import DiffractoScattering

/// What ruled out the other scales that explain a net of spots, the weakest last.
public enum LatticeScaleEvidence: Int, Sendable, Equatable, CaseIterable {
    /// No other scale explains the measured spots with the outermost of them inside `kMax`.
    case measuredSpots = 0
    /// Another scale explains them too, and predicts reflections between them that are not measured.
    case absentReflections = 1
    /// Another scale explains them too, and only the empty places INSIDE the innermost spot it explains speak against it. If a
    /// beam stop, a mask or the central disk hides that region, this is no evidence: state it in `unobservedRadiusPixels`.
    case innerReflections = 2
    /// Nothing in the pattern decided; the prior scale the caller gave did.
    case priorScale = 3
}

/// Another scale that explains the measured spots.
public struct LatticeScaleRival: Sendable, Equatable {
    public let invAngstromPerPixel: Double
    /// The reflection the innermost explained spot would be.
    public let innermost: MillerIndex
    /// F_β of recall and precision, 0 to 1, as the answer's.
    public let agreement: Double
    /// What ruled it out.
    public let ruledOutBy: LatticeScaleEvidence
}

/// One reflection found in the pattern.
public struct LatticeScaleReflection: Sendable, Equatable {
    public let hkl: MillerIndex
    /// Where it is predicted, pixels from the origin.
    public let predictedPixels: SIMD2<Double>
    /// The mean position of its peaks, pixels from the origin.
    public let measuredPixels: SIMD2<Double>
    /// How many peaks of the scan are it.
    public let peakCount: Int
    /// Forbidden by the structure and reached by double diffraction.
    public let isDoubleDiffraction: Bool
}

/// The scale of a pattern on a known zone axis.
public struct LatticeScaleEstimate: Sendable, Equatable {
    /// Δq, Å⁻¹ per pixel: the least squares over every matched peak.
    public let invAngstromPerPixel: Double
    /// The spread over the scan: the median absolute deviation of the positions' own Δq (each fitted to its own matched
    /// peaks, two at least), Å⁻¹ per pixel. Nil with fewer than two such positions.
    public let medianAbsoluteDeviation: Double?
    /// The positions `medianAbsoluteDeviation` was taken over.
    public let positionCount: Int
    /// θ in: peak − origin = R(θ) · (g · e₁, g · e₂) / Δq, R(θ) = (cos θ, −sin θ; sin θ, cos θ), e₁ and e₂ the first two
    /// columns of `ZoneAxis.detectorBasis` of the zone axis. In (−π, π]. A symmetric net has several such angles; this is
    /// the smallest. With `isMirrored`, (g · e₁, −g · e₂) stands in its place.
    public let inPlaneRotationRad: Double
    /// The net is the mirrored one: the crystal is seen from the other side, or the detector's y axis points the other way.
    /// False wherever both readings fit equally.
    public let isMirrored: Bool
    /// The reflections found, by |g|, then hkl.
    public let reflections: [LatticeScaleReflection]
    /// Peaks on one of `reflections` (within 1 % of their radius, 1 px at least), of `totalPeaks` outside the unobserved radius. A direct beam within
    /// 1 px of the origin is not counted; further off it is a peak like any other.
    public let matchedPeaks: Int
    public let totalPeaks: Int
    /// The rms distance of the matched peaks from their predicted positions, pixels.
    public let rmsResidualPixels: Double
    /// The same, Å⁻¹.
    public var rmsResidualInvAngstrom: Double { rmsResidualPixels * invAngstromPerPixel }
    /// F_β of recall and precision, 0 to 1.
    public let agreement: Double
    /// The weakest evidence the answer rests on: what ruled out the rival that was hardest to rule out.
    public let decidedBy: LatticeScaleEvidence
    /// The other scales that explain the measured spots, the best first.
    public let rivals: [LatticeScaleRival]
    /// Always "none": checked on planted patterns only.
    public var validation: String { "none" }

    /// The reflection of the innermost explained spot.
    public var innermost: MillerIndex { reflections[0].hkl }

    /// What decided, for a reader.
    public var explanation: String {
        let own = "The innermost spot is \(innermost)."
        let other = rivals.first { $0.ruledOutBy == decidedBy }
        let name = other.map { "\($0.innermost)" } ?? ""
        switch decidedBy {
        case .measuredSpots:
            return own + " No other scale within the reflections used explains the measured spots."
        case .absentReflections:
            return own + " As \(name) it would fit too, but reflections expected between the measured spots are missing."
        case .innerReflections:
            return own + " As \(name) it would fit too; only the empty places inside the innermost spot speak against it. If anything hides them (a beam stop, a mask, the central disk), this scale is not certain."
        case .priorScale:
            return own + " As \(name) it would fit as well; the scale given beforehand decided."
        }
    }
}

/// Why no scale was given.
public enum LatticeScaleError: Error, LocalizedError, Equatable, Sendable {
    /// Fewer than two spots in two directions: one row of spots fixes no net.
    case tooFewSpots(Int)
    /// The best assignment explains too little of the pattern (its agreement; 0 when nothing could be assigned).
    case poorFit(agreement: Double)
    /// Two scales explain the spots equally well: the innermost spot's reflection and Δq of each.
    case ambiguous(first: MillerIndex, firstScale: Double, second: MillerIndex, secondScale: Double)
    /// Only empty places inside the innermost spot speak for the first scale, and the prior scale agrees with the second.
    case priorDisagrees(found: MillerIndex, foundScale: Double, prior: MillerIndex, priorScale: Double)
    /// The structure's reflections were refused.
    case kinematic(KinematicError)
    /// An input is out of its range; the text names it.
    case invalidInput(String)

    public var errorDescription: String? {
        func scale(_ s: Double) -> String { String(format: "%.5f", s) }
        switch self {
        case .tooFewSpots(let n):
            return "The scale needs spots in at least two directions that return over the scan; \(n) were found. Lower the detection threshold, or choose a region of one crystal."
        case .poorFit(let agreement):
            return String(format: "The spots do not fit this crystal on this zone axis (agreement %.2f, 0.70 is needed). Check the crystal, the zone axis and the origin, and correct the elliptical distortion first.", agreement)
        case .ambiguous(let first, let firstScale, let second, let secondScale):
            return "Two scales fit equally well: the innermost spot is \(first) at \(scale(firstScale)) 1/Å per pixel or \(second) at \(scale(secondScale)). Give an approximate scale, or record a pattern that shows spots nearer the centre or farther out."
        case .priorDisagrees(let found, let foundScale, let prior, let priorScale):
            return "The spots alone read as \(found) innermost, \(scale(foundScale)) 1/Å per pixel, but only because nothing is measured nearer the centre; the scale given beforehand fits \(prior) innermost, \(scale(priorScale)). If the centre is hidden, state how far; otherwise correct the given scale."
        case .kinematic(let e): return e.description
        case .invalidInput(let s): return "The scale cannot be measured: \(s)."
        }
    }
}

extension LinearScale {

    /// Δq from the spots of `crystal` seen along `zoneAxis` (the file's header has the method and the references).
    ///
    /// The peaks have to come from one crystal at one orientation (choose a region), with the elliptical distortion
    /// corrected: a spot is explained within 1 % of its radius (1 px at least), so a larger stretch leaves spots unexplained,
    /// lowers `agreement` and in the end is refused as a poor fit.
    /// An error of the origin moves Δq where a spot's opposite is not measured.
    ///
    /// LIMITS. Only the zero layer is predicted: spots of higher layers count as unexplained. A scale at which the outermost
    /// spot would lie past `kMax` is not tried, neither as the answer nor as a rival. Reflections are expected at every
    /// azimuth up to the outermost spot's radius, so the corners of a square detector count as places where one could be
    /// recorded. Two readings of one net whose scales differ by less than 1 % (a nearly cubic cell on [100]) are one answer,
    /// the one with the higher agreement, then the smaller residual.
    /// A missing reflection counts by its |F|², so a crystal whose innermost reflections are weak (GaAs or SrTiO₃ on [001])
    /// is refused as `.ambiguous` between the true scale and √2 times it even when every spot is there, unless the
    /// pattern reaches far out: hand in `priorScale` for those. When whole families of reflections are missing from the
    /// pattern, a wrong scale can come back with `.absentReflections` as its evidence.
    ///
    /// - Parameters:
    ///   - peaksPerPosition: peak positions (pixels), one array per scan position. The direct beam may be among them: a peak
    ///     within 1 px of the origin is taken for it and dropped. One further off counts as a stray peak, and in a small pattern of few
    ///     spots it can still cause a refusal or, rarely, a wrong scale: remove it, or correct the origin first.
    ///   - origin: the direct beam (pixels). With one origin per position, hand in differences and `.zero`.
    ///   - unobservedRadiusPixels: inside this radius no peak could have been recorded, or none is to be used (the central
    ///     disk, a beam stop, a detection mask). Peaks inside are dropped, and a reflection predicted there is never missed.
    ///     No default, on purpose: the answer can rest on it.
    ///   - priorScale: an approximate Δq (Å⁻¹ per pixel). It decides a tie when it is within 10 % of exactly one of the tied
    ///     scales, as in `assign`, and it never overrules a decision by measured or absent reflections.
    ///   - kMax: the longest reflection used, Å⁻¹.
    public static func estimateOnZoneAxis(
        peaksPerPosition: [[SIMD2<Double>]], origin: SIMD2<Double>, crystal: CrystalStructure, zoneAxis: ZoneAxis,
        unobservedRadiusPixels: Double, priorScale: Double? = nil, kMax: Double = 2
    ) throws(LatticeScaleError) -> LatticeScaleEstimate {
        guard origin.x.isFinite, origin.y.isFinite else { throw .invalidInput("the origin is not a finite position") }
        guard unobservedRadiusPixels.isFinite, unobservedRadiusPixels >= 0 else {
            throw .invalidInput("the unobserved radius must be a finite number of pixels of at least 0")
        }
        if let priorScale {
            guard priorScale.isFinite, priorScale > 0 else { throw .invalidInput("the approximate scale must be a finite number above 0") }
        }
        guard kMax.isFinite, kMax > 0 else { throw .invalidInput("kMax must be a finite number above 0") }
        guard let beam = zoneAxis.cartesian(in: crystal.cell) else { throw .invalidInput("\(zoneAxis) is not a direction") }

        let peaks: [[SIMD2<Double>]] = peaksPerPosition.map { list in
            list.map { $0 - origin }.filter { p in
                let r = simd_length(p)
                // At the origin lies the reflection 000: a peak within a spot's own tolerance of it is the direct beam. Kept, it
                // would be the innermost measured spot, and no place would be left inside it to say that nothing is there.
                return r.isFinite && r > LatticeNetMatcher.tolerance(0) && r > unobservedRadiusPixels
            }
        }
        let spots = returningSpots(peaks)
        guard holdsTwoDirections(spots) else { throw .tooFewSpots(spots.count) }

        let net = try zeroLayer(of: crystal, zoneAxis: zoneAxis, beam: beam, kMax: kMax)
        let matcher = LatticeNetMatcher(spots: spots, unobservedRadius: unobservedRadiusPixels, kMax: kMax)
        let answers = matcher.distinctScales(nets: [net, net.map(\.mirrored)])
        guard var best = answers.first else { throw .poorFit(agreement: 0) }
        guard best.agreement >= LatticeNetMatcher.minimumAgreement else { throw .poorFit(agreement: best.agreement) }

        // Every other scale that explains as many measured spots: what speaks against it, the strongest evidence first.
        let bar = best.agreement - LatticeNetMatcher.tieMargin
        var ruledOut: [(answer: LatticeNetMatcher.Answer, by: LatticeScaleEvidence)] = []
        var tied = [best]
        for other in answers.dropFirst() {
            if other.agreementOfRecall < bar { continue }
            if other.agreementOutside < bar {
                ruledOut.append((other, .absentReflections))
            } else if other.agreement < bar {
                ruledOut.append((other, .innerReflections))
            } else {
                tied.append(other)
            }
        }
        func agreesWithPrior(_ a: LatticeNetMatcher.Answer, _ prior: Double) -> Bool { abs(a.scale / prior - 1) <= 0.10 }
        if tied.count > 1 {
            let agreeing = priorScale.map { prior in tied.indices.filter { agreesWithPrior(tied[$0], prior) } } ?? []
            guard agreeing.count == 1 else {
                throw .ambiguous(first: tied[0].innermost, firstScale: tied[0].scale, second: tied[1].innermost, secondScale: tied[1].scale)
            }
            best = tied.remove(at: agreeing[0])
            for t in tied { ruledOut.append((t, .priorScale)) }
        } else if let prior = priorScale, !agreesWithPrior(best, prior) {
            let supported = ruledOut.filter { $0.by == .innerReflections && agreesWithPrior($0.answer, prior) }
            if supported.count == 1 {
                throw .priorDisagrees(found: best.innermost, foundScale: best.scale, prior: supported[0].answer.innermost,
                                      priorScale: supported[0].answer.scale)
            }
        }
        let rivals = ruledOut.map {
            LatticeScaleRival(invAngstromPerPixel: $0.answer.scale, innermost: $0.answer.innermost, agreement: $0.answer.agreement,
                              ruledOutBy: $0.by)
        }.sorted { $0.agreement > $1.agreement }
        let decidedBy = rivals.map(\.ruledOutBy).max { $0.rawValue < $1.rawValue } ?? .measuredSpots
        guard let result = fitted(best, peaks: peaks, decidedBy: decidedBy, rivals: rivals) else {
            throw .poorFit(agreement: best.agreement)
        }
        return result
    }

    /// The scale and turn of `answer` fitted to every peak of the scan, and what the result reports.
    private static func fitted(_ answer: LatticeNetMatcher.Answer, peaks: [[SIMD2<Double>]], decidedBy: LatticeScaleEvidence,
                               rivals: [LatticeScaleRival]) -> LatticeScaleEstimate? {
        let nodes = answer.nodes
        var map = answer.map
        // The peaks are paired with the net's own spots only, so a stray peak cannot land on some other reflection.
        func pairs(_ list: [SIMD2<Double>]) -> [(node: Int, peak: SIMD2<Double>)] {
            var out: [(node: Int, peak: SIMD2<Double>)] = []
            for p in list {
                if let hit = LatticeNetMatcher.nearest(p, in: nodes, map: map, reach: LatticeNetMatcher.tolerance(simd_length(p))) {
                    out.append((node: hit.index, peak: p))
                }
            }
            return out
        }
        for _ in 0 ..< 2 {
            var sums = LatticeNetMatcher.Sums()
            for list in peaks { for pair in pairs(list) { sums.add(nodes[pair.node].g, pair.peak) } }
            guard let next = sums.map else { return nil }
            map = next
        }
        let scale = 1 / simd_length(map)
        var matched = 0, squares = 0.0
        var counts = [Int](repeating: 0, count: nodes.count)
        var totals = [SIMD2<Double>](repeating: .zero, count: nodes.count)
        var ownScales: [Double] = []
        for list in peaks {
            var own = LatticeNetMatcher.Sums()
            let found = pairs(list)
            for (node, peak) in found {
                matched += 1
                squares += simd_length_squared(LatticeNetMatcher.placed(nodes[node].g, by: map) - peak)
                counts[node] += 1
                totals[node] += peak
                own.add(nodes[node].g, peak)
            }
            if found.count >= 2, let c = own.map { ownScales.append(1 / simd_length(c)) }
        }
        guard matched >= 2 else { return nil }
        var reflections: [LatticeScaleReflection] = []
        for (i, node) in nodes.enumerated() where counts[i] > 0 {
            reflections.append(LatticeScaleReflection(
                hkl: node.hkl, predictedPixels: LatticeNetMatcher.placed(node.g, by: map),
                measuredPixels: totals[i] / Double(counts[i]), peakCount: counts[i], isDoubleDiffraction: !node.isKinematic))
        }
        var spread: Double?
        if ownScales.count >= 2 {
            let middle = median(ownScales)
            spread = median(ownScales.map { abs($0 - middle) })
        }
        let total = peaks.reduce(0) { $0 + $1.count }
        return LatticeScaleEstimate(
            invAngstromPerPixel: scale, medianAbsoluteDeviation: spread, positionCount: ownScales.count,
            inPlaneRotationRad: atan2(map.y, map.x), isMirrored: answer.isMirrored, reflections: reflections, matchedPeaks: matched,
            totalPeaks: total, rmsResidualPixels: (squares / Double(matched)).squareRoot(), agreement: answer.agreement,
            decidedBy: decidedBy, rivals: rivals)
    }

    /// The spots that return over the scan: the peaks (relative to the origin) of at most 400 positions, clustered within
    /// `assignmentClusterBand` of the radius (1 px at least), those in `assignmentMinimumPositionShare` of the positions that
    /// have any peak. By radius.
    static func returningSpots(_ peaks: [[SIMD2<Double>]]) -> [SIMD2<Double>] {
        struct Cluster { var sum: SIMD2<Double>; var count: Int; var positions: Int; var last: Int }
        var clusters: [Cluster] = []
        var positionsWithPeaks = 0
        for position in stride(from: 0, to: peaks.count, by: max(1, (peaks.count + 399) / 400)) where !peaks[position].isEmpty {
            positionsWithPeaks += 1
            for p in peaks[position] {
                var best: Int?
                var bestDistance = max(assignmentClusterBand * simd_length(p), 1)
                for (k, c) in clusters.enumerated() {
                    let d = simd_length(c.sum / Double(c.count) - p)
                    if d <= bestDistance { bestDistance = d; best = k }
                }
                if let best {
                    clusters[best].sum += p
                    clusters[best].count += 1
                    if clusters[best].last != position { clusters[best].positions += 1; clusters[best].last = position }
                } else {
                    clusters.append(Cluster(sum: p, count: 1, positions: 1, last: position))
                }
            }
        }
        let needed = max(1, Int((assignmentMinimumPositionShare * Double(positionsWithPeaks)).rounded(.up)))
        return clusters.filter { $0.positions >= needed }.map { $0.sum / Double($0.count) }.sorted { simd_length($0) < simd_length($1) }
    }

    /// Whether two of `vectors` point more than 5.7° apart (sine 0.1, `ZoneAxisSolver`'s seed rule), a vector and its opposite being one direction.
    static func holdsTwoDirections(_ vectors: [SIMD2<Double>]) -> Bool {
        guard let first = vectors.first else { return false }
        return vectors.contains { LatticeNetMatcher.differInDirection(first, $0) }
    }

    /// The zero layer of `zoneAxis` up to `kMax`, by |g|, then hkl: its kinematic reflections, and the forbidden ones two of them add up to.
    static func zeroLayer(of crystal: CrystalStructure, zoneAxis: ZoneAxis, beam: SIMD3<Double>, kMax: Double)
        throws(LatticeScaleError) -> [LatticeNode] {
        let list: KinematicReflectionList
        do { list = try crystal.kinematicReflections(kMax: kMax, retainingAll: false) } catch { throw .kinematic(error) }
        let basis = ZoneAxis.detectorBasis(beam)
        func inPlane(_ g: SIMD3<Double>) -> SIMD2<Double> { SIMD2(simd_dot(g, basis.columns.0), simd_dot(g, basis.columns.1)) }
        var nodes: [LatticeNode] = []
        for r in list.kept {
            let h = r.structureFactor.hkl
            guard h.h * zoneAxis.u + h.k * zoneAxis.v + h.l * zoneAxis.w == 0 else { continue }
            nodes.append(LatticeNode(hkl: h, g: inPlane(r.structureFactor.g), intensity: r.structureFactor.intensity, isKinematic: true))
        }
        var known = Set(nodes.map(\.hkl))
        let kinematic = nodes
        for a in kinematic {
            for b in kinematic {
                let sum = MillerIndex(a.hkl.h + b.hkl.h, a.hkl.k + b.hkl.k, a.hkl.l + b.hkl.l)
                guard !sum.isZero, simd_length(a.g + b.g) <= kMax, known.insert(sum).inserted else { continue }
                nodes.append(LatticeNode(hkl: sum, g: a.g + b.g, intensity: 0, isKinematic: false))
            }
        }
        return nodes.sorted { a, b in a.length != b.length ? a.length < b.length : a.hkl < b.hkl }
    }
}

/// One reflection of a zero layer.
struct LatticeNode: Sendable {
    let hkl: MillerIndex
    /// In the detector plane, Å⁻¹.
    let g: SIMD2<Double>
    let length: Double
    /// |F|², Å⁻⁴; 0 for a forbidden one.
    let intensity: Double
    let isKinematic: Bool

    init(hkl: MillerIndex, g: SIMD2<Double>, intensity: Double, isKinematic: Bool) {
        self.hkl = hkl
        self.g = g
        self.length = simd_length(g)
        self.intensity = intensity
        self.isKinematic = isKinematic
    }

    var mirrored: LatticeNode { LatticeNode(hkl: hkl, g: SIMD2(g.x, -g.y), intensity: intensity, isKinematic: isKinematic) }
}

/// Lays a zone's reflections on a net of measured spots. A map is a scale (pixels per Å⁻¹) and a turn, held as the complex
/// number c: a reflection g is seen at c · g.
struct LatticeNetMatcher {
    /// `ZoneAxisSolver.Settings`' defaults: the relative tolerance of a spot, β, the tie margin, the lowest agreement, the seeds.
    static let relativeTolerance = 0.01
    static let recallWeight = 1.5
    static let tieMargin = 0.05
    static let minimumAgreement = 0.7
    static let seeds = 8

    /// The measured spots, pixels from the origin, by radius.
    let spots: [SIMD2<Double>]
    let unobservedRadius: Double
    let kMax: Double

    /// The best hypothesis of one scale.
    struct Answer {
        let map: SIMD2<Double>
        let isMirrored: Bool
        let agreement: Double
        /// The agreement without what is missing inside the innermost spot this net explains.
        let agreementOutside: Double
        /// The agreement as if no reflection were missing.
        let agreementOfRecall: Double
        let rms: Double
        /// The reflections with a measured spot, by |g|, then hkl.
        let nodes: [LatticeNode]
        /// Δq, Å⁻¹ per pixel.
        var scale: Double { 1 / simd_length(map) }
        /// The innermost reflection found; of equivalents, the one with the largest hkl.
        var innermost: MillerIndex {
            nodes.prefix { $0.length <= nodes[0].length * (1 + 1e-9) }.map(\.hkl).max() ?? nodes[0].hkl
        }
    }

    /// The least squares of measured = c · g: c = Σ g* p / Σ |g|².
    struct Sums {
        var cross = SIMD2<Double>(0, 0)
        var squares = 0.0
        mutating func add(_ g: SIMD2<Double>, _ p: SIMD2<Double>) {
            cross += SIMD2<Double>(g.x * p.x + g.y * p.y, g.x * p.y - g.y * p.x)
            squares += simd_length_squared(g)
        }
        var map: SIMD2<Double>? {
            guard squares > 0, simd_length(cross) > 0 else { return nil }
            return cross / squares
        }
    }

    static func placed(_ g: SIMD2<Double>, by c: SIMD2<Double>) -> SIMD2<Double> {
        SIMD2<Double>(c.x * g.x - c.y * g.y, c.x * g.y + c.y * g.x)
    }

    /// How near a spot at this radius has to lie to a predicted one, pixels: 1 % of the radius, 1 px at least (the floor
    /// `LinearScale.assign` matches a ring with).
    static func tolerance(_ radius: Double) -> Double { max(relativeTolerance * radius, 1) }

    static func differInDirection(_ a: SIMD2<Double>, _ b: SIMD2<Double>) -> Bool {
        abs(a.x * b.y - a.y * b.x) > 0.1 * simd_length(a) * simd_length(b)
    }

    /// The node (ascending by length) seen nearest to `p`, and how far, pixels; nil when none is within `reach` pixels.
    static func nearest(_ p: SIMD2<Double>, in nodes: [LatticeNode], map c: SIMD2<Double>, reach: Double) -> (index: Int, distance: Double)? {
        let size = simd_length(c)
        // p carried back into the crystal's plane: c* p / |c|².
        let turned = SIMD2<Double>(c.x * p.x + c.y * p.y, c.x * p.y - c.y * p.x)
        let q = turned / (size * size)
        let radius = simd_length(q), within = reach / size
        var low = 0, high = nodes.count
        while low < high {
            let middle = (low + high) / 2
            if nodes[middle].length < radius - within { low = middle + 1 } else { high = middle }
        }
        var best: (index: Int, distance: Double)?
        var i = low
        while i < nodes.count, nodes[i].length <= radius + within {
            let d = simd_length(nodes[i].g - q)
            if d <= within, d < (best?.distance ?? .infinity) { best = (index: i, distance: d) }
            i += 1
        }
        return best.map { (index: $0.index, distance: $0.distance * size) }
    }

    /// The best hypothesis of every scale (within the relative tolerance), the best agreement first. `nets`: the zone's
    /// reflections and their mirror image.
    func distinctScales(nets: [[LatticeNode]]) -> [Answer] {
        guard let outermost = spots.last.map({ simd_length($0) }) else { return [] }
        var starts: [SIMD2<Double>] = []
        for s in spots where starts.allSatisfy({ Self.differInDirection($0, s) }) {
            starts.append(s)
            if starts.count == Self.seeds { break }
        }
        var all: [Answer] = []
        for (side, nodes) in nets.enumerated() {
            for start in starts {
                let radius = simd_length(start)
                for node in nodes where node.isKinematic && node.length * outermost / radius <= kMax * (1 + Self.relativeTolerance) {
                    // start = c · g, so c = g* · start / |g|².
                    var sums = Sums()
                    sums.add(node.g, start)
                    guard let map = sums.map, let found = hypothesis(from: map, startRadius: radius, nodes: nodes, isMirrored: side == 1) else { continue }
                    all.append(found)
                }
            }
        }
        // Equal agreement: the smaller residual, then the net that is not mirrored, then the smaller turn. Rounded, so that
        // symmetry equivalents, which differ in the last bits only, are ordered by the turn and not by rounding.
        struct Key { let agreement: Double, rms: Double, mirrored: Int, turn: Double, sign: Double }
        func key(_ a: Answer) -> Key {
            let turn = atan2(a.map.y, a.map.x)
            return Key(agreement: (a.agreement * 1e6).rounded(), rms: (a.rms * 1e6).rounded(), mirrored: a.isMirrored ? 1 : 0,
                       turn: (abs(turn) * 1e6).rounded(), sign: turn < 0 ? 1 : 0)
        }
        let ranked = all.map { (answer: $0, key: key($0)) }.sorted { a, b in
            if a.key.agreement != b.key.agreement { return a.key.agreement > b.key.agreement }
            if a.key.rms != b.key.rms { return a.key.rms < b.key.rms }
            if a.key.mirrored != b.key.mirrored { return a.key.mirrored < b.key.mirrored }
            if a.key.turn != b.key.turn { return a.key.turn < b.key.turn }
            return a.key.sign < b.key.sign
        }
        var distinct: [Answer] = []
        for (answer, _) in ranked where distinct.allSatisfy({ abs(answer.scale / $0.scale - 1) > Self.relativeTolerance }) {
            distinct.append(answer)
        }
        return distinct
    }

    /// The hypothesis that starts at `start` fitted to the net and scored; nil when it explains no two directions.
    private func hypothesis(from start: SIMD2<Double>, startRadius: Double, nodes: [LatticeNode], isMirrored: Bool) -> Answer? {
        // Outwards from the centre, the fit renewed at every spot: one spot fixes the scale to its own tolerance only, which
        // would miss a spot three times as far out.
        var map = start
        var sums = Sums()
        var fittedTo = startRadius
        for s in spots {
            let r = simd_length(s)
            let reach = Self.tolerance(r) + Self.tolerance(startRadius) * r / fittedTo
            guard let hit = Self.nearest(s, in: nodes, map: map, reach: reach) else { continue }
            sums.add(nodes[hit.index].g, s)
            if let next = sums.map { map = next }
            fittedTo = max(fittedTo, r)
        }
        // Then on the whole net at the tolerance alone.
        func matches() -> [(node: Int, spot: SIMD2<Double>, distance: Double)] {
            var out: [(node: Int, spot: SIMD2<Double>, distance: Double)] = []
            for s in spots {
                if let hit = Self.nearest(s, in: nodes, map: map, reach: Self.tolerance(simd_length(s))) {
                    out.append((node: hit.index, spot: s, distance: hit.distance))
                }
            }
            return out
        }
        for _ in 0 ..< 2 {
            var sums = Sums()
            for m in matches() { sums.add(nodes[m.node].g, m.spot) }
            guard let next = sums.map else { return nil }
            map = next
        }
        let found = matches()
        let hits = Set(found.map(\.node)).sorted()
        let foundNodes = hits.map { nodes[$0] }
        guard LinearScale.holdsTwoDirections(foundNodes.map(\.g)),
              let weakest = foundNodes.filter(\.isKinematic).map(\.intensity).min() else { return nil }

        // The predicted intensity a measured spot sits on, and what is missing: only a reflection at least as strong as the
        // weakest one matched, where a peak could have been recorded, up to the outermost spot, and with no equivalent (the
        // same |g| and |F|²) measured. Where one is, the crystal shows the family, and its other members are missing for a
        // reason that says nothing about the scale (a tilt, a mask, the detector's edge).
        let size = simd_length(map)
        // The innermost spot this net explains, not the innermost peak: a stray peak near the centre, or a direct beam further from
        // the origin than a peak's tolerance, says nothing about how far in a reflection could have been recorded.
        let innermostSpot = simd_length(found[0].spot), outermostSpot = simd_length(spots[spots.count - 1])
        let inside = innermostSpot - Self.tolerance(innermostSpot)
        let isHit = Set(hits)
        func hasMeasuredEquivalent(_ node: LatticeNode) -> Bool {
            foundNodes.contains { abs($0.length - node.length) <= 1e-9 * node.length && abs($0.intensity - node.intensity) <= 1e-6 * node.intensity }
        }
        var measured = 0.0, missingInside = 0.0, missingOutside = 0.0
        for (i, node) in nodes.enumerated() where node.isKinematic {
            if isHit.contains(i) { measured += node.intensity; continue }
            let r = node.length * size
            if r > outermostSpot * (1 + Self.relativeTolerance) { break }
            // Symmetry equivalents differ in the last bits.
            guard node.intensity >= weakest * (1 - 1e-9), r - Self.tolerance(r) > unobservedRadius, !hasMeasuredEquivalent(node) else { continue }
            if r < inside { missingInside += node.intensity } else { missingOutside += node.intensity }
        }
        let recall = Double(found.count) / Double(spots.count)
        func agreement(missing: Double) -> Double {
            let precision = measured / (measured + missing)
            let b2 = Self.recallWeight * Self.recallWeight
            return (1 + b2) * precision * recall / (b2 * precision + recall)
        }
        let squares = found.reduce(0.0) { $0 + $1.distance * $1.distance }
        return Answer(map: map, isMirrored: isMirrored, agreement: agreement(missing: missingInside + missingOutside),
                      agreementOutside: agreement(missing: missingOutside), agreementOfRecall: agreement(missing: 0),
                      rms: (squares / Double(found.count)).squareRoot(), nodes: foundNodes)
    }
}
