//  MatrixSpotDistortion.swift
//  The detector's distortion measured on a spot pattern (DiffractoKit#96).
//
//  A scan of one crystal has no ring to fit an ellipse to. With the matrix structure and its orientation per position known
//  (`MatrixOrientationField`), the matrix's predicted spots are the reference instead: the least-squares 2 × 2 matrix that
//  carries the predicted spots onto the measured vectors, over all positions, holds the detector's stretch, its axis and the
//  error of the scale.
//
//  Method: ordinary least squares of measured = A · predicted over the paired spots (the normal equations of a linear map
//  in the plane), with the pairs made twice: first against the predicted spots after the per-position in-plane fit
//  (`fittingInPlane`), then against the same spots carried by the first A, so that spots the stretch had moved out of reach
//  are paired too. A pair is mutual: the vector's nearest spot is that spot, and the spot's nearest vector is that vector, so a
//  precipitate disk beside a matrix disk is not paired as well (#282: counted too, they drew the fitted scale 0.55 % inwards
//  on the planted Al + beta'' scan). The stretch is read from A's singular value decomposition (Golub and Van Loan, Matrix Computations,
//  4th ed., section 2.4). No upstream function: py4DSTEM fits an ellipse to a ring (`fit_ellipse_1D`,
//  `fit_ellipse_amorphous_ring`), which a single-crystal pattern does not have.

import Foundation
import simd

/// The detector's distortion as fitted on the matrix's spots: measured vector = `affine` · predicted vector, in Å⁻¹, in the
/// detector's axes (x to the right, y down, as the peaks are given).
public struct MatrixSpotDistortion: Sendable, Equatable {
    /// The fitted linear map from predicted to measured vectors.
    public let affine: simd_double2x2
    /// Pairs of a predicted spot and a measured vector the fit used.
    public let pairCount: Int
    /// RMS distance of the measured vectors from the predicted spots carried by `affine`, Å⁻¹.
    public let residualInvAngstrom: Double
    /// The same without the stretch: from the predicted spots carried by the best rotation and scale alone, Å⁻¹.
    public let residualWithoutStretchInvAngstrom: Double

    /// The two singular values of `affine`, the larger first: how much a predicted length is stretched along the long and
    /// the short axis. Both 1 for a detector without distortion and with the right scale.
    public var principalScales: (long: Double, short: Double) {
        let s = Self.singularValues(affine)
        return (s.sigma1, s.sigma2)
    }

    /// Long axis over short axis, at least 1: 1.05 for a pattern stretched by 5 %.
    public var stretchRatio: Double { let s = principalScales; return s.short > 0 ? s.long / s.short : .infinity }

    /// The direction of the long axis in the detector's axes, radians in [0, π), from x towards y.
    public var stretchAxisRad: Double {
        let angle = Self.singularValues(affine).longAxisRad
        let folded = angle.truncatingRemainder(dividingBy: .pi)
        return folded < 0 ? folded + .pi : folded
    }

    /// The geometric mean of the two scales: the factor by which the Å⁻¹ per pixel in use is too small (above 1) or too
    /// large (below 1) for the matrix's lattice.
    public var meanScale: Double { let s = principalScales; return (s.long * s.short).squareRoot() }

    /// The map that takes the stretch out of a measured vector and leaves rotation and mean scale as they are:
    /// √(long · short) · S⁻¹, with S the symmetric stretch of `affine`'s polar decomposition on the measured side.
    public var removingStretch: simd_double2x2 {
        let s = Self.singularValues(affine)
        let c = cos(s.longAxisRad), sn = sin(s.longAxisRad)
        let u = simd_double2x2(columns: (SIMD2(c, sn), SIMD2(-sn, c)))
        let mean = (s.sigma1 * s.sigma2).squareRoot()
        let inverse = simd_double2x2(diagonal: SIMD2(mean / s.sigma1, mean / s.sigma2))
        return u * inverse * u.transpose
    }

    /// The map that takes the stretch and the scale error out of a measured vector and leaves the rotation: S⁻¹ of
    /// `affine`'s polar decomposition on the measured side. nil for a map that has none (a scale of 0).
    var removingStretchAndScale: simd_double2x2? {
        let s = principalScales
        guard s.short > 0, s.long.isFinite else { return nil }
        return (1 / meanScale) * removingStretch
    }

    /// Singular values of a 2 × 2 matrix and the direction of the first left singular vector (the long axis on the
    /// measured side), closed form.
    static func singularValues(_ m: simd_double2x2) -> (sigma1: Double, sigma2: Double, longAxisRad: Double) {
        // M Mᵀ is symmetric positive semidefinite; its eigenvalues are the squared singular values and its first
        // eigenvector the long axis on the measured side.
        let a = m * m.transpose
        let p = a[0][0], q = a[1][0], r = a[1][1]          // [[p, q], [q, r]]
        let half = (p + r) / 2, diff = (p - r) / 2
        let root = (diff * diff + q * q).squareRoot()
        let l1 = max(half + root, 0), l2 = max(half - root, 0)
        let angle = root > 0 ? 0.5 * atan2(2 * q, p - r) : 0
        return (l1.squareRoot(), l2.squareRoot(), angle)
    }
}

extension PhaseVectorMatcher {

    /// The detector's distortion from the matrix's spots, over a scan.
    ///
    /// At every position with a matrix orientation the matrix's predicted spots are laid on the measured vectors by the
    /// in-plane fit of the matrix removal, and every predicted spot is paired with its nearest usable measured vector when that
    /// vector has no nearer spot and lies within `pairRadiusInvAngstrom`: at most one vector per spot, so a precipitate's disk
    /// beside a matrix disk does not enter. LIMIT: it does enter where the matrix disk itself is missing, or where the
    /// distortion moved the matrix disk farther from its predicted place than the precipitate's lies. The stretch ratio, too, can
    /// then come out worse than with nearest pairing, when foreign disks sit beside every matrix spot and matrix disks are missing
    /// (a NumPy replica: 1.007 for a planted 1.05 with the disks 0.035 Å⁻¹ inwards). One linear map is fitted to all pairs, the pairs are made again against the
    /// predicted spots carried by that map, and it is fitted once more.
    ///
    /// - Parameters:
    ///   - scan: the peaks of every position, in detector pixels.
    ///   - field: the matrix orientation of every position (`matrixOrientations`), from the same scan.
    ///   - reflections: the matrix crystal's reflections (the list its template library was built from).
    ///   - pairRadiusInvAngstrom: how far a measured vector may be from a predicted spot to be paired with it. It has to
    ///     hold the distortion at the longest vectors: 0.06 Å⁻¹ holds a stretch of 8 % at 0.75 Å⁻¹.
    ///   - minimumPairs: fewer pairs give no fit.
    /// - Returns: nil when the scan and the field do not have the same number of positions, with fewer than
    ///   `minimumPairs` pairs, or when the paired spots do not span two directions (one row of spots fixes no stretch).
    public static func matrixSpotDistortion(scan: [[SIMD2<Double>]], field: MatrixOrientationField,
                                            reflections: [ACOMReflection],
                                            originX: Float, originY: Float, invAngstromPerPixel: Double,
                                            pairRadiusInvAngstrom: Double = 0.06,
                                            excitationSlabInvAngstrom: Double = matrixRemovalSlabInvAngstrom,
                                            directBeamRadiusInvAngstrom: Double = 0.15,
                                            maximumVectorInvAngstrom: Double = 0,
                                            minimumPairs: Int = 50) -> MatrixSpotDistortion? {
        guard scan.count == field.orientations.count, pairRadiusInvAngstrom > 0 else { return nil }
        // Per position: the usable measured vectors and the predicted spots after the in-plane fit.
        var positions: [(vectors: [SIMD2<Double>], spots: [SIMD2<Double>])] = []
        for (i, peaks) in scan.enumerated() {
            guard let orientation = field.orientations[i] else { continue }
            let spots = matrixSpots(reflections: reflections, orientation: orientation, excitationSlabInvAngstrom: excitationSlabInvAngstrom)
            let vectors = peaks.compactMap {
                experimentalVector(peak: $0, originX: originX, originY: originY, invAngstromPerPixel: invAngstromPerPixel,
                                   directBeamRadiusInvAngstrom: directBeamRadiusInvAngstrom, maximumVectorInvAngstrom: maximumVectorInvAngstrom)
            }
            guard spots.count >= 2, vectors.count >= 2 else { continue }
            let fitted = fittingInPlane(spots: spots, vectors: vectors, toleranceInvAngstrom: pairRadiusInvAngstrom / 3)
            positions.append((vectors, fitted.spots))
        }
        // The mutual nearest pairs of measured vectors and predicted spots, the spots carried by `carry` for the pairing.
        func mutualPairs(carry: simd_double2x2) -> [(u: SIMD2<Double>, s: SIMD2<Double>, distance: Double)] {
            var out: [(u: SIMD2<Double>, s: SIMD2<Double>, distance: Double)] = []
            for position in positions {
                let carried = position.spots.map { carry * $0 }
                var nearestVector = [Int](repeating: -1, count: carried.count)
                var vectorDistance = [Double](repeating: .infinity, count: carried.count)
                var nearestSpot = [Int](repeating: -1, count: position.vectors.count)
                for (i, u) in position.vectors.enumerated() {
                    var best = Double.infinity
                    for (k, c) in carried.enumerated() {
                        let d = simd_length(u - c)
                        if d < best { best = d; nearestSpot[i] = k }
                        if d < vectorDistance[k] { vectorDistance[k] = d; nearestVector[k] = i }
                    }
                }
                for (i, k) in nearestSpot.enumerated() where k >= 0 && nearestVector[k] == i && vectorDistance[k] <= pairRadiusInvAngstrom {
                    out.append((u: position.vectors[i], s: position.spots[k], distance: vectorDistance[k]))
                }
            }
            return out
        }
        // Normal equations of measured = A · predicted over the pairs.
        func fit(carry: simd_double2x2) -> simd_double2x2? {
            var us = simd_double2x2(0), ss = simd_double2x2(0)
            let paired = mutualPairs(carry: carry)
            for pair in paired {
                us = us + simd_double2x2(columns: (pair.u * pair.s.x, pair.u * pair.s.y))      // u sᵀ
                ss = ss + simd_double2x2(columns: (pair.s * pair.s.x, pair.s * pair.s.y))      // s sᵀ
            }
            let pairs = paired.count
            guard pairs >= max(2, minimumPairs) else { return nil }
            // Two directions: s sᵀ summed must be well conditioned (the smaller eigenvalue at least 1 % of the larger).
            let eigen = MatrixSpotDistortion.singularValues(ss)
            guard eigen.sigma1 > 0, eigen.sigma2 >= 0.01 * eigen.sigma1 else { return nil }
            return us * ss.inverse
        }
        guard let first = fit(carry: matrix_identity_double2x2), let affine = fit(carry: first) else { return nil }
        // Residuals over the final pairs: with the affine, and with the best rotation and scale alone (a similarity:
        // measured ≈ k R predicted, least squares in closed form).
        var sum = 0.0, sumSimilarity = 0.0
        var dot = 0.0, cross = 0.0, norm = 0.0
        let paired = mutualPairs(carry: affine)
        let pairs = paired.count
        for pair in paired {
            sum += pair.distance * pair.distance
            dot += pair.s.x * pair.u.x + pair.s.y * pair.u.y
            cross += pair.s.x * pair.u.y - pair.s.y * pair.u.x
            norm += simd_length_squared(pair.s)
        }
        guard pairs >= max(2, minimumPairs), norm > 0 else { return nil }
        let a = dot / norm, b = cross / norm                       // k cos, k sin
        for pair in paired {
            let carried = SIMD2(a * pair.s.x - b * pair.s.y, b * pair.s.x + a * pair.s.y)
            sumSimilarity += simd_length_squared(pair.u - carried)
        }
        return MatrixSpotDistortion(affine: affine, pairCount: pairs,
                                    residualInvAngstrom: (sum / Double(pairs)).squareRoot(),
                                    residualWithoutStretchInvAngstrom: (sumSimilarity / Double(pairs)).squareRoot())
    }
}

/// Detector positions with a measured distortion taken out about the pattern centre.
struct PeakCorrection: Sendable {
    let matrix: simd_double2x2
    let origin: SIMD2<Double>

    /// nil for a distortion that cannot be inverted.
    init?(_ distortion: MatrixSpotDistortion, originX: Float, originY: Float) {
        guard let matrix = distortion.removingStretchAndScale else { return nil }
        self.matrix = matrix
        origin = SIMD2(Double(originX), Double(originY))
    }

    func corrected(_ peak: SIMD2<Double>) -> SIMD2<Double> { origin + matrix * (peak - origin) }
}
