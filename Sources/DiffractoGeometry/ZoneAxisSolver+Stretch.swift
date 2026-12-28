//
//  ZoneAxisSolver+Stretch.swift
//  Role: the detector's stretch (elliptical distortion) measured on ONE spot pattern of a known structure, with no ring. The
//        projector lenses stretch a pattern along one axis by a few percent; a ring standard shows it as an ellipse
//        (py4DSTEM's `fit_ellipse_1D`), a single crystal's spots show it as a lattice whose lengths and angles are off by more
//        than the solver's tolerance, so `solve` explains nothing or something wrong.
//
//  Method (lattice-vector pairs, as `solve`, with the metric left free by one stretch):
//    1. Every pair of the shortest measured directions picks reflection pairs (g_a, g_b) whose lengths match within the scale window plus
//       half the stretch limit and whose angle matches within the limit. The pair fixes the linear map A that carries the plane
//       of g_a and g_b onto the pattern exactly.
//    2. A is fitted again by least squares on every spot within the solver's tolerance of a reflection of that plane, three times.
//       Its singular values are the stretch: their ratio must stay within the limit, their geometric mean within the scale window.
//    3. The stretch is taken out of the measured spots (the geometric mean of the lengths kept) and the orientation is scored on
//       them as `solve` scores (`fit`: F_β of recall and precision, at the solver's own tolerance).
//  A linear map carries any plane lattice onto any other, so positions alone cannot tell two zones apart whose lattices differ by less
//  than the limit, however many spots there are ([100] and [001] of a tetragonal cell near cubic): every such zone comes back with
//  the stretch it needs, and `PatternOrientation.index(spots:intensities:stretchLimit:)` ranks them with the intensities, once the spots as
//  measured explain too little. No Python function does this (py4DSTEM and pyxem calibrate the ellipse on a ring); the pins are
//  py4DSTEM-planted patterns under a known stretch (docs/parity.md P62).
//

import Foundation
import simd
import DiffractoCore

/// A stretch of a pattern by the detector (the microscope's elliptical distortion): lengths along the long axis are `ratio` times
/// those across it, the geometric mean of the two kept.
public struct PatternStretch: Sendable, Equatable {
    /// Long axis over short axis, at least 1: 1.05 for a pattern stretched by 5 %.
    public let ratio: Double
    /// The direction of the long axis in the pattern plane, radians in [0, π), from x towards y.
    public let axisRad: Double

    /// Traps on a ratio under 1 or a value that is not finite: give the long axis and the ratio along it.
    package init(ratio: Double, axisRad: Double) {
        precondition(ratio >= 1 && ratio.isFinite && axisRad.isFinite, "a stretch is a finite ratio of at least 1")
        self.ratio = ratio
        self.axisRad = axisRad
    }

    /// The map that puts the stretch on a spot of the undistorted pattern.
    public var applying: simd_double2x2 { Self.symmetric(along: ratio.squareRoot(), across: 1 / ratio.squareRoot(), axis: axisRad) }
    /// The map that takes the stretch out of a measured spot.
    public var removing: simd_double2x2 { Self.symmetric(along: 1 / ratio.squareRoot(), across: ratio.squareRoot(), axis: axisRad) }

    private static func symmetric(along: Double, across: Double, axis: Double) -> simd_double2x2 {
        let c = cos(axis), s = sin(axis), off = (along - across) * c * s
        return simd_double2x2(columns: (SIMD2(along * c * c + across * s * s, off), SIMD2(off, along * s * s + across * c * c)))
    }

    /// The stretch of a linear map from undistorted to measured vectors: its singular values and the long axis on the measured side.
    /// Nil when the map flattens the plane.
    static func of(_ map: simd_double2x2) -> (stretch: PatternStretch, long: Double, short: Double)? {
        let a = map.columns.0, b = map.columns.1
        // map · mapᵀ = [[p, r], [r, q]]: its eigenvalues are the squared singular values.
        let p = a.x * a.x + b.x * b.x, q = a.y * a.y + b.y * b.y, r = a.x * a.y + b.x * b.y
        let half = 0.5 * (p + q), spread = (0.25 * (p - q) * (p - q) + r * r).squareRoot()
        let long = (half + spread).squareRoot(), short = max(half - spread, 0).squareRoot()
        guard short > 0, (long / short).isFinite else { return nil }
        let angle = 0.5 * atan2(2 * r, p - q), axis = angle < 0 ? angle + .pi : angle
        return (PatternStretch(ratio: max(long / short, 1), axisRad: axis < .pi ? axis : 0), long, short)
    }
}

/// One zone axis that explains a pattern once a stretch is taken out of it.
package struct StretchedZone: Sendable {
    package let stretch: PatternStretch
    package let orientation: CrystalOrientation
    package let scale: Double
    /// F_β of the spots with the stretch taken out (`ZoneAxisCandidate.agreement`).
    package let agreement: Double
}

extension ZoneAxisSolver {

    /// The fewest spots a stretch is measured on: a stretch and an orientation have four numbers, two spots fix them.
    static let stretchSpots = 6
    /// How many of the shortest measured directions pair up.
    static let stretchSeeds = 6
    /// How many maps, those that explain the most spots first, are scored as orientations.
    static let stretchScored = 100
    /// The largest stretch looked for. Projector distortions are a few percent; past this nearly every pair of reflections matches every pair of spots.
    package static let largestStretch = 0.2

    /// The zone axes that explain `spots` (Å⁻¹, as `solve` takes them) once a stretch of at most `limit` (0.08: 8 %; held to `largestStretch`)
    /// is taken out, the best agreement first: at most `count`, more than 1° apart, within `margin` of the best agreement. Empty when none
    /// explains `stretchSpots` spots. Several say that the positions leave the choice open.
    package func stretchedZones(of spots: [SIMD2<Double>], limit: Double, count: Int = 8, margin: Double = 0.1) -> [StretchedZone] {
        let q = spots.filter { $0.x.isFinite && $0.y.isFinite && simd_length($0) > 0 }
        guard q.count >= Self.stretchSpots, limit.isFinite, limit > 0 else { return [] }
        let limit = min(limit, Self.largestStretch)
        let qn = q.map { simd_length($0) }
        var seeds: [Int] = []
        for i in q.indices.sorted(by: { qn[$0] < qn[$1] }) where seeds.count < Self.stretchSeeds {
            let u = q[i] / qn[i]
            if seeds.allSatisfy({ abs(u.x * q[$0].y - u.y * q[$0].x) / qn[$0] > 0.1 }) { seeds.append(i) }
        }
        let radius = qn.map { max(settings.tolerance * $0, settings.floor) }

        var maps: [PlaneMap] = []
        for (n, i) in seeds.enumerated() {
            for k in seeds[(n + 1)...] {
                for (a, b, handed) in stretchedPairs(q[i], q[k], limit: limit) {
                    if let map = planeMap(a, b, handed: handed, onto: (q[i], q[k]), spots: q, radius: radius, limit: limit) { maps.append(map) }
                }
            }
        }
        // The most spots first, then the closest; equal ones keep their order.
        let ranked = maps.enumerated().sorted { a, b in
            if a.element.matched != b.element.matched { return a.element.matched > b.element.matched }
            return a.element.rms != b.element.rms ? a.element.rms < b.element.rms : a.offset < b.offset
        }.map(\.element)
        let zones = ranked.prefix(Self.stretchScored).compactMap { zone(of: $0, spots: q) }
            .enumerated().sorted { a, b in
                a.element.agreement != b.element.agreement ? a.element.agreement > b.element.agreement : a.offset < b.offset
            }.map(\.element)
        guard let best = zones.first else { return [] }
        var out: [StretchedZone] = []
        for z in zones where out.count < count && z.agreement >= best.agreement - margin {
            if out.allSatisfy({ angle(between: $0.orientation, and: z.orientation) > Double.pi / 180 }) { out.append(z) }
        }
        return out
    }

    /// The plane of two reflections, its axes in the crystal frame (their cross product is the beam's), and the linear map from
    /// it onto the pattern.
    private struct PlaneMap {
        var map: simd_double2x2
        let x: SIMD3<Double>
        let y: SIMD3<Double>
        var matched: Int
        var rms: Double
    }

    /// The reflection pairs a measured pair can be under the scale window and a stretch of `limit`: indices of g_a (one per symmetry
    /// orbit) and g_b, and the side of g_a that q_k lies on (±1).
    private func stretchedPairs(_ qi: SIMD2<Double>, _ qk: SIMD2<Double>, limit: Double) -> [(Int, Int, Double)] {
        let ni = simd_length(qi), nk = simd_length(qk)
        let sine = (qi.x * qk.y - qi.y * qk.x) / (ni * nk)
        guard abs(sine) >= 0.25 else { return [] }
        let angle = acos(min(1, max(-1, simd_dot(qi, qk) / (ni * nk))))
        let window = settings.scaleWindow + limit / 2
        let wi = window + max(settings.tolerance, settings.floor / ni), wk = window + max(settings.tolerance, settings.floor / nk)
        let second = g.indices.filter { abs(gLength[$0] / nk - 1) <= wk }
        var out: [(Int, Int, Double)] = []
        for a in g.indices where canonical[a] && abs(gLength[a] / ni - 1) <= wi {
            for b in second {
                let cosine = min(1, max(-1, simd_dot(g[a], g[b]) / (gLength[a] * gLength[b])))
                if abs(acos(cosine) - angle) <= limit + 2 * settings.tolerance { out.append((a, b, sine < 0 ? -1 : 1)) }
            }
        }
        return out
    }

    /// The map of the plane of g_a and g_b onto the pattern, from the pair and then from every spot it explains; nil when its stretch or
    /// its scale leaves the limits, or under `stretchSpots` spots lie on it.
    private func planeMap(_ a: Int, _ b: Int, handed: Double, onto pair: (SIMD2<Double>, SIMD2<Double>), spots q: [SIMD2<Double>],
                          radius: [Double], limit: Double) -> PlaneMap? {
        let low = 1 - settings.scaleWindow - 0.005, high = 1 + settings.scaleWindow + 0.005
        func isInside(_ map: simd_double2x2, slack: Double) -> Bool {
            guard let s = PatternStretch.of(map) else { return false }
            let mean = (s.long * s.short).squareRoot()
            return s.stretch.ratio <= 1 + limit + slack && mean >= low - slack && mean <= high + slack
        }
        let x = g[a] / gLength[a]
        let across = g[b] - simd_dot(g[b], x) * x
        let height = simd_length(across)
        guard height > 1e-9 else { return nil }
        let y = handed / height * across
        // On the plane's axes g_a is (|g_a|, 0) and g_b is (g_b·x, ±height): the inverse of that matrix in closed form.
        let bx = simd_dot(g[b], x), by = handed * height
        let first = pair.0 / gLength[a]
        var out = PlaneMap(map: simd_double2x2(columns: (first, (pair.1 - bx * first) / by)), x: x, y: y, matched: 0, rms: 0)
        // The seeds carry their own error: a looser gate until every spot has had its say.
        guard isInside(out.map, slack: 0.02) else { return nil }
        let beam = simd_cross(x, y)
        let plane = g.indices.filter { abs(simd_dot(g[$0], beam)) < 1e-3 * gLength[$0] }.map { SIMD2(simd_dot(g[$0], x), simd_dot(g[$0], y)) }
        let rounds = 3
        for round in 0...rounds {
            let reach = round == 0 ? 2.0 : 1.0
            let image = plane.map { out.map * $0 }
            var xx = 0.0, xy = 0.0, yy = 0.0, qx = SIMD2(0.0, 0.0), qy = SIMD2(0.0, 0.0), squares = 0.0
            out.matched = 0
            for t in q.indices {
                var nearest = Double.infinity, at = 0
                for (j, p) in image.enumerated() {
                    let d = simd_distance(p, q[t])
                    if d < nearest { nearest = d; at = j }
                }
                guard nearest <= reach * radius[t] else { continue }
                let p = plane[at]
                out.matched += 1
                squares += nearest * nearest
                xx += p.x * p.x; xy += p.x * p.y; yy += p.y * p.y
                qx += p.x * q[t]; qy += p.y * q[t]
            }
            guard out.matched >= Self.stretchSpots else { return nil }
            out.rms = (squares / Double(out.matched)).squareRoot()
            if round == rounds { break }
            let determinant = xx * yy - xy * xy
            guard determinant > 1e-9 * xx * yy else { return nil }     // one row of spots fixes no map
            out.map = simd_double2x2(columns: ((yy * qx - xy * qy) / determinant, (xx * qy - xy * qx) / determinant))
        }
        return isInside(out.map, slack: 0) ? out : nil
    }

    /// The plane's zone axis fitted (`fit`) to the spots once the map's stretch is taken out of them.
    private func zone(of plane: PlaneMap, spots q: [SIMD2<Double>]) -> StretchedZone? {
        guard let stretch = PatternStretch.of(plane.map)?.stretch else { return nil }
        let undo = stretch.removing
        // What is left of the map is a turn times the mean scale; its rows give the lab x and y in the crystal frame.
        let c0 = undo * plane.map.columns.0, c1 = undo * plane.map.columns.1
        let scale = abs(c0.x * c1.y - c0.y * c1.x).squareRoot()
        guard scale > 0 else { return nil }
        let x = simd_normalize(c0.x * plane.x + c1.x * plane.y)
        let along = c0.y * plane.x + c1.y * plane.y
        let y = simd_normalize(along - simd_dot(along, x) * x)
        guard let orientation = try? CrystalOrientation(matrix: simd_double3x3(columns: (x, y, simd_cross(x, y)))),
              let f = fit(orientation, scale: scale, spots: q.map { undo * $0 }) else { return nil }
        return StretchedZone(stretch: stretch, orientation: f.orientation, scale: f.scale, agreement: f.agreement)
    }
}
