//
//  SphericalDensity.swift
//  The density of poles or crystal directions, smoothed on the sphere, in multiples of a random distribution (DiffractoKit#309).
//
//  Each direction is spread by the von Mises-Fisher kernel, the normal distribution of the sphere (Fisher 1953, Proc. R. Soc. A 217, 295):
//
//      f(x) = 1 / (W |G|) Σ_i w_i Σ_{g ∈ G} κ exp(κ x·g v_i) / sinh κ,   κ = 1 / σ²,
//
//  over the directions v_i with their weights w_i (W their sum) and the elements G of a Laue group, whose inversion counts both ends of an axis;
//  a pole figure has G = {1, -1}. The kernel's mean over the sphere is 1, so a sample without texture is 1 everywhere. MTEX smooths pole
//  figures on the sphere too, with another kernel.
//
//  WHY BESIDE `PoleDensityFunction`: orix 0.15.0, which that type follows, smooths counts over bins of azimuth and of the cosine of the tilt. Next to
//  the pole of the projection an azimuth bin is far less than a degree and the first tilt bin is 8.5° high, so a pole there is thinned out: the
//  {100} pole of a cube texture of 5° spread reads 4.7 in the centre and 26 at the rim, where both are 22 here. Nor is orix's σ this one: 53° from
//  the centre its 1° bins are as wide as high, but 0.8° on the sphere, so its σ of 5 bins is 4° here, and the peaks there are higher.
//
//  A big map costs no more than a sphere full of cells: directions are gathered in cells an eighth of σ wide, each with its weight and mean
//  direction. What is lost of their spread inside a cell raises a sharp peak by about 0.1 %, and by 0.4 % at most. Kernel values below 1e-5 of the kernel's top are left out.
//
//  Reference: scipy's `scipy.stats.vonmises_fisher`, tools/pins/orix/spherical-density-pins.py (docs/parity.md).
//

import DiffractoGeometry
import Foundation
import Synchronization

/// The density of a set of axes at any direction of the sphere, in multiples of a random distribution.
public nonisolated struct SphericalDensity: Sendable {
    public enum Refusal: Swift.Error, Equatable, Sendable, CustomStringConvertible {
        case sigma(Double)
        case weights(Int, directions: Int)
        case weight(Double)

        public var description: String {
            switch self {
            case .sigma(let s):
                "The smoothing of a texture is between \(SphericalDensity.sigmaRange.lowerBound)° and \(SphericalDensity.sigmaRange.upperBound)°, not \(s)°."
            case .weights(let n, let directions): "\(n) weights were given for \(directions) directions."
            case .weight(let w): "A direction's weight is a finite number from 0 up, not \(w)."
            }
        }
    }

    /// The widths σ a density can have, degrees.
    public static let sigmaRange = 1.0...90.0

    /// The kernel's width σ in degrees; for a narrow one the standard deviation along each of the two directions on the sphere.
    public let sigma: Double
    /// The Laue group whose copies of every direction count too; nil when only both ends of each axis do.
    public let laue: PointGroup?

    /// The gathered directions and all their copies, upper ends, ring by ring from the pole of z and by azimuth inside a ring; w is the weight.
    private let cells: [SIMD4<Double>]
    private let azimuths: [Double]
    /// Where each ring's cells start, and one more for the end.
    private let ringStarts: [Int]
    private let ringHeight: Double
    private let kappa: Double
    /// The kernel's top over the summed weight, half for each end of an axis.
    private let scale: Double

    /// - Parameters:
    ///   - directions: Poles in the sample, or a sample direction in the crystals. Any length; either end of an axis. One that is zero or not
    ///     finite has no direction and is left out.
    ///   - weights: One per direction, from 0 up; nil counts each once.
    ///   - group: For an inverse pole figure, the crystal's point group; its Laue group is applied. nil for a pole figure, whose poles are the whole family.
    ///   - sigma: The kernel's width in degrees, within `sigmaRange`.
    public init(_ directions: [SIMD3<Double>], weights: [Double]? = nil, group: PointGroup? = nil, sigma: Double = 5) throws {
        let shares = try Self.shares(weights, of: directions.count)
        var gathered = try Gathering(sigma: sigma)
        let laue = group?.laue, units = directions.map(Self.unit)
        // Copies of one direction gather in one cell when they are first taken to the sector.
        for (n, v) in (laue?.projectToFundamentalSector(units) ?? units).enumerated() { gathered.add(v, weight: shares?[n] ?? 1) }
        self.init(gathered, laue: laue, sigma: sigma)
    }

    static func kappa(sigma: Double) -> Double {
        let radians = sigma * .pi / 180
        return 1 / (radians * radians)
    }

    /// The weights over the largest of them: only their ratios count, and so no sum or square of them leaves the range of a Double.
    static func shares(_ weights: [Double]?, of count: Int) throws -> [Double]? {
        guard let weights else { return nil }
        guard weights.count == count else { throw Refusal.weights(weights.count, directions: count) }
        if let bad = weights.first(where: { !($0 >= 0 && $0.isFinite) }) { throw Refusal.weight(bad) }
        let top = weights.max() ?? 0
        return top > 0 ? weights.map { $0 / top } : weights
    }

    init(_ gathered: Gathering, laue: PointGroup?, sigma: Double) {
        self.sigma = sigma
        self.laue = laue
        kappa = Self.kappa(sigma: sigma)
        ringHeight = gathered.ringHeight
        // Not `properSubgroup`, which knows only the groups of orix's table, in its axes.
        let turns = laue?.elements.filter { !$0.improper } ?? [.identity]
        var rings = [[SIMD4<Double>]](repeating: [], count: gathered.rings), weight = 0.0
        for sum in gathered.sums where sum.w > 0 {
            weight += sum.w
            let v = Self.unit(SIMD3(sum.x, sum.y, sum.z))
            for turn in turns {
                let copy = turn * v, end = copy.z < 0 ? -copy : copy
                rings[gathered.ring(of: end)].append(SIMD4(end, sum.w))
            }
        }
        var cells: [SIMD4<Double>] = [], azimuths: [Double] = [], starts = [0]
        for ring in rings {
            let sorted = ring.map { (azimuth: atan2($0.y, $0.x), cell: $0) }.sorted { $0.azimuth < $1.azimuth }
            cells += sorted.map(\.cell)
            azimuths += sorted.map(\.azimuth)
            starts.append(cells.count)
        }
        self.cells = cells
        self.azimuths = azimuths
        ringStarts = starts
        // κ exp(κ c) / sinh κ is 2κ exp(κ (c - 1)) / (1 - exp(-2κ)); each end of an axis has half of the weight.
        scale = weight > 0 ? kappa / (1 - exp(-2 * kappa)) / (weight * Double(turns.count)) : 0
    }

    /// The density at a direction of any length, the same at both its ends; 0 without any directions, and NaN where the direction is zero or not finite.
    public func value(at direction: SIMD3<Double>) -> Double {
        let x = Self.unit(direction)
        return x == .zero ? .nan : scale * (kernels(at: x).w + kernels(at: -x).w)
    }

    /// The density at the unit direction `x` and, but for its length, its gradient there.
    func valueAndGradient(at x: SIMD3<Double>) -> (value: Double, gradient: SIMD3<Double>) {
        let near = kernels(at: x), far = kernels(at: -x)
        return (scale * (near.w + far.w), SIMD3(near.x - far.x, near.y - far.y, near.z - far.z))
    }

    /// The direction at length 1, whatever its length; zero when it is zero or not finite.
    static func unit(_ v: SIMD3<Double>) -> SIMD3<Double> {
        let longest = max(abs(v.x), abs(v.y), abs(v.z)), sum = v.x + v.y + v.z
        guard longest > 0, longest.isFinite, !sum.isNaN else { return .zero }
        return Vector3.unit(v / longest)
    }

    /// `value(at:)` of many directions, on all cores: the nodes of a figure's raster. Each costs the few thousand cells in its reach, at any σ. Nodes a
    /// quarter of σ apart draw a smooth figure: about 13 000 for a pole figure at σ 5°. A plain loop, fast enough for one figure; Accelerate and Metal have
    /// not been tried.
    public func values(at directions: [SIMD3<Double>]) -> [Double] {
        let bands = max(1, min(directions.count, ProcessInfo.processInfo.activeProcessorCount * 8))
        let per = (directions.count + bands - 1) / bands
        let parts = Mutex([[Double]](repeating: [], count: bands))
        DispatchQueue.concurrentPerform(iterations: bands) { band in
            let low = min(band * per, directions.count), high = min(low + per, directions.count)
            let part = directions[low..<high].map { value(at: $0) }
            parts.withLock { $0[band] = part }
        }
        return parts.withLock { $0.flatMap(\.self) }
    }

    /// The largest exponent κ (1 - cos) that counts: exp(-12) is 6e-6, and as large a share of the kernel lies beyond.
    static let reach = 12.0

    /// Fewer cells than this are all looked at: finding the near ones by ring and azimuth takes longer. A test sets it to try both ways.
    var few = 1000

    /// Σ w exp(κ (x·v - 1)) over the cells v within reach of the unit vector `x`, found by ring and azimuth; and in x, y and z the same sum of the cells' directions.
    private func kernels(at x: SIMD3<Double>) -> SIMD4<Double> {
        let least = 1 - Self.reach / kappa
        var sum = SIMD4<Double>.zero
        func add(_ range: Range<Int>) {
            for k in range {
                let cell = cells[k]
                let cosine = x.x * cell.x + x.y * cell.y + x.z * cell.z
                if cosine > least { sum += SIMD4(cell.x, cell.y, cell.z, 1) * (cell.w * exp(kappa * (cosine - 1))) }
            }
        }
        guard cells.count >= few else { add(cells.indices); return sum }
        let radius = least > -1 ? acos(least) : Double.pi
        let tilt = acos(min(max(x.z, -1), 1)), azimuth = atan2(x.y, x.x), rings = ringStarts.count - 1
        let first = max(Int((tilt - radius) / ringHeight), 0), last = min(Int((tilt + radius) / ringHeight), rings - 1)
        guard first <= last else { return sum }
        for ring in first...last where ringStarts[ring] < ringStarts[ring + 1] {
            let all = ringStarts[ring]..<ringStarts[ring + 1]
            // cos(radius) = cos t cos θ + sin t sin θ cos Δφ: the widest Δφ over the ring's tilts θ.
            guard let half = Self.halfWindow(tilt: tilt, from: Double(ring) * ringHeight, to: Double(ring + 1) * ringHeight, radius: radius) else { add(all); continue }
            let left = azimuth - half, right = azimuth + half
            if left < -.pi {
                add(all.lowerBound..<index(after: right, in: all))
                add(index(from: left + 2 * .pi, in: all)..<all.upperBound)
            } else if right > .pi {
                add(all.lowerBound..<index(after: right - 2 * .pi, in: all))
                add(index(from: left, in: all)..<all.upperBound)
            } else {
                add(index(from: left, in: all)..<index(after: right, in: all))
            }
        }
        return sum
    }

    /// Half the azimuth window in which a direction of tilt `from`...`to` can lie within `radius` of one of tilt `tilt`; nil for all azimuths.
    static func halfWindow(tilt: Double, from low: Double, to high: Double, radius: Double) -> Double? {
        // Within a circle that holds a pole of z every azimuth occurs. Otherwise the radius is below 90°, and it is widest at sin Δφ = sin radius / sin tilt.
        guard tilt - radius > 0, tilt + radius < .pi, low > 0, high < .pi else { return nil }
        let theta = min(max(acos(cos(tilt) / cos(radius)), low), high)
        let cosine = (cos(radius) - cos(tilt) * cos(theta)) / (sin(tilt) * sin(theta))
        return cosine <= -1 ? nil : acos(min(cosine, 1)) + 1e-9
    }

    /// The first cell of `range` at or after `azimuth`.
    private func index(from azimuth: Double, in range: Range<Int>) -> Int {
        var low = range.lowerBound, high = range.upperBound
        while low < high {
            let middle = (low + high) / 2
            if azimuths[middle] < azimuth { low = middle + 1 } else { high = middle }
        }
        return low
    }

    /// The first cell of `range` after `azimuth`.
    private func index(after azimuth: Double, in range: Range<Int>) -> Int {
        var low = range.lowerBound, high = range.upperBound
        while low < high {
            let middle = (low + high) / 2
            if azimuths[middle] <= azimuth { low = middle + 1 } else { high = middle }
        }
        return low
    }

    /// Directions summed up in cells of the upper hemisphere as they are made, so that a map's poles need not be held.
    struct Gathering {
        let ringHeight: Double
        let sizes: [Int]
        let starts: [Int]
        /// Weighted sum of the unit directions, and the weight.
        var sums: [SIMD4<Double>]

        var rings: Int { sizes.count }

        init(sigma: Double) throws {
            guard SphericalDensity.sigmaRange.contains(sigma) else { throw Refusal.sigma(sigma) }
            let cell = min(sigma / 8, 4) * .pi / 180
            let rings = Int((.pi / 2 / cell).rounded(.up))
            ringHeight = .pi / 2 / Double(rings)
            let height = ringHeight
            sizes = (0..<rings).map { ring in max(Int((2 * Double.pi * sin((Double(ring) + 0.5) * height) / cell).rounded(.up)), 1) }
            starts = sizes.reduce(into: [0]) { $0.append($0[$0.count - 1] + $1) }
            sums = [SIMD4<Double>](repeating: .zero, count: starts[rings])
        }

        /// The ring of a unit direction's tilt from z, 90° included in the last.
        func ring(of v: SIMD3<Double>) -> Int { min(Int(acos(min(v.z, 1)) / ringHeight), rings - 1) }

        mutating func add(_ direction: SIMD3<Double>, weight: Double = 1) {
            let length = Vector3.dot(direction, direction).squareRoot()
            guard length > 0, length.isFinite, weight > 0 else { return }
            let v = (direction.z < 0 ? -direction : direction) / length
            let ring = ring(of: v), size = sizes[ring]
            let turn = (atan2(v.y, v.x) + .pi) / (2 * .pi)
            sums[starts[ring] + min(Int(turn * Double(size)), size - 1)] += SIMD4(v * weight, weight)
        }
    }
}

extension PoleFigures {
    /// The pole figure of one family, smoothed on the sphere: `poles` is the whole family (`poles(family:lattice:group:)`), turned into the
    /// sample by every orientation. Read it at any direction of the sample.
    ///
    /// - Parameter weights: One per orientation, from 0 up, such as the map points of a grain given by its mean; nil counts each once.
    public static func sphericalPoleFigure(_ orientations: Orientations, poles: [SIMD3<Double>], weights: [Double]? = nil, sigma: Double = 5) throws -> SphericalDensity {
        let shares = try SphericalDensity.shares(weights, of: orientations.count)
        var gathered = try SphericalDensity.Gathering(sigma: sigma)
        for (n, q) in orientations.quaternions.enumerated() {
            let inverse = Rotation(q).inverse
            for p in poles { gathered.add(inverse * p, weight: shares?[n] ?? 1) }
        }
        return SphericalDensity(gathered, laue: nil, sigma: sigma)
    }

    /// The inverse pole figure of one sample direction, smoothed on the sphere. Read it at any direction of the crystal; the copies of `group`'s Laue
    /// group read the same, so its sector shows all of it.
    ///
    /// - Parameter weights: One per orientation, from 0 up, such as the map points of a grain given by its mean; nil counts each once.
    public static func sphericalInversePoleFigure(_ orientations: Orientations, sampleDirection: SIMD3<Double> = Vector3.z, group: PointGroup,
                                                  weights: [Double]? = nil, sigma: Double = 5) throws -> SphericalDensity {
        try SphericalDensity(crystalDirections(orientations, sampleDirection: sampleDirection), weights: weights, group: group, sigma: sigma)
    }
}
