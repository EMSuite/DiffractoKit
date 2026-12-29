//
//  StrongestByChance.swift
//  The strongest place of a figure, and how strong it gets when the same grains are turned at random (DiffractoKit#315).
//
//  With few grains a map without texture has strong places too: 48 grains of a public nickel scan reach 9.9 × random in 5 of 100 random turns. So a
//  strongest place says nothing by itself. The test here is a randomisation test (Fisher; for directions Mardia & Jupp, Directional Statistics, 2000):
//  turn every grain at random, draw the same figure with the same smoothing, keep its strongest place, repeat.
//
//  Turns are uniform over all rotations (Shoemake 1992, Graphics Gems III, 124) and act on the sample's side: a grain O, sample to crystal, becomes
//  O R⁻¹. Grains that turn together keep the turn between them, as twins do, which share poles.
//
//  THE STRONGEST PLACE is a peak between the nodes of any raster. The density f is a sum of w cosh(κ x·v), convex in x, and two facts follow:
//    * going from x to ∇f/|∇f| never makes f smaller, so repeating that climbs to a peak;
//    * at an angle r from a peak f is at least exp(-κ (1 - cos r)) of it, by Jensen's inequality.
//  So of nodes σ/2 apart, which leave no place farther than r = σ/√8 away, only those that reach 94 % of the best place found can lie beside a better peak.
//
//  Reference: tools/pins/orix/strongest-by-chance-pins.py, the same turns in NumPy with every direction by itself (docs/parity.md).
//

import DiffractoGeometry
import Foundation
import Synchronization

extension SphericalDensity {
    /// A direction and the density there.
    public struct Place: Sendable, Equatable {
        /// At length 1; for a pole figure one of the axis' two ends, for an inverse one any of the copies that the group makes equal.
        public let direction: SIMD3<Double>
        /// In multiples of a random distribution.
        public let density: Double
    }

    /// The strongest place, found between the nodes of any raster; nil without any directions.
    public func strongest() -> Place? {
        let nodes = PeakNodes(sigma: sigma, laue: laue)
        return strongest(nodes, densities: values(at: nodes.directions))
    }

    func strongest(_ nodes: PeakNodes, densities: [Double]) -> Place? {
        var best: Place?
        for k in densities.indices.sorted(by: { densities[$0] > densities[$1] }) where densities[k] > 0 {
            if let best, densities[k] < nodes.leastShare * best.density { break }
            let peak = climb(from: Place(direction: nodes.directions[k], density: densities[k]))
            if peak.density > best?.density ?? 0 { best = peak }
        }
        return best
    }

    private func climb(from start: Place) -> Place {
        var best = start, (_, gradient) = valueAndGradient(at: start.direction)
        for _ in 0..<200 {
            let next = Self.unit(gradient)
            guard next != .zero else { break }
            let (density, onward) = valueAndGradient(at: next), gain = density - best.density
            if gain > 0 { best = Place(direction: next, density: density) }
            guard gain > 1e-7 * density else { break }
            gradient = onward
        }
        return best
    }
}

/// Where the search for a density's strongest place starts: nodes over half of the sphere, or over a group's sector and just beyond it.
nonisolated struct PeakNodes: Sendable {
    let directions: [SIMD3<Double>]
    /// The share of a peak that the node next to it reaches at least.
    let leastShare: Double

    init(sigma: Double, laue: PointGroup?) {
        // A node stands for a patch at most `side` high and wide, so nothing in it is farther away than side / √2.
        let rings = Int((360 / sigma).rounded(.up)), side = .pi / Double(rings), reach = side / 2.0.squareRoot()
        // A hair less, for the kernels that are left out.
        leastShare = exp(-SphericalDensity.kappa(sigma: sigma) * (1 - cos(reach))) - 1e-3
        // Without a name a group may be given in other axes than orix's table, whose sector this is; both ends of an axis read the same in any group.
        let sector = laue.flatMap { $0.name == nil ? nil : $0.fundamentalSector.normals.map(Vector3.unit) } ?? [Vector3.z]
        var directions: [SIMD3<Double>] = []
        for ring in 0..<rings {
            let tilt = (Double(ring) + 0.5) * side
            // The ring's widest circle sets its number of nodes.
            let widest = sin(min(max(.pi / 2, Double(ring) * side), Double(ring + 1) * side)), count = max(Int((2 * .pi * widest / side).rounded(.up)), 1)
            for n in 0..<count {
                let turn = 2 * Double.pi * Double(n) / Double(count), node = SIMD3(sin(tilt) * cos(turn), sin(tilt) * sin(turn), cos(tilt))
                if sector.allSatisfy({ Vector3.dot($0, node) >= -sin(reach) }) { directions.append(node) }
            }
        }
        self.directions = directions
    }
}

/// How strong the strongest place of a figure is when the grains of a map are turned at random: what a measured one is compared with.
public nonisolated struct StrongestByChance: Sendable, Equatable {
    public enum Refusal: Swift.Error, Equatable, Sendable, CustomStringConvertible {
        case together(Int, grains: Int)
        case turns(Int)

        public var description: String {
            switch self {
            case .together(let n, let grains): "\(n) numbers say which of \(grains) grains turn together; there is one for each grain."
            case .turns(let n): "The grains are turned between 1 and \(StrongestByChance.mostTurns) times, not \(n)."
            }
        }
    }

    public static let mostTurns = 1_000_000

    /// The strongest density of every random turn, rising.
    public let densities: [Double]

    /// The density that at least this share of the turns stay at or below: 0.95 for the usual limit.
    public func limit(_ share: Double = 0.95) -> Double {
        guard !share.isNaN else { return .nan }
        let count = Double(densities.count)
        // A hair less, so that 0.95 of 1000, 950.0000000000001 in some products, is the 950th.
        return densities[Int(min(max((share * count - 1e-9).rounded(.up), 1), count)) - 1]
    }

    /// The share of turns whose strongest place is at least this dense: 0 to 1, NaN for NaN.
    public func share(atLeast density: Double) -> Double {
        density.isNaN ? .nan : Double(densities.count { $0 >= density }) / Double(densities.count)
    }
}

extension PoleFigures {
    /// A figure whose strongest place is asked for.
    public enum Figure: Sendable {
        /// A pole figure: the whole family's poles, `poles(family:lattice:group:)`.
        case poles([SIMD3<Double>])
        /// The inverse pole figure of a sample direction.
        case sampleDirection(SIMD3<Double>)
    }

    /// How strong each figure's strongest place is by chance: the map's own grains, turned at random `turns` times. A measured strongest place
    /// (`SphericalDensity.strongest()` at the same `sigma`) above the `limit()` is more than chance in 95 of 100 cases, for that one figure: with several
    /// looked at together it is more likely that one of them passes.
    ///
    /// - Parameters:
    ///   - grains: One mean orientation per grain, and the crystal's group.
    ///   - weights: One per grain, from 0 up, such as its map points; nil counts each once.
    ///   - together: One number per grain; grains with the same number turn as one, such as those joined by twin boundaries. nil turns each by itself.
    ///     Twins turned singly give too low a limit.
    ///   - seed: The same seed gives the same turns, on any number of cores.
    /// - Returns: One per figure, in their order.
    /// - Throws: `CancellationError` once the task is cancelled, a few turns later.
    @concurrent public static func strongestByChance(_ grains: Orientations, weights: [Double]? = nil, together: [Int]? = nil, figures: [Figure], sigma: Double = 5,
                                                     turns: Int = 1000, seed: UInt64 = 0) async throws -> [StrongestByChance] {
        let shares = try SphericalDensity.shares(weights, of: grains.count)
        if let together, together.count != grains.count { throw StrongestByChance.Refusal.together(together.count, grains: grains.count) }
        guard 1...StrongestByChance.mostTurns ~= turns else { throw StrongestByChance.Refusal.turns(turns) }
        // What turns as one, numbered in the order of its first grain, so that the numbers themselves do not matter.
        var numbers: [Int: Int] = [:]
        let bodies = (together ?? Array(0..<grains.count)).map { number in
            let body = numbers[number] ?? numbers.count
            numbers[number] = body
            return body
        }
        let turned = try figures.map { try TurnedFigure($0, grains: grains, shares: shares, bodies: bodies, sigma: sigma) }
        let count = numbers.count, cores = ProcessInfo.processInfo.activeProcessorCount
        let densities = Mutex([[Double]](repeating: [Double](repeating: 0, count: turns), count: figures.count))
        // A few turns for each core at a time: in between the task stops when it is cancelled, and lets others on.
        for first in stride(from: 0, to: turns, by: 4 * cores) {
            try Task.checkCancellation()
            DispatchQueue.concurrentPerform(iterations: min(4 * cores, turns - first)) { k in
                let rotations = RandomTurns.rotations(count, seed: seed, turn: first + k)
                let strongest = turned.map { $0.strongest(turnedBy: rotations) }
                densities.withLock { for (n, density) in strongest.enumerated() { $0[n][first + k] = density } }
            }
            await Task.yield()
        }
        return densities.withLock { $0.map { StrongestByChance(densities: $0.sorted()) } }
    }
}

/// A figure of a map's grains, drawn again for every turn.
private nonisolated struct TurnedFigure: Sendable {
    /// The poles in the sample, grain by grain; empty for an inverse pole figure.
    private let poles: [SIMD3<Double>]
    private let polesPerGrain: Int
    /// For an inverse pole figure, and what brings a sample direction into each crystal.
    private let sampleDirection: SIMD3<Double>?
    private let grains: [Rotation]
    private let shares: [Double]?
    private let bodies: [Int]
    private let laue: PointGroup?
    private let nodes: PeakNodes
    private let empty: SphericalDensity.Gathering
    private let sigma: Double

    init(_ figure: PoleFigures.Figure, grains: Orientations, shares: [Double]?, bodies: [Int], sigma: Double) throws {
        empty = try SphericalDensity.Gathering(sigma: sigma)
        self.grains = grains.quaternions.map { Rotation($0) }
        self.shares = shares
        self.bodies = bodies
        self.sigma = sigma
        switch figure {
        case .poles(let family):
            poles = PoleFigures.sampleDirections(grains, poles: family)
            polesPerGrain = family.count
            sampleDirection = nil
            laue = nil
        case .sampleDirection(let direction):
            poles = []
            polesPerGrain = 0
            sampleDirection = SphericalDensity.unit(direction)
            laue = grains.symmetry.laue
        }
        nodes = PeakNodes(sigma: sigma, laue: laue)
    }

    /// The strongest density once every body has its turn R: a pole p of the sample is at R p, and the sample direction d meets the crystal O at O R⁻¹ d.
    func strongest(turnedBy turns: [Rotation]) -> Double {
        var gathered = empty
        if let sampleDirection, let laue {
            let turned = turns.map { $0.inverse * sampleDirection }
            let directions = laue.projectToFundamentalSector(grains.indices.map { grains[$0] * turned[bodies[$0]] })
            for (n, v) in directions.enumerated() { gathered.add(v, weight: shares?[n] ?? 1) }
        } else {
            for n in grains.indices {
                let turn = turns[bodies[n]], share = shares?[n] ?? 1
                for k in 0..<polesPerGrain { gathered.add(turn * poles[n * polesPerGrain + k], weight: share) }
            }
        }
        let density = SphericalDensity(gathered, laue: laue, sigma: sigma)
        // One thread for each turn; the turns share the cores.
        return density.strongest(nodes, densities: nodes.directions.map { density.value(at: $0) })?.density ?? 0
    }
}

/// Rotations drawn from a seed, for each turn by itself, so that the order in which the cores take the turns does not matter.
nonisolated enum RandomTurns {
    static func rotations(_ count: Int, seed: UInt64, turn: Int) -> [Rotation] {
        var state = mixed(mixed(seed) &+ UInt64(turn))
        func uniform() -> Double {
            state &+= 0x9E37_79B9_7F4A_7C15
            return Double(mixed(state) >> 11) * 0x1p-53
        }
        return (0..<count).map { _ in
            let u = uniform(), a = 2 * Double.pi * uniform(), b = 2 * Double.pi * uniform()
            return Rotation(SIMD4((1 - u).squareRoot() * sin(a), (1 - u).squareRoot() * cos(a), u.squareRoot() * sin(b), u.squareRoot() * cos(b)))
        }
    }

    /// The output step of SplitMix64 (Steele, Lea & Flood 2014).
    static func mixed(_ x: UInt64) -> UInt64 {
        var z = x
        z = (z ^ (z >> 30)) &* 0xBF58_476D_1CE4_E5B9
        z = (z ^ (z >> 27)) &* 0x94D0_49BB_1331_11EB
        return z ^ (z >> 31)
    }
}
