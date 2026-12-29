//
//  StrongestByChance.swift
//  The strongest place of a figure, and how strong it gets when the same grains are turned at random (DiffractoKit#315).
//
//  With few grains a map without texture has strong places too: 48 grains of a public nickel scan, twins turned together, reach 9.9 × random in 5 of 100
//  random turns. So a strongest place says nothing by itself. The test here is a randomisation test (Fisher 1935, The Design of Experiments; for
//  directions Mardia & Jupp 2000, Directional Statistics): turn every grain at random, draw the same figure with the same smoothing, keep its strongest
//  place, repeat.
//
//  Turns are uniform over all rotations (Shoemake 1992, Graphics Gems III, 124) and act on the sample's side: a grain O, sample to crystal, becomes
//  O R⁻¹. Grains that turn together keep the turn between them, as twins do, which share poles.
//
//  THE STRONGEST PLACE is a peak between the nodes of any raster. The density f is a sum of w cosh(κ x·v), convex in x, and two facts follow:
//    * going from x to ∇f/|∇f| never makes f smaller, so repeating that climbs to a peak;
//    * at an angle r from a peak f is at least exp(-κ (1 - cos r)) of it, by Jensen's inequality.
//  So of nodes σ/2 apart, which leave no place farther than r = σ/√8 away, only those that reach 94 % of the best place found can lie beside a better
//  peak. In a figure without texture these are hundreds, most of them on the way up to the same few peaks, so only a node that no neighbour beats climbs.
//  Where a peak's own node has a denser neighbour on the way up to another peak, that other one is found; it is at most the same 6 % lower.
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
        let tops = densities.indices.filter { k in densities[k] > 0 && !nodes.neighbours(of: k).contains { densities[$0] > densities[k] } }
        for k in tops.sorted(by: { densities[$0] > densities[$1] }) {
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
    /// The nodes beside each, up to eight, -1 where there is none. One that is missing, over the rim or outside the sector, only makes one more node climb.
    private let beside: [SIMD8<Int32>]

    init(sigma: Double, laue: PointGroup?) {
        // A node stands for a patch at most `side` high and wide, so nothing in it is farther away than side / √2.
        let rings = Int((360 / sigma).rounded(.up)), side = .pi / Double(rings), reach = side / 2.0.squareRoot()
        // A hair less, for the kernels that are left out.
        leastShare = exp(-SphericalDensity.kappa(sigma: sigma) * (1 - cos(reach))) - 1e-3
        let sector = Self.sector(of: laue)
        var directions: [SIMD3<Double>] = [], numbers: [[Int32]] = []
        for ring in 0..<rings {
            let tilt = (Double(ring) + 0.5) * side
            // The ring's widest circle sets its number of nodes.
            let widest = sin(min(max(.pi / 2, Double(ring) * side), Double(ring + 1) * side)), count = max(Int((2 * .pi * widest / side).rounded(.up)), 1)
            numbers.append((0..<count).map { n in
                let turn = 2 * Double.pi * Double(n) / Double(count), node = SIMD3(sin(tilt) * cos(turn), sin(tilt) * sin(turn), cos(tilt))
                guard sector.allSatisfy({ Vector3.dot($0, node) >= -sin(reach) }) else { return -1 }
                directions.append(node)
                return Int32(directions.count - 1)
            })
        }
        var beside = [SIMD8<Int32>](repeating: SIMD8(repeating: -1), count: directions.count)
        for (ring, row) in numbers.enumerated() {
            for (n, node) in row.enumerated() where node >= 0 {
                var found: [Int32] = [row[(n + 1) % row.count], row[(n + row.count - 1) % row.count]]
                for other in [ring - 1, ring + 1] where numbers.indices.contains(other) {
                    let near = numbers[other], at = Int((Double(n) / Double(row.count) * Double(near.count)).rounded())
                    for step in -1...1 { found.append(near[(at + step + near.count) % near.count]) }
                }
                for (k, neighbour) in found.enumerated() where neighbour != node { beside[Int(node)][k] = neighbour }
            }
        }
        self.directions = directions
        self.beside = beside
    }

    func neighbours(of node: Int) -> [Int] {
        let near = beside[node]
        return near.indices.compactMap { near[$0] < 0 ? nil : Int(near[$0]) }
    }

    /// The edges of the group's sector, or the upper half of the sphere. The sectors are those of orix's table: a group that is not in it, or stands in
    /// other axes under the name of one that is, as the Laue group of 312 does, has none. Both ends of an axis read the same in any group.
    private static func sector(of laue: PointGroup?) -> [SIMD3<Double>] {
        guard let laue, let name = laue.name, PointGroup.named(name)?.tuples == laue.tuples else { return [Vector3.z] }
        return laue.fundamentalSector.normals.map(Vector3.unit)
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
    /// The same in the order of the turns, which are the same ones for every figure of a call.
    private let byTurn: [Double]

    init(byTurn: [Double]) {
        self.byTurn = byTurn
        densities = byTurn.sorted()
    }

    /// Several figures of one call looked at together: of every turn the strongest place in any of them. The strongest measured place of them all is
    /// compared with this limit; compared with its own figure's limit, one of several passes by chance more often.
    public static func ofAll(_ figures: [StrongestByChance]) -> StrongestByChance? {
        guard let first = figures.first, figures.allSatisfy({ $0.byTurn.count == first.byTurn.count }) else { return nil }
        return StrongestByChance(byTurn: first.byTurn.indices.map { turn in figures.reduce(0) { max($0, $1.byTurn[turn]) } })
    }

    /// The density that at least this share of the turns stay at or below: 0.95 for the usual limit.
    public func limit(_ share: Double = 0.95) -> Double {
        guard !share.isNaN else { return .nan }
        let count = Double(densities.count)
        // A hair less, so that 0.95 of 1000, 950.0000000000001 in some products, is the 950th.
        return densities[Int(min(max((share * count - 1e-9).rounded(.up), 1), count)) - 1]
    }

    /// The share of turns whose strongest place is at least this dense: 0 to 1, NaN for NaN. 0 of 1000 turns does not mean never: say below 1 in 1000.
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
    /// (`SphericalDensity.strongest()` at the same `sigma`) is compared with the `limit()`: a map without texture stays at or below it in about 95 of 100
    /// cases. That holds for one figure; for several looked at together take `StrongestByChance.ofAll(_:)`.
    ///
    /// The cost is that of `turns` figures. 1000 turns of a cubic pole figure of three poles took 3 s for 48 grains, one minute for 2,000 and four for 20,000
    /// at a `sigma` of 5° on four cores of a Linux machine, about twice that at 2°; an inverse one a third of it from 2,000 grains on. So give it grains, not
    /// map points.
    ///
    /// - Parameters:
    ///   - grains: One mean orientation per grain, and the crystal's group.
    ///   - weights: One per grain, from 0 up, such as its map points; nil counts each once.
    ///   - together: One number per grain; grains with the same number turn as one, such as those joined by twin boundaries. nil turns each by itself.
    ///     Twins turned singly give too low a limit.
    ///   - seed: The same seed gives the same turns, on any number of cores.
    /// - Returns: One per figure, in their order.
    /// - Throws: `CancellationError` once the task is cancelled, when the turns under way are done, one for each core.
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
        let densities = Mutex([[Double]](repeating: [Double](repeating: 0, count: turns), count: figures.count)), stopped = Atomic(false)
        try await withTaskCancellationHandler {
            // A few turns for each core at a time, to let other tasks on in between.
            for first in stride(from: 0, to: turns, by: 4 * cores) {
                try Task.checkCancellation()
                DispatchQueue.concurrentPerform(iterations: min(4 * cores, turns - first)) { k in
                    guard !stopped.load(ordering: .relaxed) else { return }
                    let rotations = RandomTurns.rotations(count, seed: seed, turn: first + k)
                    let strongest = turned.map { $0.strongest(turnedBy: rotations) }
                    densities.withLock { for (n, density) in strongest.enumerated() { $0[n][first + k] = density } }
                }
                await Task.yield()
            }
            // The last turns may have been left out.
            try Task.checkCancellation()
        } onCancel: {
            stopped.store(true, ordering: .relaxed)
        }
        return densities.withLock { $0.map { StrongestByChance(byTurn: $0) } }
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
