//
//  StrongestByChanceTests.swift
//  The strongest place of a figure and what it is by chance (DiffractoKit#315), against every single direction in NumPy.
//  Pins: tools/pins/orix/strongest-by-chance-pins.py.
//

import DiffractoGeometry
@testable import DiffractoOrientation
import Foundation
import Testing

struct StrongestByChanceTests {
    private struct Pins: Decodable {
        struct Case: Decodable {
            let name: String, symbol: String, sigma: Double, quaternions: [[Double]], weights: [Double], together: [Int], strongest: [Double]
            let poles: [[Double]]?, direction: [Double]?
        }
        let cases: [Case], seed: UInt64, turns: Int
    }

    private static let cube = [SIMD3(1.0, 0, 0), SIMD3(0, 1.0, 0), SIMD3(0, 0, 1.0)]

    /// Grains turned at random, cubic unless another group is given.
    private static func grains(_ count: Int, seed: UInt64, group: PointGroup = .oh) -> Orientations {
        Orientations(quaternions: RandomTurns.rotations(count, seed: seed, turn: 0).map(\.q), symmetry: group)
    }

    /// The same turns and the same strongest places as NumPy and SciPy find, to 0.5 %: the cells gather what lies close together.
    @Test func everyTurnsStrongestPlaceIsNumPys() async throws {
        let url = URL(filePath: #filePath).deletingLastPathComponent().deletingLastPathComponent().appending(path: "Fixtures/strongest-by-chance-pins.json")
        let pins = try JSONDecoder().decode(Pins.self, from: Data(contentsOf: url))
        for pin in pins.cases {
            let grains = Orientations(quaternions: pin.quaternions.map { SIMD4($0[0], $0[1], $0[2], $0[3]) }, symmetry: try #require(PointGroup.named(pin.symbol)))
            let figure: PoleFigures.Figure = pin.direction.map { .sampleDirection(SIMD3($0[0], $0[1], $0[2])) } ?? .poles((pin.poles ?? []).map { SIMD3($0[0], $0[1], $0[2]) })
            let chance = try await PoleFigures.strongestByChance(grains, weights: pin.weights, together: pin.together, figures: [figure], sigma: pin.sigma,
                                                                 turns: pins.turns, seed: pins.seed)[0]
            for (ours, theirs) in zip(chance.densities, pin.strongest) { #expect(abs(ours / theirs - 1) < 5e-3, "\(pin.name): \(ours) for \(theirs)") }
        }
    }

    /// Never below the best node of a fine raster but for the 1e-4 before which the climb may end on a flat figure, and at most what that raster can miss above it.
    @Test(arguments: [2.0, 5, 15, 60]) func theStrongestPlaceLiesBetweenTheNodes(sigma: Double) throws {
        for (seed, group) in [PointGroup.oh, PointGroup.d6h, PointGroup.ci, nil].enumerated() {
            let directions = RandomTurns.rotations(60, seed: UInt64(seed), turn: 1).map { $0 * Vector3.z }
            let density = try SphericalDensity(directions, group: group, sigma: sigma), place = try #require(density.strongest())
            #expect(abs(density.value(at: place.direction) / place.density - 1) < 1e-12 && abs(RotationConversions.norm(place.direction) - 1) < 1e-12)
            // Nodes σ/10 apart miss a peak by σ/14, so by 0.3 % at most.
            let step = max(sigma / 10, 0.5) * .pi / 180, count = Int(4 * Double.pi / (step * step)), golden = Double.pi * (3 - 5.0.squareRoot())
            let best = try #require(density.values(at: (0..<count).map { k in
                let z = 1 - (2 * Double(k) + 1) / Double(count), r = (1 - z * z).squareRoot(), a = golden * Double(k)
                return SIMD3(r * cos(a), r * sin(a), z)
            }).max())
            #expect(place.density >= best * (1 - 1e-4) && place.density < best * (sigma < 5 ? 1.05 : 1.006), "\(place.density) for \(best)")
        }
        // Flat, with many peaks of nearly the same height.
        let flat = try SphericalDensity(RandomTurns.rotations(3000, seed: 9, turn: 0).map { $0 * Vector3.z }, sigma: sigma), top = try #require(flat.strongest())
        let nodes = PeakNodes(sigma: max(sigma / 4, 1), laue: nil)
        #expect(try top.density >= #require(flat.values(at: nodes.directions).max()) * (1 - 1e-4), "\(top.density)")
        #expect(try SphericalDensity([]).strongest() == nil)
        #expect(try SphericalDensity([Vector3.z], weights: [0]).strongest() == nil)
    }

    /// A single pole is strongest where it lies, on a node or not, also at a corner of the sector and with a group in other axes than orix's. Narrow, so
    /// that its copies do not reach each other.
    @Test func aSinglePolesPlaceIsThePole() throws {
        let quarter = Rotation(SIMD4(cos(Double.pi / 8), 0, 0, sin(Double.pi / 8)))
        let turned = PointGroup(name: nil, elements: PointGroup.oh.elements.map { quarter * $0 * quarter.inverse })
        for pole in [SIMD3(0.0, 0, 1), SIMD3(1, 1, 1), SIMD3(1, 1, 0), SIMD3(3, 1, -7), SIMD3(-1, 0, 0.5)] {
            for group in [nil, PointGroup.oh, turned] {
                let density = try SphericalDensity([pole], group: group, sigma: 2), place = try #require(density.strongest())
                #expect(abs(place.density / density.value(at: pole) - 1) < 1e-6, "\(pole)")
                let copies = group?.elements ?? [.identity]
                let nearest = copies.map { abs(Vector3.dot($0 * Vector3.unit(pole), place.direction)) }.max() ?? 0
                #expect(nearest > 1 - 1e-9, "\(pole): \(place.direction)")
            }
        }
    }

    /// One pole in every group of the table, and in the Laue group of m, which has no name. The Laue groups of 211, m11 and 312 have the name of one that
    /// stands in other axes; its sector and the copies of that would leave out half of the sphere.
    @Test func aPoleIsFoundInEveryGroup() throws {
        for (n, group) in PointGroup.groups.enumerated() {
            for pole in RandomTurns.rotations(25, seed: UInt64(n), turn: 2).map({ $0 * Vector3.z }) + [SIMD3(0.306, 0.611, 0.730)] {
                let density = try SphericalDensity([pole], group: group, sigma: 3)
                let found = try #require(density.strongest(), "\(group): nothing for \(pole)").density
                #expect(found >= density.value(at: pole) * (1 - 1e-6), "\(group), \(pole): \(found)")
            }
        }
    }

    /// The figures an app measures, of grains turned by hand and weighted, have the strongest places that the test gives for these turns.
    @Test func theMeasuredFigureIsReadAsTheTurnedOnesAre() async throws {
        for group in [PointGroup.oh, PointGroup.d6h, PointGroup.d3d] {
            let grains = Self.grains(24, seed: 6, group: group), weights = (0..<24).map { Double(1 + $0 * $0 % 17) }, bodies = (0..<24).map { $0 / 2 }
            let chance = try await PoleFigures.strongestByChance(grains, weights: weights, together: bodies, figures: [.poles(Self.cube), .sampleDirection(Vector3.x)],
                                                                 sigma: 8, turns: 12, seed: 4)
            var poles: [Double] = [], directions: [Double] = []
            for turn in 0..<12 {
                let turns = RandomTurns.rotations(12, seed: 4, turn: turn)
                let turned = Orientations(quaternions: grains.quaternions.enumerated().map { (Rotation($1) * turns[bodies[$0]].inverse).q }, symmetry: group)
                poles.append(try #require(PoleFigures.sphericalPoleFigure(turned, poles: Self.cube, weights: weights, sigma: 8).strongest()).density)
                directions.append(try #require(PoleFigures.sphericalInversePoleFigure(turned, sampleDirection: Vector3.x, group: group, weights: weights, sigma: 8).strongest()).density)
            }
            for (ours, byHand) in zip(chance[0].densities + chance[1].densities, poles.sorted() + directions.sorted()) {
                #expect(abs(ours / byHand - 1) < 1e-9, "\(group): \(ours) for \(byHand)")
            }
            // Together: turn by turn the stronger of the two.
            #expect(try zip(#require(StrongestByChance.ofAll(chance)).densities, zip(poles, directions).map { max($0, $1) }.sorted()).allSatisfy { abs($0 / $1 - 1) < 1e-9 })
        }
    }

    /// 100 maps of 30 grains without texture: about 95 stay below their own limit.
    @Test func aMapWithoutTextureStaysBelowItsLimitInNineteenOfTwenty() async throws {
        var above = 0
        for trial in 0..<100 {
            let grains = Self.grains(30, seed: UInt64(1000 + trial))
            let measured = try #require(PoleFigures.sphericalPoleFigure(grains, poles: Self.cube, sigma: 10).strongest()).density
            let chance = try await PoleFigures.strongestByChance(grains, figures: [.poles(Self.cube)], sigma: 10, turns: 200, seed: UInt64(trial))[0]
            if measured > chance.limit() { above += 1 }
        }
        // 5 expected; 99.9 % of such experiments lie from 0 to 12.
        #expect(1...12 ~= above, "\(above) of 100")
    }

    /// The same number of grains within 5° of the cube: far above it, in the pole figure and in the inverse one.
    @Test func aCubeTextureIsAboveIt() async throws {
        let tilts = (0..<30).map { n in Rotation(SIMD4(1, 0.04 * sin(Double(n)), 0.04 * cos(1.7 * Double(n)), 0.04 * sin(2.3 * Double(n) + 1))) }
        let grains = Orientations(quaternions: tilts.map { $0.q / RotationConversions.norm($0.q) }, symmetry: PointGroup.oh)
        let chance = try await PoleFigures.strongestByChance(grains, figures: [.poles(Self.cube), .sampleDirection(Vector3.z)], sigma: 10, turns: 200)
        let figure = try #require(PoleFigures.sphericalPoleFigure(grains, poles: Self.cube, sigma: 10).strongest()).density
        let inverse = try #require(PoleFigures.sphericalInversePoleFigure(grains, group: PointGroup.oh, sigma: 10).strongest()).density
        #expect(figure > 1.5 * chance[0].limit() && chance[0].share(atLeast: figure) == 0, "\(figure) for \(chance[0].limit())")
        #expect(inverse > 1.5 * chance[1].limit() && chance[1].share(atLeast: inverse) == 0, "\(inverse) for \(chance[1].limit())")
    }

    /// Twins share a {111} pole, so pairs that turn together reach a higher density by chance than the same grains turned singly.
    @Test func twinsThatTurnTogetherRaiseTheLimit() async throws {
        let half = Double.pi / 6, twin = Rotation(SIMD4(cos(half), sin(half) / 3.0.squareRoot(), sin(half) / 3.0.squareRoot(), sin(half) / 3.0.squareRoot()))
        let parents = RandomTurns.rotations(24, seed: 5, turn: 0)
        let grains = Orientations(quaternions: parents.flatMap { [$0.q, (twin * $0).q] }, symmetry: PointGroup.oh)
        let octahedron: [PoleFigures.Figure] = [.poles([SIMD3(1, 1, 1), SIMD3(-1, 1, 1), SIMD3(1, -1, 1), SIMD3(1, 1, -1)].map(Vector3.unit))]
        let together = try await PoleFigures.strongestByChance(grains, together: (0..<48).map { $0 / 2 }, figures: octahedron, turns: 400)[0]
        let singly = try await PoleFigures.strongestByChance(grains, figures: octahedron, turns: 400)[0]
        #expect(together.limit() > 1.15 * singly.limit(), "\(together.limit()) for \(singly.limit())")
    }

    /// The turns belong to the seed: not to the numbers that name what turns together, nor to the other figures.
    @Test func theSameSeedGivesTheSameTurns() async throws {
        let grains = Self.grains(20, seed: 3), bodies = (0..<20).map { $0 / 2 }
        let one = try await PoleFigures.strongestByChance(grains, together: bodies, figures: [.poles(Self.cube)], turns: 60, seed: 8)
        let other = try await PoleFigures.strongestByChance(grains, together: bodies.map { 100 - 3 * $0 }, figures: [.sampleDirection(Vector3.z), .poles(Self.cube)], turns: 60, seed: 8)
        #expect(one[0] == other[1])
        #expect(try await PoleFigures.strongestByChance(grains, together: bodies, figures: [.poles(Self.cube)], turns: 60, seed: 9) != one)
        #expect(try await PoleFigures.strongestByChance(grains, figures: [], turns: 5).isEmpty)
    }

    /// Uniform: of the turn between two of them a share (ω - sin ω) / π lies below ω, and no axis is preferred.
    @Test func theTurnsAreUniform() {
        let turns = (0..<200).flatMap { RandomTurns.rotations(100, seed: 1, turn: $0) }
        for (q, w) in zip(turns, turns.dropFirst()) { #expect(abs(RotationConversions.norm(q.q) - 1) < 1e-12 && q != w) }
        for degrees in [30.0, 60, 90, 120, 150] {
            let omega = degrees * .pi / 180, expected = 20_000 * (omega - sin(omega)) / .pi
            let count = Double(turns.count { 2 * acos(min(abs($0.q[0]), 1)) < omega })
            #expect(abs(count - expected) < 4 * expected.squareRoot(), "\(degrees)°: \(count) for \(expected)")
        }
        let mean = turns.reduce(SIMD3<Double>.zero) { $0 + $1 * Vector3.x } / 20_000
        #expect(RotationConversions.norm(mean) < 0.02, "\(mean)")
    }

    @Test func aLimitIsOneOfTheTurnsAndAShareCountsThem() {
        let chance = StrongestByChance(byTurn: (1...1000).map(Double.init))
        #expect(chance.limit() == 950 && chance.limit(0.99) == 990 && chance.limit(1) == 1000 && chance.limit(0) == 1 && chance.limit(.nan).isNaN)
        #expect(StrongestByChance(byTurn: (1...100).map(Double.init)).limit() == 95 && StrongestByChance(byTurn: [7]).limit() == 7)
        #expect(StrongestByChance.ofAll([]) == nil && StrongestByChance.ofAll([chance, StrongestByChance(byTurn: [7])]) == nil)
        #expect(chance.share(atLeast: 951) == 0.05 && chance.share(atLeast: 0) == 1 && chance.share(atLeast: 1001) == 0 && chance.share(atLeast: .nan).isNaN)
    }

    @Test func whatItCannotUseIsRefusedAndWhatIsEmptyReadsZero() async throws {
        let grains = Self.grains(3, seed: 1), figures: [PoleFigures.Figure] = [.poles(Self.cube)]
        await #expect(throws: StrongestByChance.Refusal.together(2, grains: 3)) { try await PoleFigures.strongestByChance(grains, together: [1, 2], figures: figures) }
        for turns in [0, -1, StrongestByChance.mostTurns + 1] {
            await #expect(throws: StrongestByChance.Refusal.turns(turns)) { try await PoleFigures.strongestByChance(grains, figures: figures, turns: turns) }
        }
        await #expect(throws: SphericalDensity.Refusal.weights(1, directions: 3)) { try await PoleFigures.strongestByChance(grains, weights: [1], figures: figures) }
        await #expect(throws: SphericalDensity.Refusal.self) { try await PoleFigures.strongestByChance(grains, figures: figures, sigma: 0) }
        let none = try await PoleFigures.strongestByChance(Self.grains(0, seed: 1), figures: [.poles(Self.cube), .sampleDirection(.zero)], turns: 3)
        #expect(none.map(\.densities) == [[0, 0, 0], [0, 0, 0]])
    }

    @Test func aCancelledTaskStops() async throws {
        let grains = Self.grains(2000, seed: 1)
        let task = Task { try await PoleFigures.strongestByChance(grains, figures: [.poles(Self.cube)], sigma: 2, turns: 1_000_000) }
        try await Task.sleep(for: .milliseconds(200))
        task.cancel()
        await #expect(throws: CancellationError.self) { try await task.value }
    }
}
