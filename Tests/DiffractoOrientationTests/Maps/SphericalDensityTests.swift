//
//  SphericalDensityTests.swift
//  `SphericalDensity` against SciPy's von Mises-Fisher density and orix's Laue groups, and `RandomDisorientation` against random pairs and Mackenzie's
//  distribution (DiffractoKit#309). Pins: tools/pins/orix/spherical-density-pins.py.
//

import DiffractoGeometry
@testable import DiffractoOrientation
import Foundation
import Testing

struct SphericalDensityTests {
    private struct Pins: Decodable {
        struct Case: Decodable {
            let symbol: String, sigma: Double, directions: [[Double]], weights: [Double], at: [[Double]], density: [Double]
        }
        let cases: [Case]
    }

    private static func pins() throws -> Pins {
        let url = URL(filePath: #filePath).deletingLastPathComponent().deletingLastPathComponent().appending(path: "Fixtures/spherical-density-pins.json")
        return try JSONDecoder().decode(Pins.self, from: Data(contentsOf: url))
    }

    private static func vectors(_ rows: [[Double]]) -> [SIMD3<Double>] { rows.map { SIMD3($0[0], $0[1], $0[2]) } }

    /// A direction `degrees` away from [001] towards azimuth `turn` degrees.
    private static func tilted(_ degrees: Double, _ turn: Double = 0) -> SIMD3<Double> {
        let t = degrees * .pi / 180, a = turn * .pi / 180
        return SIMD3(sin(t) * cos(a), sin(t) * sin(a), cos(t))
    }

    /// Each direction alone, so that no cell gathers two: the kernel and its sum over the group, to 1e-5 of the kernel's top. Once with every cell looked at
    /// and once with the search for near cells by ring and azimuth, which a figure of many cells takes.
    @Test func everyDirectionAloneIsSciPysKernel() throws {
        for pin in try Self.pins().cases {
            let group = try #require(PointGroup.named(pin.symbol))
            let at = Self.vectors(pin.at), directions = Self.vectors(pin.directions)
            var sum = [Double](repeating: 0, count: at.count)
            for (v, w) in zip(directions, pin.weights) {
                var alone = try SphericalDensity([v], group: group, sigma: pin.sigma)
                let one = alone.values(at: at)
                alone.few = 0
                for (searched, looked) in zip(alone.values(at: at), one) { #expect(searched == looked, "\(pin.symbol), σ \(pin.sigma)") }
                for k in sum.indices { sum[k] += w * one[k] }
            }
            let total = pin.weights.reduce(0, +), kappa = pow(180 / (.pi * pin.sigma), 2)
            for (ours, theirs) in zip(sum, pin.density) {
                // The kernels left out are below exp(-12) of the top, 2κ, and there are two dozen copies at most, both ends of each.
                #expect(abs(ours / total - theirs) <= 1e-10 * theirs + 2 * kappa * 1e-5, "\(pin.symbol), σ \(pin.sigma): \(ours / total) for \(theirs)")
            }
        }
    }

    /// Together, with cells: within 0.3 % of the density's largest value for these directions.
    @Test func gatheredDirectionsStayWithinThreeThousandthsOfTheTop() throws {
        for pin in try Self.pins().cases {
            let group = try #require(PointGroup.named(pin.symbol))
            let density = try SphericalDensity(Self.vectors(pin.directions), weights: pin.weights, group: group, sigma: pin.sigma)
            let top = try #require(pin.density.max())
            for (ours, theirs) in zip(density.values(at: Self.vectors(pin.at)), pin.density) {
                #expect(abs(ours - theirs) <= 3e-3 * top, "\(pin.symbol), σ \(pin.sigma): \(ours) for \(theirs), top \(top)")
            }
        }
    }

    /// Any spread of directions has the mean 1 over the sphere.
    @Test(arguments: [1, 2, 5, 15, 40, 90]) func theMeanOverTheSphereIsOne(sigma: Double) throws {
        let density = try SphericalDensity([Self.tilted(3), Self.tilted(50, 77), Self.tilted(89.9, 181)], weights: [1, 2, 0.5], sigma: sigma)
        let count = 60_000, golden = Double.pi * (3 - 5.0.squareRoot())
        let nodes = (0..<count).map { k -> SIMD3<Double> in
            let z = 1 - (2 * Double(k) + 1) / Double(count), r = (1 - z * z).squareRoot(), a = golden * Double(k)
            return SIMD3(r * cos(a), r * sin(a), z)
        }
        let mean = density.values(at: nodes).reduce(0, +) / Double(count)
        #expect(abs(mean - 1) < (sigma < 2 ? 5e-3 : 1e-3), "\(mean)")
    }

    /// What `PoleDensityFunction` cannot do: the same pole reads the same at the centre of the figure, on the way out and at its rim.
    @Test func aPoleReadsTheSameWhereverItLies() throws {
        let tops = try [0.0, 1, 5, 30, 60, 90].map { tilt in
            let pole = Self.tilted(tilt, 33)
            return try SphericalDensity([pole], sigma: 5).value(at: pole)
        }
        for top in tops { #expect(abs(top / tops[0] - 1) < 1e-9, "\(tops)") }
        // Twice κ times half of the weight: 1 / σ² with σ = 5° in radians.
        #expect(abs(tops[0] - pow(180 / (5 * .pi), 2)) < 1e-6)
    }

    @Test func bothEndsAndEveryCopyReadTheSame() throws {
        let density = try SphericalDensity([Self.tilted(20, 10), Self.tilted(40, 30)], group: PointGroup.o, sigma: 6)
        let at = Self.tilted(23, 14), value = density.value(at: at)
        #expect(value > 1)
        for element in PointGroup.oh.elements { #expect(abs(density.value(at: element * at) - value) < 1e-9 * value) }
        #expect(abs(density.value(at: at * -7) - value) < 1e-9 * value)
    }

    /// GaAs, GaN, a trigonal and an orthorhombic crystal without a centre: their Laue group counts, not the group alone.
    @Test(arguments: [("-43m", "m-3m"), ("6mm", "6/mmm"), ("3m", "-3m"), ("mm2", "mmm")]) func aGroupWithoutACentreCountsAsItsLaueGroup(name: String, laue: String) throws {
        let directions = [Self.tilted(20, 10), Self.tilted(55, 100)], at = Self.tilted(23, 14)
        let group = try #require(PointGroup.named(name)), full = try #require(PointGroup.named(laue))
        let value = try SphericalDensity(directions, group: group, sigma: 6).value(at: at)
        #expect(try value > 0.1 && abs(value - SphericalDensity(directions, group: full, sigma: 6).value(at: at)) < 1e-9 * value)
        // A direction and its copy by any element of the Laue group are one.
        let density = try SphericalDensity(directions, group: group, sigma: 6)
        for element in full.elements { #expect(abs(density.value(at: element * at) - value) < 1e-9 * value) }
    }

    @Test func aFigureOfAMapIsTheFigureOfItsPoles() throws {
        let turns = [Rotation(SIMD4(0.9, 0.1, 0.3, -0.2)), Rotation(SIMD4(0.2, 0.7, -0.4, 0.5)), Rotation(SIMD4(1, 0, 0, 0))]
        let orientations = Orientations(quaternions: turns.map(\.q), symmetry: PointGroup.o), poles = [SIMD3(1.0, 0, 0), SIMD3(0, 1.0, 0), SIMD3(0, 0, 1.0)]
        let at = [Self.tilted(0), Self.tilted(31, 200), Self.tilted(88, 5)]
        let figure = try PoleFigures.sphericalPoleFigure(orientations, poles: poles, sigma: 10)
        let same = try SphericalDensity(turns.flatMap { turn in poles.map { turn.inverse * $0 } }, sigma: 10)
        #expect(figure.values(at: at) == same.values(at: at))
        let inverse = try PoleFigures.sphericalInversePoleFigure(orientations, group: PointGroup.o, sigma: 10)
        let sameInverse = try SphericalDensity(turns.map { $0 * Vector3.z }, group: PointGroup.o, sigma: 10)
        for (a, b) in zip(inverse.values(at: at), sameInverse.values(at: at)) { #expect(abs(a / b - 1) < 1e-9) }
    }

    @Test func whatHasNoDirectionIsLeftOutOrNotANumber() throws {
        let pole = Self.tilted(12, 3)
        let clean = try SphericalDensity([pole], group: PointGroup.o)
        let mixed = try SphericalDensity([SIMD3(.nan, 0, 1), pole, .zero, SIMD3(0, .infinity, 0)], group: PointGroup.o)
        #expect(mixed.value(at: pole) == clean.value(at: pole))
        #expect(clean.value(at: .zero).isNaN && clean.value(at: SIMD3(0, .nan, 1)).isNaN)
        #expect(try SphericalDensity([]).value(at: pole) == 0)
        #expect(try SphericalDensity([pole], weights: [0]).value(at: pole) == 0)
        #expect(clean.values(at: []).isEmpty)
    }

    /// Weights count by their ratios and directions by where they point, up to the ends of a Double's range.
    @Test func hugeAndTinyWeightsAndLengthsReadTheSame() throws {
        let poles = [Self.tilted(12, 3), Self.tilted(15, 10)], at = Self.tilted(13, 5)
        let expected = try SphericalDensity(poles, weights: [1, 1]).value(at: at)
        #expect(expected > 50)
        for size in [1e308, 1e155, 1e-161, 1e-300] {
            #expect(try abs(SphericalDensity(poles, weights: [size, size]).value(at: at) / expected - 1) < 1e-9, "weight \(size)")
            let density = try SphericalDensity(poles.map { $0 * size }, weights: [1, 1], group: nil)
            #expect(abs(density.value(at: at * size) / expected - 1) < 1e-9, "length \(size)")
        }
    }

    /// A group given by its elements, turned away from orix's axes: m-3m by 45° about z.
    @Test func aGroupInOtherAxesCountsWhole() throws {
        let turn = Rotation(SIMD4(cos(Double.pi / 8), 0, 0, sin(Double.pi / 8)))
        let turned = PointGroup(name: nil, elements: PointGroup.oh.elements.map { turn * $0 * turn.inverse })
        let pole = Self.tilted(20, 10), at = Self.tilted(23, 14)
        let expected = try SphericalDensity([pole], group: PointGroup.oh, sigma: 6), density = try SphericalDensity([turn * pole], group: turned, sigma: 6)
        for element in turned.elements { #expect(abs(density.value(at: element * (turn * at)) / expected.value(at: at) - 1) < 1e-9) }
        #expect(abs(RandomDisorientation(turned).largest - RandomDisorientation(PointGroup.oh).largest) < 1e-9)
    }

    @Test func aWidthOrWeightItCannotUseIsRefused() throws {
        for sigma in [0, -5, 0.9, 91, .nan, .infinity] { #expect(throws: SphericalDensity.Refusal.self) { try SphericalDensity([Vector3.z], sigma: sigma) } }
        #expect(throws: SphericalDensity.Refusal.weights(1, directions: 2)) { try SphericalDensity([Vector3.z, Vector3.z], weights: [1]) }
        #expect(throws: SphericalDensity.Refusal.weight(-1)) { try SphericalDensity([Vector3.z], weights: [-1]) }
    }
}

struct RandomDisorientationTests {
    private struct Pins: Decodable {
        struct Random: Decodable {
            let symbol: String, pairs: Int, mean: Double, largest: Double, counts: [Int]
        }
        let random: [Random]
    }

    /// 200 000 random pairs per Laue group in bars of 5°: each bar within five standard deviations of a count, plus three pairs.
    @Test func theCurveIsThatOfRandomPairs() throws {
        let url = URL(filePath: #filePath).deletingLastPathComponent().deletingLastPathComponent().appending(path: "Fixtures/spherical-density-pins.json")
        for pin in try JSONDecoder().decode(Pins.self, from: Data(contentsOf: url)).random {
            let random = RandomDisorientation(try #require(PointGroup.named(pin.symbol)))
            for (bar, count) in pin.counts.enumerated() {
                let expected = Double(pin.pairs) * (random.share(below: Double(bar + 1) * 5) - random.share(below: Double(bar) * 5))
                #expect(abs(Double(count) - expected) <= 5 * expected.squareRoot() + 3, "\(pin.symbol), \(bar * 5)°: \(count) pairs for \(expected)")
            }
            #expect(random.largest >= pin.largest - 1e-6 && random.largest <= pin.largest + 1.5, "\(pin.symbol): \(random.largest) for \(pin.largest)")
            #expect(abs(Self.mean(random) - pin.mean) < 0.5, "\(pin.symbol): \(Self.mean(random)) for \(pin.mean)")
        }
    }

    private static func mean(_ random: RandomDisorientation) -> Double {
        // The mean of an angle is the integral of the share above it.
        (0..<18_000).reduce(0) { $0 + (1 - random.share(below: (Double($1) + 0.5) / 100)) / 100 }
    }

    /// Mackenzie 1958: mean 40.7°, median 42.3°, most frequent at 45°, largest 62.8°.
    @Test func cubicCrystalsFollowMackenzie() {
        let cubic = RandomDisorientation(.oh)
        #expect(abs(cubic.largest - 62.7994) < 1e-4)
        #expect(abs(Self.mean(cubic) - 40.736) < 0.01, "\(Self.mean(cubic))")
        #expect(abs(cubic.share(below: 42.34) - 0.5) < 5e-4, "\(cubic.share(below: 42.34))")
        // Up to 45° no turn ends the zone: 24 (1 - cos ω) / 180 per degree.
        #expect(abs(cubic.density(at: 44.99) - 24 * (1 - cos(44.99 * .pi / 180)) / 180) < 1e-12)
        #expect(cubic.density(at: 46) < cubic.density(at: 45) && cubic.density(at: 44) < cubic.density(at: 45))
        #expect(cubic.share(below: 0) == 0 && cubic.share(below: 63) == 1 && cubic.density(at: 63) == 0)
    }

    /// The zone's farthest corner: 2 atan √3 for mmm; the others from Morawiec & Field's zones.
    @Test(arguments: [("1", 180.0), ("2/m", 180), ("222", 120), ("422", 98.4211), ("32", 104.4775), ("622", 93.8411), ("23", 90), ("4/m", 180), ("6/m", 180), ("-3", 180)])
    func theLargestAngleOfEachGroup(name: String, angle: Double) throws {
        #expect(abs(RandomDisorientation(try #require(PointGroup.named(name))).largest - angle) < 1e-3)
    }

    @Test(arguments: [("-43m", "m-3m"), ("6mm", "6/mmm"), ("3m", "-3m"), ("mm2", "mmm")]) func aGroupWithoutACentreHasItsLaueGroupsCurve(name: String, laue: String) throws {
        let curve = RandomDisorientation(try #require(PointGroup.named(name))), full = RandomDisorientation(try #require(PointGroup.named(laue)))
        #expect(curve.largest == full.largest && curve.share(below: 40) == full.share(below: 40) && curve.density(at: 30) == full.density(at: 30))
    }

    @Test func theShareEndsAtOneWithoutAStep() throws {
        for name in ["1", "2/m", "222", "422", "32", "622", "23", "432"] {
            let random = RandomDisorientation(try #require(PointGroup.named(name)))
            #expect(abs(random.share(below: random.largest - 1e-6) - 1) < 1e-4, "\(name): \(random.share(below: random.largest - 1e-6))")
            #expect(random.share(below: .nan).isNaN && random.density(at: .nan).isNaN)
        }
        // Without symmetry every turn stands for itself: (1 - cos ω) / 180 per degree, 1/90 at the end of the axis.
        let none = RandomDisorientation(try #require(PointGroup.named("-1")))
        #expect(none.largest == 180 && abs(none.density(at: 180) - 1.0 / 90) < 1e-12 && none.density(at: 180.001) == 0)
    }
}
