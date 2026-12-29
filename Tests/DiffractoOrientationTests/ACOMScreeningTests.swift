//
//  ACOMScreeningTests.swift
//  Role: the screen that spares `ACOMMatcher` the templates that cannot win (ACOMScreening.swift) moves no number: every match
//        equals, bit for bit, the match that computes every template, and the bound it rests on holds template by template.
//

import Foundation
import Testing
import simd
import DiffractoCore
import DiffractoOrientation

@Suite struct ACOMScreeningTests {
    struct Library: Sendable, CustomTestStringConvertible {
        let testDescription: String
        let laue: LaueClass
        let settings: ACOMTemplateSettings
        /// The cell the reflections come from, as the lengths along x, y and z.
        var cell = SIMD3<Double>(4, 4, 4)
    }

    /// The default route, what each setting can do to the harmonics (no blur: none is negligible; a curved sphere: the odd ones
    /// count; other lengths and ring counts) and a low symmetry.
    static let libraries: [Library] = [
        Library(testDescription: "default", laue: .mThreeBarM, settings: ACOMTemplateSettings(zoneAxisCount: 200)),
        Library(testDescription: "orthorhombic", laue: .mmm, settings: ACOMTemplateSettings(zoneAxisCount: 200), cell: SIMD3(4, 5.1, 9.7)),
        Library(testDescription: "curved", laue: .mThreeBarM,
                settings: ACOMTemplateSettings(zoneAxisCount: 60, excitation: .py4DSTEM(wavelengthAngstrom: 0.0251))),
        Library(testDescription: "no blur, no kernel", laue: .mThreeBarM,
                settings: ACOMTemplateSettings(zoneAxisCount: 60, azimuthalBlurBins: 0, radialKernel: 0)),
        Library(testDescription: "wide blur, 256 bins", laue: .mmm,
                settings: ACOMTemplateSettings(nRadial: 20, nAzimuthal: 256, zoneAxisCount: 60, azimuthalBlurBins: 6), cell: SIMD3(4, 5.1, 9.7)),
        Library(testDescription: "16 bins", laue: .mThreeBarM, settings: ACOMTemplateSettings(nRadial: 9, nAzimuthal: 16, zoneAxisCount: 40)),
        Library(testDescription: "4 bins, never screened", laue: .mThreeBarM, settings: ACOMTemplateSettings(nAzimuthal: 4, zoneAxisCount: 20)),
    ]
    static let kMax = 1.2, scale = 0.011
    static let origin: Float = 127.5

    static func generate(_ l: Library) throws -> ACOMTemplateLibrary {
        var reflections: [ACOMReflection] = []
        for h in -9...9 { for k in -9...9 { for l0 in -12...12 where (h, k, l0) != (0, 0, 0) {
            let g = SIMD3(Double(h), Double(k), Double(l0)) / l.cell
            if simd_length(g) <= kMax { reflections.append(ACOMReflection(g: g, intensity: exp(-3 * simd_length_squared(g)))) }
        } } }
        return try ACOMTemplateLibrary.generate(reflections: reflections, kMax: kMax, laueClass: l.laue, settings: l.settings)
    }

    /// Patterns of every kind a scan holds: a template as it is (its ties with itself turned by half a turn included), turned,
    /// mirrored, with disks moved, missing and added, two overlapping, strays alone, and two disks.
    static func patterns(_ lib: ACOMTemplateLibrary) -> [[ACOMPeak]] {
        var random = SystemlessRandom(state: 7)
        func pixels(_ t: Int, turn: Double, mirrored: Bool = false, jitter: Double = 0, kept: Double = 1) -> [ACOMPeak] {
            lib.templateSpots[t].compactMap { s in
                guard random.unit() < kept else { return nil }
                let a = Double(s.azimuth) * (mirrored ? -1 : 1) + turn, r = Double(s.radius) / scale
                return ACOMPeak(x: origin + Float(r * cos(a) + jitter * (random.unit() - 0.5)),
                                y: origin + Float(r * sin(a) + jitter * (random.unit() - 0.5)), intensity: 1)
            }
        }
        func strays(_ n: Int) -> [ACOMPeak] {
            (0..<n).map { _ in ACOMPeak(x: origin + Float(180 * (random.unit() - 0.5)), y: origin + Float(180 * (random.unit() - 0.5)), intensity: 1) }
        }
        var out: [[ACOMPeak]] = []
        for k in 0..<12 {
            let t = (k * 17) % lib.count, u = (k * 29 + 5) % lib.count
            out.append(pixels(t, turn: 0))
            out.append(pixels(t, turn: 0.41 * Double(k)))
            out.append(pixels(t, turn: 0.23 * Double(k), mirrored: true))
            out.append(pixels(t, turn: 0.31 * Double(k), jitter: 1.5, kept: 0.8) + strays(4))
            out.append(pixels(t, turn: 0.1, jitter: 0.5) + pixels(u, turn: 1.3, jitter: 0.5))
            out.append(strays(2 + 3 * k))
        }
        return out
    }

    /// Patterns no specimen gives, for the corners: evenly spaced disks on a ring, whose energy lies in harmonics the screen drops
    /// (they test the margin), and disks beyond the reach, where every template scores 0 and the first one wins.
    static func corners() -> [[ACOMPeak]] {
        var out: [[ACOMPeak]] = []
        for radius in [0.3, 0.5, 0.7, 0.9] {
            var ring: [ACOMPeak] = []
            for i in 0..<64 {
                let a = 2 * Double.pi * Double(i) / 64, r = radius / scale
                ring.append(ACOMPeak(x: origin + Float(r * cos(a)), y: origin + Float(r * sin(a)), intensity: 1))
            }
            out.append(ring)
        }
        out.append((0..<5).map { ACOMPeak(x: 9000, y: origin + Float($0), intensity: 1) })
        return out
    }

    /// Mutations, each seen to fail: `2 * screened.margin` replaced by 0; the odd harmonics dropped with the curved sphere; the
    /// mirrored pass left out of the screen; `eligible` not asked for the highest screened score.
    @Test(arguments: libraries) func aScreenedMatchIsTheMatchOfEveryTemplate(_ l: Library) throws {
        let lib = try Self.generate(l)
        for refines in [false, true] {
            let screened = try #require(ACOMMatcher(library: lib, refinesInPlaneAngle: refines)), full = screened.withoutScreening()
            for (k, peaks) in (Self.patterns(lib) + Self.corners()).enumerated() {
                let o = Self.origin, q = Self.scale
                #expect(screened.match(peaks: peaks, originX: o, originY: o, invAngstromPerPixel: q)
                    == full.match(peaks: peaks, originX: o, originY: o, invAngstromPerPixel: q), "pattern \(k)")
                #expect(screened.matches(peaks: peaks, originX: o, originY: o, invAngstromPerPixel: q, count: 4)
                    == full.matches(peaks: peaks, originX: o, originY: o, invAngstromPerPixel: q, count: 4), "pattern \(k)")
                let zone = lib.zoneAxes[(k * 7) % lib.count]
                #expect(screened.match(peaks: peaks, originX: o, originY: o, invAngstromPerPixel: q, near: zone, withinRadians: 0.2)
                    == full.match(peaks: peaks, originX: o, originY: o, invAngstromPerPixel: q, near: zone, withinRadians: 0.2), "pattern \(k)")
            }
        }
    }

    /// The matcher that computes every template picks what `result(scores:bins:mirrored:)` picks from every template's score, so
    /// the comparison above is with the published rule: the winner, and the best template beyond the distinct angle. Mutation, seen
    /// to fail: the last of equal templates taken instead of the first.
    @Test func theUnscreenedMatchIsTheRuleOverEveryScore() throws {
        let lib = try Self.generate(Self.libraries[1])
        let full = try #require(ACOMMatcher(library: lib)).withoutScreening()
        for peaks in Self.patterns(lib) + Self.corners() {
            let scores = full.templateScores(peaks: peaks, originX: Self.origin, originY: Self.origin, invAngstromPerPixel: Self.scale)
            let match = full.match(peaks: peaks, originX: Self.origin, originY: Self.origin, invAngstromPerPixel: Self.scale)
            let zeros = [UInt32](repeating: 0, count: lib.count), forward = [Bool](repeating: false, count: lib.count)
            let rule = full.result(scores: scores, bins: zeros, mirrored: forward)
            #expect(match.templateIndex == rule.templateIndex && match.score == rule.score && match.secondScore == rule.secondScore)
        }
    }

    /// Every template's screened score lies within the margin of the reference's, and the screen is worth having: with the
    /// default settings, few templates of a usual pattern stay within two margins of the best. Mutations, each seen to fail: the
    /// dropped harmonics left out of the margin; their energy taken from the last template instead of the largest of all.
    @Test(arguments: libraries.dropLast()) func theBoundHoldsForEveryTemplate(_ l: Library) throws {
        let lib = try Self.generate(l)
        let matcher = try #require(ACOMMatcher(library: lib)), screen = try #require(ACOMScreen(library: lib))
        var left = 0, all = 0
        let usual = Self.patterns(lib)
        for (k, peaks) in (usual + Self.corners()).enumerated() {
            let spectra = try #require(matcher.experimentalFFT(peaks: peaks, originX: Self.origin, originY: Self.origin, invAngstromPerPixel: Self.scale))
            guard let screened = screen.scores(experimentalRe: spectra.re, experimentalIm: spectra.im) else { continue }
            let reference = matcher.templateScores(peaks: peaks, originX: Self.origin, originY: Self.origin, invAngstromPerPixel: Self.scale)
            #expect(screened.values.count == reference.count)
            let worst = zip(screened.values, reference).map { abs($0 - $1) }.max() ?? 0
            #expect(worst <= screened.margin, "\(worst) against \(screened.margin)")
            guard k < usual.count else { continue }
            let highest = try #require(screened.values.max())
            left += screened.values.count { $0 >= highest - 2 * screened.margin }
            all += reference.count
        }
        #expect(all > 0)
        if l.testDescription == "default" { #expect(left * 100 < all, "\(left) of \(all) templates left") }
    }
}

/// A linear congruential generator: the same patterns on every run.
private struct SystemlessRandom {
    var state: UInt64
    mutating func unit() -> Double {
        state = state &* 6_364_136_223_846_793_005 &+ 1_442_695_040_888_963_407
        return Double(state >> 11) / Double(1 << 53)
    }
}
