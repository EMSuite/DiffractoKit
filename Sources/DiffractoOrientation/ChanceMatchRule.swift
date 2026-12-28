//
//  ChanceMatchRule.swift
//  Role: which positions of a scan match a phase better than random disks do (DiffractoKit#301): the last decision of
//        `classifyInTwoPasses`.
//
//  WHY. The second pass tries every variant of every learned relationship at every position and keeps the best, on the
//  published cut-off alone (0.07 1/Å: Thronsen et al., doi:10.1016/j.ultramic.2023.113861). The matrix's spots are in that
//  score and dilute it, so where the detection leaves two or more false disks beside the matrix, some variant lies near enough to
//  one of them nearly everywhere: of the 21,500 matrix positions of their dataset A at every third position, 17,513 were called a
//  precipitate at a relative disk threshold of 0.05 %.
//
//  WHAT. Every position is compared with twins of itself: the same matrix disks, and its own disks (those on no matrix spot),
//  as many as it has, at random places. The twins are classified by the very same code, so the variants tried, the spots they
//  predict and the matrix's dilution make a chance match as easy there as here. A position's p-value is the share of twins on which
//  the same phase fits at least as well, among the twins of all positions with the same number of own disks. Positions are then
//  called at a false discovery rate, for each number of own disks and each phase by itself: a position with two disks of its
//  own is judged against others with two, and a rare phase is not carried by a common one.
//
//  WHY A RATE OVER THE SCAN. One position with two matched disks cannot be told from chance by itself. A few thousand can: far more of
//  them match than the twins say chance would give, and that excess is the precipitate.
//
//  The parts are standard: target against decoy (Elias & Gygi 2007, doi:10.1038/nmeth1019), p-values of random draws (Phipson &
//  Smyth 2010, doi:10.2202/1544-6115.1585), the step-up rule (Benjamini & Hochberg 1995, doi:10.1111/j.2517-6161.1995.tb02031.x)
//  with the share of empty positions estimated at 1/2 (Storey 2002, doi:10.1111/1467-9868.00346, in the form of Storey, Taylor &
//  Siegmund 2004, doi:10.1111/j.1467-9868.2004.00439.x). Putting them together for a phase map is this kit's own: py4DSTEM
//  0.14.18 and pyxem 0.21.0 return the best match of every position and judge none.
//
//  LIMITS. The rate is that of random disks. It says nothing about a precipitate given the wrong name, nor about disks that are
//  false in the same place at many positions. It is not guaranteed where the false disks gather instead of falling anywhere between the
//  direct beam and the reach, nor where neighbouring positions share them: with the share of empty positions estimated at 1/2, the
//  step-up rule can miss its rate for tests that go together (Blanchard & Roquain 2009, arXiv:0707.0536, section 3.4). The
//  relationships and the matrix orientation were fitted to the real disks and are not fitted again for a twin. What was measured is
//  in docs/parity.md.
//

import Foundation
import simd

/// How well the phase called at a position explains the position's own disks: more disks matched is better, then the
/// shorter mean distance.
struct OwnDiskFit: Comparable {
    /// The phase, which the comparison does not read.
    let phase: Int32
    let matched: Int32
    /// The mean distance of the matched disks to their spots, Å⁻¹. Those that match nothing say nothing about how well the
    /// others do, so they are not in it.
    let meanDistanceInvAngstrom: Double

    init(phase: Int, matched: Int, meanDistanceInvAngstrom: Double) {
        self.phase = Int32(phase)
        self.matched = Int32(matched)
        self.meanDistanceInvAngstrom = meanDistanceInvAngstrom
    }

    /// nil where the verdict calls no phase.
    init?(_ verdict: PhaseOrientationVerdict) {
        guard verdict.verdict == .indexed else { return nil }
        self.init(phase: verdict.phaseIndex, matched: verdict.matchedCount, meanDistanceInvAngstrom: verdict.meanMatchedDistanceInvAngstrom)
    }

    static func < (a: Self, b: Self) -> Bool {
        a.matched != b.matched ? a.matched < b.matched : a.meanDistanceInvAngstrom > b.meanDistanceInvAngstrom
    }
}

enum ChanceMatchRule {
    /// The twins drawn of each of `positions` positions with the same number of own disks: five, and a hundred together at the
    /// least.
    static func twinsPerPosition(of positions: Int) -> Int { max(5, (100 + positions - 1) / max(1, positions)) }

    /// The twins of each position with which one position alone can be called, however many hold nothing beside it: with n
    /// positions and none of the n / `level` twins as good, its p times n is just under `level`. At most a hundred, so that a level
    /// under 1 % takes no more time than 1 %; no more than ``twinsPerPosition(of:)`` for a level that calls nothing.
    static func mostTwinsPerPosition(of positions: Int, level: Double) -> Int {
        max(twinsPerPosition(of: positions), level > 0 ? Int(min(100, (1 / level).rounded(.up))) : 0)
    }

    /// True where a position was refused for want of twins only: no twin is as good a fit of its phase, and yet it is not `called`.
    static func needsMoreTwins(_ fits: [OwnDiskFit?], twins: [OwnDiskFit], called: [Bool]) -> Bool {
        var best: [Int32: OwnDiskFit] = [:]
        for twin in twins { best[twin.phase] = max(twin, best[twin.phase] ?? twin) }
        return zip(fits, called).contains { fit, called in
            guard let fit, !called else { return false }
            return best[fit.phase].map { fit > $0 } ?? true
        }
    }

    /// Which of `fits` are better than chance, at a false discovery rate of `level` for every phase.
    ///
    /// - Parameters:
    ///   - fits: one per position with the same number of own disks; nil where no phase was called.
    ///   - twins: the fits of the twins on which a phase was called.
    ///   - drawn: how many twins there are, those without a phase included.
    static func isBetterThanChance(_ fits: [OwnDiskFit?], twins: [OwnDiskFit], drawn: Int, level: Double) -> [Bool] {
        /// For every fit, the share of twins that `chance` holds at least as good a fit of, the position itself counted among the twins.
        func p(_ fits: [OwnDiskFit], chance: [OwnDiskFit]) -> [Double] {
            let chance = chance.sorted(by: >)
            return fits.map { fit in
                var low = 0, high = chance.count
                while low < high {
                    let middle = (low + high) / 2
                    if chance[middle] >= fit { low = middle + 1 } else { high = middle }
                }
                return Double(low + 1) / Double(drawn + 1)
            }
        }
        let called = fits.indices.filter { fits[$0] != nil }
        // How many of the positions hold no phase at all: such a position is as often above 1/2 as below it.
        let above = fits.count - p(called.map { fits[$0]! }, chance: twins).count { $0 <= 0.5 }
        let empty = min(Double(fits.count), 2 * Double(above + 1))
        var out = [Bool](repeating: false, count: fits.count)
        for phase in Set(called.map { fits[$0]!.phase }) {
            let members = called.filter { fits[$0]!.phase == phase }
            let own = p(members.map { fits[$0]! }, chance: twins.filter { $0.phase == phase })
            // The largest p at which the number of chance matches to expect is within `level` of the positions called. A match that most
            // twins equal is never better than chance, however many good ones stand beside it.
            var limit = -1.0
            for (rank, value) in own.sorted().enumerated() where value <= 0.5 && value * empty <= level * Double(rank + 1) { limit = value }
            for (i, value) in zip(members, own) where value <= limit { out[i] = true }
        }
        return out
    }
}

/// A position's disks as the variants are laid on them, detector pixels.
struct PositionPattern: Equatable {
    /// What the matrix removal left.
    var left: [SIMD2<Double>]
    /// The whole pattern without a neighbouring grain's spots (DiffractoKit#103); nil when no scan was given.
    var whole: [SIMD2<Double>]?

    /// The pattern with every own disk at a random place of `region` instead, the same place in both lists.
    func twin(in region: TwinRegion, places: inout TwinPlaces) -> PositionPattern {
        let moved = left.filter(region.holds).map { region.place(&places) ?? $0 }
        func twin(_ disks: [SIMD2<Double>]) -> [SIMD2<Double>] { disks.filter { !region.holds($0) } + moved }
        return PositionPattern(left: twin(left), whole: whole.map(twin))
    }
}

/// Where a twin's disks may lie: between the direct beam and the reach, on no spot of the matrix. A disk outside it is not
/// moved: it is the matrix's or the direct beam's, or too far out to be compared.
struct TwinRegion {
    /// Å⁻¹.
    let inner: Double, outer: Double
    /// Å⁻¹, and how near to one a disk is the matrix's.
    let matrixSpots: [SIMD2<Double>], matrixToleranceInvAngstrom: Double
    let coordinates: PeakCoordinates
    let origin: SIMD2<Double>, invAngstromPerPixel: Double

    init(inner: Double, outer: Double, matrixSpots: [SIMD2<Double>], matrixToleranceInvAngstrom: Double,
         originX: Float, originY: Float, invAngstromPerPixel: Double) {
        self.inner = inner
        self.outer = outer
        self.matrixSpots = matrixSpots
        self.matrixToleranceInvAngstrom = matrixToleranceInvAngstrom
        coordinates = .detectorPixels(originX: originX, originY: originY, invAngstromPerPixel: invAngstromPerPixel)
        origin = SIMD2(Double(originX), Double(originY))
        self.invAngstromPerPixel = invAngstromPerPixel
    }

    private func isMatrix(_ u: SIMD2<Double>) -> Bool { matrixSpots.contains { simd_length($0 - u) <= matrixToleranceInvAngstrom } }

    /// Whether the disk at `peak` (pixels) is in the region.
    func holds(_ peak: SIMD2<Double>) -> Bool {
        let u = coordinates.vector(of: peak), length = simd_length(u)
        return length >= inner && length <= outer && !isMatrix(u)
    }

    /// A random place in it, uniform over its area, pixels; nil when a hundred tries all fall on the matrix's spots.
    func place(_ places: inout TwinPlaces) -> SIMD2<Double>? {
        for _ in 0..<100 {
            let radius = (inner * inner + places.next() * (outer * outer - inner * inner)).squareRoot(), angle = 2 * Double.pi * places.next()
            let u = SIMD2(radius * cos(angle), radius * sin(angle))
            if !isMatrix(u) { return origin + u / invAngstromPerPixel }
        }
        return nil
    }
}

/// SplitMix64 (Steele, Lea & Flood 2014, doi:10.1145/2660193.2660195): the same places on every run and machine.
struct TwinPlaces {
    private var state: UInt64

    /// The seed is scrambled before it is the state: the generator steps by a constant, so seeds that lie a step apart would give
    /// one sequence, shifted, to neighbouring positions.
    init(seed: Int) { state = Self.scrambled(UInt64(truncatingIfNeeded: seed) &+ Self.step) }

    /// Uniform in 0 ..< 1.
    mutating func next() -> Double {
        state &+= Self.step
        return Double(Self.scrambled(state) >> 11) * 0x1p-53
    }

    private static let step: UInt64 = 0x9E37_79B9_7F4A_7C15

    private static func scrambled(_ value: UInt64) -> UInt64 {
        var z = value
        z = (z ^ (z >> 30)) &* 0xBF58_476D_1CE4_E5B9
        z = (z ^ (z >> 27)) &* 0x94D0_49BB_1331_11EB
        return z ^ (z >> 31)
    }
}
