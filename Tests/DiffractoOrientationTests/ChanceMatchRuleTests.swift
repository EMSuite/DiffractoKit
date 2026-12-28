//
//  ChanceMatchRuleTests.swift
//  DiffractoKit#301: a map from the structures called a precipitate at most matrix positions as soon as a pattern held two false
//  disks. The rule that refuses such matches (ChanceMatchRule.swift), on numbers worked out by hand and on a planted scan:
//  the 13 x 13 positions of StructurePhaseMappingTests (beta'' in aluminium, 36 precipitate positions), here with two false
//  disks in every pattern, anywhere between the direct beam and the reach.
//

import Testing
import Foundation
import simd
import DiffractoCore
@testable import DiffractoOrientation

@Suite struct ChanceMatchRuleTests {
    typealias Mapping = StructurePhaseMappingTests

    /// A fit of `matched` disks, at 0.01 1/Å and of phase 0 unless said otherwise.
    private func fit(_ matched: Int, _ distance: Double = 0.01, phase: Int = 0) -> OwnDiskFit {
        OwnDiskFit(phase: phase, matched: matched, meanDistanceInvAngstrom: distance)
    }

    /// The rule on twins of which those without a phase are nil.
    private func better(_ fits: [OwnDiskFit?], twins: [OwnDiskFit?], level: Double = 0.05) -> [Bool] {
        ChanceMatchRule.isBetterThanChance(fits, twins: twins.compactMap(\.self), drawn: twins.count, level: level)
    }
    private func needsMore(_ fits: [OwnDiskFit?], twins: [OwnDiskFit?], called: [Bool]) -> Bool {
        ChanceMatchRule.needsMoreTwins(fits, twins: twins.compactMap(\.self), called: called)
    }

    /// More disks matched is the better fit, whatever the distances; with as many, the shorter mean distance.
    /// Mutation: the comparison of the distances turned round.
    @Test func moreDisksThenTheShorterDistanceIsTheBetterFit() {
        #expect(fit(3, 0.5) > fit(2, 0.001))
        #expect(fit(2, 0.010) > fit(2, 0.011))
        #expect(!(fit(2) > fit(2)) && fit(2) >= fit(2))
    }

    /// The distance that breaks a tie is that of the matched disks alone: one 0.004 and one 0.010 1/Å from its spot, beside a stray disk and a
    /// disk of the matrix, have the mean 0.007.
    /// Mutation: the stray disk counted in the mean.
    @Test func theDistanceIsThatOfTheMatchedDisks() {
        let matrix = SIMD2(0.5, 0.0), spots = [SIMD2(0.0, 0.3), SIMD2(0.0, 0.6)]
        let disks = [matrix, SIMD2(0.004, 0.3), SIMD2(0.0, 0.61), SIMD2(-0.4, 0.1)]
        let scorer = VariantScorer(vectors: disks, scoring: disks, matrixSpots: [matrix], onAllSpots: true, pairRadiusInvAngstrom: 0.02,
                                   matrixToleranceInvAngstrom: 0.02)
        let evidence = scorer.evidence(for: spots)
        #expect(evidence.ownVectors == 3 && evidence.ownMatched == 2 && abs(evidence.meanMatchedDistance - 0.007) < 1e-12)
    }

    /// By hand: 99 twins, one of them with 3 disks, nine with 2, the others without a phase. So p is 1/100 for 4 disks, 2/100 for 3,
    /// 11/100 for 2, and 1 for no phase.
    /// - 4, 3, 2 and seven without: 2 x (7 + 1) = 16 positions without a phase, at most all 10. Step-up: 10 x 0.01 / 1 = 0.10,
    ///   10 x 0.02 / 2 = 0.10, 10 x 0.11 / 3 = 0.37: none at 0.05.
    /// - 4, 4, 4, 3, 2 and four without: at most all 9. 9 x 0.01 / 3 = 0.03, 9 x 0.02 / 4 = 0.045, 9 x 0.11 / 5 = 0.20: the first four.
    /// - 4, 3, 2 alone: 2 x (0 + 1) = 2 of the 3. 2 x 0.01 / 1 = 0.02, 2 x 0.02 / 2 = 0.02, 2 x 0.11 / 3 = 0.073: the first two at 0.05,
    ///   all three at 0.08.
    /// Mutations: the share without a phase left out (every position counted: 3 x 0.11 / 3 = 0.11); p without the position itself
    /// counted; the phases judged together; the positions without a phase counted for each phase by itself; no limit on p.
    @Test func theRateIsTheOneWorkedOutByHand() {
        let twins: [OwnDiskFit?] = [fit(3)] + [OwnDiskFit?](repeating: fit(2), count: 9) + [OwnDiskFit?](repeating: nil, count: 89)
        func called(_ fits: [OwnDiskFit?], level: Double = 0.05) -> [Bool] { better(fits, twins: twins, level: level) }
        let none = [OwnDiskFit?](repeating: nil, count: 7)
        #expect(called([fit(4), fit(3), fit(2)] + none) == [Bool](repeating: false, count: 10))
        #expect(called([fit(4), fit(4), fit(4), fit(3), fit(2)] + none.prefix(4)) == [true, true, true, true, false] + [Bool](repeating: false, count: 4))
        #expect(called([fit(4), fit(3), fit(2)]) == [true, true, false])
        #expect(called([fit(4), fit(3), fit(2)], level: 0.08) == [true, true, true])
        // A phase the twins are never called is judged by itself: 2 disks of phase 1 have p = 1/100, and 2 x 0.01 / 1 = 0.02. The four
        // positions of phase 0 beside it do not carry it: called with twins of its own, 2 x 0.11 / 1 = 0.22.
        #expect(called([fit(4), fit(3), fit(2), fit(2, phase: 1)]) == [true, true, false, true])
        let own = twins.map { $0.map { fit(Int($0.matched), phase: $0.matched == 2 ? 1 : 0) } }
        #expect(better([fit(4), fit(4), fit(4), fit(4), fit(2, phase: 1)], twins: own)
                == [true, true, true, true, false])
        // How many positions hold no phase is one number for all phases: beside nine of phase 0 it is 2 x (0 + 1) = 2, so the one of phase 1 has
        // 2 x 0.01 / 1 = 0.02. With the nine counted as positions without a phase it would be 10 x 0.01 / 1 = 0.10.
        #expect(called([OwnDiskFit?](repeating: fit(4), count: 9) + [fit(4, phase: 1)]) == [Bool](repeating: true, count: 10))
        // A match that 60 of 99 twins equal (p = 0.61) is not better than chance beside a hundred good ones: 2 x (1 + 1) x 0.61 / 101 = 0.024.
        let common: [OwnDiskFit?] = [OwnDiskFit?](repeating: fit(2), count: 60) + [OwnDiskFit?](repeating: nil, count: 39)
        #expect(better([OwnDiskFit?](repeating: fit(8), count: 100) + [fit(2)], twins: common)
                == [Bool](repeating: true, count: 100) + [false])
        // Nothing passes a level that is no positive number; no position, no answer.
        #expect(called([fit(4), fit(4)], level: 0) == [false, false] && called([fit(4)], level: .nan) == [false])
        #expect(called([]).isEmpty)
    }

    /// One good position among many that hold nothing can be called, which takes 1 / 0.05 = 20 twins of each: with five its p is
    /// 1 / (5 n + 1) at best, and times the n positions without a phase that is 0.2. So a match that no twin equals asks for more
    /// twins, one that a twin equals does not, and the number is held for any rate a caller can set.
    /// Mutations: five twins a position without the hundred of a group; never more than the first twins; the match that a twin equals asks too.
    @Test func aSinglePositionCanBeCalled() {
        for n in [1, 2, 7, 50, 5_000] {
            let fits = [fit(3)] + [OwnDiskFit?](repeating: nil, count: n - 1)
            let few = [OwnDiskFit?](repeating: fit(2), count: n * ChanceMatchRule.twinsPerPosition(of: n))
            let most = [OwnDiskFit?](repeating: fit(2), count: n * ChanceMatchRule.mostTwinsPerPosition(of: n, level: 0.05))
            #expect(better(fits, twins: most).first == true, "\(n)")
            #expect(needsMore(fits, twins: few, called: better(fits, twins: few)) == (n > 5), "\(n)")
            #expect(few.count >= 100)
        }
        let none = [false, false]
        #expect(needsMore([fit(3), nil], twins: [fit(2), fit(9, phase: 1), nil], called: none))
        #expect(!needsMore([fit(3), nil], twins: [fit(3)], called: none))
        #expect(!needsMore([fit(3), nil], twins: [nil], called: [true, false]))
        #expect([0.05, 0.5, 1e-9, 0, .nan].map { ChanceMatchRule.mostTwinsPerPosition(of: 5_000, level: $0) } == [20, 5, 100, 5, 5])
    }

    /// Neighbouring positions get places that have nothing to do with each other. Unscrambled, the generator hands the next
    /// position the same sequence shifted by one number, and a group of a thousand has a thousand different twins, not five thousand.
    /// Mutation: the seed not scrambled.
    @Test func neighboursGetOtherPlaces() {
        var seen = Set<Double>()
        for seed in 0..<1_000 {
            var places = TwinPlaces(seed: seed)
            for _ in 0..<20 { seen.insert(places.next()) }
        }
        #expect(seen.count == 20_000)
    }

    /// A twin keeps the matrix's disks, the direct beam and what lies past the reach, and puts every other disk at one random place in both
    /// lists: anywhere in the ring with the same density (half of them beyond the radius that halves its area), on no matrix spot.
    /// Mutations: only the whole pattern moved; the matrix's spots allowed; the radius drawn evenly; the disks past the reach moved.
    @Test func aTwinMovesTheOwnDisksOnly() {
        let inner = 0.15, outer = 0.75, matrix = [SIMD2(0.5, 0.0), SIMD2(0.0, -0.5)]
        func pixels(_ u: SIMD2<Double>) -> SIMD2<Double> { SIMD2(repeating: Double(Mapping.origin)) + u / Mapping.q }
        let region = TwinRegion(inner: inner, outer: outer, matrixSpots: matrix, matrixToleranceInvAngstrom: 0.1,
                                originX: Mapping.origin, originY: Mapping.origin, invAngstromPerPixel: Mapping.q)
        let kept = [SIMD2(0.0, 0.0), SIMD2(0.51, 0.01), SIMD2(0.0, 0.8)].map(pixels), own = [SIMD2(-0.3, 0.2), SIMD2(0.1, 0.4)].map(pixels)
        let pattern = PositionPattern(left: [own[0], kept[2], own[1]], whole: kept + own)
        var places = TwinPlaces(seed: 0), beyond = 0
        for _ in 0..<1_000 {
            let twin = pattern.twin(in: region, places: &places)
            #expect(twin.left.count == 3 && twin.left[0] == kept[2] && twin.whole?.count == 5 && Array(twin.whole!.prefix(3)) == kept)
            #expect(Array(twin.left.suffix(2)) == Array(twin.whole!.suffix(2)))
            for disk in twin.left.suffix(2) {
                let u = (disk - SIMD2(repeating: Double(Mapping.origin))) * Mapping.q
                #expect(!own.contains(disk) && region.holds(disk) && !matrix.contains { simd_length($0 - u) <= 0.1 })
                if simd_length(u) > ((inner * inner + outer * outer) / 2).squareRoot() { beyond += 1 }
            }
        }
        // Of 2 000 places, one half, and a little more because the two matrix spots take more of the inner half: 1 019 (counted on two
        // million places), give or take 22.
        #expect(abs(beyond - 1_019) < 100, "\(beyond)")
    }

    /// The planted scan with `count` false disks in every pattern, uniform over the area between the direct beam and the reach.
    /// The generator is not the one that draws the twins, or the false disks could be the twins themselves.
    static func withFalseDisks(_ scan: [[SIMD2<Double>]], count: Int, seed: Int) -> [[SIMD2<Double>]] {
        var random = Xorshift(seed: seed)
        return scan.map { peaks in
            peaks + (0..<count).map { _ -> SIMD2<Double> in
                let radius = (0.15 * 0.15 + Double.random(in: 0..<1, using: &random) * (Mapping.reach * Mapping.reach - 0.15 * 0.15)).squareRoot() / Mapping.q
                let angle = Double.random(in: 0..<2 * .pi, using: &random)
                return SIMD2(Double(Mapping.origin) + radius * cos(angle), Double(Mapping.origin) + radius * sin(angle))
            }
        }
    }

    /// xorshift64* (Vigna 2016, doi:10.1145/2845077).
    struct Xorshift: RandomNumberGenerator {
        private var state: UInt64
        init(seed: Int) { state = UInt64(seed + 1) &* 0xD134_2543_DE82_EF95; for _ in 0..<20 { _ = next() } }
        mutating func next() -> UInt64 {
            state ^= state >> 12; state ^= state << 25; state ^= state >> 27
            return state &* 0x2545_F491_4F6C_DD1D
        }
    }

    static func map(_ scan: [[SIMD2<Double>]], width: Int = Mapping.side, height: Int = Mapping.side, positions: [Bool]? = nil,
                    falseDiscoveryRate: Double? = nil, workers: Int? = nil,
                    candidates: KeyValuePairs<String, CrystalStructure> = ["beta''": CrystalPresets.betaDoublePrime]) throws -> StructurePhaseMapping {
        var settings = StructurePhaseMappingSettings(reachInvAngstrom: Mapping.reach)
        settings.minimumPositions = 10
        if let falseDiscoveryRate { settings.falseDiscoveryRate = falseDiscoveryRate }
        return try #require(try PhaseVectorMatcher.mapFromStructures(
            scan: scan, scanWidth: width, scanHeight: height, matrix: StructurePhase(name: "Al", crystal: CrystalPresets.aluminum),
            candidates: candidates.map { StructurePhase(name: $0.key, crystal: $0.value) },
            settings: settings, originX: Mapping.origin, originY: Mapping.origin, invAngstromPerPixel: Mapping.q,
            positions: positions, maximumWorkers: workers))
    }

    /// Two false disks in every pattern. Without the rule two in five matrix positions are called beta''; with it at most one is, each
    /// refused one says why and carries none of the refused phase's numbers in the map, and every one of the 24 rich positions is still beta''. The twelve weak positions hold three disks of their own
    /// beside the two false ones: the rule costs some of those that were found.
    /// Mutations: the rule not called (the matrix positions stay beta''); the twins' own disks left where they are (nothing
    /// is better than its twin: no beta'' at all).
    @Test func falseDisksMakeNoPrecipitate() throws {
        let p = try Mapping.planted()
        let scan = Self.withFalseDisks(p.scan, count: 2, seed: 1)
        let without = try Self.map(scan, falseDiscoveryRate: 1), with = try Self.map(scan)
        func called(_ run: StructurePhaseMapping, _ kind: String) -> Int {
            p.kind.indices.count { p.kind[$0] == kind && run.map.results[$0].verdict == .indexed }
        }
        #expect(called(without, "matrix") >= 40 && !without.classification.noBetterThanChance.contains(true), "\(called(without, "matrix"))")
        #expect(called(with, "matrix") <= 1, "the rate allows a false call in one scan of twenty: \(called(with, "matrix"))")
        #expect(called(without, "rich") == 24 && called(with, "rich") == 24)
        #expect(called(with, "weak") >= 3 && called(with, "weak") <= called(without, "weak"), "\(called(with, "weak")) of \(called(without, "weak"))")
        for i in p.kind.indices {
            let verdict = with.classification.verdicts[i], before = without.classification.verdicts[i]
            if with.classification.noBetterThanChance[i] {
                #expect(before.verdict == .indexed && with.noPhaseReasons[i] == .noBetterThanChance)
                #expect(verdict.verdict == .matrix && verdict.orientation == nil)
                let inMap = with.map.results[i]
                #expect(inMap.verdict == .matrix && inMap.phaseIndex == 0 && inMap.matchedCount == 0 && inMap.score.isNaN && inMap.runnerUpPhaseIndex == -1)
                #expect(Int(inMap.survivingCount) == verdict.survivingCount && inMap.removedCount > 0)
                #expect(verdict.phaseIndex == before.phaseIndex && verdict.score == before.score && verdict.matchedCount == before.matchedCount)
            } else {
                #expect(verdict == before && with.noPhaseReasons[i] == without.noPhaseReasons[i], "the rule only refuses: position \(i)")
            }
        }
        #expect(with.classification.freeSearch == without.classification.freeSearch)
        #expect(with.classification.relationships[0].map(\.relation) == without.classification.relationships[0].map(\.relation))
    }

    /// The rate is kept where nothing is real: the 145 positions of one group hold six false disks each and no precipitate, on twenty scans.
    /// At 5 % one of them should have a false call; more than three come about once in sixty.
    /// Mutation: the seed of the twins not scrambled.
    @Test func theRateIsKeptWhereNothingIsReal() throws {
        let p = try Mapping.planted()
        let plain = p.kind.indices.map { p.kind[$0] == "rich" ? p.scan[$0] : p.scan[p.kind.firstIndex(of: "matrix")!] }
        var withFalseCall = 0
        for seed in 0..<20 {
            let noisy = Self.withFalseDisks(plain, count: 6, seed: seed)
            let run = try Self.map(p.kind.indices.map { p.kind[$0] == "rich" ? plain[$0] : noisy[$0] })
            #expect(p.kind.indices.allSatisfy { p.kind[$0] != "rich" || run.map.results[$0].verdict == .indexed })
            if p.kind.indices.contains(where: { p.kind[$0] != "rich" && run.map.results[$0].verdict == .indexed }) { withFalseCall += 1 }
        }
        #expect(withFalseCall <= 3, "\(withFalseCall) of 20")
    }

    /// One precipitate among 144 positions with as many disks of their own, all false: six disks of beta'', all matched, which no twin
    /// equals. With five twins of each position its p is 1 / 726 at best, and times 145 positions that is 0.2; it takes the second round.
    /// Three rows without any matrix disk (a hole) hold six false disks too: a match refused there is not indexed, not the matrix.
    /// Mutations: the second round not drawn; the refused position the matrix whatever was removed.
    @Test func aLonePrecipitateIsCalledAndAHoleIsNoMatrix() throws {
        let p = try Mapping.planted()
        let matrix = p.scan[p.kind.firstIndex(of: "matrix")!], rich = p.scan[p.kind.firstIndex(of: "rich")!]
        let own = rich.filter { disk in !matrix.contains { simd_length($0 - disk) * Mapping.q <= 2 * Mapping.tolerance } }
        let plain = p.kind.indices.map { p.kind[$0] == "rich" ? p.scan[$0] : matrix }, hole = 10 * Mapping.side
        let noisy = Self.withFalseDisks(plain, count: 6, seed: 3), empty = Self.withFalseDisks(plain.map { _ in [] }, count: 6, seed: 4)
        var scan = plain.indices.map { p.kind[$0] == "rich" ? plain[$0] : $0 >= hole ? empty[$0] : noisy[$0] }
        let lone = 8 * Mapping.side + 6
        #expect(p.kind[lone] == "matrix" && own.count >= 6)
        scan[lone] = matrix + own.prefix(6)
        let run = try Self.map(scan)
        #expect(run.map.results[lone].verdict == .indexed && run.map.results[lone].matchedCount >= 6, "\(run.map.results[lone])")
        let refused = (hole..<scan.count).filter { run.classification.noBetterThanChance[$0] }
        #expect(!refused.isEmpty && refused.contains { run.residual.removedCounts[$0] == 0 })
        for i in refused { #expect(run.map.results[i].verdict == (run.residual.removedCounts[i] > 0 ? .matrix : .notIndexed)) }
    }

    /// A clean scan loses nothing to the rule.
    @Test func aCleanScanKeepsEveryPrecipitate() throws {
        let p = try Mapping.planted()
        let with = try Self.map(p.scan), without = try Self.map(p.scan, falseDiscoveryRate: 1)
        #expect(with.classification.verdicts == without.classification.verdicts && !with.classification.noBetterThanChance.contains(true))
    }

    /// Six positions hold a phase too rare to teach a relationship: magnesium on [001], 18 disks, all found by the free search. A
    /// variant of beta'' lies on two of the 18 by chance and used to win, since a phase with a relationship is asked first. Refused,
    /// it gives way to the magnesium, and the position no longer counts as refused.
    /// Mutation: the refusal kept where the free search's phase takes over.
    @Test func aRefusedMatchGivesWayToAPhaseWithoutARelationship() throws {
        let p = try Mapping.planted(), places = p.kind.indices.filter { p.kind[$0] == "matrix" }.prefix(6)
        let magnesium = PhaseOrientationSearchTests.peaks(try PhaseOrientationSearchTests.plantedVectors(CrystalPresets.magnesium, zone: SIMD3(0, 0, 1)))
        var scan = p.scan
        for i in places { scan[i] += magnesium }
        let candidates: KeyValuePairs = ["beta''": CrystalPresets.betaDoublePrime, "Mg": CrystalPresets.magnesium]
        let without = try Self.map(scan, falseDiscoveryRate: 1, candidates: candidates).classification
        let with = try Self.map(scan, candidates: candidates).classification
        #expect(with.relationships.map(\.count) == [1, 0] && magnesium.count == 18)
        for i in places {
            #expect(without.verdicts[i].phaseIndex == 0 && without.verdicts[i].matchedCount == 2)
            #expect(with.verdicts[i].verdict == .indexed && with.verdicts[i].phaseIndex == 1 && with.verdicts[i].matchedCount == 18)
            #expect(!with.noBetterThanChance[i])
        }
    }

    /// The random places are the same on every run, on every number of workers, and for a rectangle of the scan as for the scan
    /// cut to it.
    /// Mutation: the places drawn by the position in the scan instead of the place in the list of judged positions.
    @Test func theRandomPlacesDependOnNothingButTheScan() throws {
        // All but the first two rows, at a rate so high that many positions lie near the limit: another draw shows.
        let p = try Mapping.planted(), above = 2
        for seed in 0..<4 {
            let scan = Self.withFalseDisks(p.scan, count: 2, seed: seed)
            let inside = scan.indices.map { $0 / Mapping.side >= above }
            let places = scan.indices.filter { inside[$0] }
            let chosen = try Self.map(scan, positions: inside, falseDiscoveryRate: 0.5, workers: 3)
            let cut = try Self.map(places.map { scan[$0] }, height: Mapping.side - above, falseDiscoveryRate: 0.5, workers: 1)
            #expect(cut.classification.noBetterThanChance.contains(true) && cut.map.count(of: .indexed) > 0)
            #expect(places.map { chosen.classification.verdicts[$0] } == cut.classification.verdicts, "seed \(seed)")
            #expect(places.map { chosen.classification.noBetterThanChance[$0] } == cut.classification.noBetterThanChance, "seed \(seed)")
        }
    }

    /// A stop during the twins (the last eighth of the two passes) gives no result.
    /// Mutation: the cancellation not handed to the twins.
    @Test func aStopWhileTheTwinsAreClassifiedIsHeard() throws {
        final class Flag: @unchecked Sendable {
            private let lock = NSLock()
            private var on = false
            var value: Bool { get { lock.withLock { on } } set { lock.withLock { on = newValue } } }
        }
        let scan = Self.withFalseDisks(try Mapping.planted().scan, count: 2, seed: 1), stop = Flag()
        var settings = StructurePhaseMappingSettings(reachInvAngstrom: Mapping.reach)
        settings.minimumPositions = 10
        // The two passes report 0.75 to 1, the twins the last 0.13 of that.
        let result = try PhaseVectorMatcher.mapFromStructures(
            scan: scan, scanWidth: Mapping.side, scanHeight: Mapping.side, matrix: StructurePhase(name: "Al", crystal: CrystalPresets.aluminum),
            candidates: [StructurePhase(name: "beta''", crystal: CrystalPresets.betaDoublePrime)], settings: settings,
            originX: Mapping.origin, originY: Mapping.origin, invAngstromPerPixel: Mapping.q,
            isCancelled: { stop.value }, progress: { if $0 > 0.75 + 0.25 * 0.88 { stop.value = true } })
        #expect(result == nil && stop.value)
    }
}
