//
//  PhaseVariantMatchingTests.swift
//  DiffractoKit#289: one pattern against every variant of the given phases, with the map's score. Planted truth: beta'' in
//  aluminium at Andersen's relationship, the pair of IndistinguishableVariantsTests (the matrix down [001]: four variants
//  alone, eight in pairs that draw the same spots) and the 13 x 13 scan of StructurePhaseMappingTests.
//

import Testing
import Foundation
import simd
import DiffractoCore
import DiffractoOrientation

@Suite struct PhaseVariantMatchingTests {
    static let q = 0.012, reach = 0.75
    static let origin: Float = 63.5

    struct Setup {
        let pair: IndistinguishableVariantsTests.Setup
        let relationship: LearnedOrientationRelationship
        let matrixReflections: [ACOMReflection]

        var phases: [PhaseVariantSet] { [PhaseVariantSet(candidate: pair.candidate, relationships: [relationship])] }

        func match(_ peaks: [SIMD2<Double>], phases: [PhaseVariantSet]? = nil, pairRadius: Double = 0.02) -> PhaseVariantMatch {
            var settings = PhaseOrientationSearchSettings(reachInvAngstrom: PhaseVariantMatchingTests.reach)
            settings.pairRadiusInvAngstrom = pairRadius
            return PhaseVectorMatcher.matchVariants(
                peaks: peaks, matrixOrientation: pair.matrix, matrixReflections: matrixReflections, phases: phases ?? self.phases,
                settings: settings,
                originX: PhaseVariantMatchingTests.origin, originY: PhaseVariantMatchingTests.origin,
                invAngstromPerPixel: PhaseVariantMatchingTests.q)
        }
        /// The matrix's spots as a detector records them, Å⁻¹.
        var matrixSpots: [SIMD2<Double>] {
            PhaseVariantMatchingTests.recorded(PhaseVectorMatcher.matrixSpots(reflections: matrixReflections, orientation: pair.matrix,
                                                                              excitationSlabInvAngstrom: 0.02))
        }
        /// A variant's spots, as the candidate predicts them.
        func spots(_ variant: Int) -> [SIMD2<Double>] {
            let orientation = pair.variants[variant].transpose * pair.matrix
            return PhaseVariantMatchingTests.recorded(PhaseVectorMatcher.matrixSpots(
                reflections: pair.candidate.reflections, orientation: orientation,
                excitationSlabInvAngstrom: pair.candidate.excitationSlabInvAngstrom))
        }
    }

    static func recorded(_ spots: [SIMD2<Double>]) -> [SIMD2<Double>] {
        spots.filter { simd_length($0) > 0.15 && simd_length($0) < reach }
    }

    static func pixels(_ spots: [SIMD2<Double>]) -> [SIMD2<Double>] {
        spots.map { p in SIMD2<Double>(Double(origin) + p.x / q, Double(origin) + p.y / q) }
    }

    static func setup() throws -> Setup {
        let pair = try IndistinguishableVariantsTests.setup()
        let al = CrystalPresets.aluminum, beta = CrystalPresets.betaDoublePrime
        let ms = CrystalOrientationSymmetry(laueClass: try #require(al.laueClass))
        let ps = CrystalOrientationSymmetry(laueClass: try #require(beta.laueClass))
        // A relationship stated beforehand: its first variant is the relation, so the variants are the pair's.
        let relationship = LearnedOrientationRelationship(relation: pair.variants[0], positionCount: 0, spreadRad: 0,
                                                          matrixSymmetry: ms, precipitateSymmetry: ps)
        return Setup(pair: pair, relationship: relationship,
                     matrixReflections: try PhaseOrientationCandidate.reflections(of: al, kMax: reach))
    }

    /// Each of the twelve variants planted beside the matrix comes first, or the one that draws the same spots does, with
    /// every vector matched. Its score is near zero (at most a twentieth of the pair radius: the matrix's in-plane fit also
    /// pairs beta'' disks near a matrix spot, which turns the matrix by hundredths of a degree); the margin and the turned
    /// score are above half the pair radius, ten times that.
    /// The equivalents are exactly the pair of the held `indistinguishableVariants` rule, and never the rival of the margin.
    /// Mutation: the margin taken to the next candidate whatever it is (zero for the eight in-plane variants).
    @Test func aPlantedVariantComesFirstWithAMarginOverTheNextThatIsNotItsEquivalent() throws {
        let s = try Self.setup()
        let variants = s.relationship.variants
        #expect(variants.count == 12)
        let groups = PhaseVectorMatcher.indistinguishableVariants(variants, matrixOrientation: s.pair.matrix, reflections: s.pair.candidate.reflections,
                                                                  excitationSlabInvAngstrom: s.pair.candidate.excitationSlabInvAngstrom,
                                                                  reachInvAngstrom: Self.reach)
        for v in s.pair.variants.indices {
            let own = s.spots(v)
            let r = s.match(Self.pixels(s.matrixSpots + own))
            #expect(r.candidates.count == variants.count && r.vectorCount == s.matrixSpots.count + own.count)
            let first = try #require(r.candidates.first)
            #expect(first.score < 0.001, "variant \(v): \(first.score)")
            #expect(first.matchedOwnCount == r.ownVectorCount && r.ownVectorCount > 0 && first.specificReflectionCount > 0)
            #expect(first.matchedCount == r.vectorCount)
            // The orientation found draws the planted spots.
            let drawn = PhaseVectorMatcher.matrixSpots(reflections: s.pair.candidate.reflections, orientation: first.orientation,
                                                       excitationSlabInvAngstrom: s.pair.candidate.excitationSlabInvAngstrom)
            #expect(own.allSatisfy { p in drawn.contains { simd_distance($0, p) < 1e-5 } }, "variant \(v): other spots")
            let group = try #require(groups.first { $0.contains(first.variantIndex) })
            let named = first.equivalents.map { r.candidates[$0].variantIndex } + [first.variantIndex]
            #expect(named.sorted() == group, "variant \(v): \(named) against \(group)")
            let margin = try #require(first.margin), away = try #require(first.rotatedAwayScore)
            #expect(margin > 0.01 && away > 0.01, "variant \(v): margin \(margin), turned \(away)")
            let rival = try #require(r.candidates.indices.first { $0 > 0 && !first.equivalents.contains($0) })
            #expect(margin == r.candidates[rival].score - first.score)
            #expect(zip(r.candidates, r.candidates.dropFirst()).allSatisfy { $0.score <= $1.score })
            #expect(r.candidates.last?.margin == nil)
        }
    }

    /// Fourteen stray disks beside the matrix: some variant is first all the same, and its numbers say what it is worth. Turned
    /// away from its fit it scores about as well, where a planted variant loses nearly everything, and its margin is smaller.
    /// Mutation: the turned score taken at the fit itself (the two shares are then one).
    @Test func strayDisksScoreAsWellTurnedAway() throws {
        let s = try Self.setup()
        var state: UInt64 = 11
        func uniform() -> Double {
            state = state &* 6364136223846793005 &+ 1442695040888963407
            return Double(state >> 11) / Double(1 << 53)
        }
        var strays: [SIMD2<Double>] = []
        while strays.count < 14 {
            let x: Double = (2 * uniform() - 1) * Self.reach
            let y: Double = (2 * uniform() - 1) * Self.reach
            strays += Self.recorded([SIMD2<Double>(x, y)])
        }
        func share(_ m: PhaseVariantMatch) throws -> (share: Double, margin: Double) {
            let first = try #require(m.candidates.first)
            let away = try #require(first.rotatedAwayScore), margin = try #require(first.margin)
            return (share: first.score / away, margin: margin)
        }
        let stray = try share(s.match(Self.pixels(s.matrixSpots + strays)))
        let planted = try share(s.match(Self.pixels(s.matrixSpots + s.spots(0))))
        #expect(planted.share < 0.5 && stray.share > 0.5, "planted \(planted), stray \(stray)")
        #expect(stray.margin < planted.margin, "planted \(planted), stray \(stray)")
    }

    /// What has nothing to rank: the matrix alone leaves no vector of its own, a phase without a relationship has no variant,
    /// and a pattern without a usable disk has no score.
    @Test func whatHasNothingToRankSaysSo() throws {
        let s = try Self.setup()
        let matrixOnly = s.match(Self.pixels(s.matrixSpots))
        #expect(matrixOnly.ownVectorCount == 0 && matrixOnly.vectorCount == s.matrixSpots.count)
        #expect(!matrixOnly.candidates.isEmpty && matrixOnly.candidates.allSatisfy { $0.matchedOwnCount == 0 && $0.specificReflectionCount == 0 })
        let untaught = s.match(Self.pixels(s.matrixSpots), phases: [PhaseVariantSet(candidate: s.pair.candidate, relationships: [])])
        #expect(untaught.candidates.isEmpty && untaught.vectorCount == s.matrixSpots.count)
        let empty = s.match([SIMD2<Double>(Double(Self.origin), Double(Self.origin))])
        #expect(empty.candidates.isEmpty && empty.vectorCount == 0 && empty.ownVectorCount == 0)
    }

    /// Without a limit on the pair distance every vector is matched, and the count of the pattern's own vectors, which is taken
    /// before there is a trial, finds no spot to pair them with. It trapped there.
    @Test func anUnlimitedPairRadiusMatchesEverything() throws {
        let s = try Self.setup()
        let match = s.match(Self.pixels(s.matrixSpots + s.spots(0)), pairRadius: .infinity)
        #expect(match.ownVectorCount > 0 && !match.candidates.isEmpty)
        #expect(match.candidates.allSatisfy { $0.matchedCount == match.vectorCount && $0.matchedOwnCount == match.ownVectorCount })
    }

    /// The two entries of the call on a finished map: the planted scan, and the scan stretched by 3 % and mapped with the
    /// distortion fit, so that the replay has to correct the disks as the run did. At every position the first
    /// candidate's score is the map's to the bit, with its counts and, where a phase was called, its orientation; and a
    /// pattern of its own is matched as the general call matches it from the same matrix orientation.
    /// Mutations: the disks not corrected for the distortion; the score of the residual alone.
    @Test func aMappedPositionIsExplainedByTheMapsOwnScore() throws {
        let p = try StructurePhaseMappingTests.planted()
        let side = StructurePhaseMappingTests.side
        let centre = SIMD2<Double>(Double(StructurePhaseMappingTests.origin), Double(StructurePhaseMappingTests.origin))
        let distortion: simd_double2x2 = MatrixSpotDistortionTests.stretch(ratio: 1.03, axisDeg: 166.3, scale: 1)
        let stretched: [[SIMD2<Double>]] = p.scan.map { peaks in
            peaks.map { peak -> SIMD2<Double> in centre + distortion * (peak - centre) }
        }
        for fits in [false, true] {
            let scan = fits ? stretched : p.scan
            let mapped = try #require(try StructurePhaseMappingTests.map(scan, width: side, height: side, fitsDistortion: fits))
            #expect((mapped.matrixDistortion != nil) == fits)
            #expect(mapped.classification.relationships.first?.isEmpty == false)
            var called = 0
            for (i, peaks) in scan.enumerated() {
                let m = try #require(mapped.match(at: i, peaks: peaks))
                let first = try #require(m.candidates.first)
                let verdict = mapped.classification.verdicts[i]
                #expect(first.score == verdict.score && first.phaseIndex == verdict.phaseIndex, "position \(i): \(first.score) against \(verdict.score)")
                #expect(first.matchedOwnCount == verdict.matchedCount && m.ownVectorCount == verdict.survivingCount, "position \(i)")
                #expect(Float(first.score) == mapped.map.results[i].score)
                if verdict.verdict == .indexed {
                    called += 1
                    #expect(first.orientation == verdict.orientation, "position \(i)")
                }
            }
            #expect(called > 0 && called == mapped.map.results.filter { $0.verdict == .indexed }.count)
            #expect(mapped.match(at: p.scan.count, peaks: []) == nil && mapped.match(at: -1, peaks: []) == nil)
            #expect(mapped.match(pattern: [], matrixOrientationOf: p.scan.count) == nil)
        }

        let mapped = try #require(try StructurePhaseMappingTests.map(p.scan, width: side, height: side))
        let rich = try #require(p.kind.firstIndex(of: "rich"))
        let orientation = try #require(mapped.matrixOrientations[rich])
        // The run's reflections go a tolerance past its reach.
        let reflectionReach = StructurePhaseMappingSettings(reachInvAngstrom: Self.reach).reflectionReachInvAngstrom
        #expect(reflectionReach > Self.reach)
        let beta = try PhaseOrientationCandidate(name: "beta''", crystal: CrystalPresets.betaDoublePrime, kMax: reflectionReach)
        let general = PhaseVectorMatcher.matchVariants(
            peaks: p.scan[rich], matrixOrientation: orientation,
            matrixReflections: try PhaseOrientationCandidate.reflections(of: CrystalPresets.aluminum, kMax: reflectionReach),
            phases: [PhaseVariantSet(candidate: beta, relationships: mapped.classification.relationships[0])],
            settings: PhaseOrientationSearchSettings(reachInvAngstrom: Self.reach),
            originX: StructurePhaseMappingTests.origin, originY: StructurePhaseMappingTests.origin, invAngstromPerPixel: StructurePhaseMappingTests.q)
        #expect(mapped.match(pattern: p.scan[rich], matrixOrientationOf: rich) == general)
        #expect((general.candidates.first?.margin ?? 0) > 0)
    }

    /// A position the run was told to leave out has no match.
    @Test func aPositionThatWasNotRunHasNoMatch() throws {
        let p = try StructurePhaseMappingTests.planted()
        let side = StructurePhaseMappingTests.side
        var chosen = [Bool](repeating: true, count: p.scan.count)
        chosen[0] = false
        let mapped = try #require(try StructurePhaseMappingTests.map(p.scan, width: side, height: side, positions: chosen))
        #expect(mapped.match(at: 0, peaks: p.scan[0]) == nil && mapped.match(at: 1, peaks: p.scan[1]) != nil)
    }
}
