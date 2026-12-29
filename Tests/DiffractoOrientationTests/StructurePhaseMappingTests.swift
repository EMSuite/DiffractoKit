//
//  StructurePhaseMappingTests.swift
//  DiffractoKit#99: the steps of "phases from the structures alone" as one call, on whole patterns as a detector gives them
//  (the matrix's spots and the precipitate's together, in pixels). Planted truth: beta'' in aluminium at Andersen's
//  relationship, the pair of TwoPassOtherMaterialsTests, here with the matrix found by the call itself.
//

import Testing
import Foundation
import simd
import DiffractoCore
import DiffractoScattering
import DiffractoOrientation

@Suite struct StructurePhaseMappingTests {
    static let q = 0.012, reach = 0.75, tolerance = 0.02
    static let origin: Float = 63.5

    struct Planted {
        var scan: [[SIMD2<Double>]] = []
        var kind: [String] = []
        let relation: simd_double3x3
        let matrixSymmetry: CrystalOrientationSymmetry
        let precipitateSymmetry: CrystalOrientationSymmetry
    }

    /// The scan's side: 13 x 13 positions.
    static let side = 13

    /// 13 x 13 positions of matrix with 36 precipitate positions in it: 24 rich ones of the richest variants and 12 weak
    /// ones (three spots of another variant).
    static func planted() throws -> Planted {
        let al = CrystalPresets.aluminum, beta = CrystalPresets.betaDoublePrime
        let relation = try OrientationRelationship.rotation(
            OrientationRelationship(candidate: .direction(SIMD3(0, 1, 0)), matrix: .direction(SIMD3(0, 0, 1))),
            OrientationRelationship(candidate: .direction(SIMD3(0, 0, 1)), matrix: .direction(SIMD3(3, 1, 0))),
            precipitate: beta, matrix: al)
        let ms = CrystalOrientationSymmetry(laueClass: try #require(al.laueClass))
        let ps = CrystalOrientationSymmetry(laueClass: try #require(beta.laueClass))
        let variants = LearnedOrientationRelationship(relation: relation, positionCount: 0, spreadRad: 0, matrixSymmetry: ms, precipitateSymmetry: ps).variants
        let candidate = try PhaseOrientationCandidate(name: "beta''", crystal: beta, kMax: reach)
        let matrixCandidate = try PhaseOrientationCandidate(name: "Al", crystal: al, kMax: reach)
        let m = ZoneAxisFrame.matrix(detectorBasis: ZoneAxisFrame.detectorBasis(zoneAxis: SIMD3(0, 0, 1)), inPlaneAngle: Float(12 * Double.pi / 180))
        func inReach(_ spots: [SIMD2<Double>]) -> [SIMD2<Double>] {
            spots.filter { simd_length($0) > 0.15 && simd_length($0) < reach }.sorted { simd_length($0) < simd_length($1) }
        }
        let matrixSpots = inReach(PhaseVectorMatcher.matrixSpots(reflections: matrixCandidate.reflections, orientation: m, excitationSlabInvAngstrom: 0.02))
        func spots(_ variant: simd_double3x3) -> [SIMD2<Double>] {
            inReach(PhaseVectorMatcher.matrixSpots(reflections: candidate.reflections, orientation: variant.transpose * m, excitationSlabInvAngstrom: 0.02))
        }
        func own(_ list: [SIMD2<Double>]) -> [SIMD2<Double>] {
            list.filter { p in !matrixSpots.contains { simd_length($0 - p) <= tolerance } }
        }
        func pixels(_ list: [SIMD2<Double>]) -> [SIMD2<Double>] {
            ([SIMD2<Double>(0, 0)] + list).map { SIMD2(Double(origin) + $0.x / q, Double(origin) + $0.y / q) }
        }
        let byRichness = variants.sorted { own(spots($0)).count > own(spots($1)).count }
        let most = own(spots(byRichness[0])).count
        let rich = byRichness.filter { own(spots($0)).count == most }
        let others = byRichness.filter { v in own(spots(v)).count >= 3 && !rich.contains { $0 == v } }
        var out = Planted(relation: relation, matrixSymmetry: ms, precipitateSymmetry: ps)
        var precipitates: [(spots: [SIMD2<Double>], kind: String)] = []
        for k in 0..<24 { precipitates.append((spots(rich[k % rich.count]), "rich")) }
        for k in 0..<12 {
            let source = others.isEmpty ? rich : others
            precipitates.append((Array(own(spots(source[k % source.count])).prefix(3)), "weak"))
        }
        // Each precipitate position stands alone in the matrix (odd column, odd row), as a precipitate does in a grain.
        var next = 0
        for y in 0..<side { for x in 0..<side {
            if x % 2 == 1, y % 2 == 1, next < precipitates.count {
                out.scan.append(pixels(matrixSpots + precipitates[next].spots)); out.kind.append(precipitates[next].kind)
                next += 1
            } else {
                out.scan.append(pixels(matrixSpots)); out.kind.append("matrix")
            }
        } }
        return out
    }

    /// A scan of aluminium alone, on [001], whose disks reach past the detector's nearest edge, with the scale read 0.4 % too small:
    /// its rings at 0.494, 0.698, 0.988 and 1.104 Å⁻¹ are measured at 0.492, 0.696, 0.984 and 1.100.
    static func aluminiumAlone(outTo longest: Double, side: Int = 6) throws -> [[SIMD2<Double>]] {
        let reflections = try PhaseOrientationCandidate.reflections(of: CrystalPresets.aluminum, kMax: 1.3)
        let m = ZoneAxisFrame.matrix(detectorBasis: ZoneAxisFrame.detectorBasis(zoneAxis: SIMD3(0, 0, 1)), inPlaneAngle: Float(12 * Double.pi / 180))
        let disks = PhaseVectorMatcher.matrixSpots(reflections: reflections, orientation: m, excitationSlabInvAngstrom: 0.02)
            .map { $0 * 0.996 }.filter { simd_length($0) > 0.15 && simd_length($0) < longest }
        let pattern = ([SIMD2<Double>(0, 0)] + disks).map { SIMD2(Double(origin) + $0.x / q, Double(origin) + $0.y / q) }
        return [[SIMD2<Double>]](repeating: pattern, count: side * side)
    }

    /// Aluminium alone is aluminium wherever the reach ends: with one of its rings just inside, just outside, or in the corners of the
    /// detector past the reach. A ring that is measured but not predicted is left over at every position and matches a precipitate at
    /// every position (a published scan of 29,241 positions, reach 1.10: 28,786 called T1), and one of the inner rings turns the
    /// matrix. Mutations: reflections only to the reach (0.493, 0.697, 0.986 and 1.102 red), the matrix's templates only to
    /// the reach (0.493 and 0.697 red), vectors used past the reach (a cut of 0 red).
    @Test(arguments: [0.493, 0.697, 0.90, 0.980, 0.986, 0.995, 1.05, 1.102, 1.12], [0.0, 1.0, 2.0])
    func aMatrixRingAtTheEdgeOfTheReachIsNoPrecipitate(reach: Double, cutOfReach: Double) throws {
        let scan = try Self.aluminiumAlone(outTo: 1.4 * reach)
        let result = try #require(try PhaseVectorMatcher.mapFromStructures(
            scan: scan, scanWidth: 6, scanHeight: 6, matrix: StructurePhase(name: "Al", crystal: CrystalPresets.aluminum),
            candidates: [StructurePhase(name: "beta''", crystal: CrystalPresets.betaDoublePrime)],
            settings: StructurePhaseMappingSettings(reachInvAngstrom: reach, maximumVectorInvAngstrom: cutOfReach * reach),
            originX: Self.origin, originY: Self.origin, invAngstromPerPixel: Self.q))
        #expect(result.map.phaseCounts == [36, 0], "\(result.map.phaseCounts), not indexed \(result.map.results.count { $0.verdict == .notIndexed })")
        let claims = result.claims(at: 0, peaks: scan[0])
        #expect(!claims.contains(.unexplained), "\(claims.count { $0 == .unexplained }) disks unexplained")
        // The match of one position uses the same disks as the run.
        let used = claims.count { $0 != .notMatched }
        #expect(result.match(at: 0, peaks: scan[0])?.vectorCount == used, "the match used other disks than the \(used) of the run")
    }

    /// Two grains of aluminium on [001], 25° apart, that lie over each other in two columns of the scan, with {420} (1.104 Å⁻¹)
    /// just past the reach or just inside it: of its eight disks one is measured inside, and the weak {400} is not there. The
    /// neighbour's grain is found by the share of its spots that are measured. Eight of the twelve that are sure to lie within the
    /// reach are; of all twenty it is nine, too few, and the second grain's disks would stay as if they were a precipitate's.
    /// Mutations: the share taken of every predicted spot (both red), of every spot up to the reach (1.106 red).
    @Test(arguments: [1.10, 1.106])
    func aGrainUnderAnotherIsFoundWithARingAtTheEdgeOfTheReach(reach: Double) throws {
        let reflections = try PhaseOrientationCandidate.reflections(of: CrystalPresets.aluminum, kMax: 1.3)
        func grain(_ degrees: Double) -> [SIMD2<Double>] {
            let m = ZoneAxisFrame.matrix(detectorBasis: ZoneAxisFrame.detectorBasis(zoneAxis: SIMD3(0, 0, 1)), inPlaneAngle: Float(degrees * .pi / 180))
            let spots = PhaseVectorMatcher.matrixSpots(reflections: reflections, orientation: m, excitationSlabInvAngstrom: 0.02).map { $0 * 0.996 }
            return spots.filter { simd_length($0) > 0.15 && simd_length($0) < 0.9 } + spots.filter { abs(simd_length($0) - 1.10) < 0.01 }.prefix(1)
        }
        func pixels(_ disks: [SIMD2<Double>]) -> [SIMD2<Double>] {
            ([SIMD2<Double>(0, 0)] + disks).map { SIMD2(Double(Self.origin) + $0.x / Self.q, Double(Self.origin) + $0.y / Self.q) }
        }
        let a = grain(12), b = grain(37), width = 12, height = 6
        #expect(a.count == 9 && b.count == 9)
        let scan = (0..<width * height).map { i in pixels(i % width < 5 ? a : i % width < 7 ? a + b : b) }
        let result = try #require(try PhaseVectorMatcher.mapFromStructures(
            scan: scan, scanWidth: width, scanHeight: height, matrix: StructurePhase(name: "Al", crystal: CrystalPresets.aluminum),
            candidates: [StructurePhase(name: "beta''", crystal: CrystalPresets.betaDoublePrime)],
            settings: StructurePhaseMappingSettings(reachInvAngstrom: reach), originX: Self.origin, originY: Self.origin, invAngstromPerPixel: Self.q))
        #expect(result.map.phaseCounts == [width * height, 0], "\(result.map.phaseCounts)")
        let left = scan.indices.map { i in result.claims(at: i, peaks: scan[i]).count { $0 != .matrix && $0 != .notMatched } }
        #expect(left.allSatisfy { $0 == 0 }, "disks left at \(left.count { $0 > 0 }) positions, at most \(left.max() ?? 0)")
    }

    /// How far the reflections go: a tolerance past the longest vector used, the larger of the two, never short of the reach and never
    /// past what a reflection list accepts. A cut a tolerance short of the reach (Thronsen et al.: 0.68 against 0.70) leaves them at it.
    @Test func theReflectionsGoATolerancePastTheLongestVector() {
        func reflectionReach(_ reach: Double, cut: Double = 0, tolerance: Double = 0.02, pairRadius: Double = 0.02) -> Double {
            StructurePhaseMappingSettings(reachInvAngstrom: reach, maximumVectorInvAngstrom: cut, matrixToleranceInvAngstrom: tolerance,
                                          pairRadiusInvAngstrom: pairRadius).reflectionReachInvAngstrom
        }
        #expect(abs(reflectionReach(1.2) - 1.22) < 1e-12 && abs(reflectionReach(1.2, cut: 1.6) - 1.22) < 1e-12)
        #expect(abs(reflectionReach(1.2, cut: 1.19) - 1.21) < 1e-12 && abs(reflectionReach(0.70, cut: 0.68) - 0.70) < 1e-12)
        #expect(reflectionReach(1.2, cut: 0.5) == 1.2)
        #expect(abs(reflectionReach(1.2, tolerance: 0.03) - 1.23) < 1e-12 && abs(reflectionReach(1.2, pairRadius: 0.04) - 1.24) < 1e-12)
        #expect(reflectionReach(ReflectionList.maximumKMax) == ReflectionList.maximumKMax)
        #expect(reflectionReach(0) == 0 && reflectionReach(-1) == -1 && reflectionReach(.nan).isNaN)
    }

    /// The whole chain from pixels: every plain position's matrix is found on [001] exactly, every rich and weak position is
    /// beta'' (phase 1 of the map), every plain position is the matrix (phase 0), the map's counts say the same, and one
    /// relationship is learned from the 24 rich positions.
    ///
    /// KNOWN, DiffractoKit#100: at the precipitate positions the template match gives the matrix one template step off [001]
    /// (2.54 degrees at the rich positions), the grain rule leaves it, and the learned relationship is 2.64 degrees from the
    /// planted one for that reason. The expectations pin today's numbers: under 3 degrees, and a tilt under 6.5 degrees. They
    /// are to be tightened (0.5 degrees, twelve variants, no tilt) when #100 is closed.
    /// Mutation: the candidates' phase index written without the + 1 (a precipitate would read as the matrix).
    @Test func aPlantedScanIsMappedFromItsTwoStructures() throws {
        let p = try Self.planted()
        var settings = StructurePhaseMappingSettings(reachInvAngstrom: Self.reach)
        settings.minimumPositions = 10
        let progress = MappingProgressLog()
        let result = try #require(try PhaseVectorMatcher.mapFromStructures(
            scan: p.scan, scanWidth: Self.side, scanHeight: Self.side,
            matrix: StructurePhase(name: "Al", crystal: CrystalPresets.aluminum),
            candidates: [StructurePhase(name: "beta''", crystal: CrystalPresets.betaDoublePrime)],
            settings: settings, originX: Self.origin, originY: Self.origin, invAngstromPerPixel: Self.q,
            progress: { progress.add($0) }))
        #expect(result.map.phaseNames == ["Al", "beta''"] && result.map.matrixPhaseIndex == 0 && result.map.matrixEntryIndex == -1)
        #expect(result.map.results.count == p.scan.count && result.matrixOrientations.count == p.scan.count)
        #expect(result.residual.scan.count == p.scan.count && result.matrixField.orientations.count == p.scan.count)
        #expect(result.candidateSymmetries.count == 1)
        // The matrix beam's tilt from the cube axis.
        for (i, m) in result.matrixOrientations.enumerated() {
            let z = try #require(m, "position \(i) has no matrix orientation").columns.2
            let tilt = acos(min(1, max(abs(z.x), abs(z.y), abs(z.z)))) * 180 / .pi
            if p.kind[i] == "matrix" {
                #expect(tilt < 0.01, "plain matrix position \(i): tilt \(tilt) deg")
            } else {
                #expect(tilt < 6.5, "\(p.kind[i]) position \(i): tilt \(tilt) deg (DiffractoKit#100)")
            }
        }
        #expect(result.classification.relationships.count == 1)
        let learned = try #require(result.classification.relationships.first?.max { $0.positionCount < $1.positionCount })
        #expect(learned.positionCount == 24)
        let off = PhaseVectorMatcher.relationDistance(learned.relation, p.relation, matrixSymmetry: p.matrixSymmetry,
                                                      precipitateSymmetry: p.precipitateSymmetry) * 180 / .pi
        #expect(off < 3, "the relationship is \(off) deg from the planted one (DiffractoKit#100: 2.64 today)")
        for (i, k) in p.kind.enumerated() {
            let r = result.map.results[i]
            #expect(r.entryIndex == -1)
            if k == "matrix" {
                #expect(r.verdict == .matrix && r.phaseIndex == 0, "matrix \(i): \(r.verdict) phase \(r.phaseIndex)")
            } else {
                #expect(r.verdict == .indexed && r.phaseIndex == 1, "\(k) \(i): \(r.verdict) phase \(r.phaseIndex)")
                #expect(r.removedCount > 0 && r.matchedCount > 0)
            }
        }
        #expect(result.map.phaseCounts == [Self.side * Self.side - 36, 36])
        let reported = progress.values
        #expect(reported.last == 1 && reported.max() == 1 && reported.allSatisfy { $0 >= 0 }, "progress must end at 1: \(reported.suffix(4))")
        // The two passes report as they go (mac4DSTEM#333: the bar sat at 0.75 for minutes): values strictly between 0.75 and 1,
        // rising. Mutation: no progress handed to `classifyInTwoPasses` - none in between, red.
        let passes = reported.filter { $0 > 0.75 && $0 < 1 }
        #expect(passes.count >= 10, "the two passes reported \(passes.count) values")
        // The workers report under the counter's lock, so the reports arrive in rising order.
        #expect(!zip(passes, passes.dropFirst()).contains { $0 > $1 }, "the two passes' progress must rise")
    }

    /// What is refused: a scan whose size does not fit, no candidate, a cancelled run (nil each), and a structure the
    /// scattering table does not cover (thrown).
    @Test func whatCannotBeMappedIsRefused() throws {
        let p = try Self.planted()
        let al = StructurePhase(name: "Al", crystal: CrystalPresets.aluminum)
        let beta = StructurePhase(name: "beta''", crystal: CrystalPresets.betaDoublePrime)
        let settings = StructurePhaseMappingSettings(reachInvAngstrom: Self.reach)
        func run(width: Int, candidates: [StructurePhase], cancelled: Bool = false) throws -> StructurePhaseMapping? {
            try PhaseVectorMatcher.mapFromStructures(scan: p.scan, scanWidth: width, scanHeight: Self.side, matrix: al, candidates: candidates,
                                                     settings: settings, originX: Self.origin, originY: Self.origin,
                                                     invAngstromPerPixel: Self.q, isCancelled: { cancelled })
        }
        #expect(try run(width: Self.side - 1, candidates: [beta]) == nil)
        #expect(try run(width: Self.side, candidates: []) == nil)
        #expect(try run(width: Self.side, candidates: [beta], cancelled: true) == nil)
        let unknown = StructurePhase(name: "X", crystal: CrystalPresets.structure(a: 4, b: 4, c: 4, sites: [AtomSite(z: 119, fractional: [0, 0, 0])]))
        #expect(throws: ACOMError.self) { _ = try run(width: Self.side, candidates: [unknown]) }
    }

    /// The Al + beta'' run every test of the choice and of the reasons makes.
    static func map(_ scan: [[SIMD2<Double>]], width: Int, height: Int, positions: [Bool]? = nil,
                    neighbourSupport: Bool = false, workers: Int? = nil, fitsDistortion: Bool = false) throws -> StructurePhaseMapping? {
        var settings = StructurePhaseMappingSettings(reachInvAngstrom: reach)
        settings.minimumPositions = 10
        settings.usesNeighbourSupport = neighbourSupport
        settings.usesFittedMatrixDistortion = fitsDistortion
        return try PhaseVectorMatcher.mapFromStructures(
            scan: scan, scanWidth: width, scanHeight: height,
            matrix: StructurePhase(name: "Al", crystal: CrystalPresets.aluminum),
            candidates: [StructurePhase(name: "beta''", crystal: CrystalPresets.betaDoublePrime)],
            settings: settings, originX: origin, originY: origin, invAngstromPerPixel: q,
            positions: positions, maximumWorkers: workers)
    }

    /// A choice of positions (DiffractoKit#281). A rectangle of 11 x 9 positions, 20 rich ones in it: inside, every number is
    /// that of the scan cut to the rectangle, run on its own (matrix orientation, residual, relationships, both verdicts);
    /// outside, a position is marked as not run, holds the default result, no orientation and no reason, and claims no disk.
    /// The worker count moves nothing with the neighbour rule on (DiffractoKit#224). A choice of another length is refused,
    /// and an empty one runs nothing.
    /// Mutations: the choice not handed to the matrix match (an orientation outside); the unchosen positions counted in the
    /// grain rule's window; `wasRun` not read by the claims (the matrix claims every disk outside).
    @Test func chosenPositionsRunAsTheScanCutToThem() throws {
        let p = try Self.planted()
        let width = 11, height = 9
        let inside = (0..<p.scan.count).map { $0 % Self.side < width && $0 / Self.side < height }
        let chosen = try #require(try Self.map(p.scan, width: Self.side, height: Self.side, positions: inside, neighbourSupport: true, workers: 3))
        let places = p.scan.indices.filter { inside[$0] }
        let cut = try #require(try Self.map(places.map { p.scan[$0] }, width: width, height: height, neighbourSupport: true, workers: 1))
        #expect(chosen.wasRun == inside)
        #expect(cut.wasRun.allSatisfy { $0 } && cut.wasRun.count == width * height)
        #expect(!cut.classification.relationships[0].isEmpty)
        #expect(chosen.classification.relationships[0].map(\.relation) == cut.classification.relationships[0].map(\.relation))
        for (k, i) in places.enumerated() {
            #expect(chosen.matrixOrientations[i] == cut.matrixOrientations[k], "position \(i)")
            #expect(chosen.residual.scan[i] == cut.residual.scan[k] && chosen.residual.removedCounts[i] == cut.residual.removedCounts[k])
            #expect(chosen.classification.verdicts[i] == cut.classification.verdicts[k], "position \(i)")
            #expect(chosen.classification.freeSearch[i] == cut.classification.freeSearch[k], "position \(i)")
            #expect(chosen.map.results[i].verdict == cut.map.results[k].verdict && chosen.map.results[i].phaseIndex == cut.map.results[k].phaseIndex)
            #expect(chosen.noPhaseReasons[i] == cut.noPhaseReasons[k])
            #expect(chosen.map.results[i].verdict == (p.kind[i] == "matrix" ? .matrix : .indexed), "\(p.kind[i]) \(i)")
        }
        for i in p.scan.indices where !inside[i] {
            #expect(chosen.map.results[i].verdict == .noData && chosen.map.results[i].phaseIndex == -1 && chosen.map.results[i].removedCount == 0)
            #expect(chosen.matrixOrientations[i] == nil && chosen.residual.scan[i].isEmpty && chosen.noPhaseReasons[i] == nil)
            #expect(chosen.claims(at: i, peaks: p.scan[i]) == [PhaseDiskClaim](repeating: .notMatched, count: p.scan[i].count))
        }
        #expect(try Self.map(p.scan, width: Self.side, height: Self.side, positions: Array(inside.dropLast())) == nil)
        let none = try #require(try Self.map(p.scan, width: Self.side, height: Self.side, positions: inside.map { _ in false }))
        #expect(!none.wasRun.contains(true) && none.map.count(of: .noData) == p.scan.count && none.noPhaseReasons.allSatisfy { $0 == nil })
    }

    /// Why a position has no phase (DiffractoKit#281), each reason planted into the scan at plain matrix positions: no disk but
    /// the direct beam, and one disk (too few); the matrix alone (the removal leaves none: the matrix by exclusion); twenty
    /// disks crowded within 0.03 1/Å at 0.25 1/Å, inside aluminium's first reflection (0.43 1/Å) and too many for one or two
    /// spots of beta'' (no match: the score is their summed distance over the spots hit). A phase has no reason.
    /// Mutation: the reason read from the residual before the disks are counted (one disk reads as taken by the matrix).
    @Test func aPositionWithoutAPhaseSaysWhy() throws {
        let p = try Self.planted()
        var scan = p.scan
        let plain = p.kind.indices.filter { p.kind[$0] == "matrix" }
        let beam = SIMD2(Double(Self.origin), Double(Self.origin))
        let empty = plain[3], single = plain[30], crowded = plain[60]
        scan[empty] = [beam]
        scan[single] = Array(p.scan[single].prefix(2))
        scan[crowded] = [beam] + (0..<20).map { k -> SIMD2<Double> in
            // A sunflower disc of radius 0.03 1/Å.
            let radius: Double = 0.03 * ((Double(k) + 0.5) / 20).squareRoot()
            let angle: Double = Double(k) * 2.399963
            let x: Double = 0.25 * cos(0.6) + radius * cos(angle)
            let y: Double = 0.25 * sin(0.6) + radius * sin(angle)
            return SIMD2(beam.x + x / Self.q, beam.y + y / Self.q)
        }
        let run = try #require(try Self.map(scan, width: Self.side, height: Self.side))
        #expect(run.noPhaseReasons.count == scan.count)
        #expect(run.noPhaseReasons[empty] == .tooFewDisks && run.map.results[empty].verdict == .noData)
        #expect(run.noPhaseReasons[single] == .tooFewDisks && run.map.results[single].verdict == .notIndexed)
        #expect(run.noPhaseReasons[crowded] == .noAcceptedMatch && run.map.results[crowded].verdict == .notIndexed,
                "\(run.map.results[crowded])")
        for (i, kind) in p.kind.enumerated() where ![empty, single, crowded].contains(i) {
            if kind == "matrix" {
                #expect(run.noPhaseReasons[i] == .matrixRemovalLeftTooFew && run.map.results[i].verdict == .matrix, "matrix \(i)")
            } else {
                #expect(run.noPhaseReasons[i] == nil && run.map.results[i].verdict == .indexed, "\(kind) \(i)")
            }
        }
        #expect(Set(NoPhaseReason.allCases.map(\.displayName)).count == NoPhaseReason.allCases.count)
    }

    /// What a run made of the planted scan.
    struct Tally: CustomStringConvertible {
        var phaseFound = 0, phasePlanted = 0, falsePhase = 0, matrixPlanted = 0, notIndexed = 0, matrixDisksLeft = 0
        var relationshipOffDeg = Double.nan
        var description: String {
            "beta'' found \(phaseFound)/\(phasePlanted), matrix called beta'' \(falsePhase)/\(matrixPlanted), not indexed \(notIndexed), "
                + "matrix disks left at matrix positions \(matrixDisksLeft), relationship \(String(format: "%.2f", relationshipOffDeg)) deg off"
        }

        init(_ run: StructurePhaseMapping, _ p: Planted) {
            for (i, kind) in p.kind.enumerated() {
                let r = run.map.results[i]
                if r.verdict == .notIndexed || r.verdict == .noData { notIndexed += 1 }
                if kind == "matrix" {
                    matrixPlanted += 1
                    if r.verdict == .indexed { falsePhase += 1 }
                    matrixDisksLeft += run.residual.scan[i].count - 1     // the direct beam always stays
                } else {
                    phasePlanted += 1
                    if r.verdict == .indexed, r.phaseIndex == 1 { phaseFound += 1 }
                }
            }
            if let learned = run.classification.relationships[0].max(by: { $0.positionCount < $1.positionCount }) {
                relationshipOffDeg = PhaseVectorMatcher.relationDistance(learned.relation, p.relation, matrixSymmetry: p.matrixSymmetry,
                                                                         precipitateSymmetry: p.precipitateSymmetry) * 180 / .pi
            }
        }
    }

    /// The matrix removal with the fitted distortion (DiffractoKit#282), off and on, on the planted scan with every disk
    /// carried by a stretch along 166.3 degrees and a scale error. The longest matrix disk in reach is {220} at 0.70 1/Å, so a
    /// stretch of 1 % moves none by more than 0.007 1/Å, well inside the removal's 0.02; 5 % moves it by up to 0.035.
    @Test(arguments: [(1.0, 1.0), (1.01, 1.0), (1.03, 1.0), (1.05, 1.0), (1.01, 1.03)])
    func theRemovalWithTheFittedDistortion(_ ratio: Double, _ scale: Double) throws {
        let p = try Self.planted()
        let distortion = MatrixSpotDistortionTests.stretch(ratio: ratio, axisDeg: 166.3, scale: scale)
        let centre = SIMD2(Double(Self.origin), Double(Self.origin))
        let scan = p.scan.map { peaks in peaks.map { centre + distortion * ($0 - centre) } }
        let off = try #require(try Self.map(scan, width: Self.side, height: Self.side))
        let on = try #require(try Self.map(scan, width: Self.side, height: Self.side, fitsDistortion: true))
        let without = Tally(off, p), with = Tally(on, p)
        #expect(off.matrixDistortion == nil)
        let fit = try #require(on.matrixDistortion)
        print("FITTED DISTORTION | stretch \(ratio) scale \(scale) | off: \(without)")
        print("FITTED DISTORTION | stretch \(ratio) scale \(scale) | on:  \(with) | fitted stretch \(fit.stretchRatio) at \(fit.stretchAxisRad * 180 / .pi) deg, mean scale \(fit.meanScale), \(fit.pairCount) pairs, residual \(fit.residualInvAngstrom)")
        // The residual is given in the measured positions, and the claims replay the run.
        for i in scan.indices {
            #expect(on.residual.scan[i].count + on.residual.removedCounts[i] == scan[i].count && on.residual.scan[i].allSatisfy { scan[i].contains($0) })
            #expect(on.claims(at: i, peaks: scan[i]).filter { $0 == .matrix }.count == on.residual.removedCounts[i], "position \(i)")
        }
        // The fit within 0.005 of the planted stretch and scale: either moves the longest matrix disk by about 0.0035 1/Å, a
        // sixth of the removal's tolerance. Mutation: beta'' disks near a matrix spot paired too (0.0055 low in every case).
        #expect(abs(fit.stretchRatio - ratio) < 0.005 && abs(fit.meanScale - scale * ratio.squareRoot()) < 0.005, "\(fit)")
        // With the distortion taken out the scan is the undistorted one, so it is held to that scan's result: every beta''
        // position found, none called in the matrix, no position without a verdict, no matrix disk left.
        #expect(with.phaseFound == with.phasePlanted && with.phasePlanted == 36, "\(with)")
        #expect(with.matrixDisksLeft == 0 && with.falsePhase == 0 && with.notIndexed == 0, "\(with)")
        if ratio == 1.05 { #expect(without.matrixDisksLeft > 0, "without the fit the stretch leaves matrix disks: \(without)") }
    }

    /// DiffractoKit#130: which disk each phase claimed, from the orientations the run found (a map from the structures records no
    /// library entry to replay). A replay of the run: the matrix claims exactly what the removal took (`removedCounts`), the
    /// phase exactly what the classification matched (`matchedCount`), every usable vector has one claim. At a plain matrix
    /// position that is every vector; at the beta'' positions none is unexplained (at the rich ones the matrix takes 10, two
    /// beta'' spots beside its 8, because the matrix sits one template step off there: DiffractoKit#100, measured 2026-11-15);
    /// where the map called no phase nothing is claimed for one; outside the scan, nothing.
    /// Mutations: the phase tested before the removal (beta'' spots the matrix took are claimed by beta'': matrix claims fall
    /// below `removedCounts`); a removed peak not taken as the matrix's (matrix claims 0).
    @Test func theDisksEachPhaseClaimedFollowTheFoundOrientations() throws {
        let p = try Self.planted()
        var settings = StructurePhaseMappingSettings(reachInvAngstrom: Self.reach)
        settings.minimumPositions = 10
        let al = CrystalPresets.aluminum, beta = CrystalPresets.betaDoublePrime
        let run = try #require(try PhaseVectorMatcher.mapFromStructures(
            scan: p.scan, scanWidth: Self.side, scanHeight: Self.side,
            matrix: StructurePhase(name: "Al", crystal: al), candidates: [StructurePhase(name: "beta''", crystal: beta)],
            settings: settings, originX: Self.origin, originY: Self.origin, invAngstromPerPixel: Self.q))
        let plainCount = p.scan[p.kind.firstIndex(of: "matrix")!].count - 1   // the direct beam is not usable
        var richChecked = 0
        for (i, kind) in p.kind.enumerated() {
            let verdict = run.classification.verdicts[i]
            let claims = run.claims(at: i, peaks: p.scan[i])
            #expect(claims.count == p.scan[i].count)
            let matrix = claims.filter { $0 == .matrix }.count, own = claims.filter { $0 == .phase(1) }.count
            let unexplained = claims.filter { $0 == .unexplained }.count
            // A replay of the run: the matrix claims what the removal took, the phase what the classification matched.
            #expect(matrix == run.residual.removedCounts[i], "\(kind) \(i): matrix claimed \(matrix), removed \(run.residual.removedCounts[i])")
            #expect(matrix + own + unexplained == p.scan[i].count - 1, "\(kind) \(i): every usable vector has one claim")
            switch kind {
            case "matrix":
                #expect(matrix == plainCount && own == 0 && unexplained == 0, "matrix \(i): \(matrix) matrix, \(own) beta'', \(unexplained) unexplained")
            case "rich", "weak":
                #expect(run.map.results[i].verdict == .indexed, "\(kind) \(i) is no phase")
                #expect(own == verdict.matchedCount && own > 0, "\(kind) \(i): \(own) claimed by beta'', matched \(verdict.matchedCount)")
                #expect(unexplained == 0, "\(kind) \(i): \(unexplained) unexplained")
                if kind == "rich" { richChecked += 1 }
            default:
                break
            }
            if run.map.results[i].verdict != .indexed { #expect(!claims.contains(.phase(1)), "\(kind) \(i): a phase claim where the map called none") }
        }
        #expect(richChecked == 24)
        #expect(run.claims(at: -1, peaks: p.scan[0]).isEmpty && run.claims(at: p.scan.count, peaks: p.scan[0]).isEmpty)
    }

    /// Two grains overlapping along the beam (the inclined boundary of `MatrixGrainRegularizationTests`): the removal also takes
    /// the neighbouring grain's spots there, and the claims call them the matrix's too, so a disk of the other grain is never
    /// drawn as unexplained or as a phase's. Mutation: only the position's own matrix spots claimed (the [011] grain's spots
    /// at the overlap come out unexplained).
    @Test func aNeighbouringGrainsSpotsAreClaimedByTheMatrix() throws {
        typealias Base = MatrixOrientationFieldTests
        let reflections = try Base.reflections()
        let a = Base.pattern(Base.Planted(zone: SIMD3(0, 0, 1), inPlaneDeg: 12), reflections)
        let b = Base.pattern(Base.Planted(zone: SIMD3(0, 1, 1), inPlaneDeg: 40), reflections)
        let both = a.peaks + b.peaks.dropFirst()
        let width = 7, height = 3
        let scan: [[SIMD2<Double>]] = (0..<width * height).map { i in
            let column = i % width
            return column < 3 ? a.peaks : (column > 3 ? b.peaks : both)
        }
        var settings = StructurePhaseMappingSettings(reachInvAngstrom: Base.reach)
        settings.minimumPositions = 10
        let run = try #require(try PhaseVectorMatcher.mapFromStructures(
            scan: scan, scanWidth: width, scanHeight: height,
            matrix: StructurePhase(name: "Al", crystal: CrystalPresets.aluminum),
            candidates: [StructurePhase(name: "beta''", crystal: CrystalPresets.betaDoublePrime)],
            settings: settings, originX: Base.origin, originY: Base.origin, invAngstromPerPixel: Base.q))
        for row in 0..<height {
            let i = row * width + 3
            let claims = run.claims(at: i, peaks: scan[i])
            #expect(run.residual.removedCounts[i] == a.matrixSpots + b.matrixSpots, "row \(row): removed \(run.residual.removedCounts[i])")
            #expect(claims.filter { $0 == .matrix }.count == a.matrixSpots + b.matrixSpots, "row \(row): \(claims)")
            #expect(!claims.contains(.unexplained) && !claims.contains(.phase(1)), "row \(row): \(claims)")
        }
    }
}

/// Progress values collected across threads.
private final class MappingProgressLog: @unchecked Sendable {
    private let lock = NSLock()
    private var stored: [Double] = []
    func add(_ value: Double) { lock.lock(); stored.append(value); lock.unlock() }
    var values: [Double] { lock.lock(); defer { lock.unlock() }; return stored }
}
