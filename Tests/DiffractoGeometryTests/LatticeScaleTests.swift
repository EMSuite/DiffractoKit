//
//  LatticeScaleTests.swift
//  DiffractoKit#289: the linear scale from the spots of a crystal on a stated zone axis. Planted truth: the zone's reflections
//  at a known scale, in-plane angle and origin. The tolerance of the noise-free plants is `assert_allclose`'s default (relative
//  1e-7): py4DSTEM's `get_dq_from_indexed_peaks`, whose least squares this is, ships no test and states none.
//

import Testing
import Foundation
import simd
import DiffractoCore
import DiffractoScattering
import DiffractoKitTestSupport
@testable import DiffractoGeometry

@Suite("LinearScale.estimateOnZoneAxis")
struct LatticeScaleTests {
    static let deltaQ = 0.01, angle = 0.2
    static let origin = SIMD2<Double>(127.3, 130.8)
    static let relativeTolerance = 1e-7

    struct Plant {
        /// Every spot of the pattern, pixels from the origin.
        var spots: [(hkl: MillerIndex, p: SIMD2<Double>)] = []
        /// The pattern repeated over a scan, detector pixels.
        func scan(_ count: Int = 12) -> [[SIMD2<Double>]] {
            [[SIMD2<Double>]](repeating: spots.map { $0.p + LatticeScaleTests.origin }, count: count)
        }
    }

    /// The spots of `crystal` down `zone` with |g| up to `reach`: its kinematic reflections that satisfy the zone law, and the
    /// ones in `extra` whatever the structure factor says.
    static func plant(_ crystal: CrystalStructure, _ zone: ZoneAxis, reach: Double, extra: [MillerIndex] = [],
                      without: (MillerIndex) -> Bool = { _ in false }) throws -> Plant {
        let beam = try #require(zone.cartesian(in: crystal.cell))
        let basis = ZoneAxis.detectorBasis(beam)
        let list = try crystal.kinematicReflections(kMax: reach, retainingAll: false)
        var hkls: [MillerIndex] = []
        for r in list.kept {
            let h = r.structureFactor.hkl
            if h.h * zone.u + h.k * zone.v + h.l * zone.w == 0, !without(h) { hkls.append(h) }
        }
        var out = Plant()
        for h in hkls + extra {
            let g = crystal.cell.gVector(h)
            let x = simd_dot(g, basis.columns.0) / deltaQ, y = simd_dot(g, basis.columns.1) / deltaQ
            let p = SIMD2<Double>(cos(angle) * x - sin(angle) * y, sin(angle) * x + cos(angle) * y)
            out.spots.append((hkl: h, p: p))
        }
        return out
    }

    static func estimate(_ scan: [[SIMD2<Double>]], _ crystal: CrystalStructure, _ zone: ZoneAxis, unobserved: Double = 5,
                         prior: Double? = nil) throws -> LatticeScaleEstimate {
        try LinearScale.estimateOnZoneAxis(peaksPerPosition: scan, origin: origin, crystal: crystal, zoneAxis: zone,
                                           unobservedRadiusPixels: unobserved, priorScale: prior)
    }

    static func isTwoHundred(_ h: MillerIndex) -> Bool { h.h * h.h + h.k * h.k + h.l * h.l == 4 }

    /// The error `estimateOnZoneAxis` throws, nil when it answers.
    static func refusal(_ scan: [[SIMD2<Double>]], _ crystal: CrystalStructure, _ zone: ZoneAxis, unobserved: Double = 5,
                        prior: Double? = nil) throws -> LatticeScaleError? {
        do { _ = try estimate(scan, crystal, zone, unobserved: unobserved, prior: prior); return nil } catch let e as LatticeScaleError { return e }
    }

    /// Every planted pattern gives its scale back: cubic, diamond and hexagonal cells on seven zone axes, a reach of one ring
    /// up to several. Every peak is indexed with a family member of its own length, and predicted where it lies.
    /// Mutations: the scale read off the starting spot alone; the zone law left out (the zone's reflections mixed with others).
    @Test func aPlantedScaleComesBack() throws {
        let al = CrystalPresets.aluminum, si = CrystalPresets.silicon, mg = CrystalPresets.magnesium
        let cases: [(CrystalStructure, ZoneAxis)] = [
            (al, ZoneAxis(0, 0, 1)), (al, ZoneAxis(0, 1, 1)), (al, ZoneAxis(1, 1, 1)), (al, ZoneAxis(1, 1, 2)),
            (si, ZoneAxis(1, 1, 0)), (mg, ZoneAxis(0, 0, 1)), (mg, ZoneAxis(1, 0, 0)),
        ]
        for (crystal, zone) in cases {
            for reach in [0.72, 1.0, 1.15] {
                let plant = try Self.plant(crystal, zone, reach: reach)
                let r = try Self.estimate(plant.scan(), crystal, zone)
                let place = "\(zone) reach \(reach)"
                #expect(abs(r.invAngstromPerPixel / Self.deltaQ - 1) <= Self.relativeTolerance, "\(place): \(r.invAngstromPerPixel)")
                #expect(r.matchedPeaks == r.totalPeaks && r.totalPeaks == 12 * plant.spots.count, "\(place): \(r.matchedPeaks) of \(r.totalPeaks)")
                #expect(r.reflections.count == plant.spots.count && r.rmsResidualPixels < 1e-5, "\(place): rms \(r.rmsResidualPixels)")
                #expect(r.positionCount == 12 && (r.medianAbsoluteDeviation ?? 1) < 1e-12)
                let beam = try #require(zone.cartesian(in: crystal.cell))
                let basis = ZoneAxis.detectorBasis(beam)
                for f in r.reflections {
                    let g = crystal.cell.gVector(f.hkl)
                    #expect(abs(simd_length(g) - simd_length(f.measuredPixels) * Self.deltaQ) < 1e-7, "\(place): \(f.hkl)")
                    // The documented meaning of the in-plane angle.
                    let x = simd_dot(g, basis.columns.0) / r.invAngstromPerPixel
                    let y = simd_dot(g, basis.columns.1) / r.invAngstromPerPixel * (r.isMirrored ? -1 : 1)
                    let c = cos(r.inPlaneRotationRad), s = sin(r.inPlaneRotationRad)
                    let predicted = SIMD2<Double>(c * x - s * y, s * x + c * y)
                    #expect(simd_distance(predicted, f.measuredPixels) < 1e-4, "\(place): \(f.hkl)")
                }
            }
        }
    }

    /// The same number as py4DSTEM's `get_dq_from_indexed_peaks` for the same indexing: dq = 1 / (c a), c the least squares of
    /// q = c sqrt(h² + k² + l²), written out here (read at 0.14.18; run on this plant without noise it gives 0.01).
    @Test func theScaleIsPy4DSTEMsLeastSquares() throws {
        let al = CrystalPresets.aluminum
        let r = try Self.estimate(try Self.plant(al, ZoneAxis(0, 0, 1), reach: 1.15).scan(), al, ZoneAxis(0, 0, 1))
        var qd = 0.0, dd = 0.0
        for f in r.reflections {
            let h = f.hkl
            let d = Double(h.h * h.h + h.k * h.k + h.l * h.l).squareRoot()
            qd += simd_length(f.measuredPixels) * d
            dd += d * d
        }
        let reference = dd / (qd * 4.0495)
        #expect(abs(r.invAngstromPerPixel / reference - 1) <= Self.relativeTolerance)
    }

    /// Aluminium on [001]: {200} and {220} are one square net at two scales, √2 apart and turned by 45°. Out to {220} only the
    /// empty places inside the first spot tell them apart; out to {400} a {420} is missing between the spots as well. The
    /// answer says which, and names the scale it ruled out.
    /// Mutation: the empty inner places not counted (the first case becomes a tie).
    @Test func onACubeAxisTheAnswerSaysWhatToldTheTwoSquareNetsApart() throws {
        let al = CrystalPresets.aluminum, zone = ZoneAxis(0, 0, 1)
        let expected: [(reach: Double, by: LatticeScaleEvidence)] = [(0.72, .innerReflections), (1.0, .absentReflections)]
        for e in expected {
            let r = try Self.estimate(try Self.plant(al, zone, reach: e.reach).scan(), al, zone)
            #expect(Self.isTwoHundred(r.innermost) && r.decidedBy == e.by, "reach \(e.reach): \(r.innermost), \(r.decidedBy)")
            let rival = try #require(r.rivals.first { $0.ruledOutBy == e.by })
            #expect(abs(rival.invAngstromPerPixel / Self.deltaQ - 2.0.squareRoot()) < 1e-6, "\(rival)")
            #expect(rival.innermost == MillerIndex(2, 2, 0), "\(rival)")
            #expect(r.explanation.contains("(2 2 0)"), "\(r.explanation)")
        }
    }

    /// All four {200} hidden behind a beam stop. Out to {420}, which the wrong net cannot place, the scale is right. Out to
    /// {400} the pattern is a square with its diagonal and nothing else: two scales fit it, and the call refuses and names both.
    /// A scale known to 4 % decides it; one that fits neither does not.
    /// Mutation: the unobserved radius not read (the refusal becomes a scale √2 too small).
    @Test func hiddenInnerDisksAreRefusedWhenNothingElseDecides() throws {
        let al = CrystalPresets.aluminum, zone = ZoneAxis(0, 0, 1)
        let wide = try Self.plant(al, zone, reach: 1.15, without: Self.isTwoHundred).scan()
        let r = try Self.estimate(wide, al, zone, unobserved: 60)
        #expect(abs(r.invAngstromPerPixel / Self.deltaQ - 1) <= Self.relativeTolerance && r.decidedBy == .absentReflections, "\(r.decidedBy)")

        let narrow = try Self.plant(al, zone, reach: 1.0, without: Self.isTwoHundred).scan()
        let refused = try Self.refusal(narrow, al, zone, unobserved: 60)
        guard case .ambiguous(_, let first, _, let second)? = refused else { Issue.record("not refused as a tie: \(String(describing: refused))"); return }
        let scales = [first, second].sorted()
        #expect(abs(scales[0] / Self.deltaQ - 0.5.squareRoot()) < 1e-6 && abs(scales[1] / Self.deltaQ - 1) < 1e-6, "\(scales)")
        #expect(refused?.errorDescription?.contains("Two scales fit equally well") == true)

        let decided = try Self.estimate(narrow, al, zone, unobserved: 60, prior: 0.0104)
        #expect(abs(decided.invAngstromPerPixel / Self.deltaQ - 1) <= Self.relativeTolerance && decided.decidedBy == .priorScale)
        let useless = try Self.refusal(narrow, al, zone, unobserved: 60, prior: 0.02)
        guard case .ambiguous? = useless else { Issue.record("a prior that fits neither scale decided: \(String(describing: useless))"); return }
    }

    /// KNOWN LIMIT, pinned: the same pattern when the caller does not say that the centre is hidden. The spots then read as the
    /// {200} net, √2 too small a scale, and the answer says that only the empty inner places decided. A prior scale that
    /// supports the hidden one turns it into a refusal.
    @Test func hiddenInnerDisksNobodyMentionedAreAnsweredWithTheReason() throws {
        let al = CrystalPresets.aluminum, zone = ZoneAxis(0, 0, 1)
        let narrow = try Self.plant(al, zone, reach: 1.0, without: Self.isTwoHundred).scan()
        let r = try Self.estimate(narrow, al, zone)
        #expect(abs(r.invAngstromPerPixel / Self.deltaQ - 0.5.squareRoot()) < 1e-6 && r.decidedBy == .innerReflections)
        #expect(r.explanation.contains("not certain"))
        let refused = try Self.refusal(narrow, al, zone, prior: 0.0104)
        guard case .priorDisagrees(_, let found, _, let prior)? = refused else { Issue.record("not refused: \(String(describing: refused))"); return }
        #expect(abs(found / Self.deltaQ - 0.5.squareRoot()) < 1e-6 && abs(prior / Self.deltaQ - 1) < 1e-6)
    }

    /// A detector that finds the direct beam too, 0.3 px off the origin, with nothing said to be hidden: the answer, its
    /// evidence, the refusal of a prior scale that fits the hidden net and the peak count are those without the beam peak.
    /// Mutation: only a peak exactly at the origin dropped (the evidence becomes `.absentReflections`, the refusal an answer).
    @Test func theDirectBeamAmongThePeaksIsNotASpot() throws {
        let al = CrystalPresets.aluminum, zone = ZoneAxis(0, 0, 1)
        let beamPeak = Self.origin + SIMD2<Double>(0.3, 0)
        let narrow = try Self.plant(al, zone, reach: 0.72).scan()
        let clean = try Self.estimate(narrow, al, zone, unobserved: 0)
        let r = try Self.estimate(narrow.map { $0 + [beamPeak] }, al, zone, unobserved: 0)
        #expect(r == clean && r.decidedBy == .innerReflections, "\(r.decidedBy)")

        let hidden = try Self.plant(al, zone, reach: 1.0, without: Self.isTwoHundred).scan().map { $0 + [beamPeak] }
        let refused = try Self.refusal(hidden, al, zone, unobserved: 0, prior: 0.0104)
        guard case .priorDisagrees? = refused else { Issue.record("not refused: \(String(describing: refused))"); return }
    }

    /// The same beam further off, where it is kept as a peak: 0.8 px off with jitter (some of its peaks within 1 px, some not), 1.6
    /// and 2.8 px off. No net explains it, so the scale, the evidence and the refusal stay.
    /// Mutation: the innermost peak taken for the innermost spot (the evidence becomes `.absentReflections`, the refusal an answer).
    @Test func aDirectBeamOffTheOriginChangesNoEvidence() throws {
        let al = CrystalPresets.aluminum, zone = ZoneAxis(0, 0, 1)
        let narrow = try Self.plant(al, zone, reach: 0.72).scan()
        let hidden = try Self.plant(al, zone, reach: 1.0, without: Self.isTwoHundred).scan()
        for (distance, jitter) in [(0.8, 0.4), (1.6, 0.2), (2.8, 0.2)] {
            func withBeam(_ scan: [[SIMD2<Double>]]) -> [[SIMD2<Double>]] {
                scan.enumerated().map { i, peaks in
                    let turn = 2.4 * Double(i)
                    return peaks + [Self.origin + SIMD2<Double>(distance + jitter * cos(turn), jitter * sin(turn))]
                }
            }
            let r = try Self.estimate(withBeam(narrow), al, zone, unobserved: 0)
            #expect(abs(r.invAngstromPerPixel / Self.deltaQ - 1) <= Self.relativeTolerance && r.decidedBy == .innerReflections,
                    "\(distance) px: \(r.invAngstromPerPixel), \(r.decidedBy)")
            let refused = try Self.refusal(withBeam(hidden), al, zone, unobserved: 0, prior: 0.0104)
            guard case .priorDisagrees? = refused else {
                Issue.record("\(distance) px, not refused: \(String(describing: refused))")
                continue
            }
        }
    }

    /// Two, then three, of the four {200} missing everywhere (a mask, a tilt): the one that is measured shows the family, so the
    /// scale stays. Mutation: a missing reflection counted although an equivalent is measured (three missing: √2 too small).
    @Test func someMissingInnerDisksDoNotMoveTheScale() throws {
        let al = CrystalPresets.aluminum, zone = ZoneAxis(0, 0, 1)
        let missing: [Set<MillerIndex>] = [
            [MillerIndex(2, 0, 0), MillerIndex(-2, 0, 0)], [MillerIndex(2, 0, 0), MillerIndex(-2, 0, 0), MillerIndex(0, 2, 0)],
        ]
        for gone in missing {
            for reach in [0.72, 1.0, 1.15] {
                let r = try Self.estimate(try Self.plant(al, zone, reach: reach, without: { gone.contains($0) }).scan(), al, zone)
                #expect(abs(r.invAngstromPerPixel / Self.deltaQ - 1) <= Self.relativeTolerance, "\(gone.count) missing, reach \(reach): \(r.invAngstromPerPixel)")
            }
        }
    }

    /// Silicon on [110] with the forbidden {002} and {222} that double diffraction shows: the scale is right, those six spots are
    /// indexed and marked, and without them in the pattern nothing is said to be missing.
    /// Mutation: the double-diffraction reflections left out (six spots unexplained).
    @Test func doubleDiffractionSpotsAreIndexedAndNeverMissed() throws {
        let si = CrystalPresets.silicon, zone = ZoneAxis(1, 1, 0)
        let forbidden = [MillerIndex(0, 0, 2), MillerIndex(0, 0, -2), MillerIndex(2, -2, 2), MillerIndex(-2, 2, 2), MillerIndex(2, -2, -2),
                         MillerIndex(-2, 2, -2)]
        for extra in [forbidden, []] {
            let r = try Self.estimate(try Self.plant(si, zone, reach: 0.72, extra: extra).scan(), si, zone)
            #expect(abs(r.invAngstromPerPixel / Self.deltaQ - 1) <= Self.relativeTolerance)
            #expect(r.matchedPeaks == r.totalPeaks && r.reflections.filter(\.isDoubleDiffraction).count == extra.count)
            #expect(abs(r.agreement - 1) < 1e-9, "\(r.agreement)")
        }
    }

    /// A scan as a detector gives it: every disk found in 70 % of the positions, 0.3 px of jitter on each axis, two stray peaks
    /// per position. The scale is within five standard errors of the least squares, σ / √(Σ r²), and the spread over the
    /// positions is positive.
    @Test func jitterMissedDisksAndStrayPeaksMoveTheScaleWithinTheLeastSquaresError() throws {
        let al = CrystalPresets.aluminum, zone = ZoneAxis(0, 0, 1)
        let plant = try Self.plant(al, zone, reach: 1.0)
        var random = LatticeScaleRandom(state: 7)
        var scan: [[SIMD2<Double>]] = []
        var squares = 0.0
        for _ in 0 ..< 60 {
            var peaks: [SIMD2<Double>] = []
            for s in plant.spots where random.uniform() < 0.7 {
                let jitter = SIMD2<Double>(random.normal(), random.normal())
                let place: SIMD2<Double> = s.p + Self.origin
                peaks.append(place + jitter * 0.3)
                squares += simd_length_squared(s.p)
            }
            for _ in 0 ..< 2 {
                let x: Double = 180 * random.uniform() - 90
                let y: Double = 180 * random.uniform() - 90
                peaks.append(Self.origin + SIMD2<Double>(x, y))
            }
            scan.append(peaks)
        }
        let r = try Self.estimate(scan, al, zone)
        #expect(abs(r.invAngstromPerPixel / Self.deltaQ - 1) < 5 * 0.3 / squares.squareRoot(), "\(r.invAngstromPerPixel)")
        #expect(Self.isTwoHundred(r.innermost) && r.reflections.count == plant.spots.count)
        #expect((r.medianAbsoluteDeviation ?? 0) > 0 && r.positionCount == 60 && r.matchedPeaks < r.totalPeaks)
    }

    /// A monoclinic net has a handedness: seen from the other side (y turned round) the scale is the same and the answer says so.
    /// Mutation: the mirrored net not tried.
    @Test func aNetSeenFromTheOtherSideIsFoundAndSaidSo() throws {
        let crystal = IndexPresets.mP, zone = ZoneAxis(0, 1, 0)
        let plant = try Self.plant(crystal, zone, reach: 0.7)
        for flipped in [false, true] {
            let turnedRound = 2 * Self.origin.y
            let scan: [[SIMD2<Double>]] = plant.scan().map { peaks in
                peaks.map { p -> SIMD2<Double> in flipped ? SIMD2<Double>(p.x, turnedRound - p.y) : p }
            }
            let r = try Self.estimate(scan, crystal, zone)
            #expect(abs(r.invAngstromPerPixel / Self.deltaQ - 1) <= Self.relativeTolerance && r.isMirrored == flipped, "flipped \(flipped)")
        }
    }

    /// What is refused, in words: one row of spots, no spot, a pattern that is not this zone's, and inputs out of range.
    @Test func whatFixesNoScaleIsRefused() throws {
        let al = CrystalPresets.aluminum, zone = ZoneAxis(0, 0, 1)
        let plant = try Self.plant(al, zone, reach: 1.15)
        let row = plant.spots.filter { $0.hkl.k == 0 }.map { $0.p + Self.origin }
        #expect(try Self.refusal([row], al, zone) == LatticeScaleError.tooFewSpots(row.count))
        #expect(try Self.refusal([], al, zone) == LatticeScaleError.tooFewSpots(0))
        for wrong in [ZoneAxis(1, 1, 1), ZoneAxis(0, 1, 1)] {
            let refused = try Self.refusal(plant.scan(), al, wrong)
            guard case .poorFit? = refused else { Issue.record("\(wrong) fitted: \(String(describing: refused))"); continue }
        }
        let outOfRange: [(unobserved: Double, axis: ZoneAxis, prior: Double)] = [
            (Double.nan, zone, 0.01), (-1.0, zone, 0.01), (5.0, ZoneAxis(0, 0, 0), 0.01), (5.0, zone, 0.0),
        ]
        for (unobserved, axis, prior) in outOfRange {
            let refused = try Self.refusal(plant.scan(), al, axis, unobserved: unobserved, prior: prior)
            guard case .invalidInput? = refused else { Issue.record("accepted: \(unobserved) \(axis) \(prior)"); continue }
        }
        let errors: [LatticeScaleError] = [.tooFewSpots(1), .poorFit(agreement: 0.3),
                                           .priorDisagrees(found: MillerIndex(2, 0, 0), foundScale: 0.007, prior: MillerIndex(2, 2, 0), priorScale: 0.01),
                                           .kinematic(.unsupportedElements([119])), .invalidInput("x")]
        for e in errors { #expect(e.errorDescription?.isEmpty == false) }
    }

    /// A documented limit: the {200} reflections of GaAs are so weak that their absence hardly counts against √2 times the
    /// scale, so the complete [001] pattern is a tie. A prior scale 4 % off decides it.
    @Test func weakInnerReflectionsNeedAPrior() throws {
        let gaAs = IndexPresets.structure(.cubic(a: 5.653), IndexPresets.fcc.map { AtomSite(z: 31, fractional: $0) }
            + IndexPresets.fcc.map { AtomSite(z: 33, fractional: $0 + SIMD3(0.25, 0.25, 0.25)) })
        let zone = ZoneAxis(0, 0, 1)
        let scan = try Self.plant(gaAs, zone, reach: 1.3).scan()
        let refused = try Self.refusal(scan, gaAs, zone)
        guard case .ambiguous(_, let first, _, let second)? = refused else { Issue.record("not refused as a tie: \(String(describing: refused))"); return }
        let scales = [first, second].sorted()
        #expect(abs(scales[0] / Self.deltaQ - 1) <= Self.relativeTolerance && abs(scales[1] / (Self.deltaQ * 2.0.squareRoot()) - 1) <= Self.relativeTolerance)
        let r = try Self.estimate(scan, gaAs, zone, prior: 0.0104)
        #expect(abs(r.invAngstromPerPixel / Self.deltaQ - 1) <= Self.relativeTolerance && r.decidedBy == .priorScale)
    }

    /// A scan of more than 400 positions is read at 400 of them at most: of 799, every second
    /// one.
    @Test func atMostFourHundredPositionsAreRead() throws {
        let p = SIMD2<Double>(40, 0), q = SIMD2<Double>(0, 40)
        // A stride of 2 reads the even positions alone; a stride of 1 would also see the odd ones.
        let peaks = (0..<799).map { $0.isMultiple(of: 2) ? [p] : [q] }
        let spots = LinearScale.returningSpots(peaks)
        #expect(spots.count == 1 && spots.first == p)
    }
}

/// A seeded generator (Knuth's LCG, as in the ring tests).
struct LatticeScaleRandom {
    var state: UInt64
    mutating func uniform() -> Double {
        state = state &* 6364136223846793005 &+ 1442695040888963407
        return Double(state >> 11) / Double(1 << 53)
    }
    mutating func normal() -> Double {
        let radius = (-2 * log(1 - uniform())).squareRoot()
        let turn = 2 * Double.pi * uniform()
        return radius * cos(turn)
    }
}
