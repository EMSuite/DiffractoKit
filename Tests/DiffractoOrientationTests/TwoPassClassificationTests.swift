//
//  TwoPassClassificationTests.swift
//  Step 4 of "find phase orientations from the structure alone" (DiffractoKit#81): the two passes as one call. The free search
//  teaches the relationships; they are refined on the strong positions and every position is classified against the variants.
//  The free-search verdict is kept beside the final one, with the angle of its orientation to the learned relationship, so a
//  caller can say "this is the phase, but not at the relationship it takes elsewhere". Here on the residual alone; the whole
//  pattern, the firm rule and the neighbour rule are in TwoPassOtherMaterialsTests.
//  Planted truth: beta'' in aluminium at Andersen's relationship, as in OrientationRelationshipLearningTests.
//

import DiffractoKitTestSupport
import Testing
import Foundation
import simd
import DiffractoCore
import DiffractoScattering
import DiffractoOrientation

@Suite struct TwoPassClassificationTests {
    typealias Learning = OrientationRelationshipLearningTests

    /// The planted residual scan of `theScanIsClassified…`: 24 rich, 12 weak, 6 turned and 6 plain matrix positions.
    static func scan(_ s: Learning.Setup) -> (scan: [[SIMD2<Double>]], kind: [String]) {
        let rich = Learning.richVariants(s)
        func same(_ a: simd_double3x3, _ b: simd_double3x3) -> Bool {
            (0..<3).allSatisfy { c in (0..<3).allSatisfy { r in abs(a[c][r] - b[c][r]) < 1e-9 } }
        }
        let others = s.variants.filter { v in !same(v, rich[0]) && Learning.peaks(s, variant: v).count >= 3 }
        #expect(!others.isEmpty)
        var scan: [[SIMD2<Double>]] = []
        var kind: [String] = []
        for k in 0..<24 { scan.append(Learning.peaks(s, variant: rich[k % rich.count])); kind.append("rich") }
        for k in 0..<12 { scan.append(Learning.peaks(s, variant: others[k % others.count], count: 3)); kind.append("weak") }
        for _ in 0..<6 { scan.append(Learning.peaks(s, variant: rich[0], turnedDeg: 45)); kind.append("turned") }
        for _ in 0..<6 { scan.append([]); kind.append("matrix") }
        return (scan, kind)
    }

    /// The matrix orientation with the removal's in-plane correction applied predicts the spots the removal fitted: a field
    /// 3 degrees off and a correction of -3 degrees give the planted matrix orientation back.
    /// Mutation: the correction applied with the other sign.
    @Test func theCorrectedMatrixOrientationIsWhereTheRemovalPutIt() throws {
        let s = try Learning.setup()
        let off = ZoneAxisFrame.matrix(detectorBasis: ZoneAxisFrame.detectorBasis(zoneAxis: SIMD3(0, 0, 1)), inPlaneAngle: Float(15 * Double.pi / 180))
        let field = MatrixOrientationField(width: 2, height: 1, results: [.empty, .empty], orientations: [off, nil])
        let corrected = field.correctedOrientations(inPlaneCorrectionsRad: [-3 * .pi / 180, 0])
        #expect(corrected.count == 2 && corrected[1] == nil)
        let m = try #require(corrected[0])
        for c in 0..<3 { for r in 0..<3 { #expect(abs(m[c][r] - s.matrixOrientation[c][r]) < 1e-6) } }
        #expect(field.correctedOrientations(inPlaneCorrectionsRad: [0]).isEmpty, "a correction list of another length is refused")
    }

    /// The whole scan in one call. Twenty-four rich positions of the rich variants, twelve weak positions (three spots each) of
    /// other variants, six rich positions of the same crystal turned 45 degrees (a stand-in for a precipitate that does not
    /// keep the relationship), and plain matrix positions.
    /// - The relationship comes back within 0.5 degrees of the planted one, with twelve variants.
    /// - Every weak position is beta''; the free search alone had refused it.
    /// - The turned positions: the free search finds the crystal, and its orientation is reported far (more than 20 degrees)
    ///   from the learned relationship; at the rich and weak positions that angle is small (under 5 degrees) or absent.
    /// - A plain matrix position is matrix.
    @Test func theScanIsClassifiedInTwoPassesAndSaysWhereAPhaseLeavesItsRelationship() throws {
        let s = try Learning.setup()
        let (scan, kind) = Self.scan(s)
        let residual = MatrixResidualScan(scan: scan, removedCounts: [Int](repeating: 8, count: scan.count),
                                          inPlaneCorrectionsRad: [Double](repeating: 0, count: scan.count))
        let matrix = [simd_double3x3?](repeating: s.matrixOrientation, count: scan.count)
        let result = try #require(PhaseVectorMatcher.classifyInTwoPasses(
            residual: residual, matrixOrientations: matrix,
            phases: [TwoPassPhase(candidate: s.candidate, symmetry: s.precipitateSymmetry)],
            matrixSymmetry: s.matrixSymmetry, settings: PhaseOrientationSearchSettings(reachInvAngstrom: Learning.reach),
            originX: Learning.origin, originY: Learning.origin, invAngstromPerPixel: Learning.q,
            minimumPositions: 10))
        #expect(result.verdicts.count == scan.count && result.freeSearch.count == scan.count && result.relationAnglesRad.count == scan.count)
        #expect(result.neighbourSupported.count == scan.count && result.relationships.count == 1)
        let learned = try #require(result.relationships.first?.first)
        let distance = PhaseVectorMatcher.relationDistance(learned.relation, s.relation, matrixSymmetry: s.matrixSymmetry,
                                                           precipitateSymmetry: s.precipitateSymmetry) * 180 / .pi
        #expect(distance < 0.5, "the relationship is \(distance) deg from the planted one")
        #expect(learned.variants.count == 12)
        for (i, k) in kind.enumerated() {
            let v = result.verdicts[i], free = result.freeSearch[i], angle = result.relationAnglesRad[i] * 180 / .pi
            switch k {
            case "rich":
                #expect(v.verdict == .indexed && v.phaseIndex == 0, "rich \(i): \(v.verdict)")
                #expect(angle < 5, "rich \(i): free-search orientation \(angle) deg from the relationship")
            case "weak":
                #expect(free.verdict == .notIndexed, "weak \(i): the free search must refuse three spots")
                #expect(v.verdict == .indexed && v.phaseIndex == 0, "weak \(i): \(v.verdict)")
                #expect(angle.isNaN, "weak \(i): no free-search orientation, so no angle")
            case "turned":
                #expect(free.verdict == .indexed && free.phaseIndex == 0, "turned \(i): the free search finds the crystal")
                #expect(angle > 20, "turned \(i): \(angle) deg from the relationship")
            default:
                #expect(v.verdict == .matrix)
                #expect(angle.isNaN)
            }
        }
        // Lengths that do not agree are refused.
        #expect(PhaseVectorMatcher.classifyInTwoPasses(
            residual: residual, matrixOrientations: Array(matrix.dropLast()),
            phases: [TwoPassPhase(candidate: s.candidate, symmetry: s.precipitateSymmetry)],
            matrixSymmetry: s.matrixSymmetry, settings: PhaseOrientationSearchSettings(reachInvAngstrom: Learning.reach),
            originX: Learning.origin, originY: Learning.origin, invAngstromPerPixel: Learning.q) == nil)
        // Cancelled once the second pass has begun (its progress runs past 0.85): no result, and no wait for the pass (#224).
        final class Flag: @unchecked Sendable {
            private let lock = NSLock()
            private var on = false
            var value: Bool { lock.lock(); defer { lock.unlock() }; return on }
            func set() { lock.lock(); defer { lock.unlock() }; on = true }
        }
        let inSecondPass = Flag()
        #expect(PhaseVectorMatcher.classifyInTwoPasses(
            residual: residual, matrixOrientations: matrix,
            phases: [TwoPassPhase(candidate: s.candidate, symmetry: s.precipitateSymmetry)],
            matrixSymmetry: s.matrixSymmetry, settings: PhaseOrientationSearchSettings(reachInvAngstrom: Learning.reach),
            originX: Learning.origin, originY: Learning.origin, invAngstromPerPixel: Learning.q,
            minimumPositions: 10,
            isCancelled: { inSecondPass.value },
            progress: { fraction in if fraction > 0.85 { inSecondPass.set() } }) == nil)
    }

    /// The second pass runs on worker threads and moves no number (#224): on one worker, on two and on the default count the
    /// result is the same to the bit, and each verdict is the one `classifyAgainstVariants` gives that position alone, called
    /// here one position after another. That the pass uses a second thread is seen from its cancellation poll: the first
    /// thread to poll once the pass has begun waits there for another one. That run has the highest priority: the workers take the
    /// priority of the thread that asks for them, and at the tests' own the other tests can keep every core of a small Mac busy
    /// for longer than the wait (GitHub's three cores, DiffractoKit#324).
    /// Mutations: the pass run as a plain loop (no second thread comes); a worker's stride starting at 0 (positions left at
    /// their empty verdict).
    @Test func theSecondPassRunsOnWorkersAndMovesNoNumber() throws {
        let s = try Learning.setup()
        let (scan, _) = Self.scan(s)
        let residual = MatrixResidualScan(scan: scan, removedCounts: [Int](repeating: 8, count: scan.count),
                                          inPlaneCorrectionsRad: [Double](repeating: 0, count: scan.count))
        let settings = PhaseOrientationSearchSettings(reachInvAngstrom: Learning.reach)
        @Sendable func run(workers: Int?, isCancelled: (@Sendable () -> Bool)? = nil, progress: (@Sendable (Double) -> Void)? = nil) -> TwoPassClassification? {
            PhaseVectorMatcher.classifyInTwoPasses(
                residual: residual, matrixOrientations: [simd_double3x3?](repeating: s.matrixOrientation, count: scan.count),
                phases: [TwoPassPhase(candidate: s.candidate, symmetry: s.precipitateSymmetry)],
                matrixSymmetry: s.matrixSymmetry, settings: settings,
                originX: Learning.origin, originY: Learning.origin, invAngstromPerPixel: Learning.q,
                minimumPositions: 10, maximumWorkers: workers, isCancelled: isCancelled, progress: progress)
        }
        let onOne = run(workers: 1)
        let one = try #require(onOne)
        // The serial reference: every position by itself, against the variants the run learned.
        var variantSettings = settings
        variantSettings.chanceLevel = .infinity
        let sets = [PhaseVariantSet(candidate: s.candidate, relationships: one.relationships[0])]
        #expect(!one.relationships[0].isEmpty)
        for (i, peaks) in scan.enumerated() {
            let alone = PhaseVectorMatcher.classifyAgainstVariants(
                peaks: peaks, removedCount: 8, matrixOrientation: s.matrixOrientation, phases: sets, settings: variantSettings,
                originX: Learning.origin, originY: Learning.origin, invAngstromPerPixel: Learning.q, countsSingleOwnVector: true)
            #expect(one.verdicts[i] == alone, "position \(i)")
        }
        let meeting = SecondPassMeeting()
        let onTwo = UrgentRun { run(workers: 2, isCancelled: { meeting.poll(); return false }, progress: { if $0 >= 0.85 { meeting.begin() } }) }.value
        let two = try #require(onTwo)
        #expect(meeting.threadCount >= 2, "the second pass polled from \(meeting.threadCount) thread(s)")
        let onAll = run(workers: nil)
        for other in [two, try #require(onAll)] {
            #expect(other.verdicts == one.verdicts && other.freeSearch == one.freeSearch)
            #expect(other.neighbourSupported == one.neighbourSupported)
            #expect(other.relationAnglesRad.map(\.bitPattern) == one.relationAnglesRad.map(\.bitPattern))
            #expect(other.relationships[0].map(\.relation) == one.relationships[0].map(\.relation))
        }
    }

    /// Cancelled inside the second pass: nil, and no position is started after the cancellation (#224). One worker, so the
    /// count is exact: the poll that says stop is the pass's last but the one that decides the return. The scan is repeated to
    /// 240 positions; before the workers the pass polled at every second position of such a scan.
    /// Mutation: the poll made once per progress batch.
    @Test func theSecondPassStopsAtThePositionItIsCancelledAt() throws {
        let s = try Learning.setup()
        let (some, _) = Self.scan(s)
        let scan = Array(repeatElement(some, count: 5).joined())
        let residual = MatrixResidualScan(scan: scan, removedCounts: [Int](repeating: 8, count: scan.count),
                                          inPlaneCorrectionsRad: [Double](repeating: 0, count: scan.count))
        // Stops at the fifth poll of the second pass: four positions are done by then.
        let stop = SecondPassStop(afterPolls: 4)
        let result = PhaseVectorMatcher.classifyInTwoPasses(
            residual: residual, matrixOrientations: [simd_double3x3?](repeating: s.matrixOrientation, count: scan.count),
            phases: [TwoPassPhase(candidate: s.candidate, symmetry: s.precipitateSymmetry)],
            matrixSymmetry: s.matrixSymmetry, settings: PhaseOrientationSearchSettings(reachInvAngstrom: Learning.reach),
            originX: Learning.origin, originY: Learning.origin, invAngstromPerPixel: Learning.q,
            minimumPositions: 10, maximumWorkers: 1, isCancelled: { stop.poll() }, progress: { stop.report($0) })
        #expect(result == nil)
        let last = try #require(stop.lastFraction)
        #expect(abs(last - (0.85 + 0.15 * 4 / Double(scan.count))) < 1e-9, "the last report is \(last): four positions of \(scan.count) and no more")
    }

    /// A closure that says stop once and then no more still cancels: the worker that heard it left positions undone, and a
    /// partial result never comes back as a complete one. In the second pass, in the free search and in the template match.
    /// Mutation: nil decided by asking the closure again after the workers are done.
    @Test func aStopSaidOnceIsNotForgotten() throws {
        let s = try Learning.setup()
        let (scan, _) = Self.scan(s)
        let residual = MatrixResidualScan(scan: scan, removedCounts: [Int](repeating: 8, count: scan.count),
                                          inPlaneCorrectionsRad: [Double](repeating: 0, count: scan.count))
        let settings = PhaseOrientationSearchSettings(reachInvAngstrom: Learning.reach)
        let inSecondPass = SecondPassStop(afterPolls: 4, once: true)
        let twoPasses = PhaseVectorMatcher.classifyInTwoPasses(
            residual: residual, matrixOrientations: [simd_double3x3?](repeating: s.matrixOrientation, count: scan.count),
            phases: [TwoPassPhase(candidate: s.candidate, symmetry: s.precipitateSymmetry)],
            matrixSymmetry: s.matrixSymmetry, settings: settings,
            originX: Learning.origin, originY: Learning.origin, invAngstromPerPixel: Learning.q,
            minimumPositions: 10, maximumWorkers: 1, isCancelled: { inSecondPass.poll() }, progress: { inSecondPass.report($0) })
        #expect(twoPasses == nil)
        let inSearch = StopOnce(atPoll: 3)
        let search = PhaseVectorMatcher.searchOrientations(
            residual: residual, candidates: [s.candidate], settings: settings,
            originX: Learning.origin, originY: Learning.origin, invAngstromPerPixel: Learning.q,
            maximumWorkers: 1, isCancelled: { inSearch.poll() })
        #expect(search == nil)
        let inMatch = StopOnce(atPoll: 3)
        let match = s.candidate.matcher.matchAll(
            peaks: scan.map { $0.map { ACOMPeak(x: Float($0.x), y: Float($0.y), intensity: 1) } }, width: scan.count, height: 1,
            originX: Learning.origin, originY: Learning.origin, invAngstromPerPixel: Learning.q,
            maxWorkers: 1, isCancelled: { inMatch.poll() })
        #expect(match == nil)
    }
}

/// Holds the first thread that polls for cancellation in the second pass until a second one does, so a pass on one thread
/// cannot pass for one on several however fast it is. Gives up after two minutes.
private final class SecondPassMeeting: @unchecked Sendable {
    private let condition = NSCondition()
    private var begun = false, gaveUp = false
    private var threads = Set<UInt64>()
    func begin() { condition.lock(); begun = true; condition.unlock() }
    func poll() {
        var id: UInt64 = 0
        pthread_threadid_np(nil, &id)
        condition.lock(); defer { condition.unlock() }
        guard begun else { return }
        threads.insert(id)
        condition.broadcast()
        let deadline = Date(timeIntervalSinceNow: 120)
        while threads.count < 2, !gaveUp { if !condition.wait(until: deadline) { gaveUp = true } }
    }
    var threadCount: Int { condition.lock(); defer { condition.unlock() }; return threads.count }
}

/// A computation on a thread of its own with the highest priority; `value` waits for it.
private final class UrgentRun<Value: Sendable>: @unchecked Sendable {
    private let done = DispatchSemaphore(value: 0)
    private var result: Value?
    init(_ body: @escaping @Sendable () -> Value) {
        let thread = Thread { [self] in
            result = body()
            done.signal()
        }
        thread.qualityOfService = .userInteractive
        thread.start()
    }
    /// To be read once.
    var value: Value {
        done.wait()
        guard let result else { preconditionFailure("the run signals after its result") }
        return result
    }
}

/// Says stop after a number of polls made once the second pass has begun, and keeps the last progress it was told.
private final class SecondPassStop: @unchecked Sendable {
    private let lock = NSLock()
    private let allowed: Int
    private var polls = 0
    private var last: Double?
    private let once: Bool
    init(afterPolls allowed: Int, once: Bool = false) { self.allowed = allowed; self.once = once }
    func report(_ fraction: Double) { lock.lock(); last = fraction; lock.unlock() }
    func poll() -> Bool {
        lock.lock(); defer { lock.unlock() }
        guard let last, last >= 0.85 else { return false }
        polls += 1
        return once ? polls == allowed + 1 : polls > allowed
    }
    var lastFraction: Double? { lock.lock(); defer { lock.unlock() }; return last }
}
