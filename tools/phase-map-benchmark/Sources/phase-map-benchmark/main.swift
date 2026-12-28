// Times PhaseVectorMatcher.mapFromStructures on a planted scan: three aluminium grains with beta'' precipitates in some of them,
// 0.25 px of position noise, three false disks and 8 % missing disks a pattern; the candidates are beta'' and silicon. Speed only:
// what the call returns is tested on planted truth in the test targets, not here. The digest is for comparing two versions.
import Foundation
import simd
import DiffractoCore
import DiffractoOrientation

let arguments = CommandLine.arguments.dropFirst().compactMap(Int.init)
let width = arguments.first ?? 64, height = arguments.dropFirst().first ?? width
let workers = arguments.dropFirst(2).first
let reach = 1.3, invAngstromPerPixel = 0.0107, origin = 127.5

/// A fixed sequence, so every run times the same scan.
struct Noise {
    var state: UInt64 = 42
    mutating func uniform() -> Double {
        state = state &* 6_364_136_223_846_793_005 &+ 1_442_695_040_888_963_407
        return Double(state >> 11) / Double(1 << 53)
    }
    mutating func gaussian() -> Double { (-2 * log(max(uniform(), 1e-300))).squareRoot() * cos(2 * .pi * uniform()) }
}

/// The disks of `crystal` at `orientation`, in 1/Å, the ones near the beam and near the edge left out.
func disks(_ reflections: [ACOMReflection], _ orientation: simd_double3x3) -> [SIMD2<Double>] {
    PhaseVectorMatcher.matrixSpots(reflections: reflections, orientation: orientation, excitationSlabInvAngstrom: 0.02)
        .filter { simd_length($0) > 0.15 && simd_length($0) < reach * 0.95 }
}

func plantedScan(aluminum: CrystalStructure, precipitate: CrystalStructure) throws -> [[SIMD2<Double>]] {
    var noise = Noise()
    // Andersen et al. 1998: (010) of beta'' on (001) of Al, [001] of beta'' along [310] of Al.
    let relation = try OrientationRelationship.rotation(
        OrientationRelationship(candidate: .direction(SIMD3(0, 1, 0)), matrix: .direction(SIMD3(0, 0, 1))),
        OrientationRelationship(candidate: .direction(SIMD3(0, 0, 1)), matrix: .direction(SIMD3(3, 1, 0))),
        precipitate: precipitate, matrix: aluminum)
    guard let matrixClass = aluminum.laueClass, let precipitateClass = precipitate.laueClass else { fatalError("no Laue class") }
    let variants = LearnedOrientationRelationship(relation: relation, positionCount: 0, spreadRad: 0,
                                                  matrixSymmetry: CrystalOrientationSymmetry(laueClass: matrixClass),
                                                  precipitateSymmetry: CrystalOrientationSymmetry(laueClass: precipitateClass)).variants
    let matrixReflections = try PhaseOrientationCandidate.reflections(of: aluminum, kMax: reach)
    let ownReflections = try PhaseOrientationCandidate.reflections(of: precipitate, kMax: reach)
    let grains = [(SIMD3(0.01, 0.015, 1), 12.0), (SIMD3(1, 0.02, 1), 40.0), (SIMD3(1, 1, 2.1), 77.0)].map { zone, degrees in
        ZoneAxisFrame.matrix(detectorBasis: ZoneAxisFrame.detectorBasis(zoneAxis: simd_normalize(zone)), inPlaneAngle: Float(degrees * .pi / 180))
    }
    let matrixDisks = grains.map { disks(matrixReflections, $0) }
    let ownDisks = grains.map { grain in
        variants.map { variant in
            Array(disks(ownReflections, variant.transpose * grain).sorted { simd_length($0) < simd_length($1) }.prefix(40))
        }
    }
    // Round precipitates, one per 200 positions.
    var variantAt = [Int?](repeating: nil, count: width * height)
    for _ in 0..<max(1, width * height / 200) {
        let x0 = noise.uniform() * Double(width), y0 = noise.uniform() * Double(height), radius = 1 + 2 * noise.uniform()
        let variant = Int(noise.uniform() * Double(variants.count))
        for y in 0..<height { for x in 0..<width where hypot(Double(x) - x0, Double(y) - y0) <= radius { variantAt[y * width + x] = variant } }
    }
    var scan: [[SIMD2<Double>]] = []
    for y in 0..<height { for x in 0..<width {
        let grain = x + y / 3 < width * 6 / 10 ? 0 : (y < height / 2 ? 1 : 2)
        var pattern = [SIMD2<Double>.zero] + matrixDisks[grain]
        if let variant = variantAt[y * width + x] { pattern += ownDisks[grain][variant] }
        for _ in 0..<3 {
            let radius = 0.2 + noise.uniform() * (reach - 0.25), angle = noise.uniform() * 2 * .pi
            pattern.append(SIMD2(radius * cos(angle), radius * sin(angle)))
        }
        scan.append(pattern.filter { _ in noise.uniform() > 0.08 }.map {
            SIMD2(origin + $0.x / invAngstromPerPixel + 0.25 * noise.gaussian(), origin + $0.y / invAngstromPerPixel + 0.25 * noise.gaussian())
        })
    } }
    return scan
}

/// When each fraction was reported, in seconds from the start.
final class Stopwatch: @unchecked Sendable {
    private let lock = NSLock()
    let start = DispatchTime.now().uptimeNanoseconds
    private var reports: [(fraction: Double, seconds: Double)] = []
    func report(_ fraction: Double) {
        let seconds = Double(DispatchTime.now().uptimeNanoseconds - start) / 1e9
        lock.lock(); reports.append((fraction, seconds)); lock.unlock()
    }
    func seconds(at fraction: Double) -> Double { reports.first { $0.fraction >= fraction - 1e-9 }?.seconds ?? .nan }
}

/// FNV-1a over the bits of the numbers it is given.
struct Digest {
    var value: UInt64 = 0xcbf2_9ce4_8422_2325
    mutating func add(_ bits: UInt64) { value = (value ^ bits) &* 0x100_0000_01b3; value ^= value >> 29 }
    mutating func add(_ number: Double) { add(number.isNaN ? 1 : number.bitPattern) }
    mutating func add(_ matrix: simd_double3x3?) {
        guard let matrix else { add(UInt64(7)); return }
        for column in 0..<3 { for row in 0..<3 { add(matrix[column][row]) } }
    }
}

let aluminum = CrystalPresets.aluminum, precipitate = CrystalPresets.betaDoublePrime
let scan = try plantedScan(aluminum: aluminum, precipitate: precipitate)
let watch = Stopwatch()
let result = try PhaseVectorMatcher.mapFromStructures(
    scan: scan, scanWidth: width, scanHeight: height, matrix: StructurePhase(name: "Al", crystal: aluminum),
    candidates: [StructurePhase(name: "beta''", crystal: precipitate), StructurePhase(name: "Si", crystal: CrystalPresets.diamond(a: 5.43, z: 14))],
    settings: StructurePhaseMappingSettings(reachInvAngstrom: reach, maximumVectorInvAngstrom: 0),
    originX: Float(origin), originY: Float(origin), invAngstromPerPixel: invAngstromPerPixel, maximumWorkers: workers,
    progress: { watch.report($0) })
guard let result else { fatalError("the run was cancelled") }

let finished = Double(DispatchTime.now().uptimeNanoseconds - watch.start) / 1e9
let perPosition = 1000 / Double(width * height)
print("scan \(width) x \(height), workers \(workers.map(String.init) ?? "all \(ProcessInfo.processInfo.activeProcessorCount)")")
var last = 0.0
for (name, fraction) in [("template libraries and matrix orientations", 0.6), ("one per grain", 0.7), ("matrix disks removed", 0.75), ("free search", 0.95),
                         ("relationships and variants", 1.0), ("map put together", nil)] as [(String, Double?)] {
    let seconds = fraction.map(watch.seconds(at:)) ?? finished
    print(String(format: "%8.2f s  %7.3f ms a position  ", seconds - last, (seconds - last) * perPosition) + name)
    last = seconds
}
print(String(format: "%8.2f s  %7.3f ms a position  the whole call", last, last * perPosition))

var digest = Digest()
for match in result.matrixField.results {
    digest.add(UInt64(bitPattern: Int64(match.templateIndex)))
    digest.add(Double(match.score))
    digest.add(Double(match.secondScore))
}
result.matrixOrientations.forEach { digest.add($0) }
digest.add(UInt64(result.regularizedPositionCount))
for (disks, removed) in zip(result.residual.scan, result.residual.removedCounts) {
    digest.add(UInt64(removed))
    for disk in disks { digest.add(disk.x); digest.add(disk.y) }
}
for verdict in result.classification.freeSearch + result.classification.verdicts {
    digest.add(UInt64(verdict.verdict.rawValue))
    digest.add(UInt64(bitPattern: Int64(verdict.phaseIndex)))
    digest.add(UInt64(bitPattern: Int64(verdict.runnerUpPhaseIndex)))
    digest.add(verdict.orientation)
    digest.add(verdict.score)
    digest.add(verdict.runnerUpScore)
    digest.add(UInt64(verdict.matchedCount))
    digest.add(UInt64(verdict.survivingCount))
}
for relationship in result.classification.relationships.joined() { digest.add(relationship.relation); digest.add(relationship.spreadRad) }
result.classification.relationAnglesRad.forEach { digest.add($0) }
print("\(result.map.count(of: .indexed)) positions indexed, relationships learned: \(result.classification.relationships.map(\.count))")
print("digest \(String(digest.value, radix: 16))")
