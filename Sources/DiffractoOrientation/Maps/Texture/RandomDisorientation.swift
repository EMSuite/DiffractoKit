//
//  RandomDisorientation.swift
//  The disorientation angles of a sample without texture: the curve a misorientation histogram is read against (DiffractoKit#309).
//
//  Of the turns R g that a symmetry with the rotations g makes equal, the disorientation is the smallest. With r = a tan(ω/2) for a turn by ω about a,
//  R is the smallest while |r·a_g| <= tan(ω_g/4) for every g, a turn by ω_g about a_g (Morawiec & Field 1996, Phil. Mag. A 73, 1113). So
//  along each axis a the angles end at ω(a) = min_g 2 atan(tan(ω_g/4) / |a·a_g|). Random turns have the share F(ω) = (ω - sin ω)/π up to ω, and each
//  disorientation stands for as many turns as the group has rotations, n: the share below ω is n times the mean of F(min(ω, ω(a))) over all axes.
//  For a cubic crystal this is Mackenzie's distribution (Mackenzie 1958, Biometrika 45, 229): mean 40.7°, largest 62.8°.
//
//  Checked against 200 000 random turns per Laue group, each the turn between two crystals (tools/pins/orix/spherical-density-pins.py) and the published cubic values (docs/parity.md).
//

import Foundation

/// How often each disorientation angle occurs between randomly turned crystals of one Laue group.
public nonisolated struct RandomDisorientation: Sendable {
    /// The largest disorientation the group allows, degrees.
    public let largest: Double

    /// The group's number of rotations.
    private let order: Double
    /// Where the angles end along evenly spread axes, radians, rising; and the running sum of F at them.
    private let ends: [Double]
    private let sums: [Double]

    /// - Parameter group: The crystal's point group; its Laue group is applied.
    public init(_ group: PointGroup) {
        // Not `properSubgroup`, which knows only the groups of orix's table, in its axes.
        let turns = group.laue.elements.filter { !$0.improper }
        order = Double(turns.count)
        // One plane per rotation: its axis and tan(ω_g / 4).
        let planes = turns.filter { abs($0.q[0]) < 1 - 1e-9 }.map { turn -> (axis: SIMD3<Double>, distance: Double) in
            let q = turn.q[0] < 0 ? -turn.q : turn.q
            return (Vector3.unit(SIMD3(q[1], q[2], q[3])), tan(acos(min(q[0], 1)) / 2))
        }
        // Axes on a Fibonacci spiral over the upper half; the lower half reads the same.
        let count = 20_000, golden = Double.pi * (3 - 5.0.squareRoot())
        ends = (0..<count).map { k -> Double in
            let z = (Double(k) + 0.5) / Double(count), r = (1 - z * z).squareRoot(), turn = golden * Double(k)
            let axis = SIMD3(r * cos(turn), r * sin(turn), z)
            return planes.reduce(.pi) { least, plane in min(least, 2 * atan2(plane.distance, abs(Vector3.dot(axis, plane.axis)))) }
        }.sorted()
        sums = ends.reduce(into: [0]) { $0.append($0[$0.count - 1] + Self.turns(below: $1)) }
        largest = Self.farthest(planes) * 180 / .pi
    }

    /// The share of random pairs whose disorientation is at most `angle` degrees: 0 to 1, NaN for NaN. A histogram's bar holds the difference between
    /// its edges.
    public func share(below angle: Double) -> Double {
        guard !angle.isNaN else { return .nan }
        guard angle < largest else { return 1 }
        guard angle > 0 else { return 0 }
        let radians = angle * .pi / 180, ended = countEnded(before: radians)
        return min(order * (sums[ended] + Double(ends.count - ended) * Self.turns(below: radians)) / Double(ends.count), 1)
    }

    /// The density at `angle` degrees, per degree; its integral is 1. NaN for NaN.
    public func density(at angle: Double) -> Double {
        guard !angle.isNaN else { return .nan }
        guard angle > 0, angle <= largest else { return 0 }   // without symmetry the curve ends at 180° above zero
        let radians = angle * .pi / 180
        return order * (1 - cos(radians)) / 180 * Double(ends.count - countEnded(before: radians)) / Double(ends.count)
    }

    /// The share of all turns with an angle up to ω.
    private static func turns(below angle: Double) -> Double { (angle - sin(angle)) / .pi }

    private func countEnded(before angle: Double) -> Int {
        var low = 0, high = ends.count
        while low < high {
            let middle = (low + high) / 2
            if ends[middle] < angle { low = middle + 1 } else { high = middle }
        }
        return low
    }

    /// The angle of the farthest corner of the zone |r·a| <= d, radians; π where the zone is open, as with one axis alone.
    private static func farthest(_ planes: [(axis: SIMD3<Double>, distance: Double)]) -> Double {
        var farthest = 0.0
        for i in planes.indices {
            for j in planes.indices where j > i {
                for k in planes.indices where k > j {
                    let a = planes[i], b = planes[j], c = planes[k]
                    let volume = Vector3.dot(a.axis, Vector3.cross(b.axis, c.axis))
                    guard abs(volume) > 1e-9 else { continue }
                    let u = Vector3.cross(b.axis, c.axis) * a.distance, v = Vector3.cross(c.axis, a.axis) * b.distance, w = Vector3.cross(a.axis, b.axis) * c.distance
                    for corner in [u + v + w, u + v - w, u - v + w, u - v - w] {
                        let r = corner / volume
                        if planes.allSatisfy({ abs(Vector3.dot(r, $0.axis)) <= $0.distance + 1e-9 }) { farthest = max(farthest, Vector3.dot(r, r).squareRoot()) }
                    }
                }
            }
        }
        return farthest > 0 ? 2 * atan(farthest) : .pi
    }
}
