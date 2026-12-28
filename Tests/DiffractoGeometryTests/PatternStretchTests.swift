//
//  PatternStretchTests.swift
//  Role: `PatternStretch` (the detector's stretch as a map) and what `ZoneAxisSolver.stretchedZones(of:limit:)` measures or refuses. The
//        py4DSTEM-planted patterns are in DiffractoKitParityTests/Orientation/IndexMatrixTests.swift (docs/parity.md P62).
//

import Foundation
import Testing
import simd
import DiffractoCore
import DiffractoGeometry

@Suite struct PatternStretchTests {

    /// α-Zr, whose <11-20> pattern has a row nearly at right angles to another: a stretch shows in its angles as much as in its lengths.
    private static let zirconium = CrystalStructure.detectingSymmetry(
        cell: UnitCell(a: 3.232, b: 3.232, c: 5.147, alphaDeg: 90, betaDeg: 90, gammaDeg: 120),
        sites: [SIMD3(1.0 / 3, 2.0 / 3, 0.25), SIMD3(2.0 / 3, 1.0 / 3, 0.75)].map { AtomSite(z: 40, fractional: $0) }, conventional: false)

    private static func planted(_ zone: SIMD3<Int>) throws -> [SIMD2<Double>] {
        let o = try CrystalOrientation(zoneAxis: zone, inPlaneAngle: 0.4, cell: zirconium.cell)
        return try SpotPattern.simulate(zirconium, orientation: o, volts: 200_000, kMax: 1.2).spots
            .sorted { $0.intensity > $1.intensity }.prefix(30).map(\.position)
    }

    @Test func theMapsUndoEachOtherAndKeepTheArea() {
        let s = PatternStretch(ratio: 1.05, axisRad: 0.6), along = SIMD2(cos(0.6), sin(0.6)), across = SIMD2(-sin(0.6), cos(0.6))
        let round = s.removing * s.applying
        #expect(abs(round.columns.0.x - 1) < 1e-14 && abs(round.columns.1.y - 1) < 1e-14 && abs(round.columns.0.y) < 1e-14 && abs(round.columns.1.x) < 1e-14)
        #expect(abs(s.applying.determinant - 1) < 1e-14)
        #expect(abs(simd_length(s.applying * along) / simd_length(s.applying * across) - 1.05) < 1e-14)
    }

    @Test(arguments: [(1.02, 0.2), (1.045, 2.6), (1.07, 1.5)])
    func aPlantedStretchIsMeasured(_ ratio: Double, _ axis: Double) throws {
        let solver = try ZoneAxisSolver(structure: Self.zirconium, volts: 200_000, kMax: 1.3)
        let truth = PatternStretch(ratio: ratio, axisRad: axis)
        let found = try #require(solver.stretchedZones(of: Self.planted(SIMD3(1, 1, 0)).map { truth.applying * $0 }, limit: 0.08).first?.stretch)
        #expect(abs(found.ratio - ratio) <= 1e-3, "ratio \(found.ratio)")
        #expect(abs(remainder(found.axisRad - axis, .pi)) <= 0.02, "axis \(found.axisRad)")
        #expect(found.axisRad >= 0 && found.axisRad < .pi)
    }

    @Test func tooFewSpotsOneRowOrNoLimitMeasureNothing() throws {
        let solver = try ZoneAxisSolver(structure: Self.zirconium, volts: 200_000, kMax: 1.3)
        let spots = try Self.planted(SIMD3(1, 1, 0))
        #expect(solver.stretchedZones(of: Array(spots.prefix(5)), limit: 0.08).isEmpty)
        #expect(solver.stretchedZones(of: (1...8).map { Double($0) * SIMD2(0.12, 0.05) }, limit: 0.08).isEmpty)
        for limit in [0, -1, Double.nan, .infinity] { #expect(solver.stretchedZones(of: spots, limit: limit).isEmpty) }
    }

    /// A limit past `largestStretch` is held to it: nearly every pair of reflections would match, for minutes on a large cell.
    @Test func aLimitPastTheLargestStretchIsHeldToIt() throws {
        let solver = try ZoneAxisSolver(structure: Self.zirconium, volts: 200_000, kMax: 1.3)
        let measured = try Self.planted(SIMD3(1, 1, 0)).map { PatternStretch(ratio: 1.05, axisRad: 0.9).applying * $0 }
        let wide = solver.stretchedZones(of: measured, limit: 10), held = solver.stretchedZones(of: measured, limit: ZoneAxisSolver.largestStretch)
        #expect(!wide.isEmpty && wide.map(\.stretch) == held.map(\.stretch))
        #expect(wide.allSatisfy { $0.stretch.ratio <= 1 + ZoneAxisSolver.largestStretch })
    }
}
