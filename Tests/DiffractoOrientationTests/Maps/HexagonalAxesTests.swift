//
//  HexagonalAxesTests.swift
//  Slip systems of a hexagonal crystal in EDAX's crystal axes (`HexagonalAxes.tsl`) against DefDAP 1.3.1 run with
//  `crystal_ortho_conv = 'tsl'` (tools/pins/defdap/hexagonal-axes-pins.py), and what tells the two conventions apart.
//

@testable import DiffractoOrientation
import DiffractoGeometry
import Foundation
import XCTest

final class HexagonalAxesTests: XCTestCase {
    private struct Pins: Decodable {
        struct File: Decodable {
            let planes: [[Double]]
            let directions: [[Double]]
            let schmid_x: [[Double]]
            let trace_angles: [[Double?]]
        }

        let c_over_a: Double
        let euler_degrees: [[Double]]
        let files: [String: File]
    }

    private static func pins() throws -> Pins {
        let url = URL(fileURLWithPath: #filePath).deletingLastPathComponent().deletingLastPathComponent()
            .appendingPathComponent("Fixtures/defdap-hexagonal-axes-pins.json")
        return try JSONDecoder().decode(Pins.self, from: Data(contentsOf: url))
    }

    private static func rotation(_ degrees: [Double]) -> Rotation {
        Rotation.fromEuler(SIMD3(degrees[0], degrees[1], degrees[2]) * (Double.pi / 180))
    }

    /// Unit vectors within 1e-12, factors and angles within 1e-6, as the bundles of the `hkl` axes (docs/parity.md).
    func testTheSystemsInEDAXsAxesAreDefDAPs() throws {
        let pins = try Self.pins()
        XCTAssertEqual(pins.files.count, 2)
        for (name, file) in pins.files {
            let set = try SlipSystemSet.load(XCTUnwrap(SlipSystemFile(rawValue: name)), crystal: .hexagonal(cOverA: pins.c_over_a), axes: .tsl)
            XCTAssertEqual(set.flattened.count, file.planes.count, name)
            for (system, (plane, direction)) in zip(set.flattened, zip(file.planes, file.directions)) {
                for k in 0..<3 {
                    XCTAssertEqual(system.plane[k], plane[k], accuracy: 1e-12, name)
                    XCTAssertEqual(system.direction[k], direction[k], accuracy: 1e-12, name)
                }
            }
            for (i, euler) in pins.euler_degrees.enumerated() {
                let rotation = Self.rotation(euler)
                let factors = SlipTraceAnalysis.schmidFactors(orientation: rotation, load: Vector3.x, systems: set).map { $0.max() ?? .nan }
                let angles = SlipTraceAnalysis.traces(orientation: rotation, systems: set).map(\.angle)
                XCTAssertEqual(factors.count, file.schmid_x[i].count)
                for (ours, theirs) in zip(factors, file.schmid_x[i]) { XCTAssertEqual(ours, theirs, accuracy: 1e-6, name) }
                for (ours, theirs) in zip(angles, file.trace_angles[i]) {
                    if let theirs { XCTAssertEqual(ours, theirs, accuracy: 1e-6, name) } else { XCTAssertTrue(ours.isNaN, name) }
                }
            }
        }
    }

    /// One crystal stated both ways: Oxford's x lies 30° from EDAX's towards b, so its last Bunge angle is 30° larger. The slip is the same,
    /// and taking one file's angles in the other's axes turns every prism trace of a crystal seen along c by 30°.
    func testOneCrystalStatedBothWaysSlipsTheSame() throws {
        for file in [SlipSystemFile.hexagonalWithCA, .hexagonalNoCA] {
            let edax = try SlipSystemSet.load(file, crystal: .hexagonal(cOverA: 1.587), axes: .tsl)
            let oxford = try SlipSystemSet.load(file, crystal: .hexagonal(cOverA: 1.587), axes: .hkl)
            for euler in [[0.0, 0, 0], [12, 34, 56], [203.3, 38.8, 171.2]] {
                let one = Self.rotation(euler), same = Self.rotation([euler[0], euler[1], euler[2] + 30])
                let a = SlipTraceAnalysis.schmidFactors(orientation: one, load: Vector3.x, systems: edax).joined()
                let b = SlipTraceAnalysis.schmidFactors(orientation: same, load: Vector3.x, systems: oxford).joined()
                for (x, y) in zip(a, b) { XCTAssertEqual(x, y, accuracy: 1e-12) }
            }
            let flat = Self.rotation([0, 0, 0])
            let right = SlipTraceAnalysis.traces(orientation: flat, systems: edax)[1..<4].map(\.angle)
            let wrong = SlipTraceAnalysis.traces(orientation: flat, systems: oxford)[1..<4].map(\.angle)
            for angle in wrong {
                let nearest = right.map { abs(remainder(angle - $0, Double.pi)) }.min()
                XCTAssertEqual(try XCTUnwrap(nearest), Double.pi / 6, accuracy: 1e-12)
            }
        }
    }

    /// The map analysis passes the axes on, and Oxford's stay the default.
    func testTheMapAnalysisTakesTheAxes() throws {
        let titanium = CrystalPhase(name: "Ti", pointGroup: "6/mmm", lattice: [2.95, 2.95, 4.683, 90, 90, 120])
        let oxford = try XCTUnwrap(MapAnalysis.slipSystems(.hexagonalWithCA, phase: titanium))
        let edax = try XCTUnwrap(MapAnalysis.slipSystems(.hexagonalWithCA, phase: titanium, axes: .tsl))
        XCTAssertEqual(oxford, MapAnalysis.slipSystems(.hexagonalWithCA, phase: titanium, axes: .hkl))
        XCTAssertEqual(oxford.groups[1][0].plane.x, 1, accuracy: 1e-12)
        XCTAssertEqual(edax.groups[1][0].plane.y, 0.5, accuracy: 1e-12)
        XCTAssertEqual(edax.groups.map { $0[0].planeLabel }, oxford.groups.map { $0[0].planeLabel })
        let nickel = CrystalPhase(name: "Ni", pointGroup: "m-3m")
        XCTAssertEqual(MapAnalysis.slipSystems(.cubicFCC, phase: nickel, axes: .tsl), MapAnalysis.slipSystems(.cubicFCC, phase: nickel))
    }

    /// A grain's slip on an EDAX map is made with EDAX's systems. Mutation: `MapAnalysis.slip` not passing the axes on.
    func testAMapsSlipIsMadeInItsAxes() throws {
        let titanium = CrystalPhase(name: "Ti", pointGroup: "6/mmm", lattice: [2.95, 2.95, 4.683, 90, 90, 120])
        let at = CrystalMap.coordinates(shape: (rows: 4, columns: 4))
        let euler = SIMD3<Double>(12, 34, 56) * (Double.pi / 180)
        let map = try CrystalMap(euler: Array(repeating: euler, count: 16), x: at.x, y: at.y, phaseList: PhaseList([(id: 0, phase: titanium)]))
        let analysis = try MapAnalysis.run(map)
        let row = try XCTUnwrap(analysis.table.first)
        let files = [0: SlipSystemFile.hexagonalWithCA]
        for axes in HexagonalAxes.allCases {
            let slip = analysis.slip(load: Vector3.x, files: files, phases: map.phases, axes: axes)
            let systems = try XCTUnwrap(MapAnalysis.slipSystems(.hexagonalWithCA, phase: titanium, axes: axes))
            let traces = SlipTraceAnalysis.traces(orientation: Rotation(unit: row.orientation), systems: systems)
            XCTAssertEqual(try XCTUnwrap(slip.first).planes.map(\.traceAngle), traces.map(\.angle), axes.rawValue)
        }
        XCTAssertEqual(analysis.slip(load: Vector3.x, files: files, phases: map.phases),
                       analysis.slip(load: Vector3.x, files: files, phases: map.phases, axes: .hkl))
    }
}
