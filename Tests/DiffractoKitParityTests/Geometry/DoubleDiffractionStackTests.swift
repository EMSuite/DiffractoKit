//
//  DoubleDiffractionStackTests.swift
//  Role: the double-diffraction spots drawn for two crystals against the multislice pattern of the stack itself
//        (docs/parity.md P64), read from Tests/DiffractoGeometryTests/Fixtures/double-diffraction-stacks.json
//        (tools/pins/double-diffraction/stacks.py: abTEM 1.0.10, Al on Si and Cu on MgO, cube on cube down [001], 50, 100
//        and 200 Å of each at 200 kV). No Python package draws these spots, so the pin is the simulated stack: its beams that
//        belong to neither crystal are the ones double diffraction adds.
//  Done when: every such beam above 5 % of the strongest reflection is drawn at the default cut, and at least 90 % of their
//  intensity lies on a sum of two drawn reflections. The rule says where, not how strong: which spots pass the cut follows
//  kinematic weights, and a stack's intensities change with thickness.
//

import DiffractoKitTestSupport
import Foundation
import Testing
import simd
import DiffractoCore
import DiffractoGeometry

private struct Stack: Decodable {
    struct Layer: Decodable { let each: Double; let strongest: Double; let beams: [[Double]] }
    let name: String
    let box: Double
    let cells: [Int]
    let thicknesses: [Layer]
}
private struct StackFile: Decodable { let volts: Double; let kMax: Double; let stacks: [Stack] }

@Suite("Double diffraction between two crystals against the simulated stack")
struct DoubleDiffractionStackTests {
    private static let file: StackFile = {
        let url = FixtureDirs.fixtures(of: "DiffractoGeometryTests").appendingPathComponent("double-diffraction-stacks.json")
        do { return try JSONDecoder().decode(StackFile.self, from: Data(contentsOf: url)) } catch { fatalError("\(error)") }
    }()

    private static func cubic(_ a: Double, _ species: [(z: Int, shift: SIMD3<Double>)]) -> CrystalStructure {
        let fcc: [SIMD3<Double>] = [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]
        let sites = species.flatMap { s in
            fcc.map { p -> AtomSite in
                let f = p + s.shift
                return AtomSite(z: s.z, fractional: f - f.rounded(.down))
            }
        }
        return CrystalPresets.structure(a: a, b: a, c: a, sites: sites)
    }

    private static func crystals(_ stack: Stack) throws -> [CrystalStructure] {
        let a = stack.cells.map { stack.box / Double($0) }
        switch stack.name {
        case "Al on Si": return [cubic(a[0], [(13, .zero)]), cubic(a[1], [(14, .zero), (14, SIMD3(repeating: 0.25))])]
        case "Cu on MgO": return [cubic(a[0], [(29, .zero)]), cubic(a[1], [(12, .zero), (8, SIMD3(0.5, 0, 0))])]
        default: throw CocoaError(.featureUnsupported)
        }
    }

    /// A position (Å⁻¹) as the integer beam of the box.
    private static func beam(_ p: SIMD2<Double>, _ box: Double) -> SIMD2<Int> {
        SIMD2(Int((p.x * box).rounded()), Int((p.y * box).rounded()))
    }

    @Test(arguments: ["Al on Si", "Cu on MgO"])
    func theDrawnSpotsAreTheStacksExtraBeams(_ name: String) throws {
        let stack = try #require(Self.file.stacks.first { $0.name == name })
        let along = try CrystalOrientation(matrix: matrix_identity_double3x3)
        let patterns = try Self.crystals(stack).map {
            try SpotPatternSimulator(structure: $0, kMax: Self.file.kMax).pattern(orientation: along, volts: Self.file.volts)
        }
        let own = Set(patterns.flatMap { $0.spots.map { Self.beam($0.position, stack.box) } })
        let drawn = Set(patterns[0].doubleDiffraction(with: patterns[1]).map { Self.beam($0.position, stack.box) })
        let anySum = Set(patterns[0].doubleDiffraction(with: patterns[1], routeWeightCut: 0)
            .map { Self.beam($0.position, stack.box) })
        #expect(stack.thicknesses.count == 3 && drawn.isDisjoint(with: own))
        // written with 96 (Al on Si) and 160 (Cu on MgO): the rule draws more places than a stack fills, not without bound
        #expect(drawn.count <= (name == "Al on Si" ? 100 : 168), "\(name): \(drawn.count) drawn")
        for layer in stack.thicknesses {
            let beams = layer.beams.map { (beam: SIMD2(Int($0[0]), Int($0[1])), intensity: $0[2] / layer.strongest) }
            let extra = beams.filter { !own.contains($0.beam) }
            let missed = extra.filter { $0.intensity > 0.05 && !drawn.contains($0.beam) }
            let total = extra.map(\.intensity).reduce(0, +)
            let onSums = extra.filter { anySum.contains($0.beam) }.map(\.intensity).reduce(0, +)
            let over1 = extra.filter { $0.intensity > 0.01 }
            print("\(name) \(layer.each) Å each: \(extra.filter { $0.intensity > 0.05 }.count) extra beams over 5 %, "
                  + "\(over1.count) over 1 % of which \(over1.filter { !drawn.contains($0.beam) }.count) not drawn; "
                  + "\(drawn.count) drawn, \(100 * onSums / total) % of the extra intensity on sums")
            #expect(missed.isEmpty, "\(name) \(layer.each) Å: \(missed)")
            #expect(onSums >= 0.9 * total, "\(name) \(layer.each) Å: \(onSums / total)")
        }
    }
}
