//
//  TwoBeamThicknessMaterialsTests.swift
//  Role: the thickness from simulated two-beam CBED discs of seven materials (docs/parity.md P62), read from
//        Tests/DiffractoGeometryTests/Fixtures/two-beam-thickness-materials.json (tools/pins/two-beam-thickness/materials.py:
//        twelve reflections at 200 kV, 85 and 140 mrad off the zone axis, 60 to 300 nm; abTEM 1.0.10 potential slices, a
//        plane-wave multislice per point of the disc). The Si 220 disc (P56) is the clean textbook case; these say where the
//        two-beam formula holds for others, and that the fit says so where it does not.
//  Done when: an answer the fit does not flag (residual at most 10 % of the peak, no second thickness, the extinction
//  distance inside its window) is within 5 % of the thickness on the weaker, higher-angle reflections (d under 1.7 Å),
//  and most discs get one. On the strong low-angle ones (Al 111, Ti 0002, ...) the row's other beams are strong too: most
//  discs are refused or flagged. Of the few that are not, two Mg 0002 discs just under the residual limit read 12 and 26
//  % thick: a known limit (docs/parity.md), held here so that it cannot grow unseen.
//

import DiffractoKitTestSupport
import Foundation
import Testing
import simd
import DiffractoCore
import DiffractoGeometry

private struct Disc: Decodable { let offAxis: Double; let thickness: Double; let intensity: [Double] }
private struct Reflection: Decodable {
    let name: String
    let set: String
    let hkl: [Int]
    let cell: [Double]
    let z: [Int]
    let frac: [[Double]]
    let deviation: [Double]
    let discs: [Disc]
}
private struct MaterialsFile: Decodable { let volts: Double; let reflections: [Reflection] }

@Suite("Two-beam thickness on simulated discs of seven materials")
struct TwoBeamThicknessMaterialsTests {
    private static let file: MaterialsFile = {
        let url = FixtureDirs.fixtures(of: "DiffractoGeometryTests").appendingPathComponent("two-beam-thickness-materials.json")
        do { return try JSONDecoder().decode(MaterialsFile.self, from: Data(contentsOf: url)) } catch { fatalError("\(error)") }
    }()

    /// Relative errors of the unflagged answers, and how many discs were refused or flagged.
    private static func answers(_ set: String) throws -> (clean: [Double], refused: Int, flagged: Int) {
        var out = (clean: [Double](), refused: 0, flagged: 0)
        for r in file.reflections where r.set == set {
            let c = r.cell
            let cell = UnitCell(a: c[0], b: c[1], c: c[2], alphaDeg: c[3], betaDeg: c[4], gammaDeg: c[5])
            let sites = zip(r.z, r.frac).map { AtomSite(z: $0.0, fractional: SIMD3($0.1[0], $0.1[1], $0.1[2])) }
            let structure = CrystalStructure.detectingSymmetry(cell: cell, sites: sites, conventional: false)
            for d in r.discs {
                let profile = TwoBeamProfile(deviations: r.deviation, intensities: d.intensity)
                do throws(TwoBeamThicknessError) {
                    let hkl = MillerIndex(r.hkl[0], r.hkl[1], r.hkl[2])
                    let fit = try TwoBeamThickness.fit(profile, reflection: hkl, in: structure, volts: file.volts)
                    let error = fit.thickness / d.thickness - 1
                    let flagged = fit.residual > 0.1 || fit.isAmbiguous || fit.extinctionDistanceAtWindowEdge
                    print("\(r.name) \(r.hkl) \(d.offAxis) mrad, \(d.thickness / 10) nm: \(100 * error) %, "
                          + "residual \(fit.residual)\(flagged ? ", flagged" : "")")
                    if flagged { out.flagged += 1 } else { out.clean.append(error) }
                } catch {
                    guard case .tooFewMinima = error else { throw error }
                    out.refused += 1
                }
            }
        }
        return out
    }

    private static func summary(_ a: (clean: [Double], refused: Int, flagged: Int)) -> String {
        "\(a.clean.count) unflagged, \(a.refused) refused, \(a.flagged) flagged, worst \(a.clean.map(abs).max() ?? .nan)"
    }

    @Test func theFixtureIsTheSet() {
        #expect(Self.file.volts == 200e3 && Self.file.reflections.count == 12)
        #expect(Self.file.reflections.allSatisfy { r in
            r.discs.count == 10 && r.deviation.count == 61 && r.discs.allSatisfy { $0.intensity.count == 61 }
        })
    }

    @Test func anUnflaggedAnswerIsWithin5PercentOnHigherAngleReflections() throws {
        let a = try Self.answers("higher angle")
        print("Two-beam materials, higher angle: \(Self.summary(a))")
        #expect(a.clean.count >= 30, "\(a.clean.count) of 60 unflagged")
        #expect(a.clean.allSatisfy { abs($0) <= 0.05 }, "\(a.clean)")
    }

    @Test func strongLowAngleReflectionsAreMostlyRefusedOrFlagged() throws {
        let a = try Self.answers("low angle")
        print("Two-beam materials, low angle: \(Self.summary(a))")
        #expect(a.refused + a.flagged >= 45, "\(a.clean.count) of 60 unflagged")
        #expect(a.clean.allSatisfy { abs($0) <= 0.3 }, "\(a.clean)")
        #expect(a.clean.filter { abs($0) > 0.1 }.count <= 2, "\(a.clean)")
    }
}
