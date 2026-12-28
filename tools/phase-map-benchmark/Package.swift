// swift-tools-version: 6.2
// DiffractoKit phase-map benchmark: a SEPARATE package that depends on DiffractoKit by path and times
// `PhaseVectorMatcher.mapFromStructures` on a planted scan. Run it with `run.sh`; it prints, never asserts.
import Foundation
import PackageDescription

let kit = URL(fileURLWithPath: Context.packageDirectory).deletingLastPathComponent().deletingLastPathComponent()
    .lastPathComponent

let package = Package(
    name: "PhaseMapBenchmark",
    platforms: [.macOS("15.0")],
    dependencies: [.package(path: "../..")],
    targets: [
        .executableTarget(name: "phase-map-benchmark", dependencies: [
            .product(name: "DiffractoOrientation", package: kit),
            .product(name: "DiffractoCore", package: kit),
        ]),
    ],
    swiftLanguageModes: [.v6]
)
