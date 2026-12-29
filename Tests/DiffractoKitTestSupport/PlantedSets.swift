//
//  PlantedSets.swift
//  Role: how much of a large planted set a test reads. On a pull request into another branch than main the heaviest tests read a part: together the
//        whole sets keep all three cores of GitHub's Mac busy for five minutes, and every other test waits. Whole sets are read on a pull request into
//        main, after a merge to main, on a tag and in a run started by hand (`DIFFRACTOKIT_WHOLE_SETS=1` in ci.yml).
//

import Foundation

package enum PlantedSets {
    package static let areWhole: Bool = {
        let whole = ProcessInfo.processInfo.environment["DIFFRACTOKIT_WHOLE_SETS"] == "1"
        print("Planted sets: read \(whole ? "whole" : "in part (DIFFRACTOKIT_WHOLE_SETS=1 reads them whole)")")
        return whole
    }()

    /// Every `step`-th place of a set of `count`. `turn` moves the start, one place for each crystal, so that the crystals together read what one of
    /// them leaves out. The sets repeat with tilts, zones and beams: a test says which of them its part reads.
    package static func part(_ count: Int, every step: Int, turn: Int = 0) -> [Int] {
        Array(stride(from: turn % step, to: count, by: step))
    }
}
