#!/bin/zsh
# DiffractoKit phase-map benchmark: builds the separate package in release and prints the time of each stage of
# `PhaseVectorMatcher.mapFromStructures` and a digest of the numbers it returned. Heavy CPU: run it with the machine otherwise
# quiet and note the load; the times are a measurement of this Mac at that moment, not a pin.
#
#   run.sh [width] [height] [workers]     scan size, default 64 x 64, on every core
#
# To compare two versions of the kit, copy this folder into a checkout of the other one and run both on the same machine: equal
# digests mean equal matrix orientations and scores, disks left, verdicts and learned relationships, bit for bit.
set -euo pipefail
here=${0:A:h}
cd $here
swift build -c release 2>&1 | tail -3
print "load: $(uptime | sed 's/.*load averages*: //')"
.build/release/phase-map-benchmark "$@"
