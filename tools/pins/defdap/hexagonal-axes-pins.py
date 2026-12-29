#!/usr/bin/env python3
"""Slip systems of a hexagonal crystal in EDAX's crystal axes: DefDAP 1.3.1 with crystal_ortho_conv = 'tsl' (its default is 'hkl').

Writes Tests/DiffractoOrientationTests/Fixtures/defdap-hexagonal-axes-pins.json. Venv: tools/pins/requirements/defdap.txt.

For both of its hexagonal files at titanium's c/a: every system's unit plane normal and slip direction, and for four orientations the
largest Schmid factor of every plane (load along x) and the angle of its trace, as DefDAP's Grain computes them.
"""
import importlib.metadata
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import defdap
from defdap.crystal import SlipSystem, crystalStructures
from defdap.ebsd import Grain
from defdap.quat import Quat

assert importlib.metadata.version("DefDAP") == "1.3.1"
C_OVER_A = 1.587
EULERS = [[0, 0, 0], [12, 34, 56], [203.3, 38.8, 171.2], [75, 90, 10]]


def main():
    defdap.defaults["crystal_ortho_conv"] = "tsl"
    files = {}
    for name in ("hexagonal_withca", "hexagonal_noca"):
        groups, _ = SlipSystem.load(name, crystalStructures["hexagonal"], c_over_a=C_OVER_A, group_by="plane")
        entry = {"planes": [s.slip_plane.tolist() for g in groups for s in g], "directions": [s.slip_dir.tolist() for g in groups for s in g],
                 "schmid_x": [], "trace_angles": []}
        for euler in EULERS:
            # A grain of one orientation: DefDAP's own methods on just the attributes they read.
            grain = SimpleNamespace(ref_ori=Quat.from_euler_angles(*np.radians(euler)), phase=SimpleNamespace(slip_systems=groups))
            Grain.calc_average_schmid_factors(grain, np.array([1.0, 0, 0]))
            Grain.calc_slip_traces(grain)
            entry["schmid_x"].append([np.max(np.abs(v)).item() for v in grain.average_schmid_factors])
            entry["trace_angles"].append([None if np.isnan(v) else float(v) for v in grain.slip_trace_angles])
        files[name] = entry
    out = Path(__file__).resolve().parents[3] / "Tests/DiffractoOrientationTests/Fixtures/defdap-hexagonal-axes-pins.json"
    out.write_text(json.dumps({"defdap": "1.3.1", "crystal_ortho_conv": "tsl", "c_over_a": C_OVER_A, "euler_degrees": EULERS, "files": files}, indent=1) + "\n")


main()
