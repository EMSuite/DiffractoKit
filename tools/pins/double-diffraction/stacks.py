"""Double diffraction between two crystals, simulated: the multislice pattern of a two-layer stack beside the kit's rule.

Run (an abTEM 1.0.10 venv: pip install abtem==1.0.10 ase==3.29.0 numpy==2.5.4 scipy==1.18.1; about 1 min):
    <venv>/bin/python -I -B tools/pins/double-diffraction/stacks.py [out.json]
Writes Tests/DiffractoGeometryTests/Fixtures/double-diffraction-stacks.json. Not in tools/pins/regenerate.sh: the reference
job has no abTEM venv, and the fixture is a simulation the test measures, not a function value it matches bit for bit.

Two stacks, cube on cube down [001], a plane wave at 200 kV: Al (4.05) on Si (5.40), 4 cells on 3 in a 16.20 Angstrom box, and Cu
(3.61) on MgO (4.2117), 7 cells on 6 in a 25.27 Angstrom box; 50, 100 and 200 Angstrom of each. The wave goes through the first crystal,
then the second; static lattice, abTEM's Lobato potential, infinite projection. Every beam on the box's reciprocal grid above
1e-4 of the strongest reflection of either crystal is written, as [h, k, I] with h and k in units of 1/box.
"""
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
import abtem  # noqa: E402
import dask  # noqa: E402
from abtem.core.energy import energy2sigma, energy2wavelength  # noqa: E402
from ase.build import bulk  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "Tests/DiffractoGeometryTests/Fixtures/double-diffraction-stacks.json"
dask.config.set(scheduler="synchronous")
abtem.config.set({"local_diagnostics.progress_bar": False, "precision": "float64"})
E0, K_MAX = 200e3, 1.5
STACKS = [  # name, box, grid, (symbol, structure, cells across, slices per cell) of the first and second crystal
    ("Al on Si", 16.2, 180, [("Al", "fcc", 4, 2), ("Si", "diamond", 3, 4)]),
    ("Cu on MgO", 6 * 4.2117, 280, [("Cu", "fcc", 7, 2), ("MgO", "rocksalt", 6, 2)]),
]


def slices(layer, box, n):
    symbol, structure, cells, count = layer
    a = box / cells
    atoms = bulk(symbol, structure, a=a, cubic=True) * (cells, cells, 1)
    v = abtem.Potential(atoms, gpts=(n, n), slice_thickness=a / count, projection="infinite").build().compute().array
    return np.asarray(v), a / count, a


def main():
    t0, out = time.time(), []
    lam, sigma = energy2wavelength(E0), energy2sigma(E0)
    for name, box, n, layers in STACKS:
        k = np.fft.fftfreq(n, box / n)
        k2 = k[:, None] ** 2 + k[None] ** 2
        mask = k2 < (2 / 3 * k.max()) ** 2
        built = [slices(layer, box, n) for layer in layers]
        order = int(K_MAX * box)
        index = np.arange(-order, order + 1)
        rec = {"name": name, "box": box, "cells": [layer[2] for layer in layers], "thicknesses": []}
        for each in (50, 100, 200):
            psi = np.ones((n, n), complex)
            for v, dz, a in built:
                trans, prop = np.exp(1j * sigma * v), np.exp(-1j * np.pi * lam * dz * k2) * mask
                for _ in range(round(each / a)):
                    for t in trans:
                        psi = np.fft.ifft2(np.fft.fft2(psi * t) * prop)
            beams = np.abs(np.fft.fft2(psi) / n ** 2) ** 2
            inside = [(int(h), int(l)) for h in index for l in index if (h or l) and np.hypot(h, l) < K_MAX * box]
            strongest = max(beams[p] for p in inside if any(p[0] % c == 0 and p[1] % c == 0 for c in rec["cells"]))
            rec["thicknesses"].append({"each": each, "strongest": float(strongest),
                                       "beams": [[h, l, float("%.5g" % beams[h, l])] for h, l in inside if beams[h, l] > 1e-4 * strongest]})
        out.append(rec)
        print(name, f"{time.time() - t0:.0f} s", flush=True)
    doc = {"source": "tools/pins/double-diffraction/stacks.py: abTEM 1.0.10 potential (Lobato, infinite projection), plane-wave multislice",
           "volts": E0, "kMax": K_MAX, "stacks": out}
    OUT.write_text(json.dumps(doc, separators=(",", ":")) + "\n")
    print("wrote", OUT, OUT.stat().st_size)


if __name__ == "__main__":
    main()
