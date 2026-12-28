"""Simulated two-beam CBED discs of seven materials for TwoBeamThickness (DiffractoGeometry): the disc.py experiment (Si 220)
on twelve reflections, static lattice, potential slices from abTEM 1.0.10 (Lobato, infinite projection).

Run (an abTEM 1.0.10 venv: pip install abtem==1.0.10 ase==3.29.0 numpy==2.5.4 scipy==1.18.1; about 4 min, two processes):
    <venv>/bin/python -I -B tools/pins/two-beam-thickness/materials.py [out.json]
Writes Tests/DiffractoGeometryTests/Fixtures/two-beam-thickness-materials.json. Not in tools/pins/regenerate.sh, as disc.py.

Per reflection g, 200 kV: one plane wave per point of the disc, tilted by dth from the exact Bragg position along g (61 points
over +-6.5 mrad, or +-0.95 Bragg angles where the discs would overlap) and by a fixed 85 or 140 mrad perpendicular to g, which
takes the beam off the zone axis so that the other beams are weak; the intensity of beam +g after about 60, 100, 150, 200 and
300 nm of material along the tilted beam. The deviation of a sample is s = g dth (1/Angstrom).

Two sets: "higher angle", d under 1.7 Angstrom and weaker (Al, Cu and MgO 220, GaAs 400, Mg and Ti 110), and "low angle",
d over 1.7 Angstrom and strong (Al 111 and 200, MgO 200, austenite 200, Mg and Ti 0002), where the row's other members carry
intensity too and the two-beam formula is the poorer description.
"""
import json
import multiprocessing
import os
import sys
import time
import warnings
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"

import numpy as np  # noqa: E402
import scipy.fft  # noqa: E402

warnings.filterwarnings("ignore")
import abtem  # noqa: E402
import dask  # noqa: E402
from abtem.atoms import orthogonalize_cell, wrap_with_tolerance  # noqa: E402
from abtem.core.energy import energy2sigma, energy2wavelength  # noqa: E402
from ase import Atoms  # noqa: E402
from ase.build import bulk  # noqa: E402
from ase.lattice.cubic import FaceCenteredCubic  # noqa: E402

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "Tests/DiffractoGeometryTests/Fixtures/two-beam-thickness-materials.json"
dask.config.set(scheduler="synchronous")
abtem.config.set({"local_diagnostics.progress_bar": False, "precision": "float64"})
E0, OFF_AXIS, THICKNESSES, SAMPLES = 200e3, (85.0, 140.0), (600, 1000, 1500, 2000, 3000), 61


def cubic(symbol, structure, a):
    return bulk(symbol, structure, a=a, cubic=True)


def turned(symbol, structure, a):
    """The cube turned by 45 degrees about z, <110> along x."""
    u = cubic(symbol, structure, a)
    u.rotate(45, "z", rotate_cell=True)
    u = wrap_with_tolerance(orthogonalize_cell(u), tol=1e-6)
    u.positions[np.abs(u.positions) < 1e-9] = 0
    return u


def along111(symbol, a):
    return FaceCenteredCubic(directions=[[1, 1, 1], [1, 1, -2], [-1, 1, 0]], size=(1, 1, 1), symbol=symbol, latticeconstant=a, pbc=True)


def hcp_a(z, a, c):
    """hcp, a along x and c along z."""
    return Atoms([z] * 4, cell=[a, a * 3 ** .5, c], pbc=True,
                 scaled_positions=[(0, 1 / 3, .25), (.5, 5 / 6, .25), (0, 2 / 3, .75), (.5, 1 / 6, .75)])


def hcp_c(z, a, c):
    """hcp, c along x and a along z."""
    return Atoms([z] * 4, cell=[c, a * 3 ** .5, a], pbc=True,
                 scaled_positions=[(.25, 1 / 3, 0), (.75, 2 / 3, 0), (.25, 5 / 6, .5), (.75, 1 / 6, .5)])


FCC = [[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]]
HCP = [[1 / 3, 2 / 3, .25], [2 / 3, 1 / 3, .75]]
AL, CU, FE = ([a, a, a, 90, 90, 90] for a in (4.0495, 3.615, 3.591))
MGO, GAAS = ([a, a, a, 90, 90, 90] for a in (4.2117, 5.6533))
MG, TI = [3.2094, 3.2094, 5.2105, 90, 90, 120], [2.9508, 2.9508, 4.6855, 90, 90, 120]
QUARTER = [[(v + .25) % 1 for v in f] for f in FCC]
HALF = [[(f[0] + .5) % 1, f[1], f[2]] for f in FCC]
# name, set, hkl, the kit's cell and sites, the box with g along x, the order of g along the box's x period
REFLECTIONS = [
    ("Al", "higher angle", [2, 2, 0], AL, [(13, FCC)], lambda: turned("Al", "fcc", AL[0]), 4),
    ("Cu", "higher angle", [2, 2, 0], CU, [(29, FCC)], lambda: turned("Cu", "fcc", CU[0]), 4),
    ("MgO", "higher angle", [2, 2, 0], MGO, [(12, FCC), (8, HALF)], lambda: turned("MgO", "rocksalt", MGO[0]), 4),
    ("GaAs", "higher angle", [4, 0, 0], GAAS, [(31, FCC), (33, QUARTER)], lambda: cubic("GaAs", "zincblende", GAAS[0]), 4),
    ("Mg", "higher angle", [1, 1, 0], MG, [(12, HCP)], lambda: hcp_a(12, MG[0], MG[2]), 2),
    ("Ti", "higher angle", [1, 1, 0], TI, [(22, HCP)], lambda: hcp_a(22, TI[0], TI[2]), 2),
    ("Al", "low angle", [1, 1, 1], AL, [(13, FCC)], lambda: along111("Al", AL[0]), 3),
    ("Al", "low angle", [2, 0, 0], AL, [(13, FCC)], lambda: cubic("Al", "fcc", AL[0]), 2),
    ("MgO", "low angle", [2, 0, 0], MGO, [(12, FCC), (8, HALF)], lambda: cubic("MgO", "rocksalt", MGO[0]), 2),
    ("austenite", "low angle", [2, 0, 0], FE, [(26, FCC)], lambda: cubic("Fe", "fcc", FE[0]), 2),
    ("Mg", "low angle", [0, 0, 2], MG, [(12, HCP)], lambda: hcp_c(12, MG[0], MG[2]), 2),
    ("Ti", "low angle", [0, 0, 2], TI, [(22, HCP)], lambda: hcp_c(22, TI[0], TI[2]), 2),
]


def run(index):
    name, group, hkl, cell, sites, make, order = REFLECTIONS[index]
    unit = make()
    box = np.diag(unit.cell.array)
    unit.positions[:, 2] += box[2] / 8
    gpts = [int(np.ceil(x / .08 / 2) * 2) for x in box[:2]]
    slices = max(2, round(box[2] / 1.5))
    v = np.asarray(abtem.Potential(unit, gpts=gpts, slice_thickness=box[2] / slices, projection="infinite").build().compute().array)
    dz, lam, g = box[2] / len(v), energy2wavelength(E0), order / box[0]
    trans = np.exp(1j * energy2sigma(E0) * v).astype(np.complex64)
    kx, ky = np.fft.fftfreq(gpts[0], box[0] / gpts[0])[:, None], np.fft.fftfreq(gpts[1], box[1] / gpts[1])[None]
    mask = kx ** 2 + ky ** 2 < (2 / 3 * min(np.abs(kx).max(), np.abs(ky).max())) ** 2
    half = min(6.5e-3, 0.95 * lam * g / 2)
    dth = np.linspace(-half, half, SAMPLES)
    ktx = -g / 2 + dth / lam
    discs = []
    for off in OFF_AXIS:
        kty = np.sin(off * 1e-3) / lam
        prop = (np.exp(-1j * np.pi * lam * dz * ((kx + ktx[:, None, None]) ** 2 + (ky + kty) ** 2)) * mask).astype(np.complex64)
        wanted = {round(t * np.cos(off * 1e-3) / box[2]): t for t in THICKNESSES}
        psi = np.ones((SAMPLES, *gpts), np.complex64)
        for c in range(1, max(wanted) + 1):
            for t in trans:
                psi = scipy.fft.ifft2(scipy.fft.fft2(psi * t, overwrite_x=True) * prop, overwrite_x=True)
            if c in wanted:
                amplitude = scipy.fft.fft2(psi)[:, order, 0] / np.prod(gpts)
                discs.append({"offAxis": off, "thickness": float(c * box[2] / np.cos(off * 1e-3)),
                              "intensity": [float("%.5g" % x) for x in np.abs(amplitude) ** 2]})
    return {"name": name, "set": group, "hkl": hkl, "cell": cell, "z": [z for z, f in sites for _ in f],
            "frac": [list(p) for _, f in sites for p in f], "deviation": [float("%.8g" % x) for x in g * dth], "discs": discs}


def main():
    t0 = time.time()
    with multiprocessing.get_context("spawn").Pool(2) as pool:
        records = pool.map(run, range(len(REFLECTIONS)), chunksize=1)
    doc = {"source": "tools/pins/two-beam-thickness/materials.py: abTEM 1.0.10 potential (Lobato, infinite projection), plane-wave "
                     "multislice per point of the disc", "volts": E0, "reflections": records}
    OUT.write_text(json.dumps(doc, separators=(",", ":")) + "\n")
    print("wrote", OUT, OUT.stat().st_size, f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
