"""Index, its tilt and Find Phases on patterns with dynamical intensities, with py4DSTEM's own answers beside each.

  ../References/python/py4dstem/bin/python -I -B tools/pins/index-dynamical/planted.py [out.json]

Writes Tests/DiffractoOrientationTests/Fixtures/index-dynamical-planted.json. The other planted sets (pattern-orientation,
index-matrix) are kinematic: they fix the arithmetic, not how the answers hold up on the intensities of a real foil. Here:
  * ten crystals in groups a user tells apart: Al, Si and GaAs; ferrite, austenite and cementite; rutile and anatase;
    hcp Ti and Mg. Per crystal the first 6 zone-axis classes with |u|, |v|, |w| <= 3 (spglib proper rotations and the
    sign), each at a tilt of 0, 1, 2 and 3 degrees about a seeded in-plane axis, one seeded in-plane turn each;
  * the pattern: py4DSTEM's Bloch waves (`calculate_dynamical_structure_factors(200e3, "Lobato", k_max=3.0)`,
    `generate_dynamical_diffraction_pattern`) at 300 Angstrom, the beams of `generate_diffraction_pattern(
    sigma_excitation_error=0.02, tol_intensity=0, k_max=1.5)`; static lattice, no absorption. Two conditions: a parallel
    beam, and a 1 degree precession cone (the intensities of 16 beam directions added; beams out to
    `tol_excitation_error_mult=3.5` instead of the default 3, because the cone brings further reflections to the sphere);
  * 000 dropped, spots below 1e-3 of the strongest dropped, the strongest 40 kept, a pattern of fewer than 6 left out;
    positions with Gaussian noise of 0.5 px (1 px = 0.00125 1/Angstrom); no noise on the intensities;
  * py4DSTEM's orientation: `orientation_plan(zone_axis_range='auto', accel_voltage=200e3)` and `match_orientations` at its
    defaults, the pattern's own crystal;
  * py4DSTEM's phase, on the patterns at 1 degree: the same for all ten crystals, then
    `CrystalPhase.quantify_single_pattern(single_phase=True)` at its defaults.
py4DSTEM 0.14.19's "WK" factors are not used: `compute_WK_factor` leaves out the elastic terms with 0.1 <= B s^2 < 1.
"""
import contextlib
import io
import itertools
import json
import math
import multiprocessing
import os
import sys
import time
import warnings
from pathlib import Path

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'  # one process per crystal below

import builtins  # noqa: E402
import importlib.metadata as md  # noqa: E402

import numpy as np  # noqa: E402
import spglib  # noqa: E402
from scipy.spatial.transform import Rotation as SR  # noqa: E402

warnings.filterwarnings('ignore')
import py4DSTEM  # noqa: E402
import py4DSTEM.process.diffraction.crystal_bloch as bloch  # noqa: E402
from emdfile import PointListArray  # noqa: E402
from py4DSTEM.braggvectors import BraggVectors  # noqa: E402
from py4DSTEM.process.diffraction import Crystal, CrystalPhase  # noqa: E402

# py4DSTEM 0.14.19 calls int() on a 1-element array, which NumPy 2.5 refuses.
bloch.int = lambda x=0: builtins.int(np.asarray(x).ravel()[0])

KIT = Path(__file__).resolve().parents[3]
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else KIT / 'Tests/DiffractoOrientationTests/Fixtures/index-dynamical-planted.json'
SEED = 20261228
K_MAX, SIGMA, VOLTS, DQ, STRONGEST, FEWEST = 1.5, 0.02, 200e3, 0.00125, 40, 6
ZONES, TILTS, THICKNESS, PRECESSION, STEPS = 6, (0.0, 1.0, 2.0, 3.0), 300.0, 1.0, 16
NAMED_TILT = 1.0
Q_PIXEL = 0.01  # the BraggVectors pixel; the positions are divided by it and multiplied back
assert md.version('py4DSTEM') == '0.14.19'

FCC = [(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0)]
HCP = [(1 / 3, 2 / 3, .25), (2 / 3, 1 / 3, .75)]
U, W = 0.3053, 0.2081  # the O parameters of rutile and anatase


def shifted(sites, *d):
    return [tuple((x + y) % 1 for x, y in zip(s, d)) for s in sites]


def pnma(x, y, z):
    s = [(x, y, z), (.5 - x, -y, .5 + z), (-x, .5 + y, -z), (.5 + x, .5 - y, .5 - z)]
    s += [tuple(-v for v in p) for p in s]
    return sorted({tuple(round(v % 1, 6) for v in p) for p in s})


BODY = [(0, 0, 0), (0, .5, .25), (.5, .5, .5), (.5, 0, .75)]  # anatase Ti, I4_1/amd origin 1
PHASES = [
    {'name': 'Al', 'cell': [4.0495] * 3 + [90, 90, 90], 'sites': [(13, FCC)]},
    {'name': 'Si', 'cell': [5.4309] * 3 + [90, 90, 90], 'sites': [(14, FCC + shifted(FCC, .25, .25, .25))]},
    {'name': 'GaAs', 'cell': [5.6533] * 3 + [90, 90, 90], 'sites': [(31, FCC), (33, shifted(FCC, .25, .25, .25))]},
    {'name': 'ferrite', 'cell': [2.8665] * 3 + [90, 90, 90], 'sites': [(26, [(0, 0, 0), (.5, .5, .5)])]},
    {'name': 'austenite', 'cell': [3.591] * 3 + [90, 90, 90], 'sites': [(26, FCC)]},
    {'name': 'cementite', 'cell': [5.091, 6.7434, 4.526, 90, 90, 90],
     'sites': [(26, pnma(.036, .25, .852) + pnma(.186, .063, .328)), (6, pnma(.89, .25, .45))]},
    {'name': 'rutile', 'cell': [4.594, 4.594, 2.959, 90, 90, 90],
     'sites': [(22, [(0, 0, 0), (.5, .5, .5)]), (8, [(U, U, 0), (1 - U, 1 - U, 0), (.5 + U, .5 - U, .5), (.5 - U, .5 + U, .5)])]},
    {'name': 'anatase', 'cell': [3.7842, 3.7842, 9.5146, 90, 90, 90],
     'sites': [(22, BODY), (8, shifted(BODY, 0, 0, W) + shifted(BODY, 0, 0, -W))]},
    {'name': 'Ti', 'cell': [2.9508, 2.9508, 4.6855, 90, 90, 120], 'sites': [(22, HCP)]},
    {'name': 'Mg', 'cell': [3.2094, 3.2094, 5.2105, 90, 90, 120], 'sites': [(12, HCP)]},
]


def crystal(ph):
    pos = np.array([f for _, sites in ph['sites'] for f in sites], float) % 1
    num = np.array([z for z, sites in ph['sites'] for _ in sites], np.intp)
    return Crystal(pos, num, ph['cell']), pos, num


def m3z(g):
    c, s = np.cos(g), np.sin(g)
    return np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]])


def tilted(M, ax, ay):
    rx = SR.from_rotvec([ax, 0, 0]).as_matrix()
    ry = SR.from_rotvec([0, ay, 0]).as_matrix()
    return M @ (ry @ rx).T


def zone_classes(cr, pos, num):
    rots = [r for r in spglib.get_symmetry((cr.lat_real, pos, num), symprec=1e-3)['rotations'] if round(np.linalg.det(r)) == 1]
    seen, zones = set(), []
    for t in sorted(itertools.product(range(-3, 4), repeat=3), key=lambda t: (sum(x * x for x in t), t)):
        if t == (0, 0, 0) or math.gcd(*t) != 1:
            continue
        key = max(tuple(int(x) for x in s * (r @ np.array(t))) for r in rots for s in (1, -1))
        if key not in seen:
            seen.add(key)
            zones.append(t)
    return zones


def directions(condition):
    """The beam directions of a condition as tangents in the lab frame."""
    if condition == 'parallel':
        return [(0.0, 0.0)]
    r = math.tan(math.radians(PRECESSION))
    return [(r * math.cos(a), r * math.sin(a)) for a in 2 * math.pi * np.arange(STEPS) / STEPS]


def pattern(cr, M, condition, rng):
    beams = cr.generate_diffraction_pattern(orientation_matrix=M, sigma_excitation_error=SIGMA, tol_intensity=0.0, k_max=K_MAX,
                                            tol_excitation_error_mult=3 if condition == 'parallel' else 3.5)
    cache, total = bloch.DynamicalMatrixCache(), np.zeros(len(beams.data))
    for tx, ty in directions(condition):
        beam = M @ np.array([tx, ty, 1.0])
        total += cr.generate_dynamical_diffraction_pattern(beams, THICKNESS, zone_axis_cartesian=beam / np.linalg.norm(beam),
                                                           dynamical_matrix_cache=cache).data['intensity']
    qx, qy = beams.data['qx'], beams.data['qy']
    keep = np.hypot(qx, qy) > 1e-6
    qx, qy, total = qx[keep], qy[keep], total[keep]
    order = [i for i in np.argsort(-total, kind='stable')[:STRONGEST] if total[i] >= 1e-3 * total.max()]
    if len(order) < FEWEST:
        return None
    noise = rng.normal(scale=0.5 * DQ, size=(len(order), 2))
    return np.column_stack([qx[order] + noise[:, 0], qy[order] + noise[:, 1], total[order]])


def patterns(index):
    """Every pattern of one crystal, and the zones used."""
    ph = PHASES[index]
    with contextlib.redirect_stdout(io.StringIO()):
        cr, pos, num = crystal(ph)
        cr.setup_diffraction(VOLTS)
        cr.calculate_dynamical_structure_factors(VOLTS, 'Lobato', k_max=2 * K_MAX, g_vec_precision=3)
    rng, cases = np.random.default_rng([SEED, index]), []
    for uvw in zone_classes(cr, pos, num)[:ZONES]:
        for tilt in TILTS:
            M0 = cr.parse_orientation(zone_axis_lattice=np.array(uvw, float)) @ m3z(rng.uniform(0, 2 * math.pi))
            phi, t = rng.uniform(0, 2 * math.pi), math.radians(tilt)
            M = tilted(M0, t * math.cos(phi), t * math.sin(phi))
            for condition in ('parallel', 'precession'):
                spots = pattern(cr, M, condition, rng)
                if spots is not None:
                    cases.append(dict(phase=index, condition=condition, zone=list(uvw), tilt=tilt,
                                      matrix=[float(v) for v in M.reshape(-1)],
                                      spots=[float('%.7g' % v) for v in spots.reshape(-1)]))
    return cases


def bragg_vectors(cases):
    dt = np.dtype([('qx', 'f8'), ('qy', 'f8'), ('intensity', 'f8')])
    points = PointListArray(dtype=dt, shape=(1, len(cases)))
    for i, c in enumerate(cases):
        s = np.array(c['spots']).reshape(-1, 3)
        d = np.zeros(len(s), dtype=dt)
        d['qx'], d['qy'], d['intensity'] = s[:, 0] / Q_PIXEL, s[:, 1] / Q_PIXEL, s[:, 2]
        points[0, i].add(d)
    b = BraggVectors((1, len(cases)), (400, 400))
    b.set_raw_vectors(points)
    b.calibration.set_Q_pixel_size(Q_PIXEL)
    b.calibration.set_Q_pixel_units('A^-1')
    b.calibration.set_origin((np.zeros((1, len(cases))), np.zeros((1, len(cases)))))
    b.setcal(center=True, ellipse=False, pixel=True, rotate=False)
    return b


def orientations(job):
    """py4DSTEM's orientation maps in one crystal: of its own patterns, and of every pattern whose phase is asked for."""
    index, own, named = job
    maps = []
    with contextlib.redirect_stdout(io.StringIO()):
        cr, _, _ = crystal(PHASES[index])
        cr.calculate_structure_factors(K_MAX)
        cr.orientation_plan(zone_axis_range='auto', accel_voltage=VOLTS, progress_bar=False)
        for cases in (own, named):
            cr.match_orientations(bragg_vectors(cases), num_matches_return=1, progress_bar=False)
            maps.append(cr.orientation_map)
    return maps


def named_phases(cases, maps):
    """The crystal `CrystalPhase` names for each pattern, by its index in PHASES."""
    crystals = []
    for ph, m in zip(PHASES, maps):
        cr, _, _ = crystal(ph)
        cr.calculate_structure_factors(K_MAX)
        cr.setup_diffraction(VOLTS)
        cr.orientation_map = m
        crystals.append(cr)
    b, out = bragg_vectors(cases), []
    with contextlib.redirect_stdout(io.StringIO()):
        cp = CrystalPhase(crystals, crystal_names=[p['name'] for p in PHASES])
        for i in range(len(cases)):
            weights = cp.quantify_single_pattern(b, (0, i), single_phase=True, plot_result=False, verbose=False)[0]
            out.append(int(cp.crystal_identity[np.argmax(weights), 0]) if weights.max() > 0 else None)
    return out


def main():
    t0 = time.time()
    with multiprocessing.get_context('spawn').Pool(min(4, os.cpu_count() or 1)) as pool:
        cases = [c for cs in pool.map(patterns, range(len(PHASES)), chunksize=1) for c in cs]
        print(len(cases), 'patterns', f'{time.time() - t0:.0f} s', flush=True)
        named = [c for c in cases if c['tilt'] == NAMED_TILT]
        own = [[c for c in cases if c['phase'] == i] for i in range(len(PHASES))]
        maps = pool.map(orientations, [(i, own[i], named) for i in range(len(PHASES))], chunksize=1)
        print('orientations', f'{time.time() - t0:.0f} s', flush=True)
    phases = named_phases(named, [m[1] for m in maps])
    for mine, (m, _) in zip(own, maps):
        for i, c in enumerate(mine):
            c['py4dstem'] = [float(v) for v in np.asarray(m.matrix[0, i, 0]).reshape(-1)]
    for c, p in zip(named, phases):
        c['py4dstem_phase'] = p
    print('phases', f'{time.time() - t0:.0f} s', flush=True)
    records = []
    for ph in PHASES:
        _, pos, num = crystal(ph)
        records.append({'name': ph['name'], 'cell': ph['cell'], 'z': num.tolist(), 'frac': pos.tolist()})
    out = {'generator': 'tools/pins/index-dynamical/planted.py', 'seed': SEED,
           'versions': {'py4DSTEM': md.version('py4DSTEM'), 'numpy': np.__version__, 'spglib': spglib.__version__},
           'commit': 'f050d207851f8accd3aa550365baaf1f38230428', 'volts': VOLTS, 'pixel': DQ, 'kmax': K_MAX,
           'thickness': THICKNESS, 'precession_degrees': PRECESSION,
           'matrix_layout': 'row-major 9 numbers; columns are lab x, y, z in the crystal Cartesian frame (py4DSTEM)',
           'spots_layout': 'qx, qy, intensity per spot, flat (1/Angstrom, fraction of the beam)', 'phases': records, 'cases': cases}
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, allow_nan=False, separators=(',', ':')) + '\n')
    print(OUT, OUT.stat().st_size)


if __name__ == '__main__':
    main()
