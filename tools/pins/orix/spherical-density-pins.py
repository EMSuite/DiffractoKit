"""Pins for the density on the sphere (`SphericalDensity`, DiffractoKit#309) and for the disorientations of a random sample.

  ../References/python/orix/bin/python -I -B tools/pins/orix/spherical-density-pins.py

SciPy 1.18.1, `scipy.stats.vonmises_fisher(mean, kappa).pdf`, is the reference for the kernel: the density at x is the mean of 4 pi pdf(x) over
both ends of every direction and over orix 0.15.0's Laue group (in orix's own axes, as `PointGroup` has them), weighted. Nothing is gathered in cells here.
`random` are disorientation angles of 200 000 random turns per Laue group, each taken as the turn between two crystals (two random orientations
differ by such a turn): orix's group, brute force over it.
Writes Tests/DiffractoOrientationTests/Fixtures/spherical-density-pins.json.
"""
import importlib.metadata as md
import json
from pathlib import Path
import numpy as np
from orix.quaternion import symmetry as S
from scipy.spatial.transform import Rotation
from scipy.stats import vonmises_fisher

KIT = Path(__file__).resolve().parents[3]
FIX = KIT / 'Tests/DiffractoOrientationTests/Fixtures'
SEED = 20261228
assert md.version('orix') == '0.15.0' and md.version('scipy') == '1.18.1'
CLASSES = [('-1', S.Ci), ('2/m', S.C2h), ('mmm', S.D2h), ('4/m', S.C4h), ('4/mmm', S.D4h), ('-3', S.S6), ('-3m', S.D3d), ('6/m', S.C6h),
           ('6/mmm', S.D6h), ('m-3', S.Th), ('m-3m', S.Oh)]


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def density(at, directions, weights, group, sigma):
    kappa = 1 / np.deg2rad(sigma) ** 2
    out = np.zeros(len(at))
    for v, w in zip(directions, weights):
        for g in group:
            p = vonmises_fisher(unit(g @ v), kappa).pdf(np.concatenate([at, -at])).reshape(2, -1).mean(axis=0)
            out += w * 4 * np.pi * p
    return out / (np.sum(weights) * len(group))


def main():
    rng = np.random.default_rng(SEED)
    cases, random = [], []
    # Probes: the poles of the projection, its rim, and anywhere.
    probes = unit(np.vstack([[0, 0, 1], [0, 0, -1], [1, 0, 0], [0, -1, 0], [-1, 1e-9, 0], [0.01, -0.02, 1], [0.3, 0.1, 1e-3], rng.normal(size=(40, 3))]))
    for symbol, sym in CLASSES:
        group = sym.laue_proper_subgroup.to_matrix().reshape(-1, 3, 3)
        for sigma in (2.0, 5.0, 20.0, 80.0) if symbol in ('-1', 'm-3m') else (5.0,):
            # A cluster at a probe, so that a narrow kernel is seen at its top, and directions anywhere.
            directions = np.vstack([probes[0] + 0.03 * rng.normal(size=(6, 3)), probes[9] + 0.03 * rng.normal(size=(6, 3)), rng.normal(size=(12, 3))])
            weights = rng.uniform(0.2, 3, len(directions))
            cases.append({'symbol': symbol, 'sigma': sigma, 'directions': directions.tolist(), 'weights': weights.tolist(), 'at': probes.tolist(),
                          'density': density(probes, unit(directions), weights, group, sigma).tolist()})
        q = Rotation.random(200_000, rng=rng).as_quat()
        g = Rotation.from_matrix(group).as_quat()
        angles = np.rad2deg(2 * np.arccos(np.clip(np.abs(q @ g.T).max(axis=1), 0, 1)))
        random.append({'symbol': symbol, 'pairs': len(angles), 'mean': float(angles.mean()), 'largest': float(angles.max()),
                       'counts': np.histogram(angles, bins=np.arange(0, 181, 5))[0].tolist()})
    out = {'scipy': md.version('scipy'), 'orix': md.version('orix'), 'seed': SEED, 'cases': cases, 'random': random}
    (FIX / 'spherical-density-pins.json').write_text(json.dumps(out, sort_keys=True, separators=(',', ':'), allow_nan=False) + '\n')
    print('ok', len(cases), [(r['symbol'], round(r['mean'], 2), round(r['largest'], 1)) for r in random])


if __name__ == '__main__':
    main()
