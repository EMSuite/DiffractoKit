"""Pins for the strongest place of a figure whose grains are turned at random (`PoleFigures.strongestByChance`, DiffractoKit#315).

  ../References/python/orix/bin/python -I -B tools/pins/orix/strongest-by-chance-pins.py

The kit's turns drawn again (SplitMix64 and Shoemake's rotations), put on the grains with orix 0.15.0, and the density of every single pole or
crystal direction summed with SciPy 1.18.1's von Mises-Fisher kernel over both ends and orix's Laue group. Nothing is gathered in cells. The strongest
place is looked for on a raster a sixth of sigma wide and then with SciPy's Nelder-Mead from its six best nodes.
Writes Tests/DiffractoOrientationTests/Fixtures/strongest-by-chance-pins.json.
"""
import importlib.metadata as md
import json
from pathlib import Path
import numpy as np
from orix.quaternion import Rotation, symmetry as S
from orix.vector import Vector3d
from scipy.optimize import minimize
from scipy.stats import vonmises_fisher

KIT = Path(__file__).resolve().parents[3]
FIX = KIT / 'Tests/DiffractoOrientationTests/Fixtures'
SEED = 20261229
TURNS = 25
MASK = (1 << 64) - 1
assert md.version('orix') == '0.15.0' and md.version('scipy') == '1.18.1'


def mixed(z):
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
    return z ^ (z >> 31)


def turns(count, seed, turn):
    state = (mixed(seed) + turn) & MASK
    state = mixed(state)
    u = np.empty(3 * count)
    for k in range(len(u)):
        state = (state + 0x9E3779B97F4A7C15) & MASK
        u[k] = (mixed(state) >> 11) * 2.0 ** -53
    a, b, c = u.reshape(-1, 3).T
    q = [np.sqrt(1 - a) * np.sin(2 * np.pi * b), np.sqrt(1 - a) * np.cos(2 * np.pi * b), np.sqrt(a) * np.sin(2 * np.pi * c), np.sqrt(a) * np.cos(2 * np.pi * c)]
    return Rotation(np.array(q).T)


def raster(sigma):
    step = np.deg2rad(sigma) / 6
    count = int(np.ceil(2 * np.pi / step ** 2))
    z = 1 - (np.arange(count) + 0.5) / count
    azimuth = np.pi * (3 - np.sqrt(5)) * np.arange(count)
    r = np.sqrt(1 - z ** 2)
    return np.column_stack([r * np.cos(azimuth), r * np.sin(azimuth), z])


def strongest(directions, weights, sigma, nodes):
    kappa = 1 / np.deg2rad(sigma) ** 2
    directions = directions / np.linalg.norm(directions, axis=1, keepdims=True)
    top = 4 * np.pi * vonmises_fisher([0, 0, 1], kappa).pdf([0, 0, 1])

    def density(x):
        x = np.atleast_2d(x)
        cosine = x / np.linalg.norm(x, axis=1, keepdims=True) @ directions.T
        return (np.exp(kappa * (cosine - 1)) + np.exp(kappa * (-cosine - 1))) @ weights * top / 2 / weights.sum()

    on_nodes = density(nodes)
    best = 0
    for k in np.argsort(on_nodes)[-6:]:
        start = nodes[k]
        side = np.linalg.svd(start[None])[2][1:]
        found = minimize(lambda p: -density(start + p @ side)[0], [0, 0], method='Nelder-Mead',
                         options={'initial_simplex': np.deg2rad(sigma) / 6 * np.array([[0, 0], [1, 0], [0, 1]]), 'xatol': 1e-7, 'fatol': 1e-10})
        best = max(best, -found.fun)
    return best


def case(rng, name, sym, count, sigma, together=None, poles=None, direction=None, weighted=False):
    group = Rotation(sym.laue_proper_subgroup.data)
    q = rng.normal(size=(count, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    if together == 'twins':
        # Every other grain is the one before it, turned by 60 degrees about its own [111].
        twin = Rotation.from_axes_angles([1, 1, 1], np.pi / 3)
        q[1::2] = (twin * Rotation(q[::2])).data
        bodies = [7 * (n // 2) for n in range(count)]
    else:
        bodies = list(range(count))
    grains = Rotation(q)
    weights = rng.uniform(0.2, 3, count) if weighted else np.ones(count)
    nodes, found = raster(sigma), []
    for turn in range(TURNS):
        numbers = {body: n for n, body in enumerate(dict.fromkeys(bodies))}
        r = turns(len(numbers), SEED, turn)[[numbers[b] for b in bodies]]
        # A grain O, sample to crystal, becomes O times the turn's inverse.
        turned = grains * ~r
        if poles is not None:
            v = np.concatenate([(~turned[n] * Vector3d(poles)).data.reshape(-1, 3) for n in range(count)])
            w = np.repeat(weights, len(poles))
        else:
            crystal = (turned * Vector3d(direction)).data.reshape(-1, 3)
            v = np.concatenate([(group * Vector3d(c)).data.reshape(-1, 3) for c in crystal])
            w = np.repeat(weights, group.size)
        found.append(strongest(v, w, sigma, nodes))
    out = {'name': name, 'symbol': sym.name, 'sigma': sigma, 'quaternions': grains.data.tolist(), 'weights': weights.tolist(), 'together': bodies,
           'strongest': sorted(found)}
    return out | ({'poles': np.asarray(poles, float).tolist()} if poles is not None else {'direction': list(map(float, direction))})


def main():
    rng = np.random.default_rng(SEED)
    d = 1 / np.sqrt(3)
    octahedron = [[d, d, d], [-d, d, d], [d, -d, d], [d, d, -d]]
    cases = [
        case(rng, 'twins in nickel, {111}', S.Oh, 24, 5.0, together='twins', poles=octahedron, weighted=True),
        case(rng, 'basal poles', S.D6h, 40, 8.0, poles=[[0, 0, 1]]),
        case(rng, 'cubic, inverse', S.Oh, 30, 5.0, direction=[0, 0, 1], weighted=True),
        case(rng, 'hexagonal, inverse', S.C6h, 20, 10.0, direction=[1, 0, 0]),
        case(rng, 'monoclinic, inverse', S.C2h, 12, 20.0, direction=[0, 1, 1], weighted=True),
    ]
    out = {'scipy': md.version('scipy'), 'orix': md.version('orix'), 'seed': SEED, 'turns': TURNS, 'cases': cases}
    (FIX / 'strongest-by-chance-pins.json').write_text(json.dumps(out, sort_keys=True, separators=(',', ':'), allow_nan=False) + '\n')
    print('ok', [(c['name'], c['symbol'], round(c['strongest'][0], 2), round(c['strongest'][-1], 2)) for c in cases])


if __name__ == '__main__':
    main()
