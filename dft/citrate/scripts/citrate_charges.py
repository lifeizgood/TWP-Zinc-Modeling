"""Citrate 3- charges: two-stage RESP fit to the HF/6-31G* potential, the recipe GAFF was made with.

  python citrate_charges.py fit shapes.npz out.json       (PySCF environment)
Ten shapes share one set of charges. Equal atoms are averaged (two end acids, their oxygens, the CH2 hydrogens).
Points: shells at 1.4 to 2.0 times the van der Waals radii, as for acetate.
"""
import json
import sys

import numpy as np
from pyscf import df, gto

from citrate_build import TYPES

NAMES = list(TYPES)
STAGE1 = [['O7'], ['O61', 'O62'], ['O11', 'O12', 'O51', 'O52'], ['C3'], ['C2', 'C4'], ['C6'], ['C1', 'C5'], ['H21', 'H22', 'H41', 'H42'], ['H7']]
VDW = {'C': 1.7, 'O': 1.52, 'H': 1.2}


def sphere(n):
    i = np.arange(n) + .5
    t, z = np.pi * (1 + 5**.5) * i, 1 - 2 * i / n
    return np.c_[np.sqrt(1 - z * z) * np.cos(t), np.sqrt(1 - z * z) * np.sin(t), z]


def potential(x):
    s = [n[0] for n in NAMES]
    mol = gto.M(atom=list(zip(s, x)), charge=-3, basis='6-31g*', verbose=0)
    mf = mol.RHF().run()
    assert mf.converged
    pts = []
    for f in (1.4, 1.6, 1.8, 2.0):
        for i in range(len(s)):
            y = x[i] + f * VDW[s[i]] * sphere(200)
            pts.append(y[np.all([np.linalg.norm(y - x[j], axis=1) >= f * VDW[s[j]] - 1e-6 for j in range(len(s))], axis=0)])
    y = np.concatenate(pts) / .529177210903
    r = np.linalg.norm(y[:, None] - mol.atom_coords()[None], axis=2)
    v = (mol.atom_charges() / r).sum(1) - np.einsum('ijp,ij->p', df.incore.aux_e2(mol, gto.fakemol_for_charges(y)), mf.make_rdm1())
    return 1 / r, v


def fit(data, groups, a, fixed):
    """Restrained fit: hyperbolic restraint of strength a (b = 0.1) on heavy atoms, total charge -3, some atoms fixed."""
    idx = [[NAMES.index(n) for n in g] for g in groups]
    A = np.concatenate([np.array([ir[:, g].sum(1) for g in idx]).T for ir, _ in data])
    fx = np.array([fixed.get(n, 0.) for n in NAMES])
    v = np.concatenate([v - ir @ fx for ir, v in data])
    size = np.array([len(g) for g in idx], float)
    heavy = np.array([g[0][0] != 'H' for g in groups])
    q = np.zeros(len(groups))
    scale = len(data)
    for _ in range(200):
        R = np.diag(scale * a * size * heavy / np.sqrt(q * q + .01))
        M = np.block([[A.T @ A + R, size[:, None]], [size[None], np.zeros((1, 1))]])
        new = np.linalg.solve(M, np.r_[A.T @ v, -3 - fx.sum()])[:-1]
        if abs(new - q).max() < 1e-8:
            break
        q = new
    return {n: float(new[i]) for i, g in enumerate(groups) for n in g}


def main():
    shapes = np.load(sys.argv[2])['x']
    data = [potential(x) for x in shapes]
    one = fit(data, STAGE1, .0005, {})
    free = [g for g in STAGE1 if g[0] in ('C2', 'H21')]        # second stage: CH2 groups, stronger restraint
    keep = {n: q for n, q in one.items() if not any(n in g for g in free)}
    q = {**keep, **fit(data, free, .001, keep)}
    q = {n: round(q[n], 6) for n in NAMES}
    q['C3'] = round(q['C3'] - 3 - sum(q.values()), 6)
    vec = np.array([q[n] for n in NAMES])
    rms = [float(np.sqrt(((ir @ vec - v)**2).mean() / (v**2).mean())) for ir, v in data]
    json.dump({'charges': q, 'positions': {n: shapes[0][i].tolist() for i, n in enumerate(NAMES)}, 'shapes': len(shapes),
               'relative_rms_error': rms}, open(sys.argv[3], 'w'), indent=1)
    print(q, 'sum', round(sum(q.values()), 6), 'rms', np.round(rms, 4))


if __name__ == '__main__':
    main()
