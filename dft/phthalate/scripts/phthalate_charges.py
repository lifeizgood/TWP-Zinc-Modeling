"""Phthalate 2- charges: RESP fit to the HF/6-31G* potential, the recipe GAFF was made with. Same method and points as citrate_charges.py.

  python phthalate_charges.py start out.json              one RDKit shape, only to start the water simulation
  python phthalate_charges.py fit shapes.npz out.json     the final charges, from ten shapes taken from water      (PySCF environment)
Equal atoms share a charge. There are no CH2 or CH3 groups, so RESP's second stage has nothing to refit.
"""
import json
import sys

import numpy as np
from pyscf import df, gto

from phthalate_build import BONDS, TYPES

NAMES, CHARGE = list(TYPES), -2
GROUPS = [['O71', 'O72', 'O81', 'O82'], ['C7', 'C8'], ['C1', 'C2'], ['C3', 'C6'], ['C4', 'C5'], ['H3', 'H6'], ['H4', 'H5']]
VDW = {'C': 1.7, 'O': 1.52, 'H': 1.2}


def sphere(n):
    i = np.arange(n) + .5
    t, z = np.pi * (1 + 5**.5) * i, 1 - 2 * i / n
    return np.c_[np.sqrt(1 - z * z) * np.cos(t), np.sqrt(1 - z * z) * np.sin(t), z]


def potential(x):
    s = [n[0] for n in NAMES]
    mol = gto.M(atom=list(zip(s, x)), charge=CHARGE, basis='6-31g*', verbose=0)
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


def fit(data, a=.0005):
    """Restrained fit: hyperbolic restraint of strength a (b = 0.1) on heavy atoms, total charge fixed."""
    idx = [[NAMES.index(n) for n in g] for g in GROUPS]
    M0 = np.concatenate([np.array([ir[:, g].sum(1) for g in idx]).T for ir, _ in data])
    v = np.concatenate([v for _, v in data])
    size = np.array([len(g) for g in idx], float)
    heavy = np.array([g[0][0] != 'H' for g in GROUPS])
    q = np.zeros(len(GROUPS))
    for _ in range(200):
        S = np.diag(len(data) * a * size * heavy / np.sqrt(q * q + .01))
        new = np.linalg.solve(np.block([[M0.T @ M0 + S, size[:, None]], [size[None], np.zeros((1, 1))]]), np.r_[M0.T @ v, CHARGE])[:-1]
        if abs(new - q).max() < 1e-8:
            break
        q = new
    return {n: float(new[i]) for i, g in enumerate(GROUPS) for n in g}


def rdkit_shape():
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles('[O-]C(=O)c1ccccc1C(=O)[O-]'))
    AllChem.EmbedMolecule(m, randomSeed=1)
    AllChem.MMFFOptimizeMolecule(m)
    ref = Chem.RWMol()
    ids = {n: ref.AddAtom(Chem.Atom(n[0])) for n in NAMES}
    for b in BONDS:
        i, j = b.split()
        ref.AddBond(ids[i], ids[j], Chem.BondType.SINGLE)
    plain = Chem.RWMol()                                     # match by element and connection only
    for at in m.GetAtoms():
        plain.AddAtom(Chem.Atom(at.GetSymbol()))
    for b in m.GetBonds():
        plain.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), Chem.BondType.SINGLE)
    for mol in (ref, plain):
        for at in mol.GetAtoms():
            at.SetNoImplicit(True)
        mol.UpdatePropertyCache(strict=False)
    match = plain.GetSubstructMatch(ref)
    assert len(match) == len(NAMES)
    return m.GetConformer().GetPositions()[list(match)]


def main():
    shapes = rdkit_shape()[None] if sys.argv[1] == 'start' else np.load(sys.argv[2])['x']
    data = [potential(x) for x in shapes]
    q = {n: round(v, 6) for n, v in fit(data).items()}
    q['C1'] = round(q['C1'] + (CHARGE - sum(q.values())), 6)          # rounding only
    vec = np.array([q[n] for n in NAMES])
    rms = [float(np.sqrt(((ir @ vec - v)**2).mean() / (v**2).mean())) for ir, v in data]
    json.dump({'charges': q, 'positions': {n: shapes[0][i].tolist() for i, n in enumerate(NAMES)}, 'shapes': len(shapes),
               'relative_rms_error': rms}, open(sys.argv[-1], 'w'), indent=1)
    print(q, 'sum', round(sum(q.values()), 6), 'rms', np.round(rms, 4))


if __name__ == '__main__':
    main()
