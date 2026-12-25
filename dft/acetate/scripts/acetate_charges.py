"""Acetate charges from its HF/6-31G* electrostatic potential (the recipe behind ff14SB).

Equal atoms share a charge. Points lie on shells at 1.4 to 2.0 times the van der Waals
radii. Runs in the PySCF environment; writes inputs/acetate_charges.json.
"""
import json

import numpy as np
from pyscf import df, gto

from common import parser

GROUPS = [['C1'], ['C2'], ['O1', 'O2'], ['H1', 'H2', 'H3']]
VDW = {'C': 1.7, 'O': 1.52, 'H': 1.2}


def sphere(n):
    i = np.arange(n) + .5
    t, z = np.pi * (1 + 5**.5) * i, 1 - 2 * i / n
    return np.c_[np.sqrt(1 - z * z) * np.cos(t), np.sqrt(1 - z * z) * np.sin(t), z]


def main():
    args = parser(__doc__).parse_args()
    from ase.build import molecule
    from tblite.ase import TBLite
    from ase.optimize import LBFGS
    a = molecule('CH3COOH')
    c = [i for i in range(len(a)) if a.numbers[i] == 6]
    methyl = max(c, key=lambda i: sum(a.get_distance(i, h) < 1.2 for h in range(len(a)) if a.numbers[h] == 1))
    acid = max((h for h in range(len(a)) if a.numbers[h] == 1), key=lambda h: a.get_distance(methyl, h))
    del a[acid]
    methyl -= acid < methyl
    a.calc = TBLite(method='GFN2-xTB', charge=-1, verbosity=0)
    LBFGS(a, logfile=None).run(fmax=.01, steps=500)
    names, count = {}, {'O': 0, 'H': 0}
    for i, s in enumerate(a.get_chemical_symbols()):
        if s == 'C':
            names[i] = 'C1' if i == methyl else 'C2'
        else:
            count[s] += 1
            names[i] = f'{s}{count[s]}'
    mol = gto.M(atom=[(s, p) for s, p in zip(a.get_chemical_symbols(), a.positions)], charge=-1, basis='6-31g*', verbose=0)
    mf = mol.RHF().run()
    pts = []
    for f in (1.4, 1.6, 1.8, 2.0):
        for i, s in enumerate(a.get_chemical_symbols()):
            x = a.positions[i] + f * VDW[s] * sphere(200)
            keep = np.all([np.linalg.norm(x - a.positions[j], axis=1) >= f * VDW[t] - 1e-6
                           for j, t in enumerate(a.get_chemical_symbols())], axis=0)
            pts.append(x[keep])
    x = np.concatenate(pts) / .529177210903
    r = np.linalg.norm(x[:, None] - mol.atom_coords()[None], axis=2)
    v = (mol.atom_charges() / r).sum(1)
    v -= np.einsum('ijp,ij->p', df.incore.aux_e2(mol, gto.fakemol_for_charges(x)), mf.make_rdm1())
    idx = {n: i for i, n in names.items()}
    A = np.array([(1 / r[:, [idx[n] for n in g]]).sum(1) for g in GROUPS]).T
    n = len(GROUPS)
    M = np.block([[A.T @ A, np.array([[len(g)] for g in GROUPS])], [np.array([[len(g) for g in GROUPS]]), np.zeros((1, 1))]])
    q = np.linalg.solve(M, np.r_[A.T @ v, -1.])[:n]
    rms = float(np.sqrt(((A @ q - v)**2).mean() / (v**2).mean()))
    order = ['C1', 'C2', 'O1', 'O2', 'H1', 'H2', 'H3']
    res = {'charges': {m: round(float(q[[m in g for g in GROUPS].index(True)]), 6) for m in order},
           'positions': {m: a.positions[idx[m]].tolist() for m in order}, 'relative_rms_error': rms}
    (args.root / 'inputs').mkdir(parents=True, exist_ok=True)
    (args.root / 'inputs/acetate_charges.json').write_text(json.dumps(res, indent=1) + '\n')
    print(res['charges'], 'relative rms', round(rms, 4))


if __name__ == '__main__':
    main()
