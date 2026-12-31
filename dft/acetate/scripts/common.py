"""Shared helpers. A study folder holds inputs/system.json; every script takes --root."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

HARTREE_KCAL = 627.509474
R_KCAL = 1.987204259e-3
T = 298.15


def parser(doc):
    p = argparse.ArgumentParser(description=doc)
    p.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1],
                   help='study folder containing inputs/system.json')
    return p


def load_system(root):
    return json.loads((root / 'inputs/system.json').read_text())


def complex_name(system, spec):
    """Example: zn_ac1_ac2_w3 = one acetate by 1 O, one by 2 O, three waters."""
    parts = [system['metal']['symbol'].lower()]
    parts += [lig.replace(':', '') for lig in spec['ligands']]
    return '_'.join(parts + [f"w{spec['waters']}"])


def load_species(root):
    with open(root / 'inputs/species.csv') as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        for k in ('charge', 'multiplicity', 'atoms', 'target_cn', 'waters', 'n_ligands'):
            r[k] = int(r[k])
    return rows


def coordination(atoms, metal, cutoff):
    """Donor oxygens within the cutoff: {'cn', 'waters', 'modes', 'distances'}.

    modes lists how many oxygens of each non-water ligand touch the metal.
    """
    from ase.neighborlist import natural_cutoffs, neighbor_list
    syms = atoms.get_chemical_symbols()
    m = syms.index(metal)
    i, j = neighbor_list('ij', atoms, natural_cutoffs(atoms, mult=1.15))
    adj = {k: set() for k in range(len(atoms))}
    for a, b in zip(i, j):
        if m not in (a, b):
            adj[int(a)].add(int(b))
    seen, frags = {m}, []
    for k in range(len(atoms)):
        if k in seen:
            continue
        stack, frag = [k], set()
        while stack:
            x = stack.pop()
            if x not in frag:
                frag.add(x)
                stack += adj[x] - frag
        seen |= frag
        frags.append(sorted(frag))
    d = atoms.get_distances(m, range(len(atoms)))
    waters, modes, dist = 0, [], []
    for f in frags:
        bound = [k for k in f if syms[k] == 'O' and d[k] < cutoff]
        dist += [round(float(d[k]), 3) for k in bound]
        if sorted(syms[k] for k in f) == ['H', 'H', 'O']:
            waters += len(bound)
        else:
            modes.append(len(bound))
    return {'cn': len(dist), 'waters': waters, 'modes': sorted(modes),
            'distances': sorted(dist), 'fragments': frags}


def rotational_symmetry_number(atoms, tol=0.15):
    """Count proper rotations that map the molecule onto itself (tol in angstrom)."""
    from scipy.spatial.distance import cdist
    z = atoms.numbers
    x = atoms.positions - np.average(atoms.positions, axis=0, weights=atoms.get_masses())
    r = np.linalg.norm(x, axis=1)
    # reference pair: non-collinear, from the rarest symmetry-equivalent shells
    size = [int(((z == z[i]) & (abs(r - r[i]) < 2 * tol)).sum()) if r[i] > .3 else 999
            for i in range(len(z))]
    order = np.argsort(size)
    a = order[0]
    b = next(k for k in order[1:] if r[k] > .3 and np.linalg.norm(np.cross(x[a], x[k])) > .3 * r[a] * r[k])

    def frame(u, v):
        e1 = u / np.linalg.norm(u)
        e3 = np.cross(u, v)
        e3 /= np.linalg.norm(e3)
        return np.array([e1, np.cross(e3, e1), e3]).T
    ref, found = frame(x[a], x[b]), []
    for i in np.flatnonzero((z == z[a]) & (abs(r - r[a]) < 2 * tol)):
        for j in np.flatnonzero((z == z[b]) & (abs(r - r[b]) < 2 * tol)):
            if i == j or abs(np.linalg.norm(x[i] - x[j]) - np.linalg.norm(x[a] - x[b])) > 2 * tol:
                continue
            if np.linalg.norm(np.cross(x[i], x[j])) < 1e-3:
                continue
            rot = frame(x[i], x[j]) @ ref.T
            y = x @ rot.T
            dist = np.where(z[:, None] == z[None], cdist(y, x), 9.)
            if dist.min(1).max() < tol and len(set(dist.argmin(1))) == len(z):
                if all(np.trace(rot.T @ q) < 2.9 for q in found):
                    found.append(rot)
    return max(1, len(found))
