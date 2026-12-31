"""Build starting structures from inputs/system.json and write inputs/species.csv.

Free molecules come from SMILES. For each complex, ligands and waters are placed
around the metal in random directions that repel each other, giving many
different starting shapes (coordination shapes, cis/trans, hydrogen bonds).
Donor atoms carry atom-map numbers in the ligand SMILES.
"""
import csv

import numpy as np
from ase import Atoms
from ase.io import write
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.spatial.transform import Rotation

from common import complex_name, load_system, parser

WATER = Atoms('OHH', [[0, 0, 0], [.76, 0, .59], [-.76, 0, .59]])


def from_smiles(smiles):
    """Atoms, donor indices and RDKit formal charge."""
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(m, randomSeed=7) == 0
    AllChem.MMFFOptimizeMolecule(m)
    donors = {a.GetAtomMapNum(): a.GetIdx() for a in m.GetAtoms() if a.GetAtomMapNum()}
    atoms = Atoms([a.GetSymbol() for a in m.GetAtoms()], m.GetConformer().GetPositions())
    return atoms, [donors[k] for k in sorted(donors)], Chem.GetFormalCharge(m)


def spread(n, rng, weights):
    """n directions on a sphere pushed apart from a random start."""
    x = rng.normal(size=(n, 3))
    x /= np.linalg.norm(x, axis=1)[:, None]
    for _ in range(400):
        d = x[:, None] - x[None]
        r = np.linalg.norm(d, axis=2) + np.eye(n)
        x += .03 * (d / r[..., None]**3 * weights[None, :, None]).sum(1)
        x /= np.linalg.norm(x, axis=1)[:, None]
    return x


def align(v, w):
    return Rotation.align_vectors([w], [v])[0]


def place(frag, donors, direction, dist, rng):
    """Put the donor(s) at dist along direction with the ligand body pointing out."""
    a = frag.copy()
    mid = a.positions[donors].mean(0)
    x = a.positions - mid
    if len(donors) == 1:
        others = [k for k in range(len(a)) if k != donors[0]]
        body = x[others].mean(0)
        nearest = x[min(others, key=lambda k: np.linalg.norm(x[k]))]
        body = body / np.linalg.norm(body) + nearest / np.linalg.norm(nearest)
        radial = dist
    else:
        body = x.mean(0)
        half = np.linalg.norm(x[donors[0]] - x[donors[1]]) / 2
        radial = np.sqrt(max(dist**2 - half**2, 1.))
    x = align(body, direction).apply(x)
    x = Rotation.from_rotvec(rng.uniform(0, 2 * np.pi) * direction).apply(x)
    a.positions = x + radial * direction
    return a


def build(system, spec, frags, rng):
    metal = system['metal']
    parts = []
    for lig in spec['ligands']:
        key, mode = lig.split(':')
        atoms, donors, _ = frags[key]
        parts.append((atoms, donors[:int(mode)]))
    parts += [(WATER, [0])] * spec['waters']
    dirs = spread(len(parts), rng, np.array([1.6 if len(d) > 1 else 1. for _, d in parts]))
    best, best_gap = None, -1
    for _ in range(60):     # random spins; keep the least crowded
        out = Atoms(metal['symbol'], [[0, 0, 0]])
        owner = [-1]
        for k, ((a, d), u) in enumerate(zip(parts, dirs)):
            out += place(a, d, u, metal['donor_distance'], rng)
            owner += [k] * len(a)
        owner = np.array(owner)
        dm = out.get_all_distances()[1:, 1:]
        other = owner[1:, None] != owner[None, 1:]
        gap = dm[other].min() if other.any() else 9
        if gap > best_gap:
            best, best_gap = out, gap
    return best


def build_cluster(solute, waters, rng):
    """Free ion with explicit waters near its oxygens (used to test the water model)."""
    out = solute.copy()
    oxygens = [k for k in range(len(solute)) if solute.symbols[k] == 'O']
    centre = solute.positions.mean(0)
    while waters:
        anchor = solute.positions[rng.choice(oxygens)]
        u = rng.normal(size=3)
        u = u / np.linalg.norm(u) + .7 * (anchor - centre) / np.linalg.norm(anchor - centre)
        w = WATER.copy()
        w.rotate(rng.uniform(0, 360), rng.normal(size=3))
        w.positions += anchor + 2.8 * u / np.linalg.norm(u)
        if np.linalg.norm(w.positions[:, None] - out.positions[None], axis=2).min() > 1.6:
            out += w
            waters -= 1
    return out


def main():
    p = parser(__doc__)
    p.add_argument('--starts', type=int, default=40, help='random starts per complex')
    args = p.parse_args()
    system = load_system(args.root)
    start = args.root / 'structures/start'
    start.mkdir(parents=True, exist_ok=True)
    frags = {k: from_smiles(v['smiles']) for k, v in system['ligands'].items()}
    for k, v in system['ligands'].items():
        assert frags[k][2] == v['charge'], f'charge of ligand {k} does not match its SMILES'
    rows = []
    for f in system['free']:
        atoms, _, q = from_smiles(f['smiles'])
        assert q == f['charge'], f['name']
        write(start / f"{f['name']}.xyz", atoms, comment=f"{f['name']} charge={q} multiplicity=1")
        rows.append([f['name'], 'free', q, 1, atoms.get_chemical_formula(), len(atoms), 0, 0, '', 0])
    free = {f['name']: f for f in system['free']}
    for n, c in enumerate(system.get('clusters', [])):
        solute, _, q = from_smiles(free[c['solute']]['smiles'])
        rng = np.random.default_rng(5000 + n)
        shapes = [build_cluster(solute, c['waters'], rng) for _ in range(args.starts)]
        write(start / f"{c['name']}.xyz", shapes, format='extxyz', columns=['symbols', 'positions'])
        rows.append([c['name'], 'cluster', q, 1, shapes[0].get_chemical_formula(), len(shapes[0]), 0, c['waters'], '', 0])
    for n, spec in enumerate(system['complexes']):
        name = complex_name(system, spec)
        q = system['metal']['charge'] + sum(system['ligands'][x.split(':')[0]]['charge'] for x in spec['ligands'])
        modes = sorted(int(x.split(':')[1]) for x in spec['ligands'])
        rng = np.random.default_rng(1000 + n)
        shapes = [build(system, spec, frags, rng) for _ in range(args.starts)]
        write(start / f'{name}.xyz', shapes, format='extxyz', columns=['symbols', 'positions'])
        a = shapes[0]
        rows.append([name, 'complex', q, system['metal']['multiplicity'], a.get_chemical_formula(), len(a),
                     sum(modes) + spec['waters'], spec['waters'], ' '.join(map(str, modes)), len(modes)])
        print(name, a.get_chemical_formula(), 'charge', q, 'CN', sum(modes) + spec['waters'])
    with open(args.root / 'inputs/species.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow('name kind charge multiplicity formula atoms target_cn waters modes n_ligands'.split())
        w.writerows(rows)


if __name__ == '__main__':
    main()
