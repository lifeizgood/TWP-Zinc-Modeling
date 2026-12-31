"""Surround each species with explicit waters and search for good shapes with xtb.

Reads inputs/microsolvation.json of the study folder. Every zinc species gets the
same number of explicit waters, and the free ligand gets the same number as the
pure water cluster it is traded for, so hydrogen bonds cancel across a reaction.

For each species: random starts -> short GFN2-xTB/ALPB dynamics with the inner
shell held -> relax snapshots -> keep distinct low-energy shapes. The inner shell
is held by springs only during the dynamics and is free in the final relaxation.
Writes structures/pool/<name>.xyz and inputs/species.csv.
"""
import csv
import itertools
import json
import multiprocessing as mp
import os

os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np
from ase import Atoms, units
from ase.constraints import Hookean
from ase.io import read, write
from ase.md.langevin import Langevin
from ase.md.velocitydistribution import thermalize_momenta
from ase.optimize import LBFGS
from tblite.ase import TBLite

from build_structures import WATER, build, from_smiles
from common import coordination, load_species, load_system, parser
from run_xtb import EV_KCAL, KeepAway, calc


def add_waters(core, n, rng):
    """Put n waters around the core, nearest free space first."""
    a = core.copy()
    heavy = [k for k in range(len(core)) if core.symbols[k] in ('O', 'Zn')] or [0]
    while n:
        w = WATER.copy()
        w.rotate(rng.uniform(0, 360), rng.normal(size=3))
        u = rng.normal(size=3)
        w.positions += a.positions[rng.choice(heavy)] + 2.9 * u / np.linalg.norm(u)
        d = np.linalg.norm(w.positions[:, None] - a.positions[None], axis=2)
        metal = [k for k in range(len(core)) if core.symbols[k] == 'Zn']
        if d.min() > 1.65 and (not metal or d[:, metal].min() > 3.6):
            a += w
            n -= 1
    return a


class Droplet:
    """Soft wall that keeps waters from evaporating during the dynamics."""
    def __init__(self, radius, k=1.):
        self.radius, self.k = radius, k

    def _out(self, atoms):
        o = np.flatnonzero(atoms.numbers == 8)
        v = atoms.positions[o] - atoms.positions[o].mean(0)
        r = np.linalg.norm(v, axis=1)
        far = r > self.radius
        return o[far], v[far] / r[far, None], r[far] - self.radius

    def adjust_positions(self, atoms, new):
        pass

    def adjust_forces(self, atoms, f):
        o, u, d = self._out(atoms)
        f[o] -= self.k * d[:, None] * u

    def adjust_potential_energy(self, atoms):
        return .5 * self.k * float((self._out(atoms)[2]**2).sum())

    def get_removed_dof(self, atoms):
        return 0

    def copy(self):
        return Droplet(self.radius, self.k)

    def todict(self):
        return {'name': 'Droplet', 'kwargs': {}}


def inner_shell(a, metal, donors):
    """Springs that keep the chosen oxygens on the metal and all others off it."""
    if metal is None:
        return []
    away = [k for k in range(len(a)) if a.symbols[k] == 'O' and k not in donors]
    return [Hookean(a1=metal, a2=int(d), rt=2.2, k=8.) for d in donors] + [KeepAway(metal, away, rmin=3.3)]


def explore(job):
    a, charge, donors, metal, radius, seed, ps, snapshots, target, cutoff = job
    rng = np.random.default_rng(seed)
    a = a.copy()
    a.calc = calc(charge)
    a.set_constraint([Droplet(radius)] + inner_shell(a, metal, donors))
    LBFGS(a, logfile=None, maxstep=.1).run(fmax=.3, steps=200)
    # heavier hydrogens allow a 2 fs step; only shapes are used, never the dynamics
    m = a.get_masses()
    m[a.numbers == 1] = 4.
    a.set_masses(m)
    thermalize_momenta(a, temperature_K=350, rng=rng)
    dyn = Langevin(a, 2 * units.fs, temperature_K=350, friction=.02 / units.fs, rng=rng)
    out = []
    for _ in range(snapshots):
        dyn.run(int(ps * 500 / snapshots))
        b = a.copy()
        b.set_masses(None)
        b.calc = calc(charge)
        LBFGS(b, logfile=None, maxstep=.1).run(fmax=.1, steps=300)
        held = b.positions.copy()
        b.set_constraint()
        LBFGS(b, logfile=None, maxstep=.1).run(fmax=.02, steps=600)
        c = coordination(b, 'Zn', cutoff) if metal is not None else None
        kept = c is None or (c['cn'] == target[0] and c['modes'] == target[1])
        if not kept:            # xtb lets go of this inner shell: hand on the held shape, DFT decides
            b.positions = held
        out.append((float(b.get_potential_energy() * EV_KCAL), b.positions.copy(), kept))
    return out


def anneal(job):
    """Slow cooling in gas-phase xtb, which favours compact hydrogen-bond networks.

    The implicit-water dynamics above misses well-known shapes such as the
    (H2O)8 cube, by 15 kcal/mol. DFT chooses between both sets of shapes.
    """
    a, charge, radius, seed, ps, donors, metal, target, cutoff, hot = job
    rng = np.random.default_rng(seed)
    a = a.copy()
    a.calc = TBLite(method='GFN2-xTB', charge=charge, verbosity=0)
    a.set_constraint([Droplet(radius)] + inner_shell(a, metal, donors))
    LBFGS(a, logfile=None, maxstep=.1).run(fmax=.3, steps=200)
    m = a.get_masses()
    m[a.numbers == 1] = 4.
    a.set_masses(m)
    thermalize_momenta(a, temperature_K=hot, rng=rng)
    for temperature in np.linspace(hot, 120, 14):
        Langevin(a, 2 * units.fs, temperature_K=temperature, friction=.02 / units.fs, rng=rng).run(int(ps * 500 / 14))
    b = a.copy()
    b.set_masses(None)
    b.set_constraint()
    b.set_constraint(inner_shell(b, metal, donors))
    b.calc = TBLite(method='GFN2-xTB', charge=charge, verbosity=0)
    LBFGS(b, logfile=None, maxstep=.1).run(fmax=.05, steps=400)
    b.calc = calc(charge)
    LBFGS(b, logfile=None, maxstep=.1).run(fmax=.1, steps=300)
    held = b.positions.copy()
    b.set_constraint()
    LBFGS(b, logfile=None, maxstep=.1).run(fmax=.02, steps=600)
    c = coordination(b, 'Zn', cutoff) if metal is not None else None
    kept = c is None or (c['cn'] == target[0] and c['modes'] == target[1])
    if not kept:
        b.positions = held
    return [(float(b.get_potential_energy() * EV_KCAL), b.positions.copy(), kept)]


def same(a, b):
    o = a.numbers > 1
    x, y = (np.sort(z.get_all_distances()[np.ix_(o, o)][np.triu_indices(o.sum(), 1)]) for z in (a, b))
    return np.abs(x - y).mean() < .08


def bound_oxygens(a, cn):
    """The cn oxygens nearest the metal."""
    d = a.get_distances(a.get_chemical_symbols().index('Zn'), range(len(a)))
    return [int(k) for k in sorted(np.flatnonzero(a.numbers == 8), key=lambda k: d[k])[:cn]]


def select(found, n):
    """Lowest distinct shapes; shapes whose inner shell survived come first if there are enough."""
    n_kept = sum(f[1] for f in found)
    if n_kept >= n:
        found = [f for f in found if f[1]]
    keep = []
    for f in sorted(found, key=lambda f: f[0]):
        if not any(same(f[2], k[2]) for k in keep):
            keep.append(f)
        if len(keep) == n:
            break
    return keep, n_kept


def main():
    p = parser(__doc__)
    p.add_argument('--runs', type=int, default=16, help='independent dynamics runs per species')
    p.add_argument('--ps', type=float, default=10., help='length of each run')
    p.add_argument('--snapshots', type=int, default=5)
    p.add_argument('--keep', type=int, default=12)
    p.add_argument('--only', default='')
    p.add_argument('--seed', type=int, default=0, help='another value repeats the whole search independently')
    p.add_argument('--cool-only', action='store_true', help='metal clusters: skip the dynamics and cool the existing pool')
    args = p.parse_args()
    shift = 1_000_000 * args.seed
    system = load_system(args.root)
    plan = json.loads((args.root / 'inputs/microsolvation.json').read_text())
    frags = {k: from_smiles(v['smiles']) for k, v in system['ligands'].items()}
    rows = []
    for s in plan['species']:
        q = (system['metal']['charge'] if s['metal'] else 0) + sum(system['ligands'][x.split(':')[0]]['charge'] for x in s['ligands'])
        modes = sorted(int(x.split(':')[1]) for x in s['ligands'])
        atoms = (1 if s['metal'] else 0) + sum(len(frags[x.split(':')[0]][0]) for x in s['ligands']) + 3 * s['waters']
        rows.append([s['name'], 'complex' if s['metal'] else 'cluster', q, 1, '', atoms, s.get('cn', 0), s['waters'],
                     ' '.join(map(str, modes)) if s['metal'] else '', len(modes) if s['metal'] else 0])
    with open(args.root / 'inputs/species.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow('name kind charge multiplicity formula atoms target_cn waters modes n_ligands'.split())
        w.writerows(rows)
    out = args.root / 'structures/pool'
    out.mkdir(parents=True, exist_ok=True)
    (args.root / 'outputs/xtb').mkdir(parents=True, exist_ok=True)
    only = set(filter(None, args.only.split(',')))
    with mp.Pool(4) as pool:
        for n, (s, sp) in enumerate(zip(plan['species'], load_species(args.root))):
            pool_file, info_file = out / f"{s['name']}.xyz", args.root / f"outputs/xtb/{s['name']}.pool.json"
            cool = args.cool_only and s['metal'] and pool_file.exists() and not json.loads(info_file.read_text()).get('cooled')
            if (only and s['name'] not in only) or (pool_file.exists() and not cool):
                continue
            modes = sorted(int(x.split(':')[1]) for x in s['ligands'])
            jobs = []
            for k in range(args.runs):
                rng = np.random.default_rng(shift + 10000 * (n + 1) + k)
                if s['metal']:
                    inner_w = s['cn'] - sum(modes)
                    bound = [x for x in s['ligands'] if not x.endswith(':0')]
                    core = build(system, {'ligands': bound, 'waters': inner_w}, frags, rng)
                    metal = core.get_chemical_symbols().index('Zn')
                    donors = [i for i in range(len(core)) if core.symbols[i] == 'O' and core.get_distance(metal, i) < 2.45]
                    for x in s['ligands']:          # second-shell ligand
                        if x.endswith(':0'):
                            lig = frags[x.split(':')[0]][0]
                            while True:
                                b = lig.copy()
                                b.rotate(rng.uniform(0, 360), rng.normal(size=3))
                                u = rng.normal(size=3)
                                b.positions += 4.6 * u / np.linalg.norm(u) - b.positions.mean(0)
                                if np.linalg.norm(b.positions[:, None] - core.positions[None], axis=2).min() > 1.7:
                                    break
                            core += b
                else:
                    inner_w, donors, metal = 0, None, None
                    core = frags[s['ligands'][0].split(':')[0]][0].copy() if s['ligands'] else Atoms(WATER)
                    inner_w = 0 if s['ligands'] else 1
                a = add_waters(core, s['waters'] - inner_w, rng)
                radius = (3 * 30 * (a.numbers == 8).sum() / (4 * np.pi))**(1 / 3) + 1.5     # 30 A^3 per water
                jobs.append((a, sp['charge'], donors, metal, radius, shift + 77 * k + n, args.ps, args.snapshots,
                             (s.get('cn'), modes), system['metal']['bond_cutoff']))
            found = []
            if cool:
                starts, results = [], []
                for b in read(pool_file, index=':'):
                    b.info.clear()
                    b.calc = calc(sp['charge'])
                    c = coordination(b, 'Zn', system['metal']['bond_cutoff'])
                    e = float(b.get_potential_energy() * EV_KCAL)
                    b.calc = None
                    found.append((e, c['cn'] == s['cn'] and c['modes'] == modes, b))
            else:
                starts, results = [j[0] for j in jobs], pool.imap(explore, jobs, chunksize=1)
            if not s['metal']:
                extra = [(add_waters(j[0][:len(j[0]) - 3 * s['waters']] if s['ligands'] else j[0][:3],
                                     s['waters'] - (0 if s['ligands'] else 1), np.random.default_rng(shift + 900 + k)),
                          sp['charge'], j[4], shift + 900 + k, 2 * args.ps, None, None, None, None, 380) for k, j in enumerate(jobs * 3)]
                starts, results = starts + [e[0] for e in extra], itertools.chain(results, pool.imap(anneal, extra, chunksize=1))
            for a, res in zip(starts, results):
                for e, x, kept in res:
                    b = a.copy()
                    b.positions = x
                    found.append((e, kept, b))
            keep, n_kept = select(found, args.keep)
            if s['metal']:          # cool the distinct shapes slowly and choose again
                j = jobs[0]
                second = [(f[2], sp['charge'], j[4], shift + 500 + k, args.ps * 1.4, bound_oxygens(f[2], s['cn']), j[3], j[8], j[9], 330)
                          for k, f in enumerate(keep * 2)]
                for f, res in zip(keep * 2, pool.imap(anneal, second, chunksize=1)):
                    for e, x, kept in res:
                        b = f[2].copy()
                        b.positions = x
                        found.append((e, kept, b))
                first = keep[0][0]
                keep, n_kept = select(found, args.keep)
                print(f"  cooling lowered the best shape by {first - keep[0][0]:.1f} kcal/mol", flush=True)
            write(pool_file, [k[2] for k in keep], format='extxyz', columns=['symbols', 'positions'])
            info = {'cooled': True, 'snapshots': len(found), 'kept_inner_shell': n_kept, 'from_kept': [bool(k[1]) for k in keep],
                    'relative_kcal': [round(k[0] - keep[0][0], 2) for k in keep]}
            info_file.write_text(json.dumps(info, indent=1))
            print(s['name'], info, flush=True)


if __name__ == '__main__':
    main()
