"""Pre-optimise every start with GFN2-xTB/ALPB(water) and keep the best shapes.

For each complex the starts are first relaxed with springs holding the intended
metal-oxygen contacts, then released. The lowest-energy shapes that still have
the intended coordination go on to DFT, up to --keep per species. If xtb never
keeps the intended coordination, the spring-held shape is passed on and
flagged, so DFT decides instead of xtb.
"""
import json
import multiprocessing as mp
import os

os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np
from ase.constraints import Hookean
from ase.io import read, write
from ase.optimize import LBFGS
from tblite.ase import TBLite

from common import coordination, load_species, load_system, parser

EV_KCAL = 23.060548


class KeepAway:
    """Spring that stops unbound ligand oxygens from closing onto the metal."""
    def __init__(self, metal, others, rmin=3.0, k=8.):
        self.metal, self.others, self.rmin, self.k = metal, others, rmin, k

    def _pairs(self, x):
        for o in self.others:
            v = x[o] - x[self.metal]
            r = np.linalg.norm(v)
            if r < self.rmin:
                yield o, v / r, self.rmin - r

    def adjust_positions(self, atoms, new):
        pass

    def adjust_forces(self, atoms, f):
        for o, u, gap in self._pairs(atoms.positions):
            f[o] += self.k * gap * u
            f[self.metal] -= self.k * gap * u

    def adjust_potential_energy(self, atoms):
        return sum(.5 * self.k * gap**2 for _, _, gap in self._pairs(atoms.positions))

    def get_removed_dof(self, atoms):
        return 0

    def copy(self):
        return KeepAway(self.metal, self.others, self.rmin, self.k)

    def todict(self):
        return {'name': 'KeepAway', 'kwargs': {}}


def calc(charge):
    return TBLite(method='GFN2-xTB', charge=charge, verbosity=0, solvation=('alpb', 'water'))


def relax(job):
    atoms, charge, donors, metal_idx = job
    away = [k for k in range(len(atoms)) if atoms.symbols[k] == 'O' and k not in (donors or [])]
    a = atoms.copy()
    a.calc = calc(charge)
    try:
        if donors:
            a.set_constraint([Hookean(a1=metal_idx, a2=int(d), rt=2.15, k=8.) for d in donors]
                             + [KeepAway(metal_idx, away)])
            LBFGS(a, logfile=None, maxstep=.1).run(fmax=.08, steps=300)
            held = a.copy()
            a.set_constraint()
        else:
            held = None
        done = LBFGS(a, logfile=None, maxstep=.1).run(fmax=.01, steps=800)
        return a.get_potential_energy() * EV_KCAL, a.positions.copy(), bool(done), \
            None if held is None else held.positions.copy()
    except Exception as err:
        return None, None, False, repr(err)


def same_shape(a, b):
    da, db = (np.sort(x.get_all_distances()[np.triu_indices(len(x), 1)]) for x in (a, b))
    return np.abs(da - db).mean() < .06


def main():
    p = parser(__doc__)
    p.add_argument('--keep', type=int, default=2)
    p.add_argument('--only', default='', help='comma-separated species names')
    args = p.parse_args()
    system = load_system(args.root)
    metal, cut = system['metal']['symbol'], system['metal']['bond_cutoff']
    out = args.root / 'structures/xtb'
    out.mkdir(parents=True, exist_ok=True)
    path = args.root / 'outputs/xtb/summary.json'
    summary = json.loads(path.read_text()) if path.exists() else {}
    only = set(filter(None, args.only.split(',')))
    with mp.Pool(4) as pool:
        for s in load_species(args.root):
            if only and s['name'] not in only:
                continue
            limit = args.keep if s['kind'] == 'complex' else 1
            starts = read(args.root / f"structures/start/{s['name']}.xyz", index=':')
            target = {'cn': s['target_cn'], 'waters': s['waters'], 'modes': [int(m) for m in s['modes'].split()]}
            jobs = []
            for a in starts:
                donors, mi = None, 0
                if s['kind'] == 'complex':
                    mi = a.get_chemical_symbols().index(metal)
                    donors = [k for k in range(len(a)) if a.symbols[k] == 'O'
                              and a.get_distance(mi, k) < 2.45]
                jobs.append((a, s['charge'], donors, mi))
            res = pool.map(relax, jobs, chunksize=1)
            found = []
            for a, (e, x, done, held) in zip(starts, res):
                if e is None:
                    continue
                b = a.copy()
                b.positions = x
                c = coordination(b, metal, cut) if s['kind'] == 'complex' else None
                hit = c is None or all(c[k] == target[k] for k in target)
                found.append({'e': e, 'atoms': b, 'hit': hit, 'done': done, 'held': held, 'coord': c})
            found.sort(key=lambda f: f['e'])
            keep = []
            for f in found:
                if f['hit'] and f['done'] and not any(same_shape(f['atoms'], k['atoms']) for k in keep):
                    keep.append(f)
                if len(keep) == limit:
                    break
            flag = 'free'
            if not keep:
                f = found[0]
                held = [g for g in found if g['held'] is not None]
                for g in held:
                    g['atoms'].positions = g['held']
                    g['atoms'].calc = calc(s['charge'])
                    g['e'] = g['atoms'].get_potential_energy() * EV_KCAL
                    c = coordination(g['atoms'], metal, cut)
                    g['hit'] = all(c[k] == target[k] for k in target)
                f = min((g for g in held if g['hit']), key=lambda g: g['e'])
                keep, flag = [f], 'held'
            write(out / f"{s['name']}.xyz", [k['atoms'] for k in keep], format='extxyz', columns=['symbols', 'positions'])
            hits = sum(f['hit'] for f in found)
            lowest = min(f['e'] for f in found)
            summary[s['name']] = {
                'starts': len(starts), 'kept_coordination': hits, 'source': flag,
                'energies_kcal': [round(float(k['e']), 3) for k in keep],
                'lowest_any_coordination_kcal': round(float(lowest), 3),
                'metal_O': [coordination(k['atoms'], metal, cut)['distances'] for k in keep]
                if s['kind'] == 'complex' else None}
            print(s['name'], flag, f'{hits}/{len(starts)}', summary[s['name']]['energies_kcal'],
                  summary[s['name']]['metal_O'], flush=True)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(summary, indent=1))


if __name__ == '__main__':
    main()
