"""Stage 2, step 1: shapes from the finished SPC/E runs and their Model 3 energies. States, counts and order: ../PLAN.md. No simulation.

  python diag_shapes.py          writes ../shapes/<molecule>_<state>_<nn>.npz (10 waters) and ..._big.npz (18 waters, the first 8 of each state)
"""
import math
import sys
import tempfile
from pathlib import Path

import numpy as np

D = Path(__file__).resolve().parents[2]
OUT = D / 'diagnosis'
KJ, COULOMB, N, NBIG = 4.184, 332.0637133, 24, 8
AC = 'acetate/models/explicit_md'
# folder with inputs and outputs, prmtop, snapshots, atom for the distance, binding atoms, contact rule, windows by state
MOL = {
    'mepy': ('methylpyridine/inputs/spce', 'methylpyridine/outputs/spce_1', 'methylpyridine/scripts', 'mepy_binding', ['N1'], 1),
    'catechol': ('catechol/inputs/spce', 'catechol/outputs/spce_1', 'catechol/scripts', 'catechol_binding', ['O1', 'O2'], 2),
    'phthalate': ('phthalate/inputs/spce', 'phthalate/outputs/spce_1', 'phthalate/scripts', 'phthalate_binding', ['O71', 'O72', 'O81', 'O82'], 1),
    'acetate': (f'{AC}/inputs/spce', f'{AC}/outputs/spce', 'acetate/scripts', 'md_binding', ['O1', 'O2'], 1)}


def region(prmtop, nw):
    """Model 3's own energy of zinc, the molecule and nw waters alone: same charges, 12-6 and C4 terms, no box, no cutoff."""
    import openmm as mm
    import parmed
    from openmm import app, unit as u
    full = parmed.load_file(str(prmtop))
    names = [r.name for r in full.residues]
    keep = [i for i, n in enumerate(names) if n not in ('WAT', 'HOH')] + [i for i, n in enumerate(names) if n in ('WAT', 'HOH')][:nw]
    full.strip('!:' + ','.join(str(i + 1) for i in keep))
    full.box = None
    with tempfile.TemporaryDirectory() as t:
        full.save(str(Path(t) / 's.prmtop'))
        prm = app.AmberPrmtopFile(str(Path(t) / 's.prmtop'))
    atoms = list(prm.topology.atoms())
    zn = next(a.index for a in atoms if a.element is not None and a.element.symbol == 'Zn')
    raw = prm._prmtop._raw_data
    nt = int(raw['POINTERS'][1])
    ty = [int(x) - 1 for x in raw['ATOM_TYPE_INDEX']]
    nb = [int(x) - 1 for x in raw['NONBONDED_PARM_INDEX']]
    c4 = [float(x) for x in raw.pop('LENNARD_JONES_CCOEF')]
    s = prm.createSystem(nonbondedMethod=app.NoCutoff, constraints=None, rigidWater=False)
    f4 = mm.CustomBondForce('-c/r^4')
    f4.addPerBondParameter('c')
    for i in range(len(atoms)):
        if i != zn:
            f4.addBond(zn, i, [c4[nb[nt * ty[zn] + ty[i]]] * KJ * 1e-4])
    s.addForce(f4)
    ctx = mm.Context(s, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName('Reference'))

    def energy(x):
        ctx.setPositions(np.asarray(x) / 10)
        return ctx.getState(energy=True).getPotentialEnergy().value_in_unit(u.kilocalorie_per_mole)
    return [a.element.symbol for a in atoms], np.array([a.charge for a in full.atoms]), energy


def main():
    import parmed
    (OUT / 'shapes').mkdir(exist_ok=True)
    for mol, (inp, run, scripts, _, bind, touch) in MOL.items():
        full = parmed.load_file(str(D / inp / 'system.prmtop'))
        q = np.array([t.charge for t in full.atoms])
        sol = [t for t in full.atoms if t.residue.name not in ('WAT', 'HOH')]
        zn = next(t.idx for t in sol if t.atomic_number == 30)
        lig = [t.idx for t in sol if t.idx != zn]
        con = [next(t.idx for t in sol if t.name == b and t.idx != zn) for b in bind]
        wat = np.array([[t.idx for t in r.atoms] for r in full.residues if r.name in ('WAT', 'HOH')])
        solute = [t.idx for t in sol]
        reg = {nw: region(D / inp / 'system.prmtop', nw) for nw in (10, 18)}
        files = sorted((D / run / 'snapshots').glob('*.npz'))
        files = files[max(1, math.ceil(.2 * len(files) - 1e-9)):] if len(files) > 8 else files[1:]
        pool = {'contact': [], 'mediated': [], 'far': []}
        for f in files:
            z = np.load(f)
            X, B = z['x'], z['b']
            here = {k: [] for k in pool}
            for i in range(len(X)):
                b = np.diag(B[i])
                v = np.array(X[i] - X[i][zn], float)
                v[lig] -= b * np.round(v[con[0]] / b)
                v[wat] -= (b * np.round(v[wat[:, 0]] / b))[:, None]
                v *= 10
                d = np.linalg.norm(v, axis=1)
                on, nwat, r = int((d[con] < 2.6).sum()), int((d[wat[:, 0]] < 2.6).sum()), d[con].min()
                if on == touch and nwat == 6 - touch:
                    here['contact'].append((i, v))
                elif on == 0 and nwat == 6 and 3.4 < r < 5.5:
                    here['mediated'].append((i, v))
                elif on == 0 and nwat == 6 and 11 < r < 14:
                    here['far'].append((i, v))
            for k in pool:
                pool[k].append([(f.stem, *h) for h in here[k]])
        rng = np.random.default_rng(1)
        for state, by_time in pool.items():
            order = [[t[j] for j in rng.permutation(len(t))] for t in by_time]
            n, k, last = 0, 0, max(len(t) for t in order)
            picked = []
            while len(picked) < N and k < last:                                 # one shape per saved time in turn
                picked += [t[k] for t in order if len(t) > k]
                k += 1
            step = len(picked)
            picked = picked[:N] if len(files) <= 8 else [picked[j] for j in np.linspace(0, min(step, 2 * len(files)) - 1, N).astype(int)] if step >= N else picked
            for sweep, window, v in picked:
                d = np.linalg.norm(v, axis=1)
                byzn = np.argsort(d[wat[:, 0]])
                dl = np.min([np.linalg.norm(v[wat[:, 0]] - v[c], axis=1) for c in con], 0)
                dl[byzn[:6]] = np.inf
                byl = np.argsort(dl)
                for nw, tag in ((10, ''), (18, '_big')):
                    if tag and n >= NBIG:
                        continue
                    sel = np.r_[byzn[:6], byl[:nw - 6]]
                    near, rest = wat[sel].ravel(), np.delete(wat, sel, 0).ravel()
                    sym, qs, energy = reg[nw]
                    x = v[[*solute, *near]]
                    r = np.linalg.norm(x[:, None] - v[rest][None], axis=2)
                    np.savez_compressed(OUT / f'shapes/{mol}_{state}_{n:02d}{tag}.npz', symbols=sym, x=x, env_x=v[rest], env_q=q[rest], charge=round(qs.sum()),
                                        model3_inside=energy(x), model3_outside=COULOMB * float((qs[:, None] * q[rest][None] / r).sum()),
                                        window=window, sweep=int(sweep), contact_distances=d[con])
                n += 1
            print(mol, state, 'available', sum(map(len, by_time)), 'kept', n, 'times', len({p[0] for p in picked}), 'windows', sorted({p[1] for p in picked}),
                  'nearest binding atom %.2f to %.2f A' % (min(np.linalg.norm(p[2][con], axis=1).min() for p in picked), max(np.linalg.norm(p[2][con], axis=1).min() for p in picked)), flush=True)


if __name__ == '__main__':
    main()
