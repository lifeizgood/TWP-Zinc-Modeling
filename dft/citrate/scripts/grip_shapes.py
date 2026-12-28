"""Grip check, step 1: take shapes from the Model 3 runs and work out their Model 3 energies.

Quantum region: zinc + citrate 3- + the 6 waters nearest zinc (37 atoms, the same in every shape). All other waters of the
box are fixed point charges, with the charges of their water model, both here and in grip_dft.py.
  A  crystal grip: alcohol, middle acid and one end acid on zinc
  B  one end acid by one oxygen
  C  middle acid by both oxygens
  python grip_shapes.py --per-run 2       writes ../grip_check/shapes/<grip>_<water><repeat>_<n>.npz
"""
import argparse
import tempfile
from pathlib import Path

import numpy as np

import citrate_binding as C

OUT = C.ROOT / 'grip_check'
NW = 6
COULOMB = 332.0637                      # kcal A / mol e^2
GRIPS = {'A': (lambda o: o[0] and o[1:3].sum() == 1 and sorted((o[3:5].sum(), o[5:7].sum())) == [0, 1], (69, 68, 67, 66)),
         'B': (lambda o: not o[0] and o[1:3].sum() == 0 and sorted((o[3:5].sum(), o[5:7].sum())) == [0, 1], range(24, 36)),
         'C': (lambda o: not o[0] and o[1:3].sum() == 2 and o[3:].sum() == 0, range(20, 36))}


def region(water):
    """Model 3's own energy of the quantum region alone: same charges, 12-6 and C4 terms, no box, no cutoff, no steering."""
    import openmm as mm
    import parmed
    from openmm import app, unit as u
    full = parmed.load_file(str(C.ROOT / f'inputs/{water}/system.prmtop'))
    names = [r.name for r in full.residues]
    keep = [i for i, n in enumerate(names) if n not in ('WAT', 'HOH')] + [i for i, n in enumerate(names) if n in ('WAT', 'HOH')][:NW]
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
            f4.addBond(zn, i, [c4[nb[nt * ty[zn] + ty[i]]] * C.KJ * 1e-4])
    s.addForce(f4)
    q = np.array([a.charge for a in full.atoms])
    ctx = mm.Context(s, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName('Reference'))

    def energy(x):
        ctx.setPositions(np.asarray(x) / 10)
        return ctx.getState(energy=True).getPotentialEnergy().value_in_unit(u.kilocalorie_per_mole)
    return [a.element.symbol for a in atoms], q, energy


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--per-run', type=int, default=2)
    a = p.parse_args()
    (OUT / 'shapes').mkdir(parents=True, exist_ok=True)
    import parmed
    for water in ('tip3p', 'spce'):
        full = parmed.load_file(str(C.ROOT / f'inputs/{water}/system.prmtop'))
        q = np.array([t.charge for t in full.atoms])
        zn = next(t.idx for t in full.atoms if t.name.upper() == 'ZN')
        cit = {t.name: t.idx for t in full.atoms if t.residue.name == 'CIT'}
        wat = np.array([[t.idx for t in r.atoms] for r in full.residues if r.name in ('WAT', 'HOH')])
        solute = [t.idx for t in full.atoms if t.residue.name not in ('WAT', 'HOH')]
        sym, qs, energy = region(water)
        for k in (1, 2, 3):
            files = sorted((C.ROOT / f'outputs/{water}_{k}/snapshots').glob('*.npz'), reverse=True)
            for g, (ok, windows) in GRIPS.items():
                n, times = 0, set()
                for f in files:                                 # latest first, one shape per saved time
                    z = np.load(f)
                    for i in windows:
                        b = np.diag(z['b'][i])
                        v = np.array(z['x'][i] - z['x'][i][zn], float)
                        v[list(cit.values())] -= b * np.round(v[cit['C3']] / b)
                        v[wat] -= (b * np.round(v[wat[:, 0]] / b))[:, None]
                        v *= 10
                        d = np.linalg.norm(v, axis=1)
                        if not ok(d[[cit[c] for c in C.OXY]] < 2.6) or f in times:
                            continue
                        order = wat[np.argsort(d[wat[:, 0]])]
                        near, rest = order[:NW].ravel(), order[NW:].ravel()
                        x = v[[*solute, *near]]
                        r = np.linalg.norm(x[:, None] - v[rest][None], axis=2)
                        inside, outside = energy(x), COULOMB * float((qs[:, None] * q[rest][None] / r).sum())
                        n += 1
                        times.add(f)
                        np.savez_compressed(OUT / f'shapes/{g}_{water}{k}_{n}.npz', symbols=sym, x=x, env_x=v[rest], env_q=q[rest],
                                            model3_inside=inside, model3_outside=outside, window=i, sweep=int(f.stem),
                                            waters_on_zinc=int((d[near[::3]] < 2.6).sum()))
                        print(f'{g} {water}{k} {n}: window {i}, sweep {f.stem}, {int((d[near[::3]] < 2.6).sum())} waters on zinc, '
                              f'Model 3 {inside:.1f} + {outside:.1f}', flush=True)
                        break
                    if n == a.per_run:
                        break
                if n < a.per_run:
                    print(f'{g} {water}{k}: only {n} found', flush=True)


if __name__ == '__main__':
    main()
