"""Step 1 of the proposed Model 3 correction: fit four zinc-oxygen numbers per water type to the PBE0 grip energies.

Plan and pass limit: ../correction/PLAN_STEP1.md. Uses no measured binding energy. Writes ../correction/step1.json.
  python correction_step1.py            (md environment)
  python correction_step1.py --check    compares the pair formula used here with OpenMM
"""
import argparse
import json
import shutil
import tempfile
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

import citrate_binding as C
from grip_compare import OUT, differences

GRIPS, PAIRS = 'ABC', ('AB', 'AC', 'CB')
SHIFT, LIMIT = .3, 5.                   # A, kcal/mol


def terms(water):
    """Today's zinc-oxygen numbers: eps, Rmin, C4 for the alcohol and the acid oxygens, and zinc-water C4."""
    import parmed
    p = parmed.load_file(str(C.ROOT / f'inputs/{water}/system.prmtop'))
    zn = next(a for a in p.atoms if a.name.upper() == 'ZN')
    by = {a.name: a for a in p.atoms if a.residue.name == 'CIT'}
    by['OW'] = next(a for a in p.atoms if a.residue.name in ('WAT', 'HOH'))
    out = {}
    for k, n in (('alcohol', 'O7'), ('acid', 'O11'), ('water', 'OW')):
        i = p.parm_data['NONBONDED_PARM_INDEX'][p.ptr('ntypes') * (zn.nb_idx - 1) + by[n].nb_idx - 1] - 1
        a, b, c = (p.parm_data[f'LENNARD_JONES_{x}COEF'][i] for x in 'ABC')
        out[k] = {'index': i, 'eps': b * b / 4 / a, 'rmin': (2 * a / b)**(1 / 6), 'c4': c, 'q': by[n].charge}
    return out


def pair(r, eps, rmin, c4):
    return eps * ((rmin / r)**12 - 2 * (rmin / r)**6) - c4 / r**4


def load(water):
    d = differences('pbe0')
    names = sorted(n for n in d if n[2:].startswith(water))
    r = []
    for n in names:
        z = np.load(OUT / f'shapes/{n}.npz')
        zn = list(z['symbols']).index('Zn')
        r.append(np.linalg.norm(z['x'][:7] - z['x'][zn], axis=1))       # citrate's oxygens in the order of C.OXY
        assert all(s == 'O' for s in z['symbols'][:7])
    y = np.array([d[n] for n in names])
    return names, np.array(r), y - y.mean(), np.array([n[0] for n in names]), np.array([int(n.split('_')[1][-1]) for n in names])


def change(v, r, t):
    """Energy the new numbers add to Model 3. v = alcohol C4, alcohol Rmin, acid C4, acid Rmin."""
    e = np.zeros(len(r))
    for k, x, c4, rm in (('alcohol', r[:, :1], v[0], v[1]), ('acid', r[:, 1:], v[2], v[3])):
        e += (pair(x, t[k]['eps'], rm, c4) - pair(x, t[k]['eps'], t[k]['rmin'], t[k]['c4'])).sum(1)
    return e


def fit(r, y, t):
    lo = np.array([0, t['alcohol']['rmin'] - SHIFT, 0, t['acid']['rmin'] - SHIFT])
    hi = np.array([2 * t['water']['c4'], t['alcohol']['rmin'] + SHIFT, 2 * t['water']['c4'], t['acid']['rmin'] + SHIFT])
    today = np.array([t['alcohol']['c4'], t['alcohol']['rmin'], t['acid']['c4'], t['acid']['rmin']])

    def res(u):
        e = y - change(lo + u * (hi - lo), r, t)
        return e - e.mean()
    rng = np.random.default_rng(1)
    starts = [(today - lo) / (hi - lo), *rng.uniform(.05, .95, (12, 4))]
    best = min((least_squares(res, s, bounds=(0, 1), x_scale=.1) for s in starts), key=lambda s: s.cost)
    u = best.x
    edge = [n for n, q in zip(('alcohol C4', 'alcohol Rmin', 'acid C4', 'acid Rmin'), u) if q < .001 or q > .999]
    return lo + u * (hi - lo), edge


def gaps(e, grip):
    m = {g: e[grip == g].mean() for g in GRIPS}
    return np.array([m[a] - m[b] for a, b in PAIRS])


def moved(v, t, r0):
    """Distance where the new pair force equals the old one at r0, the rest of the surroundings pulling as before."""
    out = {}
    x = np.arange(1.5, 3., .0005)
    for k, c4, rm in (('alcohol', v[0], v[1]), ('acid', v[2], v[3])):
        coul = 332.0637 * 2 * t[k]['q'] / x
        new = np.gradient(pair(x, t[k]['eps'], rm, c4) + coul, x)
        old = np.gradient(pair(x, t[k]['eps'], t[k]['rmin'], t[k]['c4']) + coul, x)
        want = np.interp(r0[k], x, old)
        s = np.where((new[:-1] < want) & (new[1:] >= want))[0]
        out[k] = round(float(x[s[0]] - r0[k]), 3) if len(s) else None
    return out


def check():
    """New minus old Model 3 energy from OpenMM against change(), on three shapes per water type."""
    import parmed
    import grip_shapes as G
    root, worst = C.ROOT, 0.
    for water in ('tip3p', 'spce'):
        t = terms(water)
        v = np.array([t['alcohol']['c4'] * 1.7, t['alcohol']['rmin'] - .1, t['acid']['c4'] * .6, t['acid']['rmin'] + .08])
        old = G.region(water)[2]
        with tempfile.TemporaryDirectory() as tmp:
            (Path(tmp) / f'inputs/{water}').mkdir(parents=True)
            p = parmed.load_file(str(root / f'inputs/{water}/system.prmtop'))
            for k, c4, rm in (('alcohol', v[0], v[1]), ('acid', v[2], v[3])):
                i, eps = t[k]['index'], t[k]['eps']
                for n, q in (('A', eps * rm**12), ('B', 2 * eps * rm**6), ('C', c4)):
                    p.parm_data[f'LENNARD_JONES_{n}COEF'][i] = q
            shutil.copy(root / f'inputs/{water}/system.rst7', Path(tmp) / f'inputs/{water}/')
            p.write_parm(str(Path(tmp) / f'inputs/{water}/system.prmtop'))
            C.ROOT = Path(tmp)
            try:
                new = G.region(water)[2]
            finally:
                C.ROOT = root
        for g in GRIPS:
            x = np.load(OUT / f'shapes/{g}_{water}1_1.npz')
            zn = list(x['symbols']).index('Zn')
            r = np.linalg.norm(x['x'][:7] - x['x'][zn], axis=1)[None]
            a, b = new(x['x']) - old(x['x']), change(v, r, t)[0]
            worst = max(worst, abs(a - b))
            print(f'{water} {g}: OpenMM {a:.4f}, formula {b:.4f}')
    print(f'largest difference {worst:.5f} kcal/mol')
    assert worst < .01


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--check', action='store_true')
    if p.parse_args().check:
        return check()
    out, ok = {}, True
    for water in ('tip3p', 'spce'):
        t = terms(water)
        names, r, y, grip, rep = load(water)
        bound = r[:, 1:][r[:, 1:] < 2.6]
        r0 = {'alcohol': float(r[grip == 'A', 0].mean()), 'acid': float(bound.mean())}
        left, free, before, folds = [], [], [], []
        for k in (1, 2, 3):
            tr, te = rep != k, rep == k
            v, edge = fit(r[tr], y[tr], t)
            left.append(gaps(y[te] - change(v, r[te], t), grip[te]))
            before.append(gaps(y[te], grip[te]))
            free.append(gaps(y[te], grip[te]) - gaps(y[tr], grip[tr]))
            folds.append({'numbers': v.round(3).tolist(), 'at_edge': edge})
        v, edge = fit(r, y, t)
        left, free, before = map(np.array, (left, free, before))
        avg = left.mean(0)
        e, e0 = y - change(v, r, t), y
        passed = bool((abs(avg) < LIMIT).all())
        ok &= passed
        out[water] = {
            'shapes': len(names), 'pairs': PAIRS, 'before_each_repeat': before.round(2).tolist(), 'before_average': before.mean(0).round(2).tolist(),
            'left_out_each_repeat': left.round(2).tolist(), 'left_out_average': avg.round(2).tolist(),
            'standard_error_between_repeats': (left.std(0, ddof=1) / 3**.5).round(2).tolist(),
            'average_size_without_signs': abs(left).mean(0).round(2).tolist(),
            'same_for_one_free_shift_per_grip': abs(free).mean(0).round(2).tolist(),
            'left_in_full_fit': gaps(e, grip).round(2).tolist(), 'scatter_before_after': [round(float(e0.std()), 2), round(float(e.std()), 2)],
            'order': ['alcohol C4', 'alcohol Rmin', 'acid C4', 'acid Rmin'],
            'today': [round(x, 3) for x in (t['alcohol']['c4'], t['alcohol']['rmin'], t['acid']['c4'], t['acid']['rmin'])],
            'fitted_all': v.round(3).tolist(), 'at_edge': edge, 'fits_without_one_repeat': folds, 'zinc_water_c4': t['water']['c4'],
            'distance_now': {k: round(x, 3) for k, x in r0.items()}, 'distance_shift': moved(v, t, r0), 'passed': passed}
        print(water, json.dumps(out[water], indent=1))
    out['verdict'] = 'pass' if ok else 'fail'
    print('step 1:', out['verdict'])
    (C.ROOT / 'correction/step1.json').write_text(json.dumps(out, indent=1) + '\n')


if __name__ == '__main__':
    main()
