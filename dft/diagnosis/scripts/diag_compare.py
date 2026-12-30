"""Stage 2, step 3: DFT minus Model 3, by state, and the rule of ../PLAN.md. Prints; with --write saves ../summary.json."""
import json
import sys
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1]
HA, RT = 627.5094741, .5924839
MOLS, STATES = ('mepy', 'catechol', 'phthalate', 'acetate'), ('contact', 'mediated', 'far')


def load(mol, state, method, big):
    v, t, wat = [], [], []
    for f in sorted((OUT / 'shapes').glob(f'{mol}_{state}_??{"_big" if big else ""}.npz')):
        e = OUT / f'energies_{method}/{f.stem}.json'
        if e.exists():
            z = np.load(f)
            v.append(json.loads(e.read_text())['energy_hartree'] * HA - float(z['model3_inside']) - float(z['model3_outside']))
            t.append(int(z['sweep']))
    return np.array(v), np.array(t)


def mean_se(v, t):
    """Average, and its standard error with one value per saved time."""
    m = np.array([v[t == k].mean() for k in np.unique(t)])
    return v.mean(), m.std(ddof=1) / len(m)**.5 if len(m) > 1 else np.nan


def correction(mol, a, b, method, big=False, first=99):
    (v, t), (w, s) = load(mol, a, method, big), load(mol, b, method, big)
    v, t, w, s = v[:first], t[:first], w[:first], s[:first]
    if min(len(v), len(w)) < 2:
        return None
    (m, e), (n, f) = mean_se(v, t), mean_se(w, s)
    return dict(value=m - n, se=float(np.hypot(e, f)), shapes=[len(v), len(w)], scatter=[float(v.std(ddof=1)), float(w.std(ddof=1))],
                second_order=float(-(v.var(ddof=1) - w.var(ddof=1)) / 2 / RT))


def main():
    out = {}
    for mol in MOLS:
        o = {'main': correction(mol, 'contact', 'far', 'pbe0'), 'mediated_minus_far': correction(mol, 'mediated', 'far', 'pbe0'),
             'main_same_8': correction(mol, 'contact', 'far', 'pbe0', first=8), 'larger_cluster': correction(mol, 'contact', 'far', 'pbe0', True),
             'other_dft': correction(mol, 'contact', 'far', 'wb97m-v')}
        c, checks = o['main'], [o['larger_cluster'], o['other_dft']]
        if c and all(checks):
            x, k = c['value'], [q['value'] for q in checks]
            if abs(x) >= 4 and abs(x) >= 3 * c['se'] and all(np.sign(q) == np.sign(x) and abs(q) >= 2 for q in k):
                o['verdict'] = 'force-field error found'
            elif abs(x) < 2 or (abs(x) < 4 and all(abs(q) < 4 for q in k) and c['se'] < 1.5):
                o['verdict'] = 'agreement'
            else:
                o['verdict'] = 'inconclusive'
        out[mol] = o
        print(mol, o.get('verdict', 'not finished'))
        for name, q in o.items():
            if isinstance(q, dict):
                print(f"   {name:20s} {q['value']:+7.1f} +- {q['se']:.1f}  shapes {q['shapes']}  scatter {np.round(q['scatter'], 1)}  second order {q['second_order']:+.0f}")
    if '--write' in sys.argv:
        (OUT / 'summary.json').write_text(json.dumps(out, indent=1, default=float) + '\n')


if __name__ == '__main__':
    main()
