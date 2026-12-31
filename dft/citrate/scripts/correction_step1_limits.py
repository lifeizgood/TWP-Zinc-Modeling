"""After step 1 failed: is the fit the true best, and did the allowed range decide the outcome? Not used for pass or fail.

Writes ../correction/step1_limits.json. Same data and test as correction_step1.py.
"""
import json

import numpy as np
from scipy.optimize import lsq_linear

import correction_step1 as S


def grid_fit(r, y, t, low, high, shift, n=25):
    """Exact in the two C4 terms, dense grid in the two Rmin."""
    best = None
    a = np.column_stack([-1 / r[:, 0]**4, -(1 / r[:, 1:]**4).sum(1)])
    a = a - a.mean(0)
    for x in np.linspace(-shift, shift, n):
        for z in np.linspace(-shift, shift, n):
            v = np.array([0, t['alcohol']['rmin'] + x, 0, t['acid']['rmin'] + z])
            b = y - S.change(v, r, t)
            s = lsq_linear(a, b - b.mean(), bounds=(low, high))
            if best is None or s.cost < best[0]:
                best = (s.cost, np.array([s.x[0], v[1], s.x[1], v[3]]))
    return best


out = {}
for water in ('tip3p', 'spce'):
    t = S.terms(water)
    names, r, y, grip, rep = S.load(water)
    v, _ = S.fit(r, y, t)
    e = y - S.change(v, r, t)
    top = 2 * t['water']['c4']
    c, g = grid_fit(r, y, t, 0, top, .3)
    print(water, 'step 1 cost %.1f, grid %.1f' % (((e - e.mean())**2).sum() / 2, c), g.round(3))
    for label, low, high, shift in (('wider', 0, 4 * top, .6), ('no limit on C4, even repelling', -np.inf, np.inf, .6)):
        left = []
        for k in (1, 2, 3):
            tr, te = rep != k, rep == k
            _, w = grid_fit(r[tr], y[tr], t, low, high, shift)
            left.append(S.gaps(y[te] - S.change(w, r[te], t), grip[te]))
        _, w = grid_fit(r, y, t, low, high, shift)
        avg = np.mean(left, 0)
        out[f'{water}, {label}'] = {'left_out_average': dict(zip(S.PAIRS, avg.round(2).tolist())), 'numbers': w.round(3).tolist(),
                                    'distance_shift': S.moved(w, t, {'alcohol': 2.13, 'acid': 2.07}), 'would_pass': bool((abs(avg) < S.LIMIT).all())}
        print(water, label, out[f'{water}, {label}'])
(S.C.ROOT / 'correction/step1_limits.json').write_text(json.dumps(out, indent=1) + '\n')
