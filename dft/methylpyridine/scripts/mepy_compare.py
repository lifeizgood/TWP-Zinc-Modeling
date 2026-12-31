"""4-Methylpyridine in SPC/E against the measurement, phthalate, citrate and catechol, and its strength at pH 6 and 6.5. Limits: ../PLAN.md. Writes ../results/summary.json."""
import json
from pathlib import Path

import numpy as np

import mepy_binding as P

ROOT = Path(__file__).resolve().parents[1]
F = 1.3642                                                        # kcal/mol per log unit at 298.15 K
MEASURED = {'own': -1.91, 'phthalate': -3.97, 'citrate': -8.98, 'catechol': -13.51}
H, OWN, STOP = 6.03, 1.9, 4.5                                     # measured hydrogen constant; limits


def cost(ph):
    return float(np.log10(1 + 10**(H - ph)))


def compare(g, sd, other, sd_cit):
    gap = {k: g - v for k, v in other.items()}
    want = {k: MEASURED['own'] - MEASURED[k] for k in gap}
    err = {'own': g - MEASURED['own'], **{k: gap[k] - want[k] for k in gap}}
    lim = {'own': OWN, 'phthalate': STOP, 'citrate': STOP}         # catechol is reported but does not count
    unc = {'own': sd, 'phthalate': float(np.hypot(sd, max(sd_cit, .8618))), 'citrate': float(np.hypot(sd, sd_cit / 3**.5)), 'catechol': float(np.hypot(sd, sd_cit))}
    return {'dG': g, 'gap': gap, 'measured_gap': want, 'error': err, 'uncertainty': unc,
            'verdict': 'fail' if any(abs(err[k]) > v for k, v in lim.items()) else 'pass (no big miss)',
            'uncertainty_crosses_limit': [k for k, v in lim.items() if abs(abs(err[k]) - v) < unc[k]],
            'at_pH': {str(p): {'cost_log': cost(p), 'measured_dG': MEASURED['own'] + F * cost(p), 'computed_dG': g + F * cost(p),
                               'measured_log_K': -MEASURED['own'] / F - cost(p), 'computed_log_K': -g / F - cost(p)} for p in (6., 6.5)}}


def main():
    C = P.C
    r = json.loads((ROOT / 'results/spce_1.json').read_text())
    load = lambda f: json.loads((ROOT.parent / f).read_text())['dG']
    c = [load(f'citrate/results/spce_{k}.json') for k in (1, 2, 3)]
    other = {'phthalate': load('phthalate/results/spce_1.json'), 'citrate': float(np.mean(c)), 'catechol': load('catechol/results/spce_1.json')}
    sd_cit = float(np.std(c, ddof=1))
    sd = max(sd_cit, r['standard_error'])
    z = np.load(ROOT / 'outputs/spce_1/traces.npz')
    cv, n, L, eps = z['cv'], z['cv'].shape[1], r['box_side'], C.A.EPS['spce']
    a = n // 5
    cuts = np.linspace(a, n, 5).astype(int)
    # nitrogen on zinc: everything inside the barrier, for three ways of drawing it
    touch = lambda i, j, R: C.free_energy(cv[:, i:j].reshape(len(cv), -1, 3), eps, L, R)[0]['dG']
    t = {str(R): touch(a, n, R) for R in (2.6, 2.8, 3.)}
    tb = [touch(i, j, 2.8) for i, j in zip(cuts[:-1], cuts[1:])]
    out = {'whole_run': compare(r['dG'], sd, other, sd_cit), 'second_half': compare(r['second_half'], sd, other, sd_cit), 'blocks': r['blocks'],
           'nitrogen_on_zinc': {'by_barrier': t, 'blocks_2.8': tb, 'compared': compare(t['2.8'], max(sd_cit, float(np.std(tb, ddof=1) / 2)), other, sd_cit)}}
    w = z['walkers']
    W = np.empty_like(w)
    for k in range(w.shape[1]):
        W[w[:, k], k] = np.arange(len(w))
    on, far = np.isin(W, [*range(6), *range(52, 70)]).any(1), np.isin(W, range(42, 52)).any(1)
    out['copies'] = {'ever on zinc': int(on.sum()), 'ever far': int(far.sum()), 'both': int((on & far).sum())}
    out.update({k: r[k] for k in ('grips', 'nitrogen_distance', 'by_cutoff', 'by_plateau', 'swap_rates')})
    (ROOT / 'results/summary.json').write_text(json.dumps(out, indent=1) + '\n')
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
