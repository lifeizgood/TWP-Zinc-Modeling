"""One molecule against its measurement and phthalate, with drift and sampling. Limits: ../PLAN.md. Writes ../<molecule>/results/summary.json.

  MOL=benzoate python acid_compare.py            (MOL=salicylate also gives the gap between the two molecules)
"""
import json

import numpy as np

import acid_binding as P

C, D = P.C, P.ROOT.parent.parent
MEASURED = {'benzoate': -1.81, 'salicylate': -2.46, 'phthalate': -3.97}
OWN, STOP = 1.8, 4.5                                              # limits
PHTHALATE_BLOCK = .8618                                           # phthalate's own block error in SPC/E, as in the earlier comparisons


def sampling(run):
    """The measures of ../../verification/scripts/verify_analysis.py: trips between held (under 5.2 waters) and far, and window overlap."""
    from scipy.special import logsumexp
    z, w = np.load(run / 'traces.npz'), P.windows()
    cv = z['cv'][:, z['cv'].shape[1] // 5:]
    cv = cv.reshape(len(cv), -1, 3).astype(float)
    u, logn = C.bias_energy(w, cv.reshape(-1, 3)), np.log(cv.shape[1])
    f = np.zeros(len(w))
    for _ in range(400):                                           # same equations as there, with the exponentials kept between steps (much faster)
        k = f[:, None] - u
        k = np.exp(k - k.max(0))
        x = np.ones(len(w))
        for _ in range(100):
            y = 1 / (k @ (1 / (x @ k)))
            y /= y[0]
            step, x = abs(np.log(y / x)).max(), y
        f = f + np.log(x)
        if step < 1e-7:
            break
    else:
        raise RuntimeError('window weights did not settle')
    q = logn + f[:, None] - u
    p = np.exp(q - logsumexp(q, 0))
    O = p @ p.T / cv.shape[1]
    ov = [float(O[i, j]) for i, j in P.links()]
    m = next(j for i, j in P.links() if j != i + 1)                # first window of the side branch
    main = [v for v, (i, j) in zip(ov, P.links()) if j < m]
    walk = z['walkers']
    at = np.empty_like(walk)
    for t in range(walk.shape[1]):
        at[walk[:, t], t] = np.arange(len(walk))
    tight, far = (w[:, 1] == 0) & (w[:, 2] < 5.2), (w[:, 1] > 0) & (w[:, 0] > 8.1)
    trips = []
    for row in at:
        s = (tight[row] * 1 - far[row] * 1)
        s = s[s != 0]
        trips.append(int((np.diff(s) != 0).sum()))
    k = int(np.argmin(ov))
    return {'trips': sum(trips), 'copies_making_trips': sum(t > 0 for t in trips), 'smallest_overlap': ov[k], 'at_windows': P.links()[k],
            'smallest_overlap_main_path': min(main), 'overlaps_below_0.03': sum(v < .03 for v in ov)}


def verdict(g, sd, pht):
    own, gap = g - MEASURED[P.MOL], g - pht
    want = MEASURED[P.MOL] - MEASURED['phthalate']
    e, unc = {'own': own, 'phthalate_gap': gap - want}, {'own': sd, 'phthalate_gap': float(np.hypot(sd, max(.7, PHTHALATE_BLOCK)))}
    lim = {'own': OWN, 'phthalate_gap': STOP}
    return {'dG': g, 'gap_to_phthalate': gap, 'measured_gap': want, 'error': e, 'uncertainty': unc,
            'verdict': 'fail' if any(abs(e[k]) > lim[k] for k in e) else 'pass (no big miss)',
            'uncertainty_crosses_limit': [k for k in e if abs(abs(e[k]) - lim[k]) < unc[k]]}


def main():
    load = lambda f: json.loads((D / f).read_text())
    r, pht = load(f'benzoate_salicylate/{P.MOL}/results/spce_1.json'), load('phthalate/results/spce_1.json')
    sd_cit = float(np.std([load(f'citrate/results/spce_{k}.json')['dG'] for k in (1, 2, 3)], ddof=1))
    sd = max(sd_cit, r['standard_error'])
    out = {'molecule': P.MOL, 'model': 'original Model 3, before Stage 2', 'whole_run': verdict(r['dG'], sd, pht['dG']),
           'second_half': verdict(r['second_half'], sd, pht['dG']), 'second_half_of_both': verdict(r['second_half'], sd, pht['second_half']),
           'sampling': sampling(P.ROOT / 'outputs/spce_1')}
    if P.SAL:
        b = load('benzoate_salicylate/benzoate/results/spce_1.json')
        sb = max(sd_cit, b['standard_error'])
        out['salicylate_minus_benzoate'] = {'computed': r['dG'] - b['dG'], 'second_halves': r['second_half'] - b['second_half'],
                                            'measured': MEASURED['salicylate'] - MEASURED['benzoate'], 'uncertainty': float(np.hypot(sd, sb))}
    out.update({k: r[k] for k in ('standard_error', 'blocks', 'eight_blocks', 'touching_share', 'touching_only', 'touching_blocks', 'touching_share_blocks',
                                  'touching_second_half', 'grips', 'OH_share', 'OH_distance_when_on', 'acid_distance', 'waters_on_zinc', 'by_cutoff', 'by_plateau', 'swap_rates')})
    (P.ROOT / 'results/summary.json').write_text(json.dumps(out, indent=1) + '\n')
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
