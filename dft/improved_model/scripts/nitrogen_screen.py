"""Stage 3: QM test of the published zinc-nitrogen number, the one-number fit, and the reweighted 4-methylpyridine run. Plan: ../PLAN.md. No simulation.

  python nitrogen_screen.py          writes ../results/screen.json (OpenMM environment; needs the local traces of ../../methylpyridine/outputs/spce_1)
Only C4 between zinc and the nitrogen changes, so energies change by -(C4 - 174.5) / r^4, with r the zinc-nitrogen distance.
"""
import json
import sys
from pathlib import Path

import numpy as np

D = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(D / 'diagnosis/scripts'), str(D / 'methylpyridine/scripts')]
import diag_compare as Q                    # noqa: E402
import mepy_binding as M                    # noqa: E402

OLD, RT, CUT = 174.5, Q.RT, 10.


def r4(state, big):
    f = sorted((D / 'diagnosis/shapes').glob(f'mepy_{state}_??{"_big" if big else ""}.npz'))
    return np.array([float(np.load(p)['contact_distances'][0])**-4. for p in f if (D / f'diagnosis/energies_pbe0/{p.stem}.json').exists()])


def qm(c4, method='pbe0', big=False):
    out = []
    for s in ('contact', 'far'):
        v, t = Q.load('mepy', s, method, big)
        out.append(Q.mean_se(v + (c4 - OLD) * r4(s, big)[:len(v)], t))
    return out[0][0] - out[1][0], float(np.hypot(out[0][1], out[1][1]))


def verdict(c4):
    main, checks = qm(c4), {'larger_cluster': qm(c4, big=True), 'other_dft': qm(c4, 'wb97m-v')}
    x, k = main[0], [v[0] for v in checks.values()]
    found = abs(x) >= 4 and abs(x) >= 3 * main[1] and all(np.sign(q) == np.sign(x) and abs(q) >= 2 for q in k)
    agree = abs(x) < 2 or (abs(x) < 4 and all(abs(q) < 4 for q in k) and main[1] < 1.5)
    return dict(main=main, **checks, verdict='force-field error found' if found else 'agreement' if agree else 'inconclusive')


def main():
    z = np.load(D / 'methylpyridine/outputs/spce_1/traces.npz')
    cv, gr, n = z['cv'], z['grip'], z['cv'].shape[1]
    L = float(z['volume'][:, int(.2 * n):].mean())**(1 / 3) * 10
    parts = [(int(.2 * n), n), *zip(*(lambda c: (c[:-1], c[1:]))(np.linspace(int(.2 * n), n, 5).astype(int)))]
    runs = []
    for i, j in parts:
        full, x, p = M.C.free_energy(cv[:, i:j].reshape(len(cv), -1, 3), M.C.A.EPS['spce'], L)
        runs.append((full['dG'], x[:, 0], p, gr[:, i:j].reshape(-1)))

    def binding(c4, run):
        dG, r, p, g = run
        w = p * np.exp((c4 - OLD) * np.where(r < CUT, g**-4., 0.) / RT)          # same 10 A cutoff as the simulation
        far = (r > 10.5) & (r < 14)
        shift = lambda sel: dG - RT * np.log(w[sel].sum() / p[r < 8].sum())       # far shapes are beyond the cutoff: unchanged
        on = r < 2.6
        return dict(dG=float(shift(r < 8)), on_zinc=float(shift(on)), effective_samples_on_zinc=float(w[on].sum()**2 / (w[on]**2).sum()),
                    distance=float((w[on] * r[on]).sum() / w[on].sum()), share_on_zinc=float(w[on].sum() / w[r < 8].sum()), far_check=float(w[far].sum() / p[far].sum()))

    main0, se0 = qm(OLD)
    slope = r4('contact', False).mean() - r4('far', False).mean()
    fit, fit_se = OLD - main0 / slope, se0 / slope
    out = {'fit': dict(C4=fit, standard_error=fit_se, correction_per_unit=slope)}
    for name, c4 in (('model3', OLD), ('fit_low', fit - 2 * fit_se), ('fit', fit), ('fit_high', fit + 2 * fit_se), ('published_472', 472.), ('published_494', 494.)):
        b = binding(c4, runs[0])
        q = [binding(c4, r)['on_zinc'] for r in runs[1:]]
        out[name] = dict(C4=c4, **b, on_zinc_quarters=q, qm=verdict(c4))
        print(f"{name:14s} C4 {c4:5.0f}  dG {b['dG']:+.1f}  on zinc {b['on_zinc']:+.1f}  quarters {np.round(q, 1)}  N_eff {b['effective_samples_on_zinc']:.0f}  "
              f"r {b['distance']:.2f}  share {b['share_on_zinc']:.3f}  far {b['far_check']:.4f}  QM {out[name]['qm']}")
    (D / 'improved_model/results').mkdir(exist_ok=True)
    (D / 'improved_model/results/screen.json').write_text(json.dumps(out, indent=1, default=float) + '\n')
    print(out['fit'])


if __name__ == '__main__':
    main()
