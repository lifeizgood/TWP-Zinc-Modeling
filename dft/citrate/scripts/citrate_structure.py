"""How citrate holds zinc in each repeat, for comparison with crystals. Writes ../results/structure.json.

Shares and distances are weighted by MBAR, so the steering does not count. An oxygen is 'on' zinc below 2.6 A.
Crystal: K4[Zn(citrate)2], doi 10.1007/s10947-010-0056-5: alcohol oxygen 2.135 A, acid oxygens 2.047 and 2.093 A.
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import citrate_binding as C


def one(job):
    water, k = job
    z = np.load(C.ROOT / f'outputs/{water}_{k}/traces.npz')
    cv, n = z['cv'], z['cv'].shape[1]
    a = int(.2 * n)
    L = float(z['volume'][:, a:].mean())**(1 / 3) * 10
    res, x, p = C.free_energy(cv[:, a:].reshape(len(cv), -1, 3), C.A.EPS[water], L)
    late = C.free_energy(cv[:, n // 2:].reshape(len(cv), -1, 3), C.A.EPS[water], L)[0]['dG']
    g = z['grip'][:, a:].reshape(-1, 7)
    b = x[:, 0] < 8
    g, p, on = g[b], p[b] / p[b].sum(), g[b] < 2.6
    acid = on[:, 1:]
    al, mid, ends = on[:, 0], on[:, 1:3].any(1), np.stack([on[:, 3:5].any(1), on[:, 5:7].any(1)])
    crystal = al & mid & ends.any(0)
    out = {'water': water, 'repeat': k, 'dG': res['dG'], 'dG_second_half': late,
           'acid_oxygens_on_zinc': float((p * acid.sum(1)).sum()), 'waters_on_zinc': float((p * x[b, 1]).sum()),
           'mean_acid_distance': float((p[:, None] * acid * g[:, 1:]).sum() / (p[:, None] * acid).sum()),
           'alcohol_share': float(p[al].sum()), 'crystal_grip_share': float(p[crystal].sum()),
           'crystal_grip_cost_kcal': float(-C.RT * np.log(p[crystal].sum())) if crystal.any() else None}
    if crystal.any():
        q = p[crystal] / p[crystal].sum()
        out['crystal_grip_alcohol_distance'] = float((q * g[crystal, 0]).sum())
        w = q[:, None] * on[crystal, 1:]
        out['crystal_grip_acid_distance'] = float((w * g[crystal, 1:]).sum() / w.sum())
    print({k: round(v, 5) if isinstance(v, float) else v for k, v in out.items()}, flush=True)
    return out


if __name__ == '__main__':
    with ProcessPoolExecutor(6) as ex:
        r = list(ex.map(one, [(w, k) for w in ('tip3p', 'spce') for k in (1, 2, 3)]))
    (C.ROOT / 'results/structure.json').write_text(json.dumps(r, indent=1) + '\n')
