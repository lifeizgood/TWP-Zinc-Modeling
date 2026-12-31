"""Has a model 3 run settled? Free energy from the early and late halves, and the scatter of each link.

  python md_check.py --root ../models/explicit_md --water spce          safe while the run is going
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

import md_binding as M


def links(x, blocks=4):
    """Free-energy step between neighbouring windows (Bennett), for successive blocks of time."""
    w, n = M.windows(), len(x[0])
    edges = np.linspace(n // 5, n, blocks + 1).astype(int)

    def fermi(v):
        return 1 / (1 + np.exp(np.clip(v, -500, 500)))
    out = []
    for i in range(len(w) - 1):
        row = []
        for a, b in zip(edges[:-1], edges[1:]):
            ua = M.bias_energy(w[i:i + 2], x[i][a:b].reshape(-1, 2))
            ub = M.bias_energy(w[i:i + 2], x[i + 1][a:b].reshape(-1, 2))
            row.append(M.RT * brentq(lambda f: fermi(ua[1] - ua[0] - f).sum() - fermi(ub[0] - ub[1] + f).sum(), -200, 200))
        out.append(row)
    return np.array(out)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--water', required=True, choices=['tip3p', 'spce', 'opc'])
    args = p.parse_args()
    rec = json.loads((args.root / f'outputs/{args.water}/traces.json').read_text())
    x = [np.array(s) for s in rec['x']]
    n = len(x[0])
    a, ns = n // 5, M.SWEEP * .004e-3
    half = (a + n) // 2
    for i, j in ((a, n), (a, half), (half, n)):      # every fourth sample, for speed
        q = M.free_energy([s[i:j:2, ::2].reshape(-1, 2) for s in x], M.EPS[args.water])
        print(f"{args.water} {i * ns:.2f}-{j * ns:.2f} ns per window: dG {q['dG']:+.2f}, without tail correction "
              f"{q['dG_without_tail_correction']:+.2f}")
    d = links(x)
    print('sum of all steps, by block:', d.sum(0).round(2))
    print('least settled steps:')
    for i in np.argsort(-d.std(1, ddof=1))[:5]:
        r, _, c, _ = M.windows()[i]
        print(f'  window {i} (r {r:.2f} A, n {c:.2f}): {d[i].round(2)}, swaps {rec["swaps"][i] / max(rec["tries"][i], 1):.2f}')


if __name__ == '__main__':
    main()
