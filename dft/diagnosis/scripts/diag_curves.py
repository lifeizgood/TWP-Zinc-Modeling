"""Stage 2, distance curves: one molecule pulled straight off a zinc that keeps its other waters. No surroundings, rigid shapes.

  python diag_curves.py                                   writes ../curves/shapes/<molecule>_curve_<n>.npz (AmberTools / OpenMM environment)
  DIAG_OUT=../curves python diag_dft.py --method pbe0     energies (DFT environment)
Start: the first saved contact shape of each molecule; for water, the first far shape of 4-methylpyridine without the methylpyridine.
"""
from pathlib import Path

import numpy as np

import diag_shapes as S

GRID = (1.9, 2.0, 2.1, 2.2, 2.4, 2.8, 3.4, 4.5)
OUT = S.OUT / 'curves/shapes'


def main():
    import parmed
    OUT.mkdir(parents=True, exist_ok=True)
    for mol in (*S.MOL, 'water'):
        src = 'mepy' if mol == 'water' else mol
        z = np.load(S.OUT / f"shapes/{src}_{'far' if mol == 'water' else 'contact'}_00.npz")
        top = parmed.load_file(str(S.D / S.MOL[src][0] / 'system.prmtop'))
        sol = [a for a in top.atoms if a.residue.name not in ('WAT', 'HOH')]
        names = [a.name for a in sol]
        izn = next(i for i, a in enumerate(sol) if a.atomic_number == 30)
        x, ns = z['x'] - z['x'][izn], len(sol)
        w = np.arange(ns, len(x)).reshape(-1, 3)
        first = [k for k in w if np.linalg.norm(x[k[0]]) < 2.6]
        if mol == 'water':
            move, touch, keep = first[0], [first[0][0]], [izn, *np.ravel(first)]
        else:
            move = [i for i in range(ns) if i != izn]
            bind = [names.index(b) for b in S.MOL[mol][4]]
            touch = [i for i in bind if np.linalg.norm(x[i]) < 2.6]
            keep = [*range(ns), *np.ravel(first)]
        nw = len(first)
        sym, qs, energy = S.region(S.D / S.MOL[src][0] / 'system.prmtop', nw)
        lig = [i for i in range(ns) if i != izn]
        v = x[touch].mean(0)
        v /= np.linalg.norm(v)
        t = np.linspace(-1, 6, 7001)
        mean = np.mean([np.linalg.norm(x[i][None] + t[:, None] * v, axis=1) for i in touch], 0)
        for n, d in enumerate(GRID):
            y = x.copy()
            y[move] += v * t[np.argmin(abs(mean - d) + 100 * (t < t[np.argmin(mean)]))]
            full = np.array([*y[:ns], *y[np.ravel(first)]])
            if mol == 'water':                                       # the unused methylpyridine is put 1000 A away for Model 3 and its own energy cancels
                full[lig] += 1000.
            np.savez_compressed(OUT / f'{mol}_curve_{n:02d}.npz', symbols=[s for i, s in enumerate(sym) if mol != 'water' or i not in lig],
                                x=y[keep], env_x=np.full((1, 3), 500.), env_q=np.zeros(1), charge=round(qs.sum()), distance=d, model3_inside=energy(full), model3_outside=0.)
        print(mol, len(keep), 'atoms,', nw, 'waters, touching', [names[i] if i < ns else 'water' for i in touch], flush=True)


if __name__ == '__main__':
    main()
