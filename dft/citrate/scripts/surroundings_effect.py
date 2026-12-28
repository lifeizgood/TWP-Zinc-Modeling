"""How much of Model 3's error depends on the surrounding water? Uses saved energies only; calculates nothing new.

Correction = average of (DFT - Model 3) for one grip minus the same for another, kcal/mol, with and without the ~2,100 surrounding waters.
"""
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
HARTREE = 627.509474


def energies(folder):
    return {f.stem: json.loads(f.read_text())['energy_hartree'] * HARTREE for f in (ROOT / folder).glob('*.json')}


def main():
    near = {n: e * HARTREE for n, e in json.loads((ROOT / 'mace_test/model_energies.json').read_text())['energy_hartree'].items()}
    with_, without = energies('grip_check/energies_pbe0'), energies('mace_test/energies_pbe0')
    m3 = {n: (float(z['model3_inside']), float(z['model3_outside'])) for n in with_ for z in [np.load(ROOT / f'grip_check/shapes/{n}.npz')]}
    kinds = {'DFT with surroundings': {n: with_[n] - sum(m3[n]) for n in m3}, 'DFT without': {n: without[n] - m3[n][0] for n in m3},
             'MACE-POLAR-1 without': {n: near[n] - m3[n][0] for n in m3}}
    for water in ('tip3p', 'spce'):
        for x, y in ('AB', 'AC', 'CB'):
            out = []
            for k, v in kinds.items():
                a, b = (np.array([e for n, e in v.items() if n.startswith(f'{g}_{water}')]) for g in (x, y))
                out.append(f'{k} {a.mean() - b.mean():+.1f} +- {np.hypot(a.std(ddof=1) / len(a)**.5, b.std(ddof=1) / len(b)**.5):.1f}')
            print(water, f'{x} - {y}:', '; '.join(out))


if __name__ == '__main__':
    main()
