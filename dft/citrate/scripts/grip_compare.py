"""Grip check, step 3: how far DFT moves the crystal grip (A) relative to the grips Model 3 prefers (B, C).

Writes ../grip_check/summary.json. Rule and terms: ../grip_check/PLAN.md. Negative = DFT favours the crystal grip more than Model 3 does.
"""
import json
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[1] / 'grip_check'
HARTREE = 627.509474
PREFERRED = {'tip3p': 'C', 'spce': 'B'}


def differences(method):
    """DFT minus Model 3 (kcal/mol) for every finished shape."""
    out = {}
    for f in sorted((OUT / f'energies_{method}').glob('*.json')):
        z = np.load(OUT / f'shapes/{f.stem}.npz')
        out[f.stem] = json.loads(f.read_text())['energy_hartree'] * HARTREE - float(z['model3_inside'] + z['model3_outside'])
    return out


def main():
    res = []
    for method in ('pbe0', 'wb97m-v'):
        d = differences(method)
        for water in ('tip3p', 'spce'):
            v = {g: np.array([x for n, x in d.items() if n.startswith(f'{g}_{water}')]) for g in 'ABC'}
            for g in 'BC':
                a, b = v['A'], v[g]
                if min(len(a), len(b)) < 2:
                    continue
                res.append({'method': method, 'water': water, 'against': g, 'preferred': PREFERRED[water] == g,
                            'correction': round(float(a.mean() - b.mean()), 2),
                            'standard_error': round(float(np.hypot(a.std(ddof=1) / len(a)**.5, b.std(ddof=1) / len(b)**.5)), 2),
                            'scatter': [round(float(a.std(ddof=1)), 1), round(float(b.std(ddof=1)), 1)], 'shapes': [len(a), len(b)]})
                print(res[-1])
    big, small = differences('wb97m-v-large'), differences('wb97m-v')
    shift = {n: big[n] - small[n] for n in big if n in small}
    if len(shift) == 3:
        s = {n[0]: x for n, x in shift.items()}
        basis = {'A_minus_B': round(s['A'] - s['B'], 2), 'A_minus_C': round(s['A'] - s['C'], 2)}
        print('larger basis changes the correction by', basis)
    else:
        basis = None
    main4 = [r['correction'] for r in res if r['preferred']]
    verdict = ('fault confirmed' if max(main4) <= -10 else 'no fault found' if min(main4) > -5 else 'unclear') if len(main4) == 4 else 'not finished'
    print('verdict by the rule:', verdict)
    (OUT / 'summary.json').write_text(json.dumps({'comparisons': res, 'basis_check': basis, 'verdict': verdict}, indent=1) + '\n')


if __name__ == '__main__':
    main()
