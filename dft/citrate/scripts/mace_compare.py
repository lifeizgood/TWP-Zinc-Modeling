"""MACE-POLAR-1 test, step 3: does the model rank citrate's grips as DFT does? Rule: ../mace_test/PLAN.md. Writes ../mace_test/summary.json.

Error of a shape = model minus DFT, kcal/mol, without surrounding waters. Only differences between grips have a meaning.
"""
import json

import numpy as np

from grip_compare import HARTREE
from mace_dft import OUT, SHAPES

LIMIT = 5.0


def main():
    model = json.loads((OUT / 'model_energies.json').read_text())['energy_hartree']
    names = sorted(f.stem for f in SHAPES.glob('*.npz'))
    assert sorted(model) == names
    res = {}
    for method in ('pbe0', 'wb97m-v'):
        dft = {f.stem: json.loads(f.read_text())['energy_hartree'] for f in (OUT / f'energies_{method}').glob('*.json')}
        want = names if method == 'pbe0' else [n for n in names if int(n.rsplit('_', 1)[1]) <= 2]
        res[method] = {'finished': sorted(dft) == want, 'shapes': len(dft), 'comparisons': []}
        for water in ('tip3p', 'spce'):
            def pick(g, what, k=''):
                v = {n: {'dft': e, 'model': model[n], 'error': model[n] - e}[what] * HARTREE for n, e in dft.items() if n.startswith(f'{g}_{water}{k}')}
                return np.array([v[n] for n in sorted(v)])
            for x, y in (('A', 'B'), ('A', 'C'), ('C', 'B')):
                a, b = pick(x, 'error'), pick(y, 'error')
                if min(len(a), len(b)) < 2:
                    continue
                r = {'water': water, 'pair': f'{x} minus {y}', 'average_error': round(float(a.mean() - b.mean()), 2),
                     'standard_error': round(float(np.hypot(a.std(ddof=1) / len(a)**.5, b.std(ddof=1) / len(b)**.5)), 2),
                     'dft_gap': round(float(pick(x, 'dft').mean() - pick(y, 'dft').mean()), 1),
                     'model_gap': round(float(pick(x, 'model').mean() - pick(y, 'model').mean()), 1),
                     'scatter_of_errors': [round(float(a.std(ddof=1)), 1), round(float(b.std(ddof=1)), 1)], 'shapes': [len(a), len(b)],
                     'error_in_each_repeat': [round(float(pick(x, 'error', k).mean() - pick(y, 'error', k).mean()), 1) for k in (1, 2, 3)
                                              if min(len(pick(x, 'error', k)), len(pick(y, 'error', k)))]}
                res[method]['comparisons'].append(r)
                print(method, r)
    c = res['pbe0']['comparisons']
    done = res['pbe0']['finished'] and len(c) == 6
    res['limit'] = LIMIT
    res['verdict'] = ('pass' if all(abs(r['average_error']) < LIMIT for r in c) else 'fail') if done else 'not finished'
    res['within_two_standard_errors_of_limit'] = [f"{r['water']} {r['pair']}" for r in c if abs(abs(r['average_error']) - LIMIT) < 2 * r['standard_error']]
    print('verdict by the rule:', res['verdict'], '| near the limit:', res['within_two_standard_errors_of_limit'])
    (OUT / 'summary.json').write_text(json.dumps(res, indent=1) + '\n')


if __name__ == '__main__':
    main()
