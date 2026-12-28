"""Larger grip check: PBE0 corrections from all saved shapes. Rule: ../grip_check/PLAN_LARGER.md. Writes ../grip_check/summary_larger.json.

Negative = DFT favours the crystal grip (A) more than Model 3 does. Shapes numbered 1 and 2 are the ones of the first check.
"""
import json

import numpy as np

from grip_compare import OUT, PREFERRED, differences


def compare(a, b):
    return {'correction': round(float(a.mean() - b.mean()), 2),
            'standard_error': round(float(np.hypot(a.std(ddof=1) / len(a)**.5, b.std(ddof=1) / len(b)**.5)), 2),
            'scatter': [round(float(a.std(ddof=1)), 1), round(float(b.std(ddof=1)), 1)], 'shapes': [len(a), len(b)]}


def main():
    d = differences('pbe0')
    total = len(list((OUT / 'shapes').glob('*.npz')))
    print(f'{len(d)} of {total} shapes finished')
    res = []
    for water in ('tip3p', 'spce'):
        def pick(g, repeat='', new=False):
            return np.array([x for n, x in d.items() if n.startswith(f'{g}_{water}{repeat}') and not (new and int(n.rsplit('_', 1)[1]) <= 2)])
        for x, y in (('A', 'B'), ('A', 'C'), ('C', 'B')):
            each = [float(pick(x, k).mean() - pick(y, k).mean()) for k in (1, 2, 3)]
            res.append({'water': water, 'compared': f'{x} against {y}', 'used_by_rule': x == 'A' and PREFERRED[water] == y,
                        **compare(pick(x), pick(y)), 'new_shapes_only': compare(pick(x, new=True), pick(y, new=True)),
                        'each_repeat': [round(e, 1) for e in each], 'standard_error_from_repeats': round(float(np.std(each, ddof=1) / 3**.5), 2)})
            print(res[-1])
    main2 = [r['correction'] for r in res if r['used_by_rule']]
    verdict = 'not finished' if len(d) < total else 'fault confirmed' if max(main2) <= -10 else 'no fault found' if min(main2) > -5 else 'unclear'
    print('verdict by the rule:', verdict)
    (OUT / 'summary_larger.json').write_text(json.dumps({'comparisons': res, 'verdict': verdict}, indent=1) + '\n')


if __name__ == '__main__':
    main()
