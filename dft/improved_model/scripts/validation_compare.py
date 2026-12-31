"""Candidate B's DFT test on shapes the fit never saw: DFT minus candidate B, contact minus far, and the rule of ../PLAN.md. Same formulas as diag_compare.py.

  python validation_compare.py          prints; --write saves ../results/validation.json
"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE.parent / 'diagnosis/scripts'))
import diag_compare as C                   # noqa: E402

C.OUT = HERE / 'validation'
o = {'main': C.correction('mepy', 'contact', 'far', 'pbe0'), 'main_same_24': C.correction('mepy', 'contact', 'far', 'pbe0', first=24),
     'larger_cluster': C.correction('mepy', 'contact', 'far', 'pbe0', True)}
m, b = o['main'], o['larger_cluster']
x, k = m['value'], b['value']
o['verdict'] = ('force-field error found' if abs(x) >= 4 and abs(x) >= 3 * m['se'] and np.sign(k) == np.sign(x) and abs(k) >= 2 else
                'agreement' if abs(x) < 2 or (abs(x) < 4 and abs(k) < 4 and m['se'] < 1.5) else 'inconclusive')
for n, q in o.items():
    print(n, q if isinstance(q, str) else f"{q['value']:+.2f} +- {q['se']:.2f}  shapes {q['shapes']}  scatter {np.round(q['scatter'], 1)}  second order {q['second_order']:+.0f}")
if '--write' in sys.argv:
    (HERE / 'results/validation.json').write_text(json.dumps(o, indent=1, default=float) + '\n')
