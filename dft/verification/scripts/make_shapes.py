"""Keep three saved shapes per system (bound, middle, far) so that verify_model3.py runs from the repository alone. No simulation."""
from pathlib import Path

import numpy as np

D = Path(__file__).resolve().parents[2]
PICK = {'acetate': (2, 14, 40), 'citrate': (8, 38, 50), 'phthalate': (3, 30, 48), 'catechol': (1, 24, 48), 'methylpyridine': (0, 28, 48)}
out = {}
for mol, pick in PICK.items():
    for water in ('spce', 'tip3p', 'opc'):
        run = D / ('acetate/models/explicit_md/outputs/' + water if mol == 'acetate' else f'{mol}/outputs/{water}_1') / 'snapshots'
        files = sorted(run.glob('*.npz'))
        if files:
            z = np.load(files[-1])
            out[f'{mol}_{water}_x'], out[f'{mol}_{water}_b'] = z['x'][list(pick)].astype('f4'), z['b'][list(pick)]
np.savez_compressed(D / 'verification/inputs/shapes.npz', **out)
print(sorted(k for k in out if k.endswith('_x')))
