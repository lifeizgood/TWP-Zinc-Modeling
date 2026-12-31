"""Stage 2, more shapes: ../PLAN_MORE_SHAPES.md. Continues the fixed order of diag_shapes.py and checks that the first shapes come out the same."""
import shutil
import tempfile
from pathlib import Path

import numpy as np

import diag_shapes as d

HERE = d.OUT / 'shapes'
new = []
with tempfile.TemporaryDirectory() as t:
    d.OUT, everything, d.NBIG = Path(t), dict(d.MOL), 24
    for mol, n in (('mepy', 48), ('catechol', 48), ('acetate', 24)):
        d.N, d.MOL = n, {mol: everything[mol]}
        d.main()
    for f in sorted((Path(t) / 'shapes').glob('*.npz')):
        if '_mediated_' in f.name:
            continue
        old = HERE / f.name
        if old.exists():
            a, b = np.load(old), np.load(f)
            assert all(np.array_equal(a[k], b[k]) for k in ('x', 'env_x', 'env_q', 'symbols')), f.name
            assert abs(float(a['model3_inside']) - float(b['model3_inside'])) < 1e-3, f.name
        else:
            shutil.copy(f, old)
            new.append(f.stem)
(d.D / 'diagnosis/more_shapes.txt').write_text('\n'.join(sorted(new, key=lambda s: (s.endswith('_big'), int(s.split('_')[2]), s))) + '\n')
print(len(new), 'new shapes;', sum(s.endswith('_big') for s in new), 'larger clusters')
