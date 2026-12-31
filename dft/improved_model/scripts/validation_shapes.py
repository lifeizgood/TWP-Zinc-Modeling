"""New shapes from the candidate B run for its DFT test: same states, order and energies as ../../diagnosis/scripts/diag_shapes.py, contact and far only.

  python validation_shapes.py          writes ../validation/shapes (48 per state or all there are; the first 24 also with 18 waters)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'diagnosis/scripts'))
import diag_shapes as S                    # noqa: E402

HERE = Path(__file__).resolve().parents[1]
S.OUT, S.N, S.NBIG = HERE / 'validation', 48, 24
S.MOL = {'mepy': (str(HERE / 'candidate_b/inputs/spce'), str(HERE / 'candidate_b/outputs/spce_1'), *S.MOL['mepy'][2:])}

if __name__ == '__main__':
    S.OUT.mkdir(exist_ok=True)
    S.main()
    for f in (S.OUT / 'shapes').glob('*_mediated_*.npz'):
        f.unlink()
    print(len(list((S.OUT / 'shapes').glob('*.npz'))), 'shapes kept')
