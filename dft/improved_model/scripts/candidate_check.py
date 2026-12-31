"""Checks and comparison of the candidate B run with the project's own scripts, imported unchanged. Simulates nothing.

  python candidate_check.py compare      against measurement and the other molecules (mepy_compare.py)  -> ../candidate_b/results/summary.json
  python candidate_check.py sampling     overlap, effective samples, trips, second MBAR solver (verify_analysis.py) -> ../candidate_b/results/sampling.json
  python candidate_check.py energy --water spce --folders ../candidate_b/outputs/spce_1 --out ../candidate_b/results/check_spce_energy.json
"""
import contextlib
import io
import json
import sys
import tempfile
from pathlib import Path

import candidate_binding                   # noqa: F401  points the project's modules at ../candidate_b

HERE = Path(__file__).resolve().parents[1]
D = HERE.parent


def tree():
    """The dft folder as the old scripts expect it, with candidate_b standing where methylpyridine was (links only)."""
    t = Path(tempfile.mkdtemp())
    for m in ('acetate', 'citrate', 'phthalate', 'catechol'):
        (t / m).symlink_to(D / m)
    (t / 'methylpyridine').symlink_to(HERE / 'candidate_b')
    return t


def main():
    what = sys.argv.pop(1)
    if what == 'energy':
        import citrate_check
        sys.argv.insert(1, 'energy')
        citrate_check.main()
    elif what == 'compare':
        import mepy_compare
        mepy_compare.ROOT = tree() / 'methylpyridine'
        mepy_compare.main()
    elif what == 'sampling':
        sys.path.insert(0, str(D / 'verification/scripts'))
        for m in ('acetate', 'citrate', 'phthalate', 'catechol', 'methylpyridine'):
            sys.path.insert(0, str(D / m / 'scripts'))
        import verify_analysis as V
        V.D = tree()
        s = io.StringIO()
        with contextlib.redirect_stdout(s):
            V.one('methylpyridine')
        a, b = s.getvalue().split('@@')
        rows, info = json.loads(b)
        (HERE / 'candidate_b/results/sampling.json').write_text(json.dumps(dict(checks=rows, runs=info), indent=1) + '\n')
        print(a, json.dumps(info, indent=1))


if __name__ == '__main__':
    main()
