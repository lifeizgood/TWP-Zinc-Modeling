"""Candidate B run: mepy_binding.py and citrate_binding.py imported unchanged, reading and writing ../candidate_b instead of the original folders.

  python candidate_binding.py --water spce --repeat 1 --ns 2          (resumes only its own run)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'methylpyridine/scripts'))
import mepy_binding as M                    # noqa: E402

M.ROOT = M.C.ROOT = Path(__file__).resolve().parents[1] / 'candidate_b'      # also in every worker process

if __name__ == '__main__':
    M.C.main()
