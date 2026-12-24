"""Rank the xtb cluster shapes with DFT energies and pass the best on.

xtb is not accurate enough to pick the lowest shape of a zinc cluster, so the
lowest --top shapes in structures/pool get a PBE0-D3(BJ)/def2-SVP IEF-PCM energy
(coarse grids). The best --keep go to structures/xtb for run_dft.py.
"""
import json
import os

os.environ.setdefault('OMP_NUM_THREADS', '4')

from ase.io import read, write

from common import HARTREE_KCAL, load_species, parser
from run_dft import BASIS, make_mf, write_json


def main():
    p = parser(__doc__)
    p.add_argument('--top', type=int, default=8)
    p.add_argument('--keep', type=int, default=1)
    p.add_argument('--memory', type=int, default=9000)
    p.add_argument('--only', default='')
    args = p.parse_args()
    only = set(filter(None, args.only.split(',')))
    (args.root / 'structures/xtb').mkdir(exist_ok=True)
    for s in load_species(args.root):
        if only and s['name'] not in only:
            continue
        shapes = read(args.root / f"structures/pool/{s['name']}.xyz", index=f':{args.top}')
        path = args.root / f"outputs/xtb/{s['name']}.rank.json"
        done = json.loads(path.read_text()) if path.exists() else {}
        for k, a in enumerate(shapes):
            if str(k) not in done:
                mf = make_mf(a, s['charge'], s['multiplicity'], BASIS['svp'], args.memory, quick=True)
                mf.kernel()
                assert mf.converged, (s['name'], k)
                done[str(k)] = mf.e_tot
                write_json(path, done)
        order = sorted(done, key=done.get)
        print(s['name'], [(k, round((done[k] - done[order[0]]) * HARTREE_KCAL, 1)) for k in order], flush=True)
        write(args.root / f"structures/xtb/{s['name']}.xyz", [shapes[int(k)] for k in order[:args.keep]],
              format='extxyz', columns=['symbols', 'positions'])


if __name__ == '__main__':
    main()
