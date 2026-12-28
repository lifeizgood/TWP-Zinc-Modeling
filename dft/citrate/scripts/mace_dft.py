"""MACE-POLAR-1 test, step 1: DFT energy of each saved shape WITHOUT the surrounding waters. Plan: ../mace_test/PLAN.md.

  python mace_dft.py --method pbe0                    all 142 shapes; finished ones are skipped, so it resumes
  python mace_dft.py --method wb97m-v --first-check   the 36 shapes of the first grip check
Same settings as grip_dft.py, apart from the missing point charges. Writes ../mace_test/energies_<method>/<shape>.json.
"""
import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

from grip_dft import METHODS

ROOT = Path(__file__).resolve().parents[1]
SHAPES, OUT = ROOT / 'grip_check/shapes', ROOT / 'mace_test'


def one(name, method, threads, memory):
    import numpy as np
    from pyscf import gto, lib
    lib.num_threads(threads)
    xc, disp, basis = METHODS[method]
    z = np.load(SHAPES / f'{name}.npz')
    t = time.time()
    mol = gto.M(atom=[(str(s), x) for s, x in zip(z['symbols'], z['x'])], basis=basis, charge=-1, spin=0, verbose=0, max_memory=memory)
    mf = mol.RKS(xc=xc).density_fit(auxbasis='def2-universal-jkfit')
    if disp:
        mf.disp = disp
    mf.grids.level = 3
    mf.nlcgrids.level = 1
    mf.conv_tol = 1e-8
    e = mf.kernel()
    if not mf.converged:
        mf = mf.newton()
        e = mf.kernel()
    assert mf.converged, name
    r = {'shape': name, 'method': f'{xc}{"-" + disp if disp else ""}/{basis}', 'surroundings': False, 'energy_hartree': float(e),
         'converged': True, 'homo_lumo_gap_ev': round(float(mf.mo_energy[mf.mo_occ == 0].min() - mf.mo_energy[mf.mo_occ > 0].max()) * 27.2114, 2),
         'seconds': round(time.time() - t), 'basis_functions': int(mol.nao)}
    d = OUT / f'energies_{method}'
    d.mkdir(exist_ok=True)
    (d / f'{name}.json').write_text(json.dumps(r) + '\n')
    print(time.strftime('%H:%M'), r, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--method', choices=('pbe0', 'wb97m-v'), required=True)
    p.add_argument('--first-check', action='store_true', help='only shapes numbered 1 and 2')
    p.add_argument('--only', nargs='*')
    p.add_argument('--jobs', type=int, default=3)
    p.add_argument('--threads', type=int, default=6)
    p.add_argument('--memory', type=int, default=9000)
    p.add_argument('--child')
    a = p.parse_args()
    if a.child:
        return one(a.child, a.method, a.threads, a.memory)
    names = a.only or sorted((f.stem for f in SHAPES.glob('*.npz')), key=lambda s: (int(s.rsplit('_', 1)[1]), s[2:], s[0]))
    todo = [n for n in names if not (OUT / f'energies_{a.method}/{n}.json').exists() and not (a.first_check and int(n.rsplit('_', 1)[1]) > 2)]
    env = {**os.environ, **{v: str(a.threads) for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')}}
    running, bad = [], []
    while todo or running:
        while todo and len(running) < a.jobs:
            n = todo.pop(0)
            running.append((n, subprocess.Popen([sys.executable, __file__, '--method', a.method, '--threads', str(a.threads),
                                                 '--memory', str(a.memory), '--child', n], env=env)))
        time.sleep(1)
        bad += [n for n, q in running if q.poll() not in (None, 0)]
        running = [(n, q) for n, q in running if q.poll() is None]
    if bad:
        raise SystemExit(f'FAILED: {bad}')


if __name__ == '__main__':
    main()
