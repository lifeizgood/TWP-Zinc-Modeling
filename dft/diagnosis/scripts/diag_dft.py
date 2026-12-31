"""Stage 2, step 2: DFT energy of each saved shape, with the other waters as point charges. From ../../citrate/scripts/grip_dft.py.

  python diag_dft.py --method pbe0 --jobs 3 --threads 6            all shapes; finished ones are skipped, so it resumes
  python diag_dft.py --method wb97m-v --only mepy_contact_00            one shape
Writes ../energies_<method>/<shape>.json. The energy includes the attraction to the point charges.
"""
import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

OUT = Path(os.environ.get('DIAG_OUT', Path(__file__).resolve().parents[1]))       # the distance curves use ../curves
METHODS = {'pbe0': ('pbe0', 'd3bj', 'def2-tzvp'), 'wb97m-v': ('wb97m-v', None, 'def2-tzvp'),
           'wb97m-v-large': ('wb97m-v', None, 'def2-tzvpd')}


def one(name, method, threads, memory):
    import numpy as np
    from pyscf import gto, lib, qmmm
    lib.num_threads(threads)
    xc, disp, basis = METHODS[method]
    z = np.load(OUT / f'shapes/{name}.npz')
    t = time.time()
    mol = gto.M(atom=[(str(s), x) for s, x in zip(z['symbols'], z['x'])], basis=basis, charge=int(z['charge']), spin=0, verbose=0, max_memory=memory)
    mf = mol.RKS(xc=xc).density_fit(auxbasis='def2-universal-jkfit')
    if disp:
        mf.disp = disp
    mf = qmmm.mm_charge(mf, z['env_x'], z['env_q'])
    mf.grids.level = 3
    mf.nlcgrids.level = 1               # grid for the dispersion part of wB97M-V only
    mf.conv_tol = 1e-8
    e = mf.kernel()
    if not mf.converged:
        mf = mf.newton()
        e = mf.kernel()
    r = {'shape': name, 'method': f'{xc}{"-" + disp if disp else ""}/{basis}', 'energy_hartree': float(e), 'converged': bool(mf.converged),
         'seconds': round(time.time() - t), 'basis_functions': int(mol.nao)}
    assert mf.converged, name
    d = OUT / f'energies_{method}'
    d.mkdir(exist_ok=True)
    (d / f'{name}.json').write_text(json.dumps(r) + '\n')
    print(time.strftime('%H:%M'), r, flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--method', choices=METHODS, required=True)
    p.add_argument('--only', nargs='*')
    p.add_argument('--big', action='store_true', help='the clusters with 18 waters')
    p.add_argument('--first', type=int, default=99, help='only the first shapes of each state')
    p.add_argument('--jobs', type=int, default=3)
    p.add_argument('--threads', type=int, default=6)
    p.add_argument('--memory', type=int, default=9000)
    p.add_argument('--child')
    a = p.parse_args()
    if a.child:
        return one(a.child, a.method, a.threads, a.memory)
    names = a.only or sorted((f.stem for f in (OUT / 'shapes').glob('*.npz') if f.stem.endswith('_big') == a.big), key=lambda s: (s.split('_')[2], s))
    names = [n for n in names if int(n.split('_')[2]) < a.first]
    todo = [n for n in names if not (OUT / f'energies_{a.method}/{n}.json').exists()]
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
