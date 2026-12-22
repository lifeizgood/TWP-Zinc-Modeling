"""Compare fast_pcm with unpatched PySCF (energy, gradient, Hessian).

Each side runs in its own process because fast_pcm patches PySCF on import.
"""
import subprocess
import sys
import tempfile

import numpy as np

GEOM = 'O 0 0 0; H 0.96 0 0.1; H -0.24 0.93 0; Zn 0.4 -1.0 1.75'


def run(fast, out):
    if fast:
        import fast_pcm  # noqa: F401
    from pyscf import gto
    mol = gto.M(atom=GEOM, basis='def2-svp', charge=2, verbose=0)
    mf = mol.RKS(xc='pbe0', disp='d3bj').density_fit(auxbasis='def2-universal-jkfit').PCM()
    mf.with_solvent.method = 'IEF-PCM'
    mf.with_solvent.eps = 78.3553
    mf.grids.level = 1
    mf.conv_tol = 1e-11
    mf.kernel()
    np.savez(out, e=mf.e_tot, g=mf.nuc_grad_method().kernel(), h=mf.Hessian().kernel())


if __name__ == '__main__':
    if len(sys.argv) > 1:
        run(sys.argv[1] == 'fast', sys.argv[2])
        sys.exit()
    with tempfile.TemporaryDirectory() as tmp:
        for kind in ('stock', 'fast'):
            subprocess.run([sys.executable, __file__, kind, f'{tmp}/{kind}.npz'], check=True)
        a, b = np.load(f'{tmp}/stock.npz'), np.load(f'{tmp}/fast.npz')
        diffs = {k: float(abs(a[k] - b[k]).max()) for k in 'egh'}
    print('largest difference (a.u.):', diffs)
    assert diffs['e'] < 1e-8 and diffs['g'] < 1e-6 and diffs['h'] < 1e-5
    print('PASS')
