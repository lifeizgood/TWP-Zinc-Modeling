"""Is the A1 error coming from something other than the water model?

1. Diffuse functions: PBE0-D3(BJ)/IEF-PCM with def2-TZVPD instead of def2-TZVP.
2. The functional: gas-phase A1 energy with PBE0-D3(BJ), wB97M-V and MP2, all def2-TZVPD.
The shapes are the acetate study's def2-SVP ones. Finished energies are kept in
results/method_checks.json, so a stopped run resumes. About one hour on 4 cores.
"""
import json
import os

os.environ.setdefault('OMP_NUM_THREADS', '4')

from ase.io import read
from pyscf import gto, scf
from pyscf.mp.dfmp2_native import DFMP2

from common import HARTREE_KCAL, parser
from run_dft import make_mf, write_json

# species: (charge, coefficient in A1, frozen core orbitals)
A1 = {'h2o__c1': (0, 2, 1), 'acetate__c1': (-1, -1, 4), 'zn_w6__c1': (2, -1, 11), 'zn_ac1_w4__c2': (1, 1, 13)}


def gas_energy(atoms, charge, method, frozen):
    mol = gto.M(atom=list(zip(atoms.get_chemical_symbols(), atoms.positions)), basis='def2-tzvpd',
                charge=charge, verbose=0, max_memory=8000)
    if method == 'mp2':
        mf = scf.RHF(mol).density_fit(auxbasis='def2-universal-jkfit').run()
        pt = DFMP2(mf, frozen=frozen, auxbasis='def2-tzvppd-ri')
        pt.kernel()
        return mf.e_tot + pt.e_corr
    mf = mol.RKS(xc=method).density_fit(auxbasis='def2-universal-jkfit')
    mf.grids.level = 3
    if method == 'pbe0':
        mf.disp = 'd3bj'
    mf.kernel()
    assert mf.converged
    return mf.e_tot


def main():
    root = parser(__doc__).parse_args().root
    path = root / 'results/method_checks.json'
    out = json.loads(path.read_text()) if path.exists() else {'gas_def2_tzvpd': {}, 'pcm_pbe0_diffuse': {}}

    def total(energy):
        return HARTREE_KCAL * sum(n * energy(t) for t, (_, n, _) in A1.items())
    shapes = {t: read(root / f'structures/dft_svp/{t}.xyz') for t in A1}
    for t, (q, _, _) in A1.items():
        if f'def2-tzvpd {t}' not in out['pcm_pbe0_diffuse']:
            mf = make_mf(shapes[t], q, 1, 'def2-tzvpd', 8000)
            mf.kernel()
            out['pcm_pbe0_diffuse'][f'def2-tzvpd {t}'] = mf.e_tot
            write_json(path, out)
    tz = total(lambda t: json.loads((root / f'outputs/tzvp/{t}.json').read_text())['sp']['energy'])
    td = total(lambda t: out['pcm_pbe0_diffuse'][f'def2-tzvpd {t}'])
    print(f'A1 electronic energy in implicit water: def2-TZVP {tz:.2f}, with diffuse functions {td:.2f}')
    for m in ('pbe0', 'wb97m_v', 'mp2'):
        for t, (q, _, frozen) in A1.items():
            if f'{m} {t}' not in out['gas_def2_tzvpd']:
                out['gas_def2_tzvpd'][f'{m} {t}'] = gas_energy(shapes[t], q, m, frozen)
                write_json(path, out)
        print(f"A1 gas-phase energy, {m}: {total(lambda t: out['gas_def2_tzvpd'][f'{m} {t}']):.2f}")


if __name__ == '__main__':
    main()
