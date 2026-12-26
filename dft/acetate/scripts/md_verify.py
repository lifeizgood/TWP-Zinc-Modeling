"""Does this computer reproduce the first computer's numbers? Run before continuing model 3.

  python md_verify.py                      simulation environment, about 3 minutes
  python md_verify.py --platform OpenCL    also reports the graphics chip's energies
  python md_verify.py --dft                PySCF environment, a finished DFT energy, about 2 minutes
Limit for a pass: 0.01 kcal/mol. A sampled binding energy is random and cannot repeat to that,
so only calculations without randomness are compared. --write stores new expected values.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
BENCH = HERE / 'models/explicit_md/benchmark'
LIMIT = .01


def start_energies(platform):
    """Energy (kcal/mol) of one saved shape per water model, steering included."""
    from openmm import unit as u

    import md_binding as M
    out = {}
    for water in ('tip3p', 'spce', 'opc'):
        z = np.load(BENCH / f'{water}_start.npz')
        sim, _ = M.build(BENCH.parent / 'inputs' / water, 1, platform)
        M.set_window(sim.context, M.windows()[z['window'][0]])
        M.put(sim.context, (z['x'][0], z['v'][0], z['b'][0]))
        out[f'{water} start energy'] = sim.context.getState(energy=True).getPotentialEnergy().value_in_unit(u.kilocalorie_per_mole)
    return out


def reanalysis():
    """The finished 1 ns TIP3P binding energy, recomputed from its saved traces."""
    import md_binding as M
    x = [np.array(s) for s in json.loads((BENCH / 'tip3p_1ns_traces.json').read_text())['x']]
    return {'tip3p 1 ns binding energy': M.free_energy([s[len(s) // 5:].reshape(-1, 2) for s in x], M.EPS['tip3p'])['dG']}


def dft():
    """(H2O)8, PBE0-D3(BJ)/def2-TZVP with IEF-PCM, as in model 1."""
    from ase.io import read

    from run_dft import BASIS, make_mf
    root = HERE / 'models/cluster_continuum'
    mf = make_mf(read(root / 'structures/dft_svp/w8__c1.xyz'), 0, 1, BASIS['tzvp'], 9000)
    mf.kernel()
    old = json.loads((root / 'outputs/tzvp/w8__c1.json').read_text())['sp']['energy']
    return {'(H2O)8 DFT energy': mf.e_tot * 627.5095}, {'(H2O)8 DFT energy': old * 627.5095}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--platform', help='also report this platform, against the same expected values')
    p.add_argument('--dft', action='store_true')
    p.add_argument('--write', action='store_true', help=argparse.SUPPRESS)
    args = p.parse_args()
    store = BENCH / 'expected.json'
    if args.dft:
        got, want = dft()
    else:
        got = {**start_energies('Reference'), **reanalysis()}
        if args.write:
            store.write_text(json.dumps(got, indent=1) + '\n')
        want = json.loads(store.read_text())
    if args.platform:
        for k, v in start_energies(args.platform).items():
            got[f'{k} on {args.platform}'], want[f'{k} on {args.platform}'] = v, want[k]
    bad = 0
    for k in got:
        d = got[k] - want[k]
        bad += abs(d) > LIMIT
        print(f"{'PASS' if abs(d) <= LIMIT else 'FAIL'}  {k}: {got[k]:.4f}, expected {want[k]:.4f}, difference {d:+.4f} kcal/mol")
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
