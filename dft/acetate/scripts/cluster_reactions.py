"""Free energies of the cluster-continuum reactions, next to experiment.

A1: Zn(H2O)n + L(H2O)m -> ZnL(H2O)n + (H2O)m, and A2 the same way for a second ligand.
G = E(def2-TZVP, chosen outer solvent) + G_corr(GFN2-xTB frequencies) + 1.89 (1 atm -> 1 M);
the water cluster product adds RT ln(55.5 / m), its concentration in liquid water.

The xtb frequencies are taken after relaxing the DFT shape with xtb. Writes
outputs/xtb/<tag>.freq.json and results/reactions_<source>.json.
"""
import json
import math
import multiprocessing as mp
import os

os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np
from ase.io import read
from ase.optimize import LBFGS

from common import HARTREE_KCAL, R_KCAL, T, load_species, parser
from run_dft import ANG, EV, normal_modes, write_json
from run_xtb import calc
from thermo import gibbs_correction

RT = R_KCAL * T


def xtb_thermal(job):
    """Finite-difference xtb Hessian; imaginary modes are followed downhill first."""
    path, xyz, charge = job
    ref = read(xyz)
    ref.info.clear()
    if path.exists():
        old = json.loads(path.read_text())
        if np.allclose(old['dft_positions'], ref.positions, atol=1e-6):
            return
    a = ref.copy()
    a.calc = calc(charge)
    n, h = len(a), .005
    for attempt in range(8):
        LBFGS(a, logfile=None, maxstep=.05).run(fmax=.001, steps=3000)
        x0, hess = a.positions.copy(), np.zeros((3 * n, 3 * n))
        for i in range(3 * n):
            g = []
            for s in (1, -1):
                x = x0.copy()
                x.flat[i] += s * h
                a.positions = x
                g.append(-a.get_forces().ravel())
            hess[i] = (g[0] - g[1]) / (2 * h)
        a.positions = x0
        freq, modes = normal_modes(a, (hess + hess.T) / 2 * ANG**2 / EV)
        if freq[0] > 0:
            break
        d = modes[:, 0].reshape(-1, 3)
        a.positions = x0 + d / np.linalg.norm(d, axis=1).max() * .1 * (attempt + 1)
    moved = a.positions - ref.positions
    o = a.numbers == 8
    write_json(path, {'frequencies_cm': [round(float(f), 2) for f in freq], 'positions': a.positions.tolist(),
                      'dft_positions': ref.positions.tolist(),
                      'oxygen_shift_from_dft': float(np.sqrt((moved[o]**2).sum(1).mean()))})


def analyse(root, source='sp', key='ac'):
    plan = json.loads((root / 'inputs/microsolvation.json').read_text())['species']
    exp = json.loads((root.parents[1] / 'inputs/experiment.json').read_text())[key]
    info = {s['name']: s for s in load_species(root)}
    G = {}
    for s in plan:
        for f in sorted((root / 'outputs/tzvp').glob(f"{s['name']}__c*.json")):
            d, fr = json.loads(f.read_text()), root / f'outputs/xtb/{f.stem}.freq.json'
            if source not in d or not fr.exists():
                continue
            q = json.loads(fr.read_text())
            assert q['frequencies_cm'][0] > 0, f'{f.stem}: imaginary xtb mode'
            a = read(root / f'structures/dft_svp/{f.stem}.xyz')
            a.positions = q['positions']
            e = d[source]['energy'] * HARTREE_KCAL
            th = gibbs_correction(a, q['frequencies_cm'])['G_corr']
            G[f.stem] = {'E': e, 'thermal': th, 'G': e + th, 'ligands': len(s['ligands']), 'metal': s['metal'],
                         'waters': s['waters'], 'charge': info[s['name']]['charge'],
                         'formula': a.get_chemical_formula(),
                         'coordination': json.loads((root / f'outputs/svp/{f.stem}.json').read_text())['coordination']}

    def group(metal, n):
        return sorted((t for t in G if G[t]['metal'] == metal and G[t]['ligands'] == n), key=lambda t: G[t]['G'])
    water, lig = group(False, 0)[0], group(False, 1)[0]
    m = G[water]['waters']
    assert m == G[lig]['waters']
    w_term = RT * math.log(55.5 / m)
    out = {'source': source, 'species': G, 'steps': [], 'water_cluster_term': w_term}
    prev = group(True, 0)[0]
    for n, logk in enumerate(exp['logK_steps'], 1):
        tags = group(True, n)
        if not tags:
            break
        assert G[tags[0]]['waters'] == G[prev]['waters']
        assert G[tags[0]]['charge'] + G[water]['charge'] == G[prev]['charge'] + G[lig]['charge']
        meas = -RT * math.log(10) * logk

        def delta(k, t):
            return G[t][k] + G[water][k] - G[prev][k] - G[lig][k]
        rows = [{'tag': t, 'dE': delta('E', t), 'thermal': delta('thermal', t), 'dG': delta('G', t) + w_term,
                 'coordination': G[t]['coordination']} for t in tags]
        out['steps'].append({'label': f'A{n}', 'left': [prev, lig], 'right': [tags[0], water], 'dG': rows[0]['dG'],
                             'measured': meas, 'error': rows[0]['dG'] - meas, 'shapes': rows})
        prev = tags[0]
    return out


def main():
    p = parser(__doc__)
    p.add_argument('--source', default='sp', choices=['sp', 'sp_smd'])
    args = p.parse_args()
    info = {s['name']: s for s in load_species(args.root)}
    jobs = [(args.root / f'outputs/xtb/{f.stem}.freq.json', f, info[f.stem.split('__')[0]]['charge'])
            for f in sorted((args.root / 'structures/dft_svp').glob('*.xyz'))]
    with mp.Pool(4) as pool:
        pool.map(xtb_thermal, jobs, chunksize=1)
    res = analyse(args.root, args.source)
    (args.root / 'results').mkdir(exist_ok=True)
    write_json(args.root / f'results/reactions_{args.source}.json', res)
    for s in res['steps']:
        print(f"{s['label']}: {s['dG']:+.2f}  measured {s['measured']:+.2f}  error {s['error']:+.2f}")
        for r in s['shapes']:
            c = r['coordination']
            print(f"   {r['tag']:26s} dE {r['dE']:+7.2f} thermal {r['thermal']:+6.2f} dG {r['dG']:+7.2f} "
                  f"bound O {c['cn']} acetate O {c['modes']}")


if __name__ == '__main__':
    main()
