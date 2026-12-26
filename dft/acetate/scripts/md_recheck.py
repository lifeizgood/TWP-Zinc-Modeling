"""Final recheck: energies of saved snapshots recomputed on the CPU, and what they do to the binding energy.

  python md_recheck.py --root ../models/explicit_md --water tip3p [--times 8]
Uses snapshots of all 44 windows at evenly spaced times after the dropped 20%. Each snapshot's weight in the
unbiased (MBAR) average is multiplied by exp(-(E_CPU - E_graphics) / RT): the binding energy that the same shapes
would give if every energy came from the CPU. Also done with double precision (Reference).
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

import md_binding as M


def energies(folder, platform, snaps):
    from openmm import unit as u
    sim, bias = M.build(folder, 1, platform)
    e, rn = [], []
    for x, b in snaps:
        for i, w in enumerate(M.windows()):
            sim.context.setPeriodicBoxVectors(*b[i])
            sim.context.setPositions(x[i])
            M.set_window(sim.context, w)
            e.append(sim.context.getState(energy=True).getPotentialEnergy().value_in_unit(u.kilocalorie_per_mole))
            r, n = bias.getCollectiveVariableValues(sim.context)
            rn.append((r * 10, n))
    return np.array(e), np.array(rn)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--water', required=True, choices=['tip3p', 'spce', 'opc'])
    p.add_argument('--times', type=int, default=8)
    a = p.parse_args()
    folder = a.root.resolve() / 'inputs' / a.water
    files = sorted((a.root / f'outputs/{a.water}/snapshots').glob('*.npz'))
    last = int(files[-1].stem)
    files = [f for f in files if int(f.stem) > .2 * last]
    files = [files[i] for i in np.unique(np.linspace(0, len(files) - 1, a.times).round().astype(int))]
    snaps = [(z['x'], z['b']) for z in map(np.load, files)]
    e, rn = {}, None
    for q in ('OpenCL', 'CPU', 'Reference'):
        e[q], rn = energies(folder, q, snaps)
    # unbiased weight of each snapshot from its own MBAR solution
    nt = len(snaps)
    x, w = M.mbar([rn.reshape(nt, 44, 2)[:, i] for i in range(44)])
    order = np.array([t * 44 + i for i in range(44) for t in range(nt)])
    assert np.allclose(x, rn[order])
    r, lw = x[:, 0], np.log(np.maximum(w, 1e-300))
    near, far = r < 6.5, (r > 9.) & (r < 11.5)
    out = {'water': a.water, 'snapshots': len(r), 'sweeps': [int(f.stem) for f in files]}
    for q in ('CPU', 'Reference'):
        d = (e[q] - e['OpenCL'])[order]
        s = [-M.RT * (logsumexp(lw[k] - d[k] / M.RT) - logsumexp(lw[k])) for k in (near, far)]
        se = (d[near].var(ddof=1) / near.sum() + d[far].var(ddof=1) / far.sum())**.5
        out[f'{q} minus graphics chip'] = {
            'mean': float(d.mean()), 'largest': float(d[np.abs(d).argmax()]), 'change in binding energy': float(s[0] - s[1]),
            'plain bound minus free difference': float(d[near].mean() - d[far].mean()), 'its standard error': float(se)}
    out['energies'] = {k: v.round(5).tolist() for k, v in e.items()}
    (a.root / f'results/{a.water}_recheck.json').write_text(json.dumps(out) + '\n')
    print(json.dumps({k: v for k, v in out.items() if k != 'energies'}, indent=1))


if __name__ == '__main__':
    main()
