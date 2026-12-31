"""Checks of the graphics chip for the citrate runs.

  python citrate_check.py energy --water tip3p --folders ../outputs/tip3p_1        saved shapes: processor and double precision
                                                                                   (Reference) minus graphics chip
  python citrate_check.py temperature --water tip3p                                100 ps in a bound and a far window
A constant shift cancels in a binding energy, so what counts is the shift in bound windows minus that in far ones.
"""
import argparse
import json
from pathlib import Path

import numpy as np

import citrate_binding as C


def energies(folder, platform, cfg):
    from openmm import unit as u
    sim, *_ = C.build(folder, platform, threads=8)
    w, out = C.windows(), []
    for i, x, b in cfg:
        C.set_window(sim.context, w[i])
        sim.context.setPeriodicBoxVectors(*b)
        sim.context.setPositions(x)
        out.append(sim.context.getState(energy=True).getPotentialEnergy().value_in_unit(u.kilocalorie_per_mole))
    return np.array(out)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('job', choices=['energy', 'temperature'])
    p.add_argument('--water', required=True)
    p.add_argument('--folders', type=Path, nargs='*', default=[])
    p.add_argument('--every', type=int, default=1, help='use every k-th saved set')
    p.add_argument('--start', type=Path, help='states.npz for the temperature job')
    p.add_argument('--out', type=Path)
    a = p.parse_args()
    folder, w = C.ROOT / 'inputs' / a.water, C.windows()
    far = np.array([v[0] > 9 for v in w])
    bound = w[:, 1] == 0
    if a.job == 'energy':
        cfg = []
        for f in a.folders:
            for s in sorted((f / 'snapshots').glob('*.npz'))[::a.every]:
                z = np.load(s)
                cfg += [(i, z['x'][i], z['b'][i]) for i in range(len(w))]
        k = np.array([c[0] for c in cfg])
        gpu = energies(folder, 'OpenCL', cfg)
        res = {'water': a.water, 'snapshots': len(cfg)}
        for name in ('CPU', 'Reference'):
            d = energies(folder, name, cfg) - gpu
            m = np.array([d[k == i].mean() for i in range(len(w))])
            res[name] = {'mean': d.mean(), 'largest': float(d[np.argmax(abs(d))]), 'bound_minus_far': d[bound[k]].mean() - d[far[k]].mean(),
                         'worst_bound_window_minus_far': float(max(abs(m[bound] - d[far[k]].mean()))), 'by_window': m.round(5).tolist()}
            print(name, {q: round(v, 5) for q, v in res[name].items() if q != 'by_window'}, flush=True)
    else:
        from openmm import unit as u
        z, res = np.load(a.start), {'water': a.water}
        for name in ('OpenCL', 'CPU'):
            sim, *_ = C.build(folder, name, threads=8)
            dof = 3 * sim.system.getNumParticles() - sim.system.getNumConstraints()
            for i in (6, len(w) - 1, int(np.argmax(w[:, 0]))):
                C.A.put(sim.context, (z['x'][i], z['v'][i], z['b'][i]))
                C.set_window(sim.context, w[i])
                sim.step(2500)
                t = []
                for _ in range(100 if name == 'OpenCL' else 20):
                    sim.step(250)
                    t.append((2 * sim.context.getState(energy=True).getKineticEnergy() / (dof * u.MOLAR_GAS_CONSTANT_R)).value_in_unit(u.kelvin))
                res[f'{name}, window {i}'] = [round(float(np.mean(t)), 2), round(float(np.std(t)), 2)]
        print(res)
    if a.out:
        a.out.write_text(json.dumps(res) + '\n')


if __name__ == '__main__':
    main()
