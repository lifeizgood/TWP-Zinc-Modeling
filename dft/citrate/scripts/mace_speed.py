"""MACE-POLAR-1 test, step 4: time per energy-and-forces step on this Mac, for periodic boxes cut from a Model 3 citrate box.

  python mace_speed.py --model FILE --device mps --sides 16 20 25 31 full
Run it with nothing else running. Writes ../mace_test/speed_<device>.json. Boxes smaller than full are cut out with whole waters, so their
edges are unphysical: they are for timing only. No simulation is run. 32-bit numbers, as the makers advise for simulations.
"""
import argparse
import json
import resource
import time

import numpy as np
import torch
from ase import Atoms

import citrate_binding as C
from mace_energy import OUT, calculator


def full_box():
    import re
    snap = sorted((C.ROOT / 'outputs/tip3p_1/snapshots').glob('*.npz'))[-1]
    z = np.load(snap)
    text = (C.ROOT / 'inputs/tip3p/system.prmtop').read_text()
    num = [int(v) for v in re.search(r'%FLAG ATOMIC_NUMBER\s+%FORMAT\(\S+\)\s+([\d\s]+)', text).group(1).split()]
    return np.array(num), np.array(z['x'][69], float) * 10, np.diag(z['b'][69]) * 10


def cut(num, x, b, side):
    zn = int(np.where(num == 30)[0][0])
    solute = [i for i in range(len(num)) if i <= 18]                    # citrate and zinc come first
    w = np.arange(19, len(num)).reshape(-1, 3)
    assert zn in solute and (num[w] == [8, 1, 1]).all()
    v = x - x[zn]
    v[solute] -= b * np.round((v[solute] - v[solute[0]]) / b)
    v -= v[solute].mean(0)
    v[w] -= (b * np.round(v[w[:, 0]] / b))[:, None]
    if side == 'full':
        return Atoms(num, v, cell=b, pbc=True)
    keep = np.r_[solute, w[(np.abs(v[w[:, 0]]) < float(side) / 2).all(1)].ravel()]
    return Atoms(num[keep], v[keep], cell=[float(side)] * 3, pbc=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--model', required=True)
    p.add_argument('--device', choices=('cpu', 'mps'), required=True)
    p.add_argument('--sides', nargs='+', default=['16', '20', '25', '31', 'full'])
    p.add_argument('--repeats', type=int, default=3)
    p.add_argument('--threads', type=int, default=6)
    a = p.parse_args()
    torch.set_num_threads(a.threads)
    if a.device == 'mps':                                               # this one step does not run on the Apple graphics chip
        inv = torch.linalg.inv_ex
        torch.linalg.inv_ex = lambda m, **k: tuple(t.to(m.device) for t in inv(m.contiguous().cpu(), **k))
    calc = calculator(a.model, a.device, 'float32')
    box, res = full_box(), []
    for side in a.sides:
        m = cut(*box, side)
        m.info.update(charge=-1, spin=1, external_field=[0.0, 0.0, 0.0])
        m.calc = calc
        times = []
        try:
            for i in range(a.repeats + 1):                              # the first one includes setup and is not counted
                t = time.time()
                f = m.get_forces()
                times.append(time.time() - t)
                m.rattle(1e-3, seed=i)
        except RuntimeError as e:
            print(side, len(m), 'stopped:', str(e)[:200], flush=True)
            res.append({'side_angstrom': side, 'atoms': len(m), 'failed': str(e)[:200]})
            break
        s = float(np.median(times[1:]))
        gb = torch.mps.driver_allocated_memory() / 1e9 if a.device == 'mps' else resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9
        res.append({'side_angstrom': side, 'atoms': len(m), 'seconds_per_step': round(s, 3), 'all_seconds': [round(v, 2) for v in times],
                    'ps_per_day_at_1fs': round(86.4 / s, 2), 'memory_gb': round(gb, 1), 'finite': bool(np.isfinite(f).all())})
        print(res[-1], flush=True)
        (OUT / f'speed_{a.device}.json').write_text(json.dumps(res, indent=1) + '\n')


if __name__ == '__main__':
    main()
