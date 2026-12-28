"""MACE-POLAR-1 test, step 2: the model's energy of each saved shape, without the surrounding waters. Plan: ../mace_test/PLAN.md.

  python mace_energy.py --model /path/to/MACE-POLAR-1-M.model [--threads 2]
Checks the setup first (rotated shape, forces against energy differences), then writes ../mace_test/model_energies.json.
The model file is under an academic, non-commercial licence and is not in this repository.
"""
import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import torch
from ase import Atoms
from ase.units import Hartree

ROOT = Path(__file__).resolve().parents[1]
SHAPES, OUT = ROOT / 'grip_check/shapes', ROOT / 'mace_test'
SHA256 = 'fab8b8713c832f31a2a853aaa22fd638be8a369cbf5095e6b3e982a18d10e93a'      # polar-1-m, from the official release page


def calculator(path, device='cpu', dtype='float64', **kw):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest() == SHA256, 'not the released polar-1-m file'
    from mace.calculators import mace_polar
    return mace_polar(model=str(path), device=device, default_dtype=dtype, **kw)


def load(name):
    z = np.load(SHAPES / f'{name}.npz')
    a = Atoms([str(s) for s in z['symbols']], z['x'], pbc=False)
    a.info.update(charge=-1, spin=1, external_field=[0.0, 0.0, 0.0])           # spin = multiplicity: 1 means no unpaired electrons
    return a


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--model', required=True)
    p.add_argument('--threads', type=int, default=2)
    a = p.parse_args()
    torch.set_num_threads(a.threads)
    calc = calculator(a.model)
    names = sorted(f.stem for f in SHAPES.glob('*.npz'))

    m = load(names[0])
    m.calc = calc
    e0, f0 = m.get_potential_energy(), m.get_forces()
    q, _ = np.linalg.qr(np.random.default_rng(1).normal(size=(3, 3)))
    r = m.copy()
    r.info, r.calc = dict(m.info), calc
    r.positions = m.positions @ (q * np.sign(np.linalg.det(q))).T + 5
    turned = r.get_potential_energy() - e0
    zn, h, num = list(m.symbols).index('Zn'), 1e-3, []
    for k in range(3):
        e = []
        for s in (h, -h):
            b = m.copy()
            b.info, b.calc = dict(m.info), calc
            b.positions[zn, k] += s
            e.append(b.get_potential_energy())
        num.append(-(e[0] - e[1]) / (2 * h))
    checks = {'energy_change_when_rotated_ev': float(turned), 'largest_zinc_force_error_ev_per_a': float(np.abs(np.array(num) - f0[zn]).max())}
    print(checks, flush=True)
    assert abs(turned) < 1e-3 and checks['largest_zinc_force_error_ev_per_a'] < 1e-2

    energies, t = {}, time.time()
    for n in names:
        m = load(n)
        m.calc = calc
        energies[n] = float(m.get_potential_energy() / Hartree)
    print(f'{len(energies)} shapes in {time.time() - t:.0f} s')
    (OUT / 'model_energies.json').write_text(json.dumps({'model': 'MACE-POLAR-1-M', 'sha256': SHA256, 'checks': checks, 'energy_hartree': energies}, indent=1) + '\n')


if __name__ == '__main__':
    main()
