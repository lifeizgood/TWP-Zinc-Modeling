"""Time one real exchange sweep of model 3 (md_binding.py) on this computer.

It runs md_binding.sample unchanged: 44 windows, 5 ps each, one simulation per process,
from saved starting shapes. Nothing is written into the study folders.
  python md_benchmark.py                                  CPU, one process per core
  python md_benchmark.py --processes 8                    choose the number of processes
  python md_benchmark.py --platform OpenCL --processes 1  graphics chip
  python md_benchmark.py --water opc                      the larger, four-site water model
The energy line must agree between computers and platforms to about 5 kJ/mol.
"""
import argparse
import json
import multiprocessing as mp
import os
import platform as host
import time
from pathlib import Path

import numpy as np

import md_binding as M

ROOT = Path(__file__).resolve().parents[1] / 'models/explicit_md'


def simulation(water, name, threads, precision):
    import openmm as mm
    from openmm import app
    sim, bias = M.build(ROOT / 'inputs' / water, threads)
    if name != 'CPU':       # same system and integrator settings, other platform
        prop = {'Precision': precision} if name in ('OpenCL', 'CUDA', 'HIP', 'Metal') else {}
        sim = app.Simulation(sim.topology, sim.system, mm.LangevinMiddleIntegrator(M.T, 1., .004),
                             mm.Platform.getPlatformByName(name), prop)
        bias = next(f for f in sim.system.getForces() if isinstance(f, mm.CustomCVForce))
    return sim, bias


def start(water, name, threads, precision, barrier):
    M.SIM = simulation(water, name, threads, precision)
    z = np.load(ROOT / f'benchmark/{water}_start.npz')
    M.put(M.SIM[0].context, (z['x'][0], z['v'][0], z['b'][0]))
    M.SIM[0].step(100)      # finish any one-time set-up before the clock starts
    barrier.wait()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--water', choices=['tip3p', 'spce', 'opc'], default='tip3p')
    p.add_argument('--platform', default='CPU')
    p.add_argument('--precision', default='single', choices=['single', 'mixed'], help='graphics chips only')
    p.add_argument('--processes', type=int, default=os.cpu_count())
    p.add_argument('--threads', type=int, default=1, help='CPU threads per process; the real run uses 1')
    p.add_argument('--windows', type=int, default=44, help='44 is a full sweep; fewer only to try the script')
    args = p.parse_args()
    import openmm as mm
    from openmm import unit as u
    z = np.load(ROOT / f'benchmark/{args.water}_start.npz')
    w = z['window']
    sim, _ = simulation(args.water, args.platform, args.threads, args.precision)
    M.put(sim.context, (z['x'][0], z['v'][0], z['b'][0]))
    M.set_window(sim.context, M.windows()[w[0]])
    energy = sim.context.getState(energy=True).getPotentialEnergy().value_in_unit(u.kilojoule_per_mole)
    used = sim.context.getPlatform()
    props = {k: used.getPropertyValue(sim.context, k) for k in used.getPropertyNames() if k in ('Threads', 'DeviceName', 'Precision')}
    atoms = sim.system.getNumParticles()
    del sim
    ctx = mp.get_context('spawn')
    barrier = ctx.Barrier(args.processes + 1)
    jobs = [(int(w[i]), (z['x'][i], z['v'][i], z['b'][i])) for i in range(args.windows)]
    with ctx.Pool(args.processes, start, (args.water, args.platform, args.threads, args.precision, barrier)) as pool:
        barrier.wait()
        t = time.time()
        res = pool.map(M.sample, jobs, chunksize=1)
        t = time.time() - t
    ok = all(np.isfinite(c[0]).all() and np.isfinite(d).all() for d, c, _ in res)
    ns = args.windows * M.SWEEP * .004e-3
    print(json.dumps({'water': args.water, 'atoms': atoms, 'platform': args.platform, **props, 'processes': args.processes,
                      'openmm': mm.version.version, 'python': host.python_version(), 'machine': host.platform(),
                      'start_energy_kJ_mol': round(energy, 1), 'finite': ok, 'windows': args.windows, 'simulated_ns': round(ns, 4),
                      'seconds': round(t, 1), 'ns_per_day': round(ns / t * 86400, 1)}, indent=1))


if __name__ == '__main__':
    main()
