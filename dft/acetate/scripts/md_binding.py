"""Binding free energy of Zn2+ and acetate from explicit-water umbrella sampling (OpenMM).

Coordinate: distance r between zinc and the carboxylate carbon. Neighbouring windows swap
places by Hamiltonian replica exchange. All windows are combined with WHAM into the
probability p(r), and with the volume element already inside p(r):
  K = c0 * integral_0^R p(r) dr / [p(r)/(4 pi r^2)]_plateau,  dG = -RT ln K, c0 = 1 M
R is the end of the ion-pair region (every bound form counts, as in the measured constant).
  python md_binding.py --root ../models/explicit_md --water opc --ns 2      (resumes)
  python md_binding.py --root ../models/explicit_md --water opc --analyse
"""
import argparse
import json
import math
import multiprocessing as mp
import time
from pathlib import Path

import numpy as np

T, KJ = 298.15, 4.184
SWEEP = 1250                # steps of 4 fs (5 ps) between exchange attempts
RT = .0019872043 * T        # kcal/mol
EPS = {'tip3p': 94., 'spce': 71., 'opc': 78.4}     # dielectric constant of each water model near 298 K, rounded


def windows():
    """Centres (A) and force constants (kcal/mol/A^2, U = k/2 (r - r0)^2)."""
    r = np.r_[np.arange(2.3, 4.6, .15), np.arange(4.7, 7.1, .3), np.arange(7.2, 11.8, .5)]
    k = np.where(r < 4.6, 60., np.where(r < 7.2, 15., 6.))
    return r, k


def build(folder, threads):
    import openmm as mm
    from openmm import app, unit as u
    prm = app.AmberPrmtopFile(str(folder / 'system.prmtop'))
    crd = app.AmberInpcrdFile(str(folder / 'system.rst7'))
    prm.topology.setPeriodicBoxVectors(crd.boxVectors)
    atoms = list(prm.topology.atoms())
    zn = next(a.index for a in atoms if a.element is not None and a.element.symbol == 'Zn')
    c2 = next(a.index for a in atoms if a.residue.name == 'ACT' and a.name == 'C2')
    raw = prm._prmtop._raw_data
    n = int(raw['POINTERS'][1])
    ty = [int(x) - 1 for x in raw['ATOM_TYPE_INDEX']]
    nb = [int(x) - 1 for x in raw['NONBONDED_PARM_INDEX']]
    c4 = [float(x) for x in raw.pop('LENNARD_JONES_CCOEF')]     # handled by the cheap force below
    system = prm.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1 * u.nanometer, constraints=app.HBonds,
                              rigidWater=True, ewaldErrorTolerance=5e-4)
    f4 = mm.CustomNonbondedForce('-c4/r^4; c4=max(c1, c2)*step(0.5-m1*m2)')     # zinc with everything else, -C4/r^4
    f4.addPerParticleParameter('c')
    f4.addPerParticleParameter('m')
    for i in range(len(atoms)):
        v = 0. if i == zn else c4[nb[n * ty[zn] + ty[i]]] * KJ * 1e-4       # kcal A^4 -> kJ nm^4
        f4.addParticle([v, 1. if i == zn else 0.])
    nbf = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    for i in range(nbf.getNumExceptions()):
        a, b, *_ = nbf.getExceptionParameters(i)
        f4.addExclusion(a, b)
    f4.addInteractionGroup({zn}, set(range(len(atoms))) - {zn})
    f4.setNonbondedMethod(f4.CutoffPeriodic)
    f4.setCutoffDistance(1.)
    system.addForce(f4)
    bias = mm.CustomBondForce('0.5*kb*(r-r0)^2')
    bias.addGlobalParameter('kb', 0.)
    bias.addGlobalParameter('r0', .5)
    bias.addBond(zn, c2)
    bias.setUsesPeriodicBoundaryConditions(True)
    system.addForce(bias)
    system.addForce(mm.MonteCarloBarostat(1.01325, T, 50))
    integ = mm.LangevinMiddleIntegrator(T, 1., .004)
    sim = app.Simulation(prm.topology, system, integ, mm.Platform.getPlatformByName('CPU'), {'Threads': str(threads)})
    sim.context.setPeriodicBoxVectors(*crd.boxVectors)
    sim.context.setPositions(crd.positions)
    return sim, zn, c2


def set_window(ctx, r0, k):
    ctx.setParameter('r0', r0 / 10)
    ctx.setParameter('kb', k * KJ * 100)


def distance(state, a, b):
    from openmm import unit as u
    x = state.getPositions(asNumpy=True).value_in_unit(u.angstrom)
    box = np.diag(state.getPeriodicBoxVectors(asNumpy=True).value_in_unit(u.angstrom))
    d = x[a] - x[b]
    d -= box * np.round(d / box)
    return float(np.linalg.norm(d))


def start_worker(folder, seeds):
    """One single-thread simulation per process; faster than one simulation on several threads."""
    global SIM
    SIM = build(folder, 1)
    SIM[0].context.getIntegrator().setRandomNumberSeed(seeds.get())


def pull(job):
    """Starting shapes: move zinc from 5 A outwards or inwards, stopping in each window."""
    path, seed = job
    sim, *_ = SIM
    r0, k = windows()
    set_window(sim.context, 5., 6.)
    sim.minimizeEnergy(maxIterations=2000)
    sim.context.setVelocitiesToTemperature(T, seed)
    sim.step(50000)
    out = []
    for i in path:
        set_window(sim.context, r0[i], k[i])
        sim.step(5000)
        out.append((i, snap(sim.context)))
    return out


def sample(job):
    """5 ps in one window; returns a distance every 1 ps."""
    i, cfg = job
    sim, zn, c2 = SIM
    r0, k = windows()
    put(sim.context, cfg)
    set_window(sim.context, r0[i], k[i])
    d = []
    for _ in range(5):
        sim.step(SWEEP // 5)
        d.append(round(distance(sim.context.getState(positions=True), zn, c2), 4))
    return d, snap(sim.context)


def run(folder, ns, processes, seed=1):
    r0, k = windows()
    out = folder.parents[1] / 'outputs' / folder.name
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng()
    seeds = mp.Queue()
    for x in rng.integers(1, 2**31 - 1, processes):
        seeds.put(int(x))
    st, tr = out / 'states.npz', out / 'traces.json'
    ns_sweep = SWEEP * .004e-3
    with mp.Pool(processes, start_worker, (folder, seeds)) as pool:
        if tr.exists():
            rec, z = json.loads(tr.read_text()), np.load(st)
            assert int(z['n']) == len(rec['r'][0]), 'states and traces differ'
            cfg = [(z['x'][i], z['v'][i], z['b'][i]) for i in range(len(r0))]
        else:
            rec = {'r': [[] for _ in r0], 'swaps': [0] * (len(r0) - 1), 'tries': [0] * (len(r0) - 1)}
            first = int(np.argmin(abs(r0 - 5)))
            cfg = dict(sum(pool.map(pull, [(range(first, len(r0)), seed), (range(first - 1, -1, -1), seed + 1)], chunksize=1), []))
        n0, t0 = len(rec['r'][0]), time.time()
        while len(rec['r'][0]) * ns_sweep < ns:
            last = []
            res = pool.map(sample, [(i, cfg[i]) for i in range(len(r0))], chunksize=1)
            for i, (d, c) in enumerate(res):
                rec['r'][i].append(d)
                last.append(d[-1])
            cfg = [c for _, c in res]
            for i in range(len(rec['r'][0]) % 2, len(r0) - 1, 2):
                def u(w, d):
                    return .5 * k[w] * (d - r0[w])**2 / RT
                rec['tries'][i] += 1
                if math.log(rng.random()) < u(i, last[i]) + u(i + 1, last[i + 1]) - u(i, last[i + 1]) - u(i + 1, last[i]):
                    cfg[i], cfg[i + 1] = cfg[i + 1], cfg[i]
                    rec['swaps'][i] += 1
            m = len(rec['r'][0])
            if m % 5 == 0 or m * ns_sweep >= ns:      # traces and states are saved as a pair
                np.savez(out / 'tmp.npz', x=[c[0] for c in cfg], v=[c[1] for c in cfg], b=[c[2] for c in cfg], n=m)
                (out / 'tmp.json').write_text(json.dumps(rec))
                (out / 'tmp.npz').replace(st)
                (out / 'tmp.json').replace(tr)
                speed = (m - n0) * ns_sweep * len(r0) / (time.time() - t0) * 86400
                print(f'{time.strftime("%H:%M")} {folder.name} {m * ns_sweep:.3f} ns per window, {speed:.0f} ns/day total', flush=True)


def snap(ctx):
    from openmm import unit as u
    s = ctx.getState(positions=True, velocities=True)
    return (s.getPositions(asNumpy=True).value_in_unit(u.nanometer).astype('f4'),
            s.getVelocities(asNumpy=True).value_in_unit(u.nanometer / u.picosecond).astype('f4'),
            s.getPeriodicBoxVectors(asNumpy=True).value_in_unit(u.nanometer))


def put(ctx, c):
    ctx.setPeriodicBoxVectors(*c[2])
    ctx.setPositions(c[0])
    ctx.setVelocities(c[1])


def wham(samples, dr=.02):
    r0, k = windows()
    edges = np.arange(1.5, 13.5 + dr, dr)
    mid = (edges[1:] + edges[:-1]) / 2
    H = sum(np.histogram(s, edges)[0] for s in samples).astype(float)
    N = np.array([len(s) for s in samples], float)
    B = np.exp(-.5 * k[:, None] * (mid - r0[:, None])**2 / RT)
    f = np.zeros(len(r0))
    for _ in range(200000):
        p = H / (N * np.exp(f) @ B)
        new = -np.log(B @ p)
        new -= new[0]
        if abs(new - f).max() < 1e-7:
            break
        f = new
    return mid, p / dr


def free_energy(samples, eps, R=6.5, plateau=(9., 11.5)):
    r, p = wham(samples)
    dr = r[1] - r[0]
    far = (r > plateau[0]) & (r < plateau[1])
    bulk = p[far].sum() / (4 * np.pi * r[far]**2).sum()
    # ions still attract at the plateau: screened Coulomb with this water model's own dielectric constant
    w = 332.0637 * -2 / eps / r[far] / RT
    bulk_corr = p[far].sum() / (4 * np.pi * r[far]**2 * np.exp(-w)).sum()
    c0 = 6.02214e-4                       # 1 M in molecules per A^3
    K = p[r < R].sum() * dr * c0
    return {'dG': -RT * math.log(K / bulk_corr), 'dG_without_tail_correction': -RT * math.log(K / bulk),
            'r': r.tolist(), 'pmf': (-RT * np.log(np.maximum(p, 1e-300) / (4 * np.pi * r**2) / bulk_corr)).tolist()}


def analyse(folder, skip=.2, blocks=4):
    rec = json.loads((folder.parents[1] / 'outputs' / folder.name / 'traces.json').read_text())
    x = [np.array(s) for s in rec['r']]
    n = len(x[0])
    a = int(skip * n)
    eps = EPS[folder.name]
    full = free_energy([s[a:].ravel() for s in x], eps)
    cut = np.linspace(a, n, blocks + 1).astype(int)
    part = [free_energy([s[i:j].ravel() for s in x], eps)['dG'] for i, j in zip(cut[:-1], cut[1:])]
    full.update(blocks=part, standard_error=float(np.std(part, ddof=1) / blocks**.5), ns_per_window=n * .005,
                swap_rates=[round(s / max(t, 1), 2) for s, t in zip(rec['swaps'], rec['tries'])],
                by_cutoff={str(R): free_energy([s[a:].ravel() for s in x], eps, R)['dG'] for R in (4., 5.5, 6.5, 7.5)})
    return full


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--water', required=True, choices=['tip3p', 'spce', 'opc'])
    p.add_argument('--ns', type=float, default=2., help='per window')
    p.add_argument('--processes', type=int, default=4)
    p.add_argument('--analyse', action='store_true')
    args = p.parse_args()
    folder = args.root.resolve() / 'inputs' / args.water
    if not args.analyse:
        run(folder, args.ns, args.processes)
    res = analyse(folder)
    (args.root / 'results').mkdir(exist_ok=True)
    (args.root / f'results/{args.water}.json').write_text(json.dumps(res) + '\n')
    print({k: v for k, v in res.items() if k not in ('r', 'pmf')})


if __name__ == '__main__':
    main()
