"""Binding free energy of Zn2+ and acetate from explicit-water umbrella sampling (OpenMM).

Two coordinates are steered:
  r   distance between zinc and the carboxylate carbon
  n   smooth count of water oxygens on zinc, sum of 1 / (1 + exp((d - 2.6 A) / 0.15 A));
      five bound waters give about 4.85 and six about 5.8
Binding swaps one water for acetate. Steering r alone gets stuck at that swap, so the
windows follow a path: bound, acetate pulled away with five waters held, sixth water let
in, then acetate taken out to 11.7 A. Neighbouring windows swap places by Hamiltonian
replica exchange. MBAR removes every bias, which gives the unbiased p(r) over all n:
  K = c0 * integral_0^R p(r) dr / [p(r) / (4 pi r^2)]_plateau,  dG = -RT ln K, c0 = 1 M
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
    """Rows r0 (A), kr (kcal/mol/A^2), n0, kn (kcal/mol): U = kr/2 (r - r0)^2 + kn/2 (n - n0)^2."""
    w = [(r, 40., 4.85, 0.) for r in np.arange(2.4, 3.3, .2)]                 # bound, water count free
    w += [(r, 200., 4.85, 150.) for r in np.arange(3.35, 4.3, .1)]           # acetate leaves, five waters: steep
    w += [(r, 60., 4.85, 150.) for r in (4.4, 4.55)]
    w += [(4.6, 60., n, 150.) for n in np.arange(4.96, 5.85, .11)]          # sixth water enters
    w += [(r, 15., 5.8, 0.) for r in np.arange(4.8, 7.0, .3)]
    w += [(r, 6., 5.8, 0.) for r in np.arange(7.2, 11.8, .5)]
    return np.array(w)


START = 5.1         # A, where the free ion pair is prepared


def build(folder, threads, platform='CPU', precision='single'):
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
    dist = mm.CustomBondForce('r')
    dist.addBond(zn, c2)
    count = mm.CustomBondForce('1/(1+exp((r-0.26)/0.015))')
    for a in atoms:
        if a.element is not None and a.element.symbol == 'O' and a.residue.name != 'ACT':
            count.addBond(zn, a.index)
    bias = mm.CustomCVForce('0.5*kr*(r-r0)^2 + 0.5*kn*(n-n0)^2')
    for name, cv in (('r', dist), ('n', count)):
        cv.setUsesPeriodicBoundaryConditions(True)
        bias.addCollectiveVariable(name, cv)
    for name in ('kr', 'r0', 'kn', 'n0'):
        bias.addGlobalParameter(name, 0.)
    system.addForce(bias)
    system.addForce(mm.MonteCarloBarostat(1.01325, T, 50))
    integ = mm.LangevinMiddleIntegrator(T, 1., .004)
    sim = app.Simulation(prm.topology, system, integ, mm.Platform.getPlatformByName(platform),
                         {'CPU': {'Threads': str(threads)}, 'Reference': {}}.get(platform, {'Precision': precision}))
    sim.context.setPeriodicBoxVectors(*crd.boxVectors)
    sim.context.setPositions(crd.positions)
    return sim, bias


def set_window(ctx, w):
    ctx.setParameter('r0', w[0] / 10)
    ctx.setParameter('kr', w[1] * KJ * 100)
    ctx.setParameter('n0', w[2])
    ctx.setParameter('kn', w[3] * KJ)


def start_worker(folder, seeds, platform='CPU', precision='single'):
    """One single-thread simulation per process; faster than one simulation on several threads."""
    global SIM
    SIM = build(folder, 1, platform, precision)
    SIM[0].context.getIntegrator().setRandomNumberSeed(seeds.get())


def pull(job):
    """Starting shapes: prepare the free ion pair with six waters, then move along the path."""
    path, seed = job
    sim, _ = SIM
    w = windows()
    set_window(sim.context, (START, 60., 5.8, 150.))
    sim.minimizeEnergy(maxIterations=2000)
    sim.context.setVelocitiesToTemperature(T, seed)
    sim.step(50000)
    out = []
    for i in path:
        set_window(sim.context, w[i])
        sim.step(5000)
        out.append((i, snap(sim.context)))
    return out


def sample(job):
    """5 ps in one window; returns r and n every 1 ps."""
    i, cfg = job
    sim, bias = SIM
    put(sim.context, cfg)
    set_window(sim.context, windows()[i])
    d = []
    for _ in range(5):
        sim.step(SWEEP // 5)
        r, n = bias.getCollectiveVariableValues(sim.context)
        d.append((round(r * 10, 4), round(n, 4)))
    return d, snap(sim.context)


def bias_energy(w, x):
    """In units of RT. w: windows (nw, 4), x: samples (ns, 2)."""
    w, x = np.atleast_2d(w), np.atleast_2d(x)
    return (.5 * w[:, 1, None] * (x[None, :, 0] - w[:, 0, None])**2 + .5 * w[:, 3, None] * (x[None, :, 1] - w[:, 2, None])**2) / RT


def run(folder, ns, processes, seed=1, platform='CPU', precision='single'):
    w = windows()
    out = folder.parents[1] / 'outputs' / folder.name
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng()
    seeds = mp.Queue()
    for x in rng.integers(1, 2**31 - 1, processes):
        seeds.put(int(x))
    st, tr = out / 'states.npz', out / 'traces.json'
    ns_sweep = SWEEP * .004e-3
    with mp.Pool(processes, start_worker, (folder, seeds, platform, precision)) as pool:
        if tr.exists():
            rec, z = json.loads(tr.read_text()), np.load(st)
            assert int(z['n']) == len(rec['x'][0]), 'states and traces differ'
            cfg = [(z['x'][i], z['v'][i], z['b'][i]) for i in range(len(w))]
        else:
            rec = {'x': [[] for _ in w], 'swaps': [0] * (len(w) - 1), 'tries': [0] * (len(w) - 1)}
            first = next(i for i, v in enumerate(w) if v[0] > START)
            cfg = dict(sum(pool.map(pull, [(range(first, len(w)), seed), (range(first - 1, -1, -1), seed + 1)], chunksize=1), []))
        n0, t0 = len(rec['x'][0]), time.time()
        while len(rec['x'][0]) * ns_sweep < ns:
            last = []
            res = pool.map(sample, [(i, cfg[i]) for i in range(len(w))], chunksize=1)
            for i, (d, c) in enumerate(res):
                rec['x'][i].append(d)
                last.append(d[-1])
            cfg = [c for _, c in res]
            u = bias_energy(w, last)
            for i in range(len(rec['x'][0]) % 2, len(w) - 1, 2):
                rec['tries'][i] += 1
                if math.log(rng.random()) < u[i, i] + u[i + 1, i + 1] - u[i, i + 1] - u[i + 1, i]:
                    cfg[i], cfg[i + 1] = cfg[i + 1], cfg[i]
                    rec['swaps'][i] += 1
            m = len(rec['x'][0])
            if m % 5 == 0 or m * ns_sweep >= ns:      # traces and states are saved as a pair
                np.savez(out / 'tmp.npz', x=[c[0] for c in cfg], v=[c[1] for c in cfg], b=[c[2] for c in cfg], n=m)
                (out / 'tmp.json').write_text(json.dumps(rec))
                (out / 'tmp.npz').replace(st)
                (out / 'tmp.json').replace(tr)
                speed = (m - n0) * ns_sweep * len(w) / (time.time() - t0) * 86400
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


def mbar(samples):
    """Unbiased weight of every sample. samples: one (ns, 2) array per window."""
    from scipy.optimize import minimize
    from scipy.special import logsumexp
    N = np.array([len(s) for s in samples], float)
    x = np.concatenate(samples)
    u = bias_energy(windows(), x)
    logn = np.log(N)

    def loss(f):                # convex; its minimum solves the MBAR equations
        q = logn[:, None] + f[:, None] - u
        d = logsumexp(q, 0)
        return (d.sum() - N @ f) / N.sum(), (np.exp(q - d).sum(1) - N) / N.sum()
    f = np.zeros(len(N))
    for _ in range(50):
        f = -logsumexp(-u - logsumexp(logn[:, None] + f[:, None] - u, 0), 1)
        f -= f[0]
    f = minimize(loss, f, jac=True, method='BFGS', options={'gtol': 1e-7, 'maxiter': 2000}).x
    lw = -logsumexp(logn[:, None] + f[:, None] - u, 0)
    return x, np.exp(lw - logsumexp(lw))


def free_energy(samples, eps, R=6.5, plateau=(9., 11.5)):
    x, p = mbar(samples)
    r = x[:, 0]
    far = p[(r > plateau[0]) & (r < plateau[1])].sum()
    g = np.linspace(*plateau, 2001)
    # ions still attract at the plateau: screened Coulomb with this water model's own dielectric constant
    shell = np.trapezoid(4 * np.pi * g**2, g)
    shell_corr = np.trapezoid(4 * np.pi * g**2 * np.exp(332.0637 * 2 / eps / g / RT), g)
    c0 = 6.02214e-4                       # 1 M in molecules per A^3
    bound = p[r < R].sum() * c0
    edges = np.arange(2., 12.01, .1)
    mid = (edges[1:] + edges[:-1]) / 2
    h = np.histogram(r, edges, weights=p)[0] / .1
    w = -RT * np.log(np.maximum(h, 1e-300) / (4 * np.pi * mid**2) / (far / shell_corr))
    return {'dG': -RT * math.log(bound / (far / shell_corr)), 'dG_without_tail_correction': -RT * math.log(bound / (far / shell)),
            'r': mid.round(3).tolist(), 'pmf': [round(float(v), 3) if q > 0 else None for v, q in zip(w, h)]}


def analyse(folder, skip=.2, blocks=4):
    rec = json.loads((folder.parents[1] / 'outputs' / folder.name / 'traces.json').read_text())
    x = [np.array(s) for s in rec['x']]
    n = len(x[0])
    a = int(skip * n)
    eps = EPS[folder.name]
    full = free_energy([s[a:].reshape(-1, 2) for s in x], eps)
    cut = np.linspace(a, n, blocks + 1).astype(int)
    part = [free_energy([s[i:j].reshape(-1, 2) for s in x], eps)['dG'] for i, j in zip(cut[:-1], cut[1:])]
    full.update(blocks=part, standard_error=float(np.std(part, ddof=1) / blocks**.5), ns_per_window=n * .005,
                swap_rates=[round(s / max(t, 1), 2) for s, t in zip(rec['swaps'], rec['tries'])],
                by_cutoff={str(R): free_energy([s[a:].reshape(-1, 2) for s in x], eps, R)['dG'] for R in (4., 5.5, 6.5, 7.5)})
    return full


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--water', required=True, choices=['tip3p', 'spce', 'opc'])
    p.add_argument('--ns', type=float, default=2., help='per window')
    p.add_argument('--processes', type=int, default=4)
    p.add_argument('--platform', default='CPU', help='CPU, or OpenCL for a graphics chip; saved states load on either')
    p.add_argument('--precision', default='single', choices=['single', 'mixed'], help='graphics chips only')
    p.add_argument('--analyse', action='store_true')
    args = p.parse_args()
    folder = args.root.resolve() / 'inputs' / args.water
    if not args.analyse:
        run(folder, args.ns, args.processes, platform=args.platform, precision=args.precision)
    res = analyse(folder)
    (args.root / 'results').mkdir(exist_ok=True)
    (args.root / f'results/{args.water}.json').write_text(json.dumps(res) + '\n')
    print({k: v for k, v in res.items() if k not in ('r', 'pmf')})


if __name__ == '__main__':
    main()
