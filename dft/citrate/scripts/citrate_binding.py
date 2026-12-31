"""Binding free energy of Zn2+ and citrate 3- from explicit-water umbrella sampling: Model 3, citrate version.

Forces, water box, pressure control, precision and MBAR are those of the acetate runs (../../acetate/scripts/md_binding.py).
Only the steering differs, because citrate can hold zinc with up to seven oxygens:
  r   distance from zinc to citrate's middle carbon (C3)
  n   smooth count of water oxygens on zinc (same function as for acetate)
  o   distance from zinc to citrate's alcohol oxygen (O7)
Bound windows let r move freely below 7 A and lower n from six waters to two. As waters leave, citrate oxygens take their
place and as they return the grip lets go, so windows that swap places try different grips. A side branch of windows puts
the alcohol on and off zinc (o from 4.1 to 2.1 A) at three waters: the first test never tried the alcohol, which holds zinc in the
crystals. Other windows pull the ion pair apart to 14 A with six waters on zinc. All steering is removed exactly by MBAR,
so none of it favours a grip in the result.
Every bound form counts, as in the measured constant (R below). dG = -RT ln K at 1 M.
  python citrate_binding.py --water tip3p --repeat 1 --ns 2 --platform OpenCL --processes 8        (resumes)
  python citrate_binding.py --water tip3p --repeat 1 --analyse
"""
import argparse
import json
import math
import multiprocessing as mp
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'acetate/scripts'))
import md_binding as A                      # noqa: E402  the acetate code

ROOT = Path(__file__).resolve().parents[1]
RT, KJ, T = A.RT, A.KJ, A.T
SWEEP, SAMPLES = 500, 2                     # 2 ps between exchange attempts, one sample per ps
WALL, KWALL = 7., 10.                       # A, kcal/mol/A^2: upper wall on r in the bound windows
OXY = ['O7', 'O61', 'O62', 'O11', 'O12', 'O51', 'O52']
START = 8.                                  # A, where the free pair is prepared


def windows():
    """Rows r0, kr, n0, kn, kwall, o0, ko: U = kr/2 (r-r0)^2 + kn/2 (n-n0)^2 + kwall/2 max(0, r-WALL)^2 + ko/2 (o-o0)^2."""
    stiff = (2.6, 4.98, 5.06, 5.42, 5.49, 5.55, 5.6, 5.66)      # where a water comes or goes, neighbours met too rarely
    n = sorted([*(v for v in np.arange(2.17, 5.86, .11) if not 5.44 < v < 5.6), *stiff])
    w = [(0., 0., v, 400. if v in stiff else 150., KWALL, 0., 0.) for v in n]
    w += [(r, 15., 5.8, 150., 0., 0., 0.) for r in np.arange(5.6, 7.8, .35)]
    w += [(r, 4., 5.8, 0., 0., 0., 0.) for r in np.arange(8.2, 14.4, .68)]
    d = sorted([*((v, 60.) for v in np.linspace(4.1, 2.1, 12)), (2.74, 150.)], reverse=True)
    w += [(0., 0., 2.9, 100., KWALL, v, k) for v, k in d]
    return np.array(w)


def links():
    """Pairs of windows that swap: the main path in order, and the alcohol branch joined to it at three waters."""
    w = windows()
    m = next(i for i, v in enumerate(w) if v[6] > 0)
    join = int(np.argmin(abs(w[:m, 2] - 2.83) + 9 * (w[:m, 1] > 0)))
    return [(i, i + 1) for i in range(m - 1)] + [(join, m)] + [(i, i + 1) for i in range(m, len(w) - 1)]


def bias_energy(w, x):
    """In units of RT. w: windows (nw, 7), x: samples (ns, 3)."""
    w, x = np.atleast_2d(w), np.atleast_2d(x)
    r, n, o = x[None, :, 0], x[None, :, 1], x[None, :, 2]
    return (.5 * w[:, 1, None] * (r - w[:, 0, None])**2 + .5 * w[:, 3, None] * (n - w[:, 2, None])**2
            + .5 * w[:, 4, None] * np.maximum(0, r - WALL)**2 + .5 * w[:, 6, None] * (o - w[:, 5, None])**2) / RT


def build(folder, platform='CPU', precision='single', threads=1):
    import openmm as mm
    from openmm import app, unit as u
    prm = app.AmberPrmtopFile(str(folder / 'system.prmtop'))
    crd = app.AmberInpcrdFile(str(folder / 'system.rst7'))
    prm.topology.setPeriodicBoxVectors(crd.boxVectors)
    atoms = list(prm.topology.atoms())
    zn = next(a.index for a in atoms if a.element is not None and a.element.symbol == 'Zn')
    cit = {a.name: a.index for a in atoms if a.residue.name == 'CIT'}
    raw = prm._prmtop._raw_data
    nt = int(raw['POINTERS'][1])
    ty = [int(x) - 1 for x in raw['ATOM_TYPE_INDEX']]
    nb = [int(x) - 1 for x in raw['NONBONDED_PARM_INDEX']]
    c4 = [float(x) for x in raw.pop('LENNARD_JONES_CCOEF')]
    system = prm.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1 * u.nanometer, constraints=app.HBonds,
                              rigidWater=True, ewaldErrorTolerance=5e-4)
    f4 = mm.CustomNonbondedForce('-c4/r^4; c4=max(c1, c2)*step(0.5-m1*m2)')     # as for acetate
    f4.addPerParticleParameter('c')
    f4.addPerParticleParameter('m')
    for i in range(len(atoms)):
        f4.addParticle([0. if i == zn else c4[nb[nt * ty[zn] + ty[i]]] * KJ * 1e-4, 1. if i == zn else 0.])
    count = mm.CustomNonbondedForce('1/(1+exp((r-0.26)/0.015))')
    for _ in atoms:
        count.addParticle([])
    nbf = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    for i in range(nbf.getNumExceptions()):
        a, b, *_ = nbf.getExceptionParameters(i)
        f4.addExclusion(a, b)
    f4.addInteractionGroup({zn}, set(range(len(atoms))) - {zn})
    count.addInteractionGroup({zn}, {a.index for a in atoms if a.element is not None and a.element.symbol == 'O'
                                     and a.residue.name != 'CIT'})
    for f in (f4, count):
        f.setNonbondedMethod(f.CutoffPeriodic)
        f.setCutoffDistance(1.)
    system.addForce(f4)
    dist = mm.CustomBondForce('r')
    dist.addBond(zn, cit['C3'])
    dist.setUsesPeriodicBoundaryConditions(True)
    alc = mm.CustomBondForce('r')
    alc.addBond(zn, cit['O7'])
    alc.setUsesPeriodicBoundaryConditions(True)
    bias = mm.CustomCVForce(f'0.5*kr*(r-r0)^2 + 0.5*kn*(n-n0)^2 + 0.5*kw*max(0, r-{WALL / 10})^2 + 0.5*ko*(o-o0)^2')
    for name, cv in (('r', dist), ('n', count), ('o', alc)):
        bias.addCollectiveVariable(name, cv)
    for name in ('kr', 'r0', 'kn', 'n0', 'kw', 'ko', 'o0'):
        bias.addGlobalParameter(name, 0.)
    system.addForce(bias)
    system.addForce(mm.MonteCarloBarostat(1.01325, T, 50))
    prop = {'CPU': {'Threads': str(threads)}, 'Reference': {}}.get(platform, {'Precision': precision})
    sim = app.Simulation(prm.topology, system, mm.LangevinMiddleIntegrator(T, 1., .004), mm.Platform.getPlatformByName(platform), prop)
    sim.context.setPeriodicBoxVectors(*crd.boxVectors)
    sim.context.setPositions(crd.positions)
    assert len(sim.context.getMolecules()) > .9 * prm.topology.getNumResidues(), 'waters are joined: the barostat would not work'
    return sim, bias, (zn, [cit[o] for o in OXY])


def set_window(ctx, w):
    for name, v in zip(('r0', 'kr', 'n0', 'kn', 'kw', 'o0', 'ko'),
                       (w[0] / 10, w[1] * KJ * 100, w[2], w[3] * KJ, w[4] * KJ * 100, w[5] / 10, w[6] * KJ * 100)):
        ctx.setParameter(name, v)


def start_worker(folder, seeds, platform, precision):
    global SIM
    SIM = build(folder, platform, precision)
    SIM[0].context.getIntegrator().setRandomNumberSeed(seeds.get())


def grip(ctx, where):
    """Distances (A) from zinc to citrate's seven oxygens."""
    x, _, b = A.snap(ctx)
    d = x[where[1]] - x[where[0]]
    return np.linalg.norm(d - np.round(d / np.diag(b)) * np.diag(b), axis=1) * 10


def prepare(job):
    """Free ion pair with six waters, settled box, then 0.2 ns at START so that each repeat meets citrate from its own side."""
    seed, = job
    sim = SIM[0]
    set_window(sim.context, (START, 10., 5.8, 150., 0., 0., 0.))
    sim.minimizeEnergy(maxIterations=2000)
    sim.context.setVelocitiesToTemperature(T, seed)
    A.settle(sim)
    sim.step(50000)
    return A.snap(sim.context)


def pull(job):
    path, cfg, seed = job
    sim, w, out = SIM[0], windows(), []
    A.put(sim.context, cfg)
    sim.context.setVelocitiesToTemperature(T, seed)
    for i in path:
        set_window(sim.context, w[i])
        sim.step(5000)
        out.append((i, A.snap(sim.context)))
    return out


def sample(job):
    i, cfg = job
    sim, bias, where = SIM
    A.put(sim.context, cfg)
    set_window(sim.context, windows()[i])
    d, g, v = [], [], []
    for _ in range(SAMPLES):
        sim.step(SWEEP // SAMPLES)
        r, n, o = bias.getCollectiveVariableValues(sim.context)
        d.append((r * 10, n, o * 10))
        g.append(grip(sim.context, where))
        v.append(sim.context.getState().getPeriodicBoxVolume()._value)
    return d, g, v, A.snap(sim.context)


def run(water, repeat, ns, processes, platform, precision, tag=''):
    folder, w = ROOT / 'inputs' / water, windows()
    out = ROOT / 'outputs' / f'{water}_{repeat}{tag}'
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng()
    seeds = mp.Queue()
    for x in rng.integers(1, 2**31 - 1, processes):
        seeds.put(int(x))
    st, step = out / 'states.npz', SWEEP * .004e-3
    nb = next(i for i, v in enumerate(w) if v[1] > 0)           # first window outside the bound set
    pairs = links()
    m1 = next(j for i, j in pairs if j != i + 1)                # first window of the alcohol branch
    join = next(i for i, j in pairs if j != i + 1)
    with mp.Pool(processes, start_worker, (folder, seeds, platform, precision)) as pool:
        if st.exists():
            z = np.load(st)
            cfg = [(z['x'][i], z['v'][i], z['b'][i]) for i in range(len(w))]
            old = np.load(out / 'traces.npz')
            assert old['cv'].shape[1] == int(z['n']), 'states and traces differ'
            cv, gr, vol, swaps, tries = ([old[k]] for k in ('cv', 'grip', 'volume', 'swaps', 'tries'))
            swaps, tries, walker = swaps[0], tries[0], list(z['walker'])
            walks = [old['walkers']]
        else:
            # two independent approaches per repeat: odd and even bound windows start from different pulls
            free = pool.map(prepare, [(int(s),) for s in rng.integers(1, 2**31 - 1, 2)], chunksize=1)
            jobs = [(range(nb, m1), free[0], 1)] + [(range(nb - 1, -1, -1), f, int(s)) for f, s in zip(free, rng.integers(1, 2**31 - 1, 2))]
            far, a, b = pool.map(pull, jobs, chunksize=1)
            a, b = dict(a), dict(b)
            c, d = pool.map(pull, [(range(m1, len(w)), s[join], int(k)) for s, k in zip((a, b), rng.integers(1, 2**31 - 1, 2))], chunksize=1)
            c, d = dict(c), dict(d)
            cfg = [(a if i % 2 else b)[i] for i in range(nb)] + [v for _, v in far] + [(c if i % 2 else d)[i] for i in range(m1, len(w))]
            h = A.hole(folder, [c[0] for c in cfg], [c[2] for c in cfg])
            print(f'{out.name} starting shapes: largest hole {h.max():.3f} nm', flush=True)
            if h.max() > A.MAX_HOLE:
                raise SystemExit('STOPPED: a starting box has a bubble')
            cv, gr, vol, walks = [], [], [], []
            swaps, tries, walker = np.zeros(len(pairs), int), np.zeros(len(pairs), int), list(range(len(w)))
        m = sum(c.shape[1] for c in cv)
        m0, t0 = m, time.time()
        while m * step < ns - 1e-9:
            res = pool.map(sample, [(i, cfg[i]) for i in range(len(w))], chunksize=1)
            cv.append(np.array([r[0] for r in res], 'f4')[:, None])          # window, sweep, sample, (r, n, o)
            gr.append(np.array([r[1] for r in res], 'f4')[:, None])
            vol.append(np.array([r[2] for r in res], 'f4')[:, None])
            walks.append(np.array(walker, 'i2')[:, None])
            cfg = [r[3] for r in res]
            u = bias_energy(w, [r[0][-1] for r in res])
            at = list(range(len(w)))                                        # which sampled shape sits in each window
            for k in [*range(m % 2, len(pairs), 2), *range(1 - m % 2, len(pairs), 2)]:
                i, j = pairs[k]
                tries[k] += 1
                if math.log(rng.random()) < u[i, at[i]] + u[j, at[j]] - u[i, at[j]] - u[j, at[i]]:
                    at[i], at[j] = at[j], at[i]
                    swaps[k] += 1
            cfg, walker = [cfg[k] for k in at], [walker[k] for k in at]
            m += 1
            if m % 25 == 0 or m * step >= ns - 1e-9:                        # every 50 ps
                cv, gr, vol, walks = ([np.concatenate(k, 1)] for k in (cv, gr, vol, walks))
                np.savez_compressed(out / 'tmp_t.npz', cv=cv[0], grip=gr[0], volume=vol[0], walkers=walks[0], swaps=swaps, tries=tries)
                np.savez(out / 'tmp_s.npz', x=[c[0] for c in cfg], v=[c[1] for c in cfg], b=[c[2] for c in cfg], n=m, walker=walker)
                (out / 'tmp_t.npz').replace(out / 'traces.npz')
                (out / 'tmp_s.npz').replace(st)
                print(f'{time.strftime("%H:%M")} {out.name} {m * step:.3f} ns per window, '
                      f'{(m - m0) * step * len(w) / (time.time() - t0) * 86400:.0f} ns/day total', flush=True)
            if m % 125 == 0 or m * step >= ns - 1e-9:                       # every 0.25 ns: box check, and keep the shapes
                (out / 'snapshots').mkdir(exist_ok=True)
                np.savez(out / f'snapshots/{m:05d}.npz', x=[c[0] for c in cfg], b=[c[2] for c in cfg], n=m)
                A.check_box(folder, vol[0][:, -125:].reshape(len(w), -1) if len(vol) == 1 else np.concatenate(vol, 1)[:, -125:].reshape(len(w), -1),
                            cfg, f'{out.name} {m * step:.2f} ns')


def mbar(cv):
    """Unbiased weight of every sample. cv: (windows, samples, 3)."""
    from scipy.optimize import minimize
    from scipy.special import logsumexp
    N = np.full(len(cv), cv.shape[1], float)
    x = cv.reshape(-1, 3).astype(float)
    u = bias_energy(windows(), x)
    logn = np.log(N)

    def loss(f):
        q = logn[:, None] + f[:, None] - u
        d = logsumexp(q, 0)
        return (d.sum() - N @ f) / N.sum(), (np.exp(q - d).sum(1) - N) / N.sum()
    # start from neighbour-to-neighbour (Bennett-like) steps, then solve
    f = np.zeros(len(N))
    for _ in range(200):
        f = -logsumexp(-u - logsumexp(logn[:, None] + f[:, None] - u, 0), 1)
        f -= f[0]
    f = minimize(loss, f, jac=True, method='BFGS', options={'gtol': 1e-8, 'maxiter': 5000}).x
    lw = -logsumexp(logn[:, None] + f[:, None] - u, 0)
    return x, np.exp(lw - logsumexp(lw))


def shell(eps, L, lo, hi, zz=6.):
    """Integral of 4 pi r^2 exp(-W/RT) for ions that still attract by screened Coulomb, in a periodic box of side L (A)."""
    g = np.linspace(lo, hi, 2001)
    return np.trapezoid(4 * np.pi * g**2 * np.exp(332.0637 * zz / eps / RT * (1 / g + 2 * np.pi / 3 * g**2 / L**3)), g)


def free_energy(cv, eps, L, R=8., plateau=(10.5, 14.)):
    x, p = mbar(cv)
    r = x[:, 0]
    far = p[(r > plateau[0]) & (r < plateau[1])].sum() / shell(eps, L, *plateau)
    edges = np.arange(2.4, 14.81, .1)
    mid = (edges[1:] + edges[:-1]) / 2
    h = np.histogram(r, edges, weights=p)[0] / .1
    w = -RT * np.log(np.maximum(h, 1e-300) / (4 * np.pi * mid**2) / far)
    ne = np.arange(1., 7.01, .1)
    hn = np.histogram(x[r < R, 1], ne, weights=p[r < R])[0]
    return {'dG': -RT * math.log(p[r < R].sum() * 6.02214e-4 / far), 'r': mid.round(3).tolist(),
            'pmf': [round(float(a), 3) if b > 0 else None for a, b in zip(w, h)],
            'waters': (ne[:-1] + .05).round(2).tolist(), 'waters_share': (hn / hn.sum()).round(5).tolist()}, x, p


def shapes(grip_, p, x, R=8.):
    """Share of each grip among bound samples. An oxygen is 'on' zinc below 2.6 A."""
    from collections import Counter
    on = grip_.reshape(-1, 7) < 2.6
    b = x[:, 0] < R
    mid, a, c = on[:, 1:3].sum(1), on[:, 3:5].sum(1), on[:, 5:7].sum(1)
    out = Counter()
    for o, m, e1, e2, q in zip(on[b, 0], mid[b], a[b], c[b], p[b]):
        ends = ''.join(str(k) for k in sorted((e1, e2), reverse=True))
        out[f'alcohol {int(o)}, middle acid {m}, end acids {ends}'] += q
    s = sum(out.values())
    return {k: round(v / s, 4) for k, v in out.most_common(12)}


def analyse(water, repeat, skip=.2, blocks=4, tag=''):
    out = ROOT / 'outputs' / f'{water}_{repeat}{tag}'
    z = np.load(out / 'traces.npz')
    cv, gr = z['cv'], z['grip']
    n = cv.shape[1]
    a, eps, L = int(skip * n), A.EPS[water], float(z['volume'][:, int(skip * n):].mean())**(1 / 3) * 10

    def part(i, j):
        return cv[:, i:j].reshape(len(cv), -1, 3)
    full, x, p = free_energy(part(a, n), eps, L)
    cut = np.linspace(a, n, blocks + 1).astype(int)
    b = [free_energy(part(i, j), eps, L)[0]['dG'] for i, j in zip(cut[:-1], cut[1:])]
    g = gr[:, a:n].reshape(-1, 7)
    low = p.reshape(len(cv), -1)
    full.update(water=water, repeat=repeat, ns_per_window=n * SWEEP * .004e-3, blocks=b, standard_error=float(np.std(b, ddof=1) / blocks**.5),
                box_side=L, grips=shapes(g, p, x),
                by_cutoff={str(R): free_energy(part(a, n), eps, L, R)[0]['dG'] for R in (6., 7., 9.)},
                by_plateau={f'{q[0]}-{q[1]}': free_energy(part(a, n), eps, L, plateau=q)[0]['dG'] for q in ((9.5, 11.), (11., 12.5), (12.5, 14.))},
                swap_rates=(z['swaps'] / np.maximum(z['tries'], 1)).round(2).tolist(), weight_by_window=low.sum(1).round(5).tolist())
    (ROOT / 'results').mkdir(exist_ok=True)
    (ROOT / f'results/{water}_{repeat}{tag}.json').write_text(json.dumps(full) + '\n')
    return full


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--water', required=True, choices=['tip3p', 'spce'])
    p.add_argument('--repeat', type=int, default=1)
    p.add_argument('--ns', type=float, default=2., help='per window')
    p.add_argument('--processes', type=int, default=8)
    p.add_argument('--platform', default='OpenCL')
    p.add_argument('--precision', default='single')
    p.add_argument('--tag', default='')
    p.add_argument('--analyse', action='store_true')
    a = p.parse_args()
    if not a.analyse:
        run(a.water, a.repeat, a.ns, a.processes, a.platform, a.precision, a.tag)
    res = analyse(a.water, a.repeat, tag=a.tag)
    print(json.dumps({k: v for k, v in res.items() if k not in ('r', 'pmf', 'waters')}, indent=1))


if __name__ == '__main__':
    main()
