"""Binding free energy of Zn2+ and benzoate 1- or salicylate 1-: Model 3 as it is. Plan and limits: ../PLAN.md.

Runs, swaps, box checks and MBAR are the citrate code (../../citrate/scripts/citrate_binding.py), imported unchanged. Only what depends on
the molecule is replaced here:
  r   distance from zinc to the acid carbon (C7)
  n   smooth count of water oxygens on zinc, as before
  o   salicylate: distance from zinc to the OH oxygen, steered only in the side branch. Benzoate: the same distance as r, never steered
Window rows have two more columns than citrate's, r1 and k1: a second spring on r for the bound windows, which brings the acid group on as a
water leaves (4-methylpyridine and catechol did this through o, which salicylate needs for its OH).
  MOL=benzoate python acid_binding.py --water spce --repeat 1 --ns 2 --platform OpenCL --processes 8        (resumes)
  MOL=benzoate python acid_binding.py --water spce --repeat 1 --analyse
"""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'citrate/scripts'))
import citrate_binding as C                 # noqa: E402
from molecules import MOL, OXY, RES, ROOT, SAL   # noqa: E402,F401

C_WINDOWS = C.windows()                     # citrate's, before they are replaced
ZZ = 2.                                     # charges 2+ and 1-, for the attraction left at long range


def windows():
    """Rows r0, kr, n0, kn, kwall, o0, ko, r1, k1. 70 windows, as for the other molecules."""
    W = C.KWALL
    w = [(0., 0., 4.83, 150., W, 0., 0., 0., 0.)]                                                                      # acid group and five waters
    w += [(0., 0., 4.83 + .97 * t, 200., W, 0., 0., 3. + 1.7 * t, 200.) for t in np.linspace(0, 1, 27 if SAL else 29)]     # a water comes on as the acid group leaves
    w += [(0., 0., 5.8, 150., W, 0., 0., r, k) for r, k in
          (((4.88, 60.), (5.12, 20.), (5.38, 15.)) if SAL else ((4.85, 60.), (5., 25.), (5.15, 15.), (5.3, 15.), (5.45, 15.)))]       # moving away behind the six waters
    w += [(*v, 0., 0.) for v in C_WINDOWS if v[1] > 0]                                                                 # pulling apart, as before
    if SAL:                                                                                                            # side branch: the OH onto zinc at four waters
        w += [(0., 0., n, k, W, 0., 0., 0., 0.) for n, k in ((4.74, 150.), (4.65, 150.), (4.56, 250.), (4.47, 250.), (4.38, 250.), (4.27, 200.),
                                                             (4.14, 150.), (4.02, 100.))]
        w += [(0., 0., 3.9, 100., W, o, k, 0., 0.) for o, k in (*((v, 40.) for v in (4.45, 4.2, 3.95, 3.7, 3.45, 3.25)), (3.06, 60.), (2.93, 120.),
                                                                (2.83, 200.), (2.76, 250.), (2.68, 250.), (2.58, 200.), (2.47, 120.), (2.32, 60.))]
    else:                                                                                                              # side branch: fewer waters
        w += [(0., 0., n, k, W, 0., 0., 0., 0.) for n, k in ((4.72, 150.), (4.61, 150.), (4.53, 300.), (4.46, 300.), (4.38, 300.))]
        w += [(0., 0., n, 150., W, 0., 0., 0., 0.) for n in np.arange(4.28, 2.9, -.11)]
    return np.array(w)


def links():
    w = windows()
    m = max(i for i in range(len(w)) if w[i][1] > 0) + 1
    return [(i, i + 1) for i in range(m - 1)] + [(0, m)] + [(i, i + 1) for i in range(m, len(w) - 1)]


def bias_energy(w, x):
    """citrate's, plus the second spring on r. In units of RT."""
    w, x = np.atleast_2d(w), np.atleast_2d(x)
    return _bias_energy(w[:, :7], x) + .5 * w[:, 8, None] * (x[None, :, 0] - w[:, 7, None])**2 / C.RT


def set_window(ctx, w):
    _set_window(ctx, w[:7])
    r1, k1 = w[7:] if len(w) > 7 else (0., 0.)
    ctx.setParameter('r1', r1 / 10)
    ctx.setParameter('k1', k1 * C.KJ * 100)


def build(folder, platform='CPU', precision='single', threads=1):
    """As in citrate_binding.build, apart from the residue name, the distances r and o, and the second spring on r."""
    import openmm as mm
    from openmm import app, unit as u
    prm = app.AmberPrmtopFile(str(folder / 'system.prmtop'))
    crd = app.AmberInpcrdFile(str(folder / 'system.rst7'))
    prm.topology.setPeriodicBoxVectors(crd.boxVectors)
    atoms = list(prm.topology.atoms())
    zn = next(a.index for a in atoms if a.element is not None and a.element.symbol == 'Zn')
    mol = {a.name: a.index for a in atoms if a.residue.name == RES}
    raw = prm._prmtop._raw_data
    nt = int(raw['POINTERS'][1])
    ty = [int(x) - 1 for x in raw['ATOM_TYPE_INDEX']]
    nb = [int(x) - 1 for x in raw['NONBONDED_PARM_INDEX']]
    c4 = [float(x) for x in raw.pop('LENNARD_JONES_CCOEF')]
    system = prm.createSystem(nonbondedMethod=app.PME, nonbondedCutoff=1 * u.nanometer, constraints=app.HBonds,
                              rigidWater=True, ewaldErrorTolerance=5e-4)
    f4 = mm.CustomNonbondedForce('-c4/r^4; c4=max(c1, c2)*step(0.5-m1*m2)')
    f4.addPerParticleParameter('c')
    f4.addPerParticleParameter('m')
    for i in range(len(atoms)):
        f4.addParticle([0. if i == zn else c4[nb[nt * ty[zn] + ty[i]]] * C.KJ * 1e-4, 1. if i == zn else 0.])
    count = mm.CustomNonbondedForce('1/(1+exp((r-0.26)/0.015))')
    for _ in atoms:
        count.addParticle([])
    nbf = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
    for i in range(nbf.getNumExceptions()):
        a, b, *_ = nbf.getExceptionParameters(i)
        f4.addExclusion(a, b)
    f4.addInteractionGroup({zn}, set(range(len(atoms))) - {zn})
    count.addInteractionGroup({zn}, {a.index for a in atoms if a.element is not None and a.element.symbol == 'O'
                                     and a.residue.name != RES})
    for f in (f4, count):
        f.setNonbondedMethod(f.CutoffPeriodic)
        f.setCutoffDistance(1.)
    system.addForce(f4)
    dist, oh = mm.CustomBondForce('r'), mm.CustomBondForce('r')
    dist.addBond(zn, mol['C7'])
    oh.addBond(zn, mol['O2' if SAL else 'C7'])
    bias = mm.CustomCVForce(f'0.5*kr*(r-r0)^2 + 0.5*k1*(r-r1)^2 + 0.5*kn*(n-n0)^2 + 0.5*kw*max(0, r-{C.WALL / 10})^2 + 0.5*ko*(o-o0)^2')
    for f in (dist, oh):
        f.setUsesPeriodicBoundaryConditions(True)
    for name, cv in (('r', dist), ('n', count), ('o', oh)):
        bias.addCollectiveVariable(name, cv)
    for name in ('kr', 'r0', 'kn', 'n0', 'kw', 'ko', 'o0', 'k1', 'r1'):
        bias.addGlobalParameter(name, 0.)
    system.addForce(bias)
    system.addForce(mm.MonteCarloBarostat(1.01325, C.T, 50))
    prop = {'CPU': {'Threads': str(threads)}, 'Reference': {}}.get(platform, {'Precision': precision})
    sim = app.Simulation(prm.topology, system, mm.LangevinMiddleIntegrator(C.T, 1., .004), mm.Platform.getPlatformByName(platform), prop)
    sim.context.setPeriodicBoxVectors(*crd.boxVectors)
    sim.context.setPositions(crd.positions)
    assert len(sim.context.getMolecules()) > .9 * prm.topology.getNumResidues(), 'waters are joined: the barostat would not work'
    return sim, bias, (zn, [mol[o] for o in OXY])


def shapes(grip_, p, x, R=8.):
    """Share of each grip among bound samples. An oxygen is 'on' zinc below 2.6 A."""
    on = grip_.reshape(-1, len(OXY)) < 2.6
    b = x[:, 0] < R
    out = Counter()
    for a, h, q in zip(on[b, :2].sum(1), on[b, 2:].sum(1), p[b]):
        out[f'{a} acid oxygens' + (f', OH {"on" if h else "off"}' if SAL else '')] += q
    s = sum(out.values())
    return {k: round(v / s, 5) for k, v in out.most_common()}


def analyse(water, repeat, skip=.2, blocks=4, tag=''):
    """As in phthalate_binding.analyse; adds the part in which an acid oxygen touches zinc, and eight stretches."""
    z = np.load(ROOT / 'outputs' / f'{water}_{repeat}{tag}/traces.npz')
    cv, gr = z['cv'], z['grip']
    n, k = cv.shape[1], len(OXY)
    a, eps, L = int(skip * n), C.A.EPS[water], float(z['volume'][:, int(skip * n):].mean())**(1 / 3) * 10

    def part(i, j):
        """All shapes closer than 8 A, and only those with an acid oxygen on zinc."""
        full, x, p = C.free_energy(cv[:, i:j].reshape(len(cv), -1, 3), eps, L)
        b = x[:, 0] < 8
        t = (gr[:, i:j].reshape(-1, k)[b, :2] < 2.6).any(1)
        share = float(p[b][t].sum() / p[b].sum())
        return full, x, p, share, full['dG'] - C.RT * np.log(max(share, 1e-300))

    def stretches(m):
        cut = np.linspace(a, n, m + 1).astype(int)
        return [part(i, j) for i, j in zip(cut[:-1], cut[1:])]
    full, x, p, share, touching = part(a, n)
    four, eight, half = stretches(blocks), stretches(8), part(n // 2, n)
    b = [v[0]['dG'] for v in four]
    g, near = gr[:, a:n].reshape(-1, k), x[:, 0] < 8
    q, on, d = p[near], g[near] < 2.6, g[near]
    mean = lambda c: float((q[:, None] * on[:, c] * d[:, c]).sum() / max((q[:, None] * on[:, c]).sum(), 1e-300))
    full.update(water=water, repeat=repeat, ns_per_window=n * C.SWEEP * .004e-3, blocks=b, standard_error=float(np.std(b, ddof=1) / blocks**.5),
                eight_blocks=[v[0]['dG'] for v in eight], second_half=half[0]['dG'], box_side=L, grips=shapes(g, p, x),
                touching_share=share, touching_only=touching, touching_blocks=[v[4] for v in four], touching_share_blocks=[v[3] for v in four],
                touching_second_half=half[4], acid_distance=mean([0, 1]), OH_distance_when_on=mean([2]) if SAL and on[:, 2].any() else None,
                OH_share=float(q[on[:, 2]].sum() / q.sum()) if SAL else None, waters_on_zinc=float((q * x[near, 1]).sum() / q.sum()),
                by_cutoff={str(R): C.free_energy(cv[:, a:n].reshape(len(cv), -1, 3), eps, L, R)[0]['dG'] for R in (6., 7., 9.)},
                by_plateau={f'{v[0]}-{v[1]}': C.free_energy(cv[:, a:n].reshape(len(cv), -1, 3), eps, L, plateau=v)[0]['dG']
                            for v in ((9.5, 11.), (11., 12.5), (12.5, 14.))},
                swap_rates=(z['swaps'] / np.maximum(z['tries'], 1)).round(2).tolist(), weight_by_window=p.reshape(len(cv), -1).sum(1).round(5).tolist())
    (ROOT / 'results').mkdir(exist_ok=True)
    (ROOT / f'results/{water}_{repeat}{tag}.json').write_text(json.dumps(full) + '\n')
    return full


_shell, _bias_energy, _set_window = C.shell, C.bias_energy, C.set_window
C.ROOT, C.windows, C.links, C.build, C.analyse = ROOT, windows, links, build, analyse      # also runs in every worker process
C.bias_energy, C.set_window = bias_energy, set_window
C.shell = lambda eps, L, lo, hi, zz=ZZ: _shell(eps, L, lo, hi, zz)

if __name__ == '__main__':
    C.main()
