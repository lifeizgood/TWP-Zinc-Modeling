"""Binding free energy of Zn2+ and neutral 4-methylpyridine: Model 3 as it is. Plan and limits: ../PLAN.md.

Runs, swaps, box checks and MBAR are the citrate code (../../citrate/scripts/citrate_binding.py), imported unchanged. Only what depends on
the molecule is replaced here:
  r   distance from zinc to the ring nitrogen
  n   smooth count of water oxygens on zinc, as before
  o   the same distance as r, steered together with n where the nitrogen lands on zinc as a water leaves
The side branch covers fewer than five waters.
  python mepy_binding.py --water spce --repeat 1 --ns 2 --platform OpenCL --processes 8        (resumes)
  python mepy_binding.py --water spce --repeat 1 --analyse
"""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'citrate/scripts'))
import citrate_binding as C                 # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OXY = ['N1']
C_WINDOWS = C.windows()                     # citrate's, before they are replaced
ZZ = 0.                                     # the molecule has no charge: nothing added at long range


def windows():
    """Same form of steering and same number of windows as phthalate and catechol; positions are for one nitrogen."""
    W = C.KWALL
    w = [(0., 0., 4.83, 150., W, 0., 0.)]                                                                # nitrogen and five waters
    w += [(0., 0., 4.83 + .97 * t, 200., W, 2.1 + 1.8 * t, 200.) for t in np.linspace(0, 1, 29)]         # a water comes on as the nitrogen leaves
    w += [(0., 0., 5.8, 150., W, o, k) for o, k in ((4.05, 60.), (4.3, 25.), (4.6, 15.), (5., 15.), (5.4, 15.))]                     # moving away behind the six waters
    w += [tuple(v) for v in C_WINDOWS if v[1] > 0]                                                       # pulling apart, as before
    w += [(0., 0., n, 150., W, 0., 0.) for n in np.arange(4.72, 2.8, -.11)]                              # side branch: fewer waters
    return np.array(w)


def links():
    w = windows()
    m = max(i for i in range(len(w)) if w[i][1] > 0) + 1
    return [(i, i + 1) for i in range(m - 1)] + [(0, m)] + [(i, i + 1) for i in range(m, len(w) - 1)]


def build(folder, platform='CPU', precision='single', threads=1):
    """As in citrate_binding.build, apart from the residue name and the distances r and o."""
    import openmm as mm
    from openmm import app, unit as u
    prm = app.AmberPrmtopFile(str(folder / 'system.prmtop'))
    crd = app.AmberInpcrdFile(str(folder / 'system.rst7'))
    prm.topology.setPeriodicBoxVectors(crd.boxVectors)
    atoms = list(prm.topology.atoms())
    zn = next(a.index for a in atoms if a.element is not None and a.element.symbol == 'Zn')
    mpy = {a.name: a.index for a in atoms if a.residue.name == 'MPY'}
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
                                     and a.residue.name != 'MPY'})
    for f in (f4, count):
        f.setNonbondedMethod(f.CutoffPeriodic)
        f.setCutoffDistance(1.)
    system.addForce(f4)
    dist = mm.CustomBondForce('r')
    dist.addBond(zn, mpy['N1'])
    dist.setUsesPeriodicBoundaryConditions(True)
    far = mm.CustomBondForce('r')
    far.addBond(zn, mpy['N1'])
    far.setUsesPeriodicBoundaryConditions(True)
    bias = mm.CustomCVForce(f'0.5*kr*(r-r0)^2 + 0.5*kn*(n-n0)^2 + 0.5*kw*max(0, r-{C.WALL / 10})^2 + 0.5*ko*(o-o0)^2')
    for name, cv in (('r', dist), ('n', count), ('o', far)):
        bias.addCollectiveVariable(name, cv)
    for name in ('kr', 'r0', 'kn', 'n0', 'kw', 'ko', 'o0'):
        bias.addGlobalParameter(name, 0.)
    system.addForce(bias)
    system.addForce(mm.MonteCarloBarostat(1.01325, C.T, 50))
    prop = {'CPU': {'Threads': str(threads)}, 'Reference': {}}.get(platform, {'Precision': precision})
    sim = app.Simulation(prm.topology, system, mm.LangevinMiddleIntegrator(C.T, 1., .004), mm.Platform.getPlatformByName(platform), prop)
    sim.context.setPeriodicBoxVectors(*crd.boxVectors)
    sim.context.setPositions(crd.positions)
    assert len(sim.context.getMolecules()) > .9 * prm.topology.getNumResidues(), 'waters are joined: the barostat would not work'
    return sim, bias, (zn, [mpy[o] for o in OXY])


def shapes(grip_, p, x, R=8.):
    """Share of each grip among bound samples: nitrogen on zinc (below 2.6 A) or not."""
    on = grip_.reshape(-1, 1) < 2.6
    b = x[:, 0] < R
    out = Counter()
    for a, q in zip(on[b].sum(1), p[b]):
        out['nitrogen on zinc' if a else 'near, not touching'] += q
    s = sum(out.values())
    return {k: round(v / s, 4) for k, v in out.most_common()}


def analyse(water, repeat, skip=.2, blocks=4, tag=''):
    """As in citrate_binding.analyse, with one nitrogen; adds the nitrogen-bound part alone."""
    z = np.load(ROOT / 'outputs' / f'{water}_{repeat}{tag}/traces.npz')
    cv, gr = z['cv'], z['grip']
    n = cv.shape[1]
    a, eps, L = int(skip * n), C.A.EPS[water], float(z['volume'][:, int(skip * n):].mean())**(1 / 3) * 10

    def part(i, j):
        return cv[:, i:j].reshape(len(cv), -1, 3)
    full, x, p = C.free_energy(part(a, n), eps, L)
    cut = np.linspace(a, n, blocks + 1).astype(int)
    b = [C.free_energy(part(i, j), eps, L)[0]['dG'] for i, j in zip(cut[:-1], cut[1:])]
    g = gr[:, a:n].reshape(-1, 1)
    q, on = p[x[:, 0] < 8], g[x[:, 0] < 8] < 2.6
    full.update(water=water, repeat=repeat, ns_per_window=n * C.SWEEP * .004e-3, blocks=b, standard_error=float(np.std(b, ddof=1) / blocks**.5),
                touching_only=C.free_energy(part(a, n), eps, L, 2.6)[0]['dG'],
                second_half=C.free_energy(part(n // 2, n), eps, L)[0]['dG'], box_side=L, grips=shapes(g, p, x),
                nitrogen_distance=float((q[:, None] * on * g[x[:, 0] < 8]).sum() / (q[:, None] * on).sum()),
                by_cutoff={str(R): C.free_energy(part(a, n), eps, L, R)[0]['dG'] for R in (6., 7., 9.)},
                by_plateau={f'{v[0]}-{v[1]}': C.free_energy(part(a, n), eps, L, plateau=v)[0]['dG'] for v in ((9.5, 11.), (11., 12.5), (12.5, 14.))},
                swap_rates=(z['swaps'] / np.maximum(z['tries'], 1)).round(2).tolist(), weight_by_window=p.reshape(len(cv), -1).sum(1).round(5).tolist())
    (ROOT / 'results').mkdir(exist_ok=True)
    (ROOT / f'results/{water}_{repeat}{tag}.json').write_text(json.dumps(full) + '\n')
    return full


_shell = C.shell
C.ROOT, C.windows, C.links, C.build, C.analyse = ROOT, windows, links, build, analyse      # also runs in every worker process
C.shell = lambda eps, L, lo, hi, zz=ZZ: _shell(eps, L, lo, hi, zz)

if __name__ == '__main__':
    C.main()
