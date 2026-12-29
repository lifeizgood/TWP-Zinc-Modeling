"""Binding free energy of Zn2+ and catechol 2- (both hydrogens off): Model 3 as it is. Plan and limits: ../PLAN.md.

Runs, swaps, box checks and MBAR are the citrate code (../../citrate/scripts/citrate_binding.py), imported unchanged. Only what depends on
the molecule is replaced here:
  r   distance from zinc to the midpoint of the two ring carbons that carry oxygen (C1, C2)
  n   smooth count of water oxygens on zinc, as before
  o   distance from zinc to the farther of the two oxygens; steered where the second oxygen lands on zinc as a water leaves
The side branch holds zinc with both oxygens and fewer than four waters.
  python catechol_binding.py --water spce --repeat 1 --ns 2 --platform OpenCL --processes 8        (resumes)
  python catechol_binding.py --water spce --repeat 1 --analyse
"""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'citrate/scripts'))
import citrate_binding as C                 # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OXY = ['O1', 'O2']
C_WINDOWS = C.windows()                     # citrate's, before they are replaced
ZZ = 4.                                     # charges 2+ and 2-, for the attraction left at long range


def windows():
    """Same form of steering and same number of windows as phthalate; positions are for catechol. Why: ../PLAN.md, "Changes after the short test"."""
    W = C.KWALL
    w = [(0., 0., n, 150., W, 0., 0.) for n in (3.6, 3.71, 3.82, 3.93)]                                  # both oxygens on zinc
    w += [(0., 0., 3.93 + .9 * t, 200., W, 2.12 + 1.78 * t, 200.) for t in np.linspace(0, 1, 20)]        # a water comes on as the second oxygen leaves
    w += [(0., 0., n, 150., W, 0., 0.) for n in (4.81, 4.92)]                                            # one oxygen on zinc
    w += [(0., 0., n, 400., W, 0., 0.) for n in (4.98, 5.02, 5.06, 5.1, 5.14, 5.18, 5.22, 5.26, 5.31, 5.36, 5.42, 5.49, 5.55, 5.6, 5.66)]
    w += [(0., 0., n, 150., W, 0., 0.) for n in (5.69, 5.8)]
    w += [tuple(v) for v in C_WINDOWS if v[1] > 0]                                                       # pulling apart, as before
    w += [(0., 0., n, 400. if n in (2.6, 2.72) else 150., W, 0., 0.) for n in (3.49, 3.38, 3.27, 3.16, 3.05, 2.94, 2.83, 2.72, 2.6, 2.5)]   # side branch: fewer waters
    return np.array(w)


def links():
    w = windows()
    m = max(i for i in range(len(w)) if w[i][1] > 0) + 1
    return [(i, i + 1) for i in range(m - 1)] + [(0, m)] + [(i, i + 1) for i in range(m, len(w) - 1)]


def build(folder, platform='CPU', precision='single', threads=1):
    """As in citrate_binding.build, apart from the residue name and the two distances r and o."""
    import openmm as mm
    from openmm import app, unit as u
    prm = app.AmberPrmtopFile(str(folder / 'system.prmtop'))
    crd = app.AmberInpcrdFile(str(folder / 'system.rst7'))
    prm.topology.setPeriodicBoxVectors(crd.boxVectors)
    atoms = list(prm.topology.atoms())
    zn = next(a.index for a in atoms if a.element is not None and a.element.symbol == 'Zn')
    cat = {a.name: a.index for a in atoms if a.residue.name == 'CAT'}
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
                                     and a.residue.name != 'CAT'})
    for f in (f4, count):
        f.setNonbondedMethod(f.CutoffPeriodic)
        f.setCutoffDistance(1.)
    system.addForce(f4)
    dist = mm.CustomCentroidBondForce(2, 'distance(g1, g2)')
    dist.addGroup([zn])
    dist.addGroup([cat['C1'], cat['C2']], [1., 1.])
    dist.addBond([0, 1], [])
    dist.setUsesPeriodicBoundaryConditions(True)
    far = mm.CustomCompoundBondForce(3, 'max(distance(p1, p2), distance(p1, p3))')
    far.addBond([zn, cat['O1'], cat['O2']], [])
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
    return sim, bias, (zn, [cat[o] for o in OXY])


def shapes(grip_, p, x, R=8.):
    """Share of each grip among bound samples: how many of the two oxygens are on zinc (below 2.6 A)."""
    on = grip_.reshape(-1, 2) < 2.6
    b = x[:, 0] < R
    out = Counter()
    for a, q in zip(on[b].sum(1), p[b]):
        out[f'{a} oxygens'] += q
    s = sum(out.values())
    return {k: round(v / s, 4) for k, v in out.most_common()}


def analyse(water, repeat, skip=.2, blocks=4, tag=''):
    """As in citrate_binding.analyse, with two oxygens."""
    z = np.load(ROOT / 'outputs' / f'{water}_{repeat}{tag}/traces.npz')
    cv, gr = z['cv'], z['grip']
    n = cv.shape[1]
    a, eps, L = int(skip * n), C.A.EPS[water], float(z['volume'][:, int(skip * n):].mean())**(1 / 3) * 10

    def part(i, j):
        return cv[:, i:j].reshape(len(cv), -1, 3)
    full, x, p = C.free_energy(part(a, n), eps, L)
    cut = np.linspace(a, n, blocks + 1).astype(int)
    b = [C.free_energy(part(i, j), eps, L)[0]['dG'] for i, j in zip(cut[:-1], cut[1:])]
    g = gr[:, a:n].reshape(-1, 2)
    q, on = p[x[:, 0] < 8], g[x[:, 0] < 8] < 2.6
    full.update(water=water, repeat=repeat, ns_per_window=n * C.SWEEP * .004e-3, blocks=b, standard_error=float(np.std(b, ddof=1) / blocks**.5),
                second_half=C.free_energy(part(n // 2, n), eps, L)[0]['dG'], box_side=L, grips=shapes(g, p, x),
                oxygen_distance=float((q[:, None] * on * g[x[:, 0] < 8]).sum() / (q[:, None] * on).sum()),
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
