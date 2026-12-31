"""Binding free energy of Zn2+ and phthalate 2-: Model 3 as it is. Plan and limits: ../PLAN.md.

Runs, swaps, box checks and MBAR are the citrate code (../../citrate/scripts/citrate_binding.py), imported unchanged. Only what depends on
the molecule is replaced here:
  r   distance from zinc to the midpoint of the two acid carbons (C7, C8)
  n   smooth count of water oxygens on zinc, as before
  o   distance from zinc to the farther of the two acid carbons; steered only in the side branch, which brings the second acid group onto
      and off zinc at four waters. Citrate's side branch did the same with its alcohol at three waters.
  python phthalate_binding.py --water tip3p --repeat 1 --ns 2 --platform OpenCL --processes 8        (resumes)
  python phthalate_binding.py --water tip3p --repeat 1 --analyse
"""
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'citrate/scripts'))
import citrate_binding as C                 # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OXY = ['O71', 'O72', 'O81', 'O82']
ZZ = 4.                                     # charges 2+ and 2-, for the attraction left at long range
# Citrate's main path, with two windows moved to where a water leaves zinc (n near 5): the short test had a gap there. Same number of windows.
_MOVED = {4.92: 5.01, 5.03: 5.035}
_main_path = [tuple(v) for v in C.windows() if v[6] == 0]
_main_path = sorted(((*v[:2], next((b for a, b in _MOVED.items() if abs(a - v[2]) < 1e-6), v[2]),
                      400. if any(abs(a - v[2]) < 1e-6 for a in _MOVED) else v[3], *v[4:]) for v in _main_path if v[1] == 0),
                    key=lambda v: v[2]) + [v for v in _main_path if v[1] > 0]


def windows():
    d = [(4.9, 60.), (4.68, 60.), (4.46, 60.), (4.27, 60.), (4.08, 60.), (3.95, 150.), (3.84, 250.), (3.76, 250.), (3.71, 300.),
         (3.66, 250.), (3.6, 250.), (3.5, 150.), (3.35, 100.)]              # closer and stiffer where the second acid group lands on zinc
    return np.array([*_main_path, *((0., 0., 3.9, 100., C.KWALL, v, k) for v, k in d)])


def links():
    m = len(_main_path)
    join = min((i for i in range(m) if _main_path[i][1] == 0), key=lambda i: abs(_main_path[i][2] - 3.9))
    return [(i, i + 1) for i in range(m - 1)] + [(join, m)] + [(i, i + 1) for i in range(m, len(windows()) - 1)]


def build(folder, platform='CPU', precision='single', threads=1):
    """As in citrate_binding.build, apart from the residue name and the two distances r and o."""
    import openmm as mm
    from openmm import app, unit as u
    prm = app.AmberPrmtopFile(str(folder / 'system.prmtop'))
    crd = app.AmberInpcrdFile(str(folder / 'system.rst7'))
    prm.topology.setPeriodicBoxVectors(crd.boxVectors)
    atoms = list(prm.topology.atoms())
    zn = next(a.index for a in atoms if a.element is not None and a.element.symbol == 'Zn')
    pht = {a.name: a.index for a in atoms if a.residue.name == 'PHT'}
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
                                     and a.residue.name != 'PHT'})
    for f in (f4, count):
        f.setNonbondedMethod(f.CutoffPeriodic)
        f.setCutoffDistance(1.)
    system.addForce(f4)
    dist = mm.CustomCentroidBondForce(2, 'distance(g1, g2)')
    dist.addGroup([zn])
    dist.addGroup([pht['C7'], pht['C8']], [1., 1.])
    dist.addBond([0, 1], [])
    dist.setUsesPeriodicBoundaryConditions(True)
    far = mm.CustomCompoundBondForce(3, 'max(distance(p1, p2), distance(p1, p3))')
    far.addBond([zn, pht['C7'], pht['C8']], [])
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
    return sim, bias, (zn, [pht[o] for o in OXY])


def shapes(grip_, p, x, R=8.):
    """Share of each grip among bound samples: oxygens on zinc (below 2.6 A) from one acid group and from the other."""
    on = grip_.reshape(-1, 4) < 2.6
    b = x[:, 0] < R
    out = Counter()
    for a, c, q in zip(on[b, :2].sum(1), on[b, 2:].sum(1), p[b]):
        out[f'{max(a, c)} + {min(a, c)} acid oxygens'] += q
    s = sum(out.values())
    return {k: round(v / s, 4) for k, v in out.most_common()}


def analyse(water, repeat, skip=.2, blocks=4, tag=''):
    """As in citrate_binding.analyse, with four oxygens."""
    z = np.load(ROOT / 'outputs' / f'{water}_{repeat}{tag}/traces.npz')
    cv, gr = z['cv'], z['grip']
    n = cv.shape[1]
    a, eps, L = int(skip * n), C.A.EPS[water], float(z['volume'][:, int(skip * n):].mean())**(1 / 3) * 10

    def part(i, j):
        return cv[:, i:j].reshape(len(cv), -1, 3)
    full, x, p = C.free_energy(part(a, n), eps, L)
    cut = np.linspace(a, n, blocks + 1).astype(int)
    b = [C.free_energy(part(i, j), eps, L)[0]['dG'] for i, j in zip(cut[:-1], cut[1:])]
    g = gr[:, a:n].reshape(-1, 4)
    q, on = p[x[:, 0] < 8], g[x[:, 0] < 8] < 2.6
    full.update(water=water, repeat=repeat, ns_per_window=n * C.SWEEP * .004e-3, blocks=b, standard_error=float(np.std(b, ddof=1) / blocks**.5),
                second_half=C.free_energy(part(n // 2, n), eps, L)[0]['dG'], box_side=L, grips=shapes(g, p, x),
                acid_distance=float((q[:, None] * on * g[x[:, 0] < 8]).sum() / (q[:, None] * on).sum()),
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
