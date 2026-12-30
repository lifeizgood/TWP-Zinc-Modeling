"""Independent checks of Model 3's force field and OpenMM code. Energies of fixed shapes only: no dynamics, nothing fitted or changed.

  python verify_model3.py            AmberTools + OpenMM environment, a few minutes; writes ../results/checks.json, parameters.json, checks.md
                                     exit code 1 if any check fails
What is compared with what:
  built files (system.prmtop)   published parameter files, read here as plain text: gaff.dat, parm10.dat, frcmod.spce ..., lj_1264_pol.dat
  OpenMM forces (build())       the prmtop, a bond search written here, plain NumPy energies with an Ewald sum written here, and Amber's own engine (sander)
Limits were set before the first complete run. The last section breaks the forces on purpose: those checks must notice.
"""
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
D = HERE.parent
os.environ.setdefault('AMBERHOME', str(Path(sys.executable).parents[1]))
PARM = Path(os.environ['AMBERHOME']) / 'dat/leap/parm'
for s in ('acetate', 'citrate', 'phthalate', 'catechol', 'methylpyridine'):
    sys.path.insert(0, str(D / s / 'scripts'))
import openmm as mm                                                         # noqa: E402
from openmm import unit as u                                                # noqa: E402
import parmed                                                               # noqa: E402
import md_binding as A                                                      # noqa: E402
import citrate_binding as C                                                 # noqa: E402
CIT_BUILD, CIT_OXY = C.build, list(C.OXY)                                   # before the other modules replace them
import phthalate_binding as PH                                              # noqa: E402
import catechol_binding as CA                                               # noqa: E402
import mepy_binding as ME                                                   # noqa: E402

KCAL, COUL_AMBER, COUL = 4.184, 18.2223**2, 332.0637133
# name: residue, waters, charge file, folder, build function, contact atoms, net charge, intended atom types
MOL = {
    'acetate': ('ACT', ('spce', 'tip3p', 'opc'), 'acetate/models/explicit_md/inputs/acetate_charges.json', 'acetate/models/explicit_md/inputs',
                lambda f, p: A.build(f, 8, p), ['O1', 'O2'], -1),
    'citrate': ('CIT', ('spce', 'tip3p'), 'citrate/inputs/citrate_charges.json', 'citrate/inputs', lambda f, p: CIT_BUILD(f, p, threads=8), CIT_OXY, -3),
    'phthalate': (None, ('spce', 'tip3p'), 'phthalate/inputs/phthalate_charges.json', 'phthalate/inputs', lambda f, p: PH.build(f, p, threads=8), PH.OXY, -2),
    'catechol': ('CAT', ('spce',), 'catechol/inputs/catechol_charges.json', 'catechol/inputs', lambda f, p: CA.build(f, p, threads=8), CA.OXY, -2),
    'methylpyridine': ('MPY', ('spce',), 'methylpyridine/inputs/mepy_charges.json', 'methylpyridine/inputs', lambda f, p: ME.build(f, p, threads=8), ME.OXY, 0)}
WATER = {'spce': dict(file='frcmod.spce', ion='frcmod.ions234lm_1264_spce', q=-.8476, roh=1.0, rhh=1.633, c4=231.2),
         'tip3p': dict(file='frcmod.tip3p', ion='frcmod.ions234lm_1264_tip3p', q=-.834, roh=.9572, rhh=1.5136, c4=231.6),
         'opc': dict(file='frcmod.opc', ion='frcmod.ionslm_1264_opc', q=0., roh=.8724, rhh=1.3712, c4=225.0)}
DIST = (1.8, 2.0, 2.2, 2.5, 3.0, 4.0, 5.0, 7.0)
ROWS, PAR = [], {}


def check(system, what, ok, detail):
    ROWS.append(dict(system=system, check=what, ok=bool(ok), detail=detail))
    print('PASS' if ok else 'FAIL', '|', system, '|', what, '|', detail, flush=True)


# ---------------------------------------------------------------- published files, read as text
def nonbon(name):
    """Rmin/2 and well depth by atom type, from the MOD4 / NONBON section."""
    out, on = {}, False
    for line in (PARM / name).read_text().split('\n'):
        t = line.split()
        if line.startswith(('MOD4', 'NONB')):
            on = True
        elif on and len(t) >= 3:
            try:
                out[t[0]] = (float(t[1]), float(t[2]))
            except ValueError:
                pass
        elif on and out:
            break
    return out


def bonded(name):
    """Bond (k, r0) and angle (k, theta0) tables of a parm file."""
    b, a = {}, {}
    for line in (PARM / name).read_text().split('\n')[1:]:
        if len(line) > 5 and line[2] == '-':
            key = tuple(x.strip() for x in ((line[:2], line[3:5]) if line[5:6] != '-' else (line[:2], line[3:5], line[6:8])))
            t = line[5 if len(key) == 2 else 8:].split()
            try:
                v = (float(t[0]), float(t[1]))
            except (ValueError, IndexError):
                continue
            if len(key) == 2:
                b.setdefault(key, v)
                b.setdefault(key[::-1], v)
            elif len(line) > 8 and line[8] != '-':
                a.setdefault(key, v)
                a.setdefault(key[::-1], v)
    return b, a


POL = {t[0]: float(t[1]) for t in (x.split() for x in (PARM / 'lj_1264_pol.dat').read_text().split('\n')) if len(t) > 1}


# ---------------------------------------------------------------- raw prmtop, read as text
def read_prmtop(path):
    out, name, fmt = {}, None, None
    for line in path.read_text().split('\n'):
        if line.startswith('%FLAG'):
            name = line.split()[1]
            out[name] = []
        elif line.startswith('%FORMAT'):
            w = line[line.index('(') + 1:line.index(')')]
            fmt = (int(''.join(c for c in w.lower().split('a')[-1].split('i')[-1].split('e')[-1].split('.')[0] if c.isdigit())), 'a' in w.lower())
        elif name and line and not line.startswith('%'):
            k, text = fmt
            v = [line[i:i + k] for i in range(0, len(line), k)]
            out[name] += [x.strip() for x in v] if text else [float(x) for x in v if x.strip()]
    return out


class Top:
    """Everything the checks need, straight from the file."""
    def __init__(self, path):
        r = read_prmtop(path)
        self.names, self.types = r['ATOM_NAME'], r['AMBER_ATOM_TYPE']
        n = self.n = int(r['POINTERS'][0])
        nt = int(r['POINTERS'][1])
        self.q = np.array(r['CHARGE'][:n]) / 18.2223
        self.mass = np.array(r['MASS'][:n])
        self.z = np.array(r['ATOMIC_NUMBER'][:n], int)
        ptr = [int(x) - 1 for x in r['RESIDUE_POINTER']] + [n]
        self.res = np.concatenate([[i] * (b - a) for i, (a, b) in enumerate(zip(ptr[:-1], ptr[1:]))])
        self.label = r['RESIDUE_LABEL']
        ty = np.array(r['ATOM_TYPE_INDEX'][:n], int) - 1
        idx = np.array(r['NONBONDED_PARM_INDEX'], int).reshape(nt, nt) - 1
        a, b, c = (np.array(r[f'LENNARD_JONES_{k}COEF']) for k in 'ABC')
        self.zn = int(np.flatnonzero(self.z == 30)[0])
        k = idx[ty[self.zn], ty]
        self.Azn, self.Bzn, self.Czn = a[k], b[k], c[k]                      # zinc with each atom, kcal/mol and A
        self.Czz = [c[idx[i, j]] for i in range(nt) for j in range(nt) if ty[self.zn] not in (i, j)]
        s = idx[ty, ty]
        with np.errstate(divide='ignore', invalid='ignore'):
            self.rmin2 = np.nan_to_num((2 * a[s] / b[s])**(1 / 6) / 2)
            self.eps = np.nan_to_num(b[s]**2 / 4 / a[s])
        raw = [int(x) for x in r['BONDS_INC_HYDROGEN'] + r['BONDS_WITHOUT_HYDROGEN']]
        kb, r0 = r['BOND_FORCE_CONSTANT'], r['BOND_EQUIL_VALUE']
        self.bonds = [(raw[i] // 3, raw[i + 1] // 3, kb[raw[i + 2] - 1], r0[raw[i + 2] - 1]) for i in range(0, len(raw), 3)]
        raw = [int(x) for x in r['ANGLES_INC_HYDROGEN'] + r['ANGLES_WITHOUT_HYDROGEN']]
        ka, t0 = r['ANGLE_FORCE_CONSTANT'], r['ANGLE_EQUIL_VALUE']
        self.angles = [(raw[i] // 3, raw[i + 1] // 3, raw[i + 2] // 3, ka[raw[i + 3] - 1], math.degrees(t0[raw[i + 3] - 1])) for i in range(0, len(raw), 4)]
        self.water = np.array([self.label[k] in ('WAT', 'HOH') for k in self.res])
        self.lig = np.flatnonzero(~self.water & (np.arange(n) != self.zn))
        self.oxy = np.flatnonzero(self.water & (self.z == 8))

    def exclusions(self):
        """Pairs one, two or three bonds apart, by a search along the bonds: {pair: number of bonds}."""
        nb = [[] for _ in range(self.n)]
        for i, j, *_ in self.bonds:
            nb[i].append(j)
            nb[j].append(i)
        for k in range(self.n):                                              # virtual sites share their water's exclusions
            if self.water[k] and self.z[k] <= 0:
                for j in np.flatnonzero(self.res == self.res[k]):
                    if j != k:
                        nb[k].append(int(j))
                        nb[int(j)].append(k)
        out = {}
        for i in range(self.n):
            seen, edge = {i}, {i}
            for d in (1, 2, 3):
                edge = {j for e in edge for j in nb[e]} - seen
                seen |= edge
                for j in edge:
                    if j > i:
                        out[(i, j)] = d
        return out


# ---------------------------------------------------------------- energies written here from the textbook formulas
def ewald(x, q, L, alpha=.45):
    """Coulomb energy (kcal/mol) of point charges in a periodic rectangular box (sides L) with a uniform neutralising background; no exclusions."""
    from scipy.special import erfc
    i, j = np.triu_indices(len(q), 1)
    d = x[i] - x[j]
    d -= L * np.round(d / L)
    r = np.linalg.norm(d, axis=1)
    e = (q[i] * q[j] * erfc(alpha * r) / r).sum()
    m = [int(np.ceil(2 * alpha * 5.6 * v / 2 / np.pi)) for v in L]
    k = [2 * np.pi / v * np.arange(-n, n + 1) for v, n in zip(L, m)]
    ph = [np.exp(1j * np.outer(k[a], x[:, a])) for a in range(3)]
    k2 = k[0][:, None, None]**2 + k[1][None, :, None]**2 + k[2][None, None, :]**2
    V = np.prod(L)
    S = np.einsum('n,an,bn,cn->abc', q, *ph)
    k2[tuple(m)] = np.inf
    e += 2 * np.pi / V * (np.abs(S)**2 * np.exp(-k2 / 4 / alpha**2) / k2).sum()
    return COUL * (e - alpha / np.pi**.5 * (q**2).sum() - np.pi / 2 / alpha**2 / V * q.sum()**2)


def zinc_terms(t, x, L, atoms, cut=10.):
    """12-6, C4 (kcal/mol) between zinc and atoms, nearest image, within the cutoff."""
    d = x[atoms] - x[t.zn]
    d -= L * np.round(d / L)
    r = np.linalg.norm(d, axis=1)
    k = r < cut
    a, r = atoms[k], r[k]
    return float((t.Azn[a] / r**12 - t.Bzn[a] / r**6).sum()), float(-(t.Czn[a] / r**4).sum())


def sander(prmtop, x, L):
    """Energy of one shape from Amber's own engine, with a fine Ewald grid (its default grid alone gives errors near 1 kcal/mol in these boxes)."""
    import re
    import subprocess
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        n = [int(2 * math.ceil(v)) for v in L]
        n = [next(m for m in range(k, 2 * k) if m % 2 == 0 and max(f for f in (2, 3, 5, *range(7, m + 1)) if m % f == 0 and all(f % g for g in range(2, f))) <= 5) for k in n]
        (tmp / 'in').write_text(f"one energy\n &cntrl imin=1, maxcyc=1, ncyc=1, ntb=1, cut=10., ntc=1, ntf=2, lj1264=1, ntpr=1 /\n"
                                f" &ewald nfft1={n[0]}, nfft2={n[1]}, nfft3={n[2]}, order=8, dsum_tol=1e-8, skinnb=1. /\n")
        v = np.r_[x.ravel()]
        rows = [''.join(f'{a:12.7f}' for a in v[k:k + 6]) for k in range(0, len(v), 6)]
        (tmp / 'crd').write_text('\n'.join(['one shape', f'{len(x):6d}', *rows, ''.join(f'{a:12.7f}' for a in (*L, 90, 90, 90))]) + '\n')
        subprocess.run([str(Path(os.environ['AMBERHOME']) / 'bin/sander'), *f'-O -i in -c crd -p {prmtop} -o out -r r -inf inf'.split()], cwd=tmp, check=True, capture_output=True)
        text = (tmp / 'out').read_text().split('NSTEP', 1)[1]
        terms = {k: float(re.search(k.replace('-', r'\-') + r'\s*=\s*(-?[\d.]+)', text).group(1))
                 for k in ('BOND', 'ANGLE', 'DIHED', 'VDWAALS', 'EEL', '1-4 VDW', '1-4 EEL')}
        k = COUL / COUL_AMBER                                                # the two programs use slightly different Coulomb constants
        return sum(v * (k if 'EEL' in n else 1) for n, v in terms.items())


def energy(ctx, groups=-1):
    return ctx.getState(energy=True, groups=groups).getPotentialEnergy().value_in_unit(u.kilocalorie_per_mole)


def copy(system):
    return mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(system))


def forces(system):
    f = {type(x).__name__ + ('4' if isinstance(x, mm.CustomNonbondedForce) and 'c4' in x.getEnergyFunction() else ''): x for x in system.getForces()}
    return f


def context(system, L, platform='Reference'):
    c = mm.Context(system, mm.VerletIntegrator(.001), mm.Platform.getPlatformByName(platform))
    c.setPeriodicBoxVectors(*np.diag(L / 10))
    return c


def only(system, keep, tight):
    """Model 3's own System with every atom outside keep switched off, bonded terms and steering removed."""
    s = copy(system)
    for k in reversed(range(s.getNumForces())):
        f = s.getForce(k)
        if not isinstance(f, mm.NonbondedForce) and not (isinstance(f, mm.CustomNonbondedForce) and 'c4' in f.getEnergyFunction()):
            s.removeForce(k)
    f = forces(s)
    nb, f4 = f['NonbondedForce'], f['CustomNonbondedForce4']
    keep = set(int(i) for i in keep)
    for i in range(s.getNumParticles()):
        if i not in keep:
            nb.setParticleParameters(i, 0., .1, 0.)
            f4.setParticleParameters(i, [0., 0.])
    for i in range(nb.getNumExceptions()):
        a, b, *_ = nb.getExceptionParameters(i)
        if a not in keep or b not in keep:
            nb.setExceptionParameters(i, a, b, 0., .1, 0.)
    nb.setUseDispersionCorrection(False)
    if tight:
        nb.setEwaldErrorTolerance(1e-6)
    return s


# ---------------------------------------------------------------- the checks
def chemistry():
    """Point 1: atom types."""
    import subprocess
    import tempfile
    import mepy_build as MB
    import catechol_build as CB
    amber = {}
    for name, B, q, charge in (('methylpyridine', MB, MOL['methylpyridine'][2], 0), ('catechol', CB, MOL['catechol'][2], -2)):
        pos = json.loads((D / q).read_text())['positions']
        with tempfile.TemporaryDirectory() as tmp:
            pdb = ''.join(f'HETATM{i:5d} {n:<4} LIG     1    {p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}  1.00  0.00          {n[0]:>2}\n'
                          for i, (n, p) in enumerate(((k, pos[k]) for k in B.TYPES), 1)) + 'END\n'
            (Path(tmp) / 'a.pdb').write_text(pdb)
            bin_ = Path(os.environ['AMBERHOME']) / 'bin/antechamber'
            subprocess.run([str(bin_), *'-i a.pdb -fi pdb -o a.mol2 -fo mol2 -at gaff -pf y -dr no -nc'.split(), str(charge)], cwd=tmp, capture_output=True)
            f = Path(tmp) / 'a.mol2'
            got = {x.split()[1]: x.split()[5] for x in f.read_text().split('@<TRIPOS>ATOM')[1].split('@')[0].strip().split('\n')} if f.exists() else {}
        amber[name] = got
        nb = {n: [a if b == n else b for a, b in (x.split() for x in B.BONDS) if n in (a, b)] for n in B.TYPES}
        x = {n: np.array(pos[n]) for n in B.TYPES}
        ring = [n for n in B.TYPES if n[0] in 'CN' and B.TYPES[n] in ('ca', 'nb')]
        c = np.array([x[n] for n in ring])
        flat = np.linalg.svd(c - c.mean(0))[1][-1] / 6**.5
        found = sum(np.linalg.norm(x[a] - x[b]) < (1.25 if 'H' in (a[0], b[0]) else 1.75) for i, a in enumerate(x) for b in list(x)[:i])
        check(name, 'bond list matches the shape', found == len(B.BONDS), f'{found} close pairs, {len(B.BONDS)} bonds; ring flat to {flat:.3f} A')
        PAR.setdefault(name, {})['types'] = {n: dict(used=B.TYPES[n], antechamber=got.get(n), neighbours=nb[n]) for n in B.TYPES}
    g, used = amber['methylpyridine'], MB.TYPES
    check('methylpyridine', 'atom types equal antechamber\'s', g == used, 'nb ring nitrogen, ca ring carbons, c3 methyl, h4 next to N, ha other ring H, hc methyl H' if g == used
          else str({n: (used[n], g.get(n)) for n in used if g.get(n) != used[n]}))
    g, used = amber['catechol'], CB.TYPES
    check('catechol', 'oxygen and hydrogen types equal antechamber\'s', all(g.get(n) == used[n] for n in used if n[0] in 'OH'), f"O {g.get('O1')}/{used['O1']}, H {g.get('H3')}/{used['H3']}")
    diff = {n: g.get(n) for n in used if g.get(n) != used[n]}
    lj = nonbon('gaff.dat')
    check('catechol', 'ring carbons typed aromatic (ca), not quinone', all(used[n] == 'ca' for n in used if n[0] == 'C'),
          f'antechamber gives {diff or "the same"}; Lennard-Jones and C4 the same either way: '
          + str(all(lj[v] == lj['ca'] and POL[v] == POL['ca'] for v in diff.values() if v)))


def topology(sysname, mol, water, t):
    """Points 2 and 3: the built file against the published numbers."""
    res, _, qfile, _, _, contact, charge = MOL[mol]
    W, types = WATER[water], [t.types[i] for i in t.lig]
    names = [t.names[i] for i in t.lig]
    gaff = mol != 'acetate'
    lj = nonbon('gaff.dat') if gaff else nonbon('parm10.dat')
    if not gaff:                                                             # equivalence line of parm10: C* and C share C's numbers, O2 has its own
        lj.setdefault('CT', lj.get('CT'))
    wl, il = nonbon(W['file']), nonbon(W['ion'])
    q = json.loads((D / qfile).read_text())['charges']
    zr, ze = il['Zn2+']
    PAR.setdefault(mol, {})[water] = {n: dict(type=ty, charge=round(float(t.q[i]), 6), rmin_half=round(float(t.rmin2[i]), 4), epsilon=round(float(t.eps[i]), 5),
                                              A_zn=float(t.Azn[i]), B_zn=float(t.Bzn[i]), C4_zn=round(float(t.Czn[i]), 3)) for n, ty, i in zip(names, types, t.lig)}
    o = t.oxy[0]
    h = [i for i in np.flatnonzero(t.res == t.res[o]) if t.z[i] == 1]
    PAR[mol][water]['Zn'] = dict(charge=float(t.q[t.zn]), rmin_half=round(float(t.rmin2[t.zn]), 4), epsilon=round(float(t.eps[t.zn]), 8))
    PAR[mol][water]['water O'] = dict(charge=round(float(t.q[o]), 4), rmin_half=round(float(t.rmin2[o]), 4), epsilon=round(float(t.eps[o]), 5), C4_zn=float(t.Czn[o]))
    dq = max(abs(t.q[i] - q[n]) for n, i in zip(names, t.lig))
    check(sysname, 'ligand charges = fitted charges', dq < 2e-6 and abs(t.q[t.lig].sum() - charge) < 1e-5, f'largest difference {dq:.1e} e, sum {t.q[t.lig].sum():+.5f}')
    qo = t.q[o] if water != 'opc' else -t.q[h].sum()
    wq = t.q[t.water].reshape(-1, len(np.flatnonzero(t.res == t.res[o])))
    good = abs(t.q[t.zn] - 2) < 1e-6 and np.ptp(wq, 0).max() < 1e-9 and abs(wq.sum(1)).max() < 1e-6 and (water == 'opc' or abs(qo - W['q']) < 1e-5)
    check(sysname, 'zinc 2+, water charges published, all waters alike', good, f'O {t.q[o]:.4f}, H {t.q[h[0]]:.4f}, {len(t.oxy)} waters')
    e = [max(abs(t.rmin2[i] - lj[ty][0]), abs(t.eps[i] - lj[ty][1])) for i, ty in zip(t.lig, types) if ty in lj]
    e += [abs(t.rmin2[t.zn] - zr), abs(t.eps[t.zn] - ze), abs(t.rmin2[o] - wl['OW'][0]), abs(t.eps[o] - wl['OW'][1])]
    miss = [ty for ty in types if ty not in lj]
    check(sysname, 'Lennard-Jones = published', max(e) < 2e-5 and not miss, f'largest difference {max(e):.1e}' + (f'; no entry read for {sorted(set(miss))}' if miss else ''))
    # zinc's pairs from the combining rules
    r = zr + t.rmin2
    ep = np.sqrt(ze * t.eps)
    rel = max(np.abs(t.Azn - ep * r**12).max() / t.Azn.max(), np.abs(t.Bzn - 2 * ep * r**6).max() / t.Bzn.max())
    check(sysname, 'zinc pairs follow the Lorentz-Berthelot rule', rel < 1e-5, f'largest relative difference {rel:.1e}')
    want = np.array([W['c4'] * POL[ty] / POL['OW'] for ty in t.types])
    k = np.arange(t.n) != t.zn
    d = np.abs(t.Czn - want)[k]
    check(sysname, 'C4 = zinc-water C4 x polarisability ratio, each atom', d.max() < 2e-3, f'largest difference {d.max():.1e}; water {t.Czn[o]:.1f}, '
          + ', '.join(f'{ty} {t.Czn[i]:.1f}' for ty, i in dict(zip(types, t.lig)).items()))
    check(sysname, 'C4 zero for every pair without zinc', max(map(abs, t.Czz)) == 0, f'{len(t.Czz)} type pairs')
    # bonded terms
    b, a = bonded('gaff.dat' if gaff else 'parm10.dat')
    ls = set(int(i) for i in t.lig)
    be = [(t.types[i], t.types[j], k_, r_) for i, j, k_, r_ in t.bonds if i in ls]
    ae = [(t.types[i], t.types[j], t.types[l], k_, r_) for i, j, l, k_, r_ in t.angles if i in ls]
    bad = [x for x in be if x[:2] not in b or max(abs(np.array(b[x[:2]]) - x[2:])) > .06] + [x for x in ae if x[:3] not in a or max(abs(np.array(a[x[:3]]) - x[3:])) > .06]
    check(sysname, 'ligand bonds and angles = published', not bad and len(be) >= len(t.lig) - 1, f'{len(be)} bonds, {len(ae)} angles' + (f'; differ: {bad[:3]}' if bad else ''))


def openmm_forces(sysname, mol, water, t, sim):
    """Point 4: indexing, units, groups, exclusions, double counting."""
    s = sim.system
    kinds = [type(f).__name__ for f in s.getForces()]
    c4 = [f for f in s.getForces() if isinstance(f, mm.CustomNonbondedForce)]
    nbs = [f for f in s.getForces() if isinstance(f, mm.NonbondedForce)]
    check(sysname, 'one 12-6 + Coulomb force and one C4 force', len(nbs) == 1 and len(c4) == 1 and 'c4' in c4[0].getEnergyFunction(), ', '.join(sorted(kinds)))
    nb, f4 = nbs[0], c4[0]
    top = list(sim.topology.atoms())
    same = all(a.name == n and a.index == i for i, (a, n) in enumerate(zip(top, t.names)))
    check(sysname, 'atom order equals the file, zinc found', same and len(top) == t.n and top[t.zn].element.symbol == 'Zn' and (t.z == 30).sum() == 1, f'{t.n} atoms, zinc is number {t.zn}')
    p = [nb.getParticleParameters(i) for i in range(t.n)]
    q = np.array([v[0]._value for v in p])
    sg = np.array([v[1]._value for v in p])
    ep = np.array([v[2]._value for v in p])
    on = t.eps > 0
    e = (np.abs(q - t.q).max(), np.abs(sg[on] - 2 * t.rmin2[on] / 2**(1 / 6) / 10).max(), np.abs(ep - t.eps * KCAL).max())
    check(sysname, 'charge, sigma, epsilon in OpenMM units', max(e) < 1e-5, 'largest difference %.0e e, %.0e nm, %.0e kJ/mol' % e)
    v = np.array([f4.getParticleParameters(i) for i in range(t.n)])
    want = t.Czn * KCAL * 1e-4
    want[t.zn] = 0
    d = np.abs(v[:, 0] - want).max()
    check(sysname, 'C4 per atom, kcal A^4 to kJ nm^4', d < 1e-9 and v[:, 1].sum() == 1 and v[t.zn, 1] == 1, f'largest difference {d:.0e} kJ nm^4')
    g = [f4.getInteractionGroupParameters(i) for i in range(f4.getNumInteractionGroups())]
    ok = len(g) == 1 and set(g[0][0]) == {t.zn} and set(g[0][1]) == set(range(t.n)) - {t.zn}
    check(sysname, 'C4 group: zinc with every other atom, once', ok, f'{len(g)} group, {len(g[0][0])} x {len(g[0][1])}')
    ex = t.exclusions()
    got = {}
    for i in range(nb.getNumExceptions()):
        a, b, qq, sig, eps = nb.getExceptionParameters(i)
        got[(min(a, b), max(a, b))] = (qq._value, sig._value, eps._value)
    wrong = set(ex) ^ set(got)
    bad = 0
    for k, dd in ex.items():
        if k not in got:
            continue
        i, j = k
        w = (q[i] * q[j] / 1.2, math.sqrt(ep[i] * ep[j]) / 2) if dd == 3 else (0., 0.)
        bad += abs(got[k][0] - w[0]) > 1e-5 or abs(got[k][2] - w[1]) > 1e-5
        if dd == 3 and got[k][2] > 0:
            bad += abs(got[k][1] - (sg[i] + sg[j]) / 2) > 1e-6
    e4 = {tuple(sorted(f4.getExclusionParticles(i))) for i in range(f4.getNumExclusions())}
    check(sysname, 'exclusions = pairs within 3 bonds; 1-4 scaled 1/1.2 and 1/2', not wrong and not bad, f'{len(ex)} pairs, {sum(d == 3 for d in ex.values())} of them 1-4; mismatches {len(wrong) + bad}')
    check(sysname, 'zinc excluded from nothing', not any(t.zn in k for k in got) and not any(t.zn in k for k in e4) and e4 == set(got), 'both forces share one exclusion list')
    con = {}
    for i in range(s.getNumConstraints()):
        a, b, r = s.getConstraintParameters(i)
        con[(min(a, b), max(a, b))] = r._value * 10
    W, o = WATER[water], t.oxy[0]
    hh = [i for i in np.flatnonzero(t.res == t.res[o]) if t.z[i] == 1]
    r = [con.get(tuple(sorted((int(o), int(h))))) for h in hh] + [con.get(tuple(sorted(map(int, hh))))]
    ok = None not in r and max(abs(r[0] - W['roh']), abs(r[1] - W['roh']), abs(r[2] - W['rhh'])) < 2e-3
    check(sysname, 'water geometry', ok, 'O-H %.4f %.4f, H-H %.4f A' % tuple(r))
    ok = nb.getNonbondedMethod() == nb.PME and abs(nb.getCutoffDistance()._value - 1) < 1e-9 and f4.getNonbondedMethod() == f4.CutoffPeriodic and abs(f4.getCutoffDistance()._value - 1) < 1e-9
    check(sysname, 'cutoffs 10 A and particle-mesh Ewald', ok and not nb.getUseSwitchingFunction(), f'Ewald tolerance {nb.getEwaldErrorTolerance()}')


def pair_energies(sysname, mol, water, t, sim, L, x0):
    """Point 5: zinc with the ligand, and zinc with one water, at fixed distances, everything else switched off."""
    contact = MOL[mol][5][0]
    lig = {t.names[i]: int(i) for i in t.lig}
    o = int(t.oxy[0])
    wat = np.flatnonzero(t.res == t.res[o])
    hs = [i for i in wat if t.z[i] == 1]
    table = {}
    for label, atoms, at, back in (('ligand', t.lig, lig[contact], None), ('water', wat, o, hs)):
        x = np.array(x0, float)
        mid = x[atoms].mean(0)
        x[atoms] -= L * np.round((x[atoms] - x[at]) / L)
        if back is not None:                                                 # zinc on the oxygen side, along the dipole
            v = x[at] - x[back].mean(0)
        else:
            v = x[at] - x[[i for i in atoms]].mean(0)
            other = [lig[n] for n in MOL[mol][5][1:2]]
            if mol in ('catechol', 'acetate') and other:                     # and also touching both oxygens is reached by the full-box shapes
                nb = [j if i == at else i for i, j, *_ in t.bonds if at in (i, j)][0]
                v = x[at] - x[nb]
        v /= np.linalg.norm(v)
        keep = np.r_[atoms, t.zn]
        rows = []
        for tight in (False, True):
            ctx = context(only(sim.system, keep, tight), L)
            e = []
            for d in (*DIST, 9.):
                y = x.copy()
                y[t.zn] = x[at] + d * v
                ctx.setPositions(y / 10)
                e.append(energy(ctx))
            rows.append(np.array(e) - e[-1])
            del ctx
        mine, parts = [], []
        for d in (*DIST, 9.):
            y = x.copy()
            y[t.zn] = x[at] + d * v
            lj, c4 = zinc_terms(t, y, L, np.asarray(atoms))
            r = np.linalg.norm(y[atoms] - y[t.zn], axis=1)
            parts.append((float(COUL * 2 * (t.q[atoms] / r).sum()), lj, c4))
            mine.append(ewald(y[keep], t.q[keep], L) + lj + c4)
        mine = np.array(mine) - mine[-1]
        dt, dp = np.abs(rows[1] - mine).max(), np.abs(rows[0] - mine).max()
        check(sysname, f'zinc-{label} energy at 8 distances', dt < .01 and dp < .1,
              f'largest difference {dt:.4f} kcal/mol, {dp:.4f} with the run\'s Ewald setting; at 2.0 A {rows[1][1]:.2f} against {mine[1]:.2f}')
        table[label] = [dict(distance=d, contact_atom=t.names[at], openmm=round(float(a), 4), openmm_run_setting=round(float(b), 4), independent=round(float(c), 4),
                             coulomb=round(p[0], 3), lj=round(p[1], 3), c4=round(p[2], 3)) for d, a, b, c, p in zip(DIST, rows[1], rows[0], mine, parts)]
    PAR[mol].setdefault('pair_energies', {})[water] = table


def full_box(sysname, mol, water, t, sim, xs, bs):
    """Whole boxes in saved shapes: C4 against NumPy, steering against NumPy, total against sander."""
    s = copy(sim.system)
    nb, f4 = forces(s)['NonbondedForce'], forces(s)['CustomNonbondedForce4']
    for f in s.getForces():
        f.setForceGroup(0)
    nb.setEwaldErrorTolerance(1e-6)
    f4.setForceGroup(1)
    bias = [f for f in s.getForces() if isinstance(f, mm.CustomCVForce)][0]
    bias.setForceGroup(2)
    ctx = context(s, np.diag(bs[0]) * 10, 'CPU')
    every = np.flatnonzero(np.arange(t.n) != t.zn)
    d4, tot, cvd, ex = [], [], [], 0.
    lig = {t.names[i]: int(i) for i in t.lig}
    for x, b in zip(xs, bs):
        L = np.diag(b) * 10.
        ctx.setPeriodicBoxVectors(*b)
        ctx.setPositions(x)
        y = np.array(x, float) * 10
        d4.append(energy(ctx, 1 << 1) - zinc_terms(t, y, L, every)[1])
        tot.append(energy(ctx, 1 | 2))

        def dist(i, j):
            d = y[i] - y[j]
            return np.linalg.norm(d - L * np.round(d / L))
        n = (1 / (1 + np.exp((np.array([dist(t.zn, o) for o in t.oxy]) - 2.6) / .15)))
        n = n.sum()
        want = {'acetate': lambda: (dist(t.zn, lig['C2']), n), 'citrate': lambda: (dist(t.zn, lig['C3']), n, dist(t.zn, lig['O7'])),
                'methylpyridine': lambda: (dist(t.zn, lig['N1']), n, dist(t.zn, lig['N1']))}.get(mol)
        cv = bias.getCollectiveVariableValues(ctx)
        cv = [cv[0] * 10, cv[1]] + [v * 10 for v in cv[2:]]
        if want is None:                                                     # distance to the middle of two carbons; farther oxygen (catechol) or acid group (phthalate)
            c = ('C1', 'C2') if mol == 'catechol' else ('C7', 'C8')              # ring carbons, or the two acid carbons
            m = y[t.zn] + np.mean([(lambda d: d - L * np.round(d / L))(y[lig[k]] - y[t.zn]) for k in c], 0)
            w = [np.linalg.norm(m - y[t.zn]), n]
            w.append(max(dist(t.zn, lig[k]) for k in (('O1', 'O2') if mol == 'catechol' else c)))
        else:
            w = want()
        cvd.append(np.abs(np.array(cv) - w).max())
    check(sysname, 'C4 energy of the whole box', np.abs(d4).max() < 2e-3, f'largest difference {np.abs(d4).max():.1e} kcal/mol, 3 shapes')
    check(sysname, 'steered distance and water count', max(cvd) < 2e-3, f'largest difference {max(cvd):.1e}')
    amb = np.array([sander(D / MOL[mol][3] / water / 'system.prmtop', np.array(x, float) * 10, np.diag(b) * 10.) for x, b in zip(xs, bs)])
    d = np.array(tot) - amb
    check(sysname, 'total energy against Amber\'s own engine (sander)', np.abs(d).max() < .1,
          f'OpenMM minus sander {d.round(3).tolist()} kcal/mol of about {amb[0]:.0f}')
    return dict(openmm=np.round(tot, 3).tolist(), sander=np.round(amb, 3).tolist())


def broken(t, sim, L, x0):
    """Deliberate faults in a copy. The zinc-water comparison has to notice each one."""
    o = int(t.oxy[0])
    wat = np.flatnonzero(t.res == t.res[o])
    hs = [i for i in wat if t.z[i] == 1]
    x = np.array(x0, float)
    v = x[o] - x[hs].mean(0)
    v /= np.linalg.norm(v)
    keep = np.r_[wat, t.zn]

    def diff(fault):
        s = only(sim.system, keep, True)
        f = forces(s)
        fault(s, f['NonbondedForce'], f['CustomNonbondedForce4'])
        ctx, e, m = context(s, L), [], []
        for d in (2., 9.):
            y = x.copy()
            y[t.zn] = x[o] + d * v
            ctx.setPositions(y / 10)
            e.append(energy(ctx))
            m.append(ewald(y[keep], t.q[keep], L) + sum(zinc_terms(t, y, L, wat)))
        return abs(e[0] - e[1] - m[0] + m[1])

    def scale(k):
        def g(s, nb, f4):
            f4.setParticleParameters(o, [f4.getParticleParameters(o)[0] * k, 0.])
        return g

    def shifted(s, nb, f4):
        a, b = f4.getParticleParameters(o), f4.getParticleParameters(hs[0])
        f4.setParticleParameters(o, b)
        f4.setParticleParameters(int(hs[0]), a)

    def excluded(s, nb, f4):
        nb.addException(int(t.zn), o, 0., .1, 0.)
        f4.addExclusion(int(t.zn), o)
    base = diff(lambda *a: None)
    got = {'C4 counted twice': diff(lambda s, nb, f4: s.addForce(mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(f4)))), 'C4 left out': diff(scale(0.)),
           'C4 in the wrong unit (factor 4.184)': diff(scale(4.184)), 'C4 one atom off': diff(shifted), 'zinc and water excluded': diff(excluded)}
    check('self-test', 'five deliberate faults are all caught', base < .01 and min(got.values()) > .1, f'no fault {base:.4f}; ' + ', '.join(f'{k} {v:.1f}' for k, v in got.items()) + ' kcal/mol')


def main():
    chemistry()
    shapes = np.load(HERE / 'inputs/shapes.npz')
    amber = {}
    for mol, (_, waters, _, folder, build, *_) in MOL.items():
        for water in waters:
            name = f'{mol} {water}'
            f = D / folder / water
            t = Top(f / 'system.prmtop')
            xs, bs = shapes[f'{mol}_{water}_x'], shapes[f'{mol}_{water}_b']
            topology(name, mol, water, t)
            sim = build(f, 'CPU')[0]
            openmm_forces(name, mol, water, t, sim)
            L = np.diag(bs[0]) * 10.
            pair_energies(name, mol, water, t, sim, L, np.array(xs[0], float) * 10)
            amber[name] = full_box(name, mol, water, t, sim, xs, bs)
            if name == 'methylpyridine spce':
                broken(t, sim, L, np.array(xs[0], float) * 10)
            del sim
    PAR['whole_box_energies'] = amber
    out = HERE / 'results'
    out.mkdir(exist_ok=True)
    (out / 'checks.json').write_text(json.dumps(ROWS, indent=1) + '\n')
    (out / 'parameters.json').write_text(json.dumps(PAR, indent=1) + '\n')
    bad = [r for r in ROWS if not r['ok']]
    lines = [f'# Automated checks: {len(ROWS) - len(bad)} pass, {len(bad)} fail', '', '| Result | System | Check | Detail |', '|--|--|--|--|']
    lines += [f"| {'pass' if r['ok'] else '**FAIL**'} | {r['system']} | {r['check']} | {r['detail']} |" for r in sorted(ROWS, key=lambda r: r['ok'])]
    (out / 'checks.md').write_text('\n'.join(lines) + '\n')
    print(f'{len(ROWS) - len(bad)} pass, {len(bad)} fail')
    sys.exit(bool(bad))


if __name__ == '__main__':
    main()
