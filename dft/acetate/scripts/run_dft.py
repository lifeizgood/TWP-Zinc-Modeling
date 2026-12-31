"""PBE0-D3(BJ) with IEF-PCM water in PySCF: optimise, frequencies, energies.

Stages (run in this order; finished work is skipped, stopped work resumes):
  opt    optimise the xtb shapes with def2-SVP
  freq   def2-SVP Hessian at that shape; any imaginary mode is followed downhill,
         the shape re-optimised and the Hessian repeated
  sp     def2-TZVP energy at the def2-SVP shape
  tzopt  def2-TZVP re-optimisation starting from the def2-SVP shape
"""
import gc
import json
import os
import subprocess
import sys
import time

if '--threads' in sys.argv:
    n = sys.argv[sys.argv.index('--threads') + 1]
    for var in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[var] = n

import numpy as np
from ase.io import read, write

from common import coordination, load_species, load_system, parser

EV, ANG = 27.211386245988, 0.529177210544
BASIS = {'svp': 'def2-svp', 'tzvp': 'def2-tzvp'}
METHOD = 'PBE0-D3(BJ)/{} IEF-PCM(eps=78.3553), density fitting, grid level 3'


SMD_GRID = 590      # surface points per atom; --smd-grid 302 (the IEF-PCM value) for large clusters


def make_mf(atoms, charge, mult, basis, memory, solvent='IEF-PCM', quick=False):
    """quick: coarser grids, used only to approach a minimum before the full settings."""
    import fast_pcm  # noqa: F401
    from pyscf import gto
    mol = gto.M(atom=list(zip(atoms.get_chemical_symbols(), atoms.positions)), basis=basis,
                charge=charge, spin=mult - 1, verbose=0, max_memory=memory)
    mf = (mol.RKS if mult == 1 else mol.UKS)(xc='pbe0', disp='d3bj')
    mf = mf.density_fit(auxbasis='def2-universal-jkfit')
    if solvent == 'SMD':
        mf = mf.SMD()
        mf.with_solvent.solvent = 'water'
        mf.with_solvent.sasa_ng = SMD_GRID
    elif solvent != 'gas':
        mf = mf.PCM()
        mf.with_solvent.method = solvent
        mf.with_solvent.eps = 78.3553
    mf.grids.level = 1 if quick else 3
    mf.conv_tol = 1e-8 if quick else 1e-9
    if len(atoms) > 40:     # solvent integrals may be single precision: energy noise 2e-7 hartree
        mf.conv_tol, mf.conv_tol_grad = 1e-6, 1e-4
    if quick and solvent != 'gas':
        mf.with_solvent.lebedev_order = 17
    return mf


class DFT:
    """Energy and forces with the previous density as the next guess."""
    def __init__(self, charge, mult, basis, memory, quick=False):
        self.args = charge, mult, basis, memory
        self.quick = quick
        self.dm = None

    def __call__(self, atoms):
        mf = make_mf(atoms, *self.args, quick=self.quick)
        mf.kernel(dm0=self.dm)
        if not mf.converged:
            mf = mf.newton()
            mf.kernel()
        assert mf.converged, 'SCF did not converge'
        self.dm = mf.make_rdm1()
        if len(atoms) > 40 and mf.with_solvent._intermediates:
            mf.with_solvent._intermediates.pop('v_pack', None)      # frees gigabytes for the gradient
        g = mf.nuc_grad_method().kernel()
        return mf.e_tot, -g * EV / ANG      # hartree, eV/angstrom


def optimise(atoms, dft, charge, ckpt, log, fmax=.02, max_steps=100, trust=.15, prior=None):
    """Optimise with delta_opt; every DFT point is saved, so a stopped run resumes.

    prior: a DeltaGP from a coarser run, used as the starting correction.
    Returns the result and the fitted DeltaGP.
    """
    from tblite.ase import TBLite

    from delta_opt import DeltaGP, minimise
    base = atoms.copy()
    base.calc = TBLite(method='GFN2-xTB', charge=charge, accuracy=.1, verbosity=0, solvation=('alpb', 'water'))

    def xtb(x):
        base.positions = x
        e, f = base.get_potential_energy(), base.get_forces()
        if prior is not None:
            ep, fp = prior(x)
            e, f = e + ep, f + fp
        return e, f
    x, seen = atoms.positions.copy(), []
    if ckpt.exists():
        c = np.load(ckpt)
        x, seen = c['next'], list(zip(c['x'], c['e'], c['f']))
    gp = DeltaGP()

    def learn(point):
        ex, fx = xtb(point[0])
        gp.add(point[0], point[1] * EV - ex, point[2] - fx)
    for pt in seen:
        learn(pt)

    def model(y):
        (ex, fx), (ed, fd) = xtb(y), gp(y)
        return ex + ed, fx + fd
    for k, (xk, ek, fk) in enumerate(seen):
        force = np.linalg.norm(fk, axis=1).max()
        if force < fmax:
            atoms.positions = xk
            return {'energy': float(ek), 'fmax': float(force), 'steps': k + 1, 'converged': True}, gp
    for step in range(len(seen), max_steps):
        a = atoms.copy()
        a.positions = x
        t = time.time()
        e, f = dft(a)
        force = np.linalg.norm(f, axis=1).max()
        print(f'  step {step} E={e:.8f} fmax={force:.4f} {time.time() - t:.0f}s', file=log, flush=True)
        if force < fmax:
            atoms.positions = x
            seen.append((x, e, f))
            learn(seen[-1])
            np.savez(ckpt, x=[p[0] for p in seen], e=[p[1] for p in seen], f=[p[2] for p in seen], next=x)
            return {'energy': float(e), 'fmax': float(force), 'steps': step + 1, 'converged': True}, gp
        if seen and e > min(p[1] for p in seen) + 2e-4:
            trust = max(trust / 2, .05)
        seen.append((x, e, f))
        learn(seen[-1])
        x = minimise(min(seen, key=lambda p: p[1])[0], model, trust)
        np.savez(ckpt, x=[p[0] for p in seen], e=[p[1] for p in seen], f=[p[2] for p in seen], next=x)
    raise RuntimeError(f'not converged in {max_steps} steps (fmax {force:.4f})')


def normal_modes(atoms, hess_au):
    """Wavenumbers (imaginary as negative) and Cartesian modes, rotations removed.

    hess_au: (3N, 3N) in hartree/bohr^2.
    """
    from ase.data import atomic_masses
    m = atomic_masses[atoms.numbers] * 1822.888486
    x = atoms.positions / ANG
    x = x - np.average(x, axis=0, weights=m)
    s = np.repeat(np.sqrt(m), 3)
    tr = [np.kron(np.sqrt(m), e) for e in np.eye(3)]
    tr += [(np.cross(e, x) * np.sqrt(m)[:, None]).ravel() for e in np.eye(3)]
    u, sv, _ = np.linalg.svd(np.array(tr).T, full_matrices=True)
    vib = u[:, int((sv > 1e-6 * sv[0]).sum()):]
    w, v = np.linalg.eigh(vib.T @ (hess_au / np.outer(s, s)) @ vib)
    freq = np.sign(w) * np.sqrt(abs(w)) * 219474.6313632
    return freq, (vib @ v) / s[:, None]


def dft_hessian(atoms, charge, mult, memory, coarse_response=True):
    """Analytic Hessian, hartree/bohr^2.

    coarse_response: the orbital-response equations (only) use a level-1 grid and
    a 1e-6 tolerance, the usual practice for DFT frequencies.
    """
    from pyscf import dft
    mf = make_mf(atoms, charge, mult, BASIS['svp'], memory)
    mf.conv_tol = 1e-10
    mf.kernel()
    n = 3 * len(atoms)
    hobj = mf.Hessian()
    if coarse_response:
        mf.conv_tol_cpscf = 1e-6
        fine, coarse = mf.grids, dft.gen_grid.Grids(mf.mol)
        coarse.level = 1
        solve = hobj.solve_mo1

        def solve_coarse(*args, **kwargs):
            hobj.base.grids = coarse
            try:
                return solve(*args, **kwargs)
            finally:
                hobj.base.grids = fine
        hobj.solve_mo1 = solve_coarse
    h = hobj.kernel().transpose(0, 2, 1, 3).reshape(n, n)
    return (h + h.T) / 2


def write_json(path, data):
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(data, indent=1))
    tmp.replace(path)


def describe(atoms, system, kind):
    if kind != 'complex':
        return None
    c = coordination(atoms, system['metal']['symbol'], system['metal']['bond_cutoff'])
    c.pop('fragments')
    return c


def job(args, sp):
    """One species, one stage."""
    root, name, conf = args.root, sp['name'], args.worker.split('__')[1]
    tag = f'{name}__{conf}'
    system = load_system(root)
    q, mult = sp['charge'], sp['multiplicity']
    svp_xyz = root / f'structures/dft_svp/{tag}.xyz'
    svp_json, hess_file = root / f'outputs/svp/{tag}.json', root / f'outputs/svp/{tag}.hess.npz'
    log = open(root / f"outputs/{'svp' if args.stage in ('opt', 'freq') else 'tzvp'}/{tag}.log", 'a')
    ck = args.scratch / f'{tag}.{args.stage}.npz'
    t0 = time.time()
    print(f'{args.stage} started {time.ctime()}, {args.threads} threads', file=log, flush=True)

    def save_shape(atoms, path, energy):
        write(path, atoms, format='extxyz', columns=['symbols', 'positions'],
              comment=f'{tag} charge={q} multiplicity={mult} E={energy:.8f} Ha')

    if args.stage == 'opt':
        a = read(root / f'structures/xtb/{name}.xyz', index=int(conf[1:]) - 1)
        a.info.clear()
        print('  approach with coarse grids', file=log, flush=True)
        r0, gp = optimise(a, DFT(q, mult, BASIS['svp'], args.memory, quick=True), q,
                      args.scratch / f'{tag}.quick.npz', log, fmax=args.fmax)
        if not args.coarse:
            print('  finish with full grids', file=log, flush=True)
        if args.coarse:
            r = {**r0, 'grids': 'coarse'}
        else:
            r, _ = optimise(a, DFT(q, mult, BASIS['svp'], args.memory), q, ck, log, trust=.05, prior=gp)
            r['coarse_steps'] = r0['steps']
        save_shape(a, svp_xyz, r['energy'])
        write_json(svp_json, {'name': name, 'conformer': conf, 'charge': q, 'multiplicity': mult,
                              'method': METHOD.format('def2-SVP'), 'opt': r,
                              'coordination': describe(a, system, sp['kind']), 'seconds_opt': time.time() - t0})
    elif args.stage == 'freq':
        data = json.loads(svp_json.read_text())
        a = read(svp_xyz)
        a.info.clear()
        fixes = data.get('imaginary_fixes', [])
        if 'frequencies_cm' not in data and data['opt']['fmax'] > .005:
            # settle floppy motions first; this avoids most spurious imaginary modes
            tight = args.scratch / f'{tag}.tight.npz'
            dft = DFT(q, mult, BASIS['svp'], args.memory)
            try:
                r, _ = optimise(a, dft, q, tight, log, fmax=.005, trust=.05, max_steps=25)
            except RuntimeError:        # very flat surface: take the smallest-force point, the Hessian decides
                c = np.load(tight)
                best = float(np.linalg.norm(c['f'], axis=2).max(1).min()) + 1e-6
                r, _ = optimise(a, dft, q, tight, log, fmax=best, trust=.05)
            save_shape(a, svp_xyz, r['energy'])
            data.update(opt=r, coordination=describe(a, system, sp['kind']))
            write_json(svp_json, data)
        for attempt in range(6):
            saved = np.load(hess_file) if hess_file.exists() else None
            if saved is not None and np.allclose(saved['positions'], a.positions, atol=1e-6):
                h = saved['hess']       # resuming after a stop
            else:
                h = dft_hessian(a, q, mult, args.memory)
            freq, modes = normal_modes(a, h)
            imag = [float(f) for f in freq if f < 0]
            print(f'  Hessian {attempt}: lowest {np.round(freq[:4], 1)} {time.time() - t0:.0f}s', file=log, flush=True)
            data.update(frequencies_cm=[round(float(f), 2) for f in freq], imaginary=imag,
                        imaginary_fixes=fixes, seconds_freq=time.time() - t0)
            np.savez_compressed(hess_file, hess=h, positions=a.positions)
            write_json(svp_json, data)
            if not imag:
                break
            # step down each imaginary mode, then re-optimise
            b = a.copy()
            push = .15 * (len(fixes) + 1) * (-1)**len(fixes)
            for k in range(len(imag)):
                d = modes[:, k].reshape(-1, 3)
                b.positions += d / np.linalg.norm(d, axis=1).max() * push
            fixes = fixes + [imag]
            ck2 = args.scratch / f'{tag}.fix{len(fixes)}.npz'
            dft = DFT(q, mult, BASIS['svp'], args.memory)
            r, _ = optimise(b, dft, q, ck2, log, fmax=.005, trust=.05)
            a = b
            save_shape(a, svp_xyz, r['energy'])
            data.update(opt=r, coordination=describe(a, system, sp['kind']), imaginary_fixes=fixes)
            write_json(svp_json, data)
    elif args.stage == 'sp':
        a = read(svp_xyz)
        mf = make_mf(a, q, mult, BASIS['tzvp'], args.memory, args.solvent)
        guess = None
        if len(a) > 40:     # start from a cheap def2-SVP density; saves cycles, not used otherwise
            from pyscf.scf.addons import project_dm_nr2nr
            small = make_mf(a, q, mult, BASIS['svp'], args.memory, args.solvent, quick=True)
            small.kernel()
            guess = project_dm_nr2nr(small.mol, small.make_rdm1(), mf.mol)
            small.with_solvent._intermediates.clear()      # gigabytes, and kept alive by reference cycles
            del small
            gc.collect()
        mf.kernel(dm0=guess)
        assert mf.converged
        key = 'sp' if args.solvent == 'IEF-PCM' else f'sp_{args.solvent.lower()}'
        path = root / f'outputs/tzvp/{tag}.json'
        data = json.loads(path.read_text()) if path.exists() else {'name': name, 'conformer': conf}
        data[key] = {'energy': mf.e_tot, 'geometry': 'def2-SVP', 'solvent': args.solvent,
                     **({'surface_points_per_atom': SMD_GRID} if args.solvent == 'SMD' else {}),
                     'method': METHOD.format('def2-TZVP').replace('IEF-PCM', args.solvent) if args.solvent in ('IEF-PCM', 'C-PCM', 'COSMO')
                     else METHOD.format('def2-TZVP').replace('IEF-PCM(eps=78.3553)', args.solvent),
                     'svp_energy': json.loads(svp_json.read_text())['opt']['energy'],
                     'seconds': time.time() - t0}
        write_json(path, data)
    elif args.stage == 'tzopt':
        a = read(svp_xyz)
        a.info.clear()
        r, _ = optimise(a, DFT(q, mult, BASIS['tzvp'], args.memory), q, ck, log, trust=.05)
        save_shape(a, root / f'structures/dft_tzvp/{tag}.xyz', r['energy'])
        path = root / f'outputs/tzvp/{tag}.json'
        data = json.loads(path.read_text()) if path.exists() else {'name': name, 'conformer': conf}
        data['tzopt'] = {**r, 'geometry': 'def2-TZVP', 'method': METHOD.format('def2-TZVP'),
                         'coordination': describe(a, system, sp['kind']), 'seconds': time.time() - t0}
        write_json(path, data)
    print(f'{args.stage} finished {time.time() - t0:.0f}s', file=log, flush=True)


def done(root, tag, stage, solvent):
    f = root / f"outputs/{'svp' if stage in ('opt', 'freq') else 'tzvp'}/{tag}.json"
    if not f.exists():
        return False
    d = json.loads(f.read_text())
    if stage == 'opt':
        return d.get('opt', {}).get('converged', False)
    if stage == 'freq':
        return 'imaginary' in d and not d['imaginary']
    if stage == 'sp':
        # out of date if the def2-SVP shape changed afterwards (imaginary-mode fix)
        rec = d.get('sp' if solvent == 'IEF-PCM' else f'sp_{solvent.lower()}', {})
        now = json.loads((root / f'outputs/svp/{tag}.json').read_text())['opt']['energy']
        return rec.get('svp_energy') == now
    return 'tzopt' in d


def main():
    from pathlib import Path
    p = parser(__doc__)
    p.add_argument('--stage', required=True, choices=['opt', 'freq', 'sp', 'tzopt'])
    p.add_argument('--only', default='', help='comma-separated names or name__c1 tags')
    p.add_argument('--jobs', type=int, default=4, help='species run at the same time')
    p.add_argument('--threads', type=int, default=1, help='cores per species')
    p.add_argument('--memory', type=int, default=3300, help='MB per species')
    p.add_argument('--solvent', default='IEF-PCM', choices=['IEF-PCM', 'SMD', 'gas', 'C-PCM', 'COSMO'])
    p.add_argument('--smd-grid', type=int, default=590, choices=[302, 590], help='same value for every species of a reaction')
    p.add_argument('--fmax', type=float, default=.02, help='eV/A, opt stage')
    p.add_argument('--coarse', action='store_true', help='opt stage: stop after the coarse-grid optimisation (large clusters)')
    p.add_argument('--scratch', type=Path, default=None, help='restart files')
    p.add_argument('--worker', default='', help=__import__('argparse').SUPPRESS)
    args = p.parse_args()
    args.scratch = args.scratch or args.root / 'scratch'
    for d in ('structures/dft_svp', 'structures/dft_tzvp', 'outputs/svp', 'outputs/tzvp'):
        (args.root / d).mkdir(parents=True, exist_ok=True)
    args.scratch.mkdir(exist_ok=True)
    species = {s['name']: s for s in load_species(args.root)}
    if args.worker:
        global SMD_GRID
        SMD_GRID = args.smd_grid
        return job(args, species[args.worker.split('__')[0]])
    tags = []
    for name, s in species.items():
        n = len(read(args.root / f'structures/xtb/{name}.xyz', index=':'))
        tags += [(s['atoms'], f'{name}__c{k + 1}') for k in range(n)]
    only = set(filter(None, args.only.split(',')))
    dup = args.root / 'outputs/svp/duplicates.json'
    skip = json.loads(dup.read_text()) if dup.exists() and args.stage != 'opt' else {}
    todo = [t for _, t in sorted(tags, reverse=True)
            if (not only or t in only or t.split('__')[0] in only) and t not in skip
            and not done(args.root, t, args.stage, args.solvent)]
    print(len(todo), 'to do:', ' '.join(todo), flush=True)
    running, failed = {}, []
    while todo or running:
        while todo and len(running) < args.jobs:
            tag = todo.pop(0)
            cmd = [sys.executable, __file__, '--root', str(args.root), '--stage', args.stage, '--worker', tag,
                   '--threads', str(args.threads), '--memory', str(args.memory), '--solvent', args.solvent, '--smd-grid', str(args.smd_grid),
                   '--scratch', str(args.scratch), '--fmax', str(args.fmax)] + ['--coarse'] * args.coarse
            err = open(args.scratch / f'{tag}.{args.stage}.err', 'w')
            running[tag] = subprocess.Popen(cmd, stderr=err, stdout=err), time.time()
        for tag, (proc, t) in list(running.items()):
            if proc.poll() is not None:
                del running[tag]
                ok = proc.returncode == 0
                failed += [] if ok else [tag]
                print(time.strftime('%H:%M'), tag, args.stage, 'done' if ok else 'FAILED', f'{time.time() - t:.0f}s', flush=True)
        time.sleep(2)
    print('finished; failed:', failed or 'none', flush=True)


if __name__ == '__main__':
    main()
