"""Independent checks of Model 3's binding-energy analysis. Reads finished runs; simulates nothing.

  python verify_analysis.py            all molecules; writes ../results/analysis.json and analysis.md
For every finished run: the steering energy against OpenMM, the MBAR equations against a second solver, overlap of windows, effective sample size,
the standard-state step, trips between bound and free, and what counts as bound. A made-up system with an exactly known answer goes through the same code.
"""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
D = HERE.parent
RUNS = {'acetate': ['tip3p', 'spce', 'opc'], 'citrate': [f'{w}_{k}' for w in ('tip3p', 'spce') for k in (1, 2, 3)], 'phthalate': ['tip3p_1', 'spce_1'],
        'catechol': ['spce_1'], 'methylpyridine': ['spce_1']}
MODULE = {'citrate': 'citrate_binding', 'phthalate': 'phthalate_binding', 'catechol': 'catechol_binding', 'methylpyridine': 'mepy_binding'}


def newton(u, N):
    """MBAR by Newton steps with line search (float64), written apart from the project's BFGS solver. Returns f and the largest violated equation."""
    from scipy.special import logsumexp
    f, logn = np.zeros(len(N)), np.log(N)

    def parts(f):
        q = logn[:, None] + f[:, None] - u
        d = logsumexp(q, 0)
        P = np.exp(q - d)
        return d.sum() - N @ f, P
    for _ in range(300):
        f = -logsumexp(-u - logsumexp(logn[:, None] + f[:, None] - u, 0), 1)
        f -= f[0]
    val, P = parts(f)
    for _ in range(200):
        g = P.sum(1) - N
        if np.abs(g / N).max() < 1e-10:
            break
        H = np.diag(P.sum(1)) - P @ P.T
        step = np.zeros(len(N))
        step[1:] = -np.linalg.lstsq(H[1:, 1:], g[1:], rcond=None)[0]
        t = 1.
        while t > 1e-10:
            v2, P2 = parts(f + t * step)
            if v2 <= val + 1e-9:
                break
            t /= 2
        f, val, P = f + t * step, v2, P2
    return f, float(np.abs((P.sum(1) - N) / N).max()), P


def exact_case(mod, solve, acetate, rng, zz, eps, L):
    """Samples drawn from a made-up free-energy surface through the module's own windows. True answer by direct integration."""
    r = np.arange(1.8, 15.5, .02)
    w = mod.windows()
    RT = mod.RT if hasattr(mod, 'RT') else .0019872043 * 298.15
    centre = 3.1 if acetate else 2.3            # where the steered windows can hold it: a well they cannot follow leaves windows without overlap
    W = -6. * np.exp(-((r - centre) / .45)**2) + 60 * np.clip(centre - .5 - r, 0, None)**2 - 332.0637 * zz / eps * (1 / np.maximum(r, 4) + (0 if acetate else 2 * np.pi / 3 * r**2 / L**3))
    n = np.arange(1.8, 6.4, .05)
    Wn = 3. * (n - np.where(r < centre + .8, 4.6, 5.8)[:, None])**2                   # count follows distance
    norm = -RT * np.log(np.exp(-Wn / RT).sum(1))
    logp = -(W - 0)[:, None] / RT - (Wn - norm[:, None]) / RT + 2 * np.log(r)[:, None]
    x = np.stack(np.broadcast_arrays(r[:, None], n[None]), -1).reshape(-1, 2)
    if not acetate:
        x = np.c_[x, x[:, 0]]                                                         # third distance equals the first
    lp = logp.ravel()
    out = []
    for v in w:
        q = lp - mod.bias_energy(v, x)[0]
        q = np.exp(q - q.max())
        out.append(x[rng.choice(len(x), 1500, p=q / q.sum())] )
    R = 6.5 if acetate else 8.
    true = -RT * np.log(6.02214e-4 * (4 * np.pi * r**2 * np.exp(-W / RT))[r < R].sum() * .02)
    got = solve(out)
    return float(got), float(true)


def one(mol):
    rows, info = [], {}

    def check(system, what, ok, detail):
        rows.append(dict(system=system, check=what, ok=bool(ok), detail=detail))
        print('PASS' if ok else 'NOTE', '|', system, '|', what, '|', detail, flush=True)
    for s in ('acetate', 'citrate', 'phthalate', 'catechol', 'methylpyridine'):
        sys.path.insert(0, str(D / s / 'scripts'))
    import md_binding as A
    ac = mol == 'acetate'
    if ac:
        M = A
    else:
        mod = __import__(MODULE[mol])
        M = mod if mol == 'citrate' else mod.C
    zz = {'acetate': 2., 'citrate': 6., 'phthalate': 4., 'catechol': 4., 'methylpyridine': 0.}[mol]
    R = 6.5 if ac else 8.
    # exact made-up system
    rng = np.random.default_rng(7)
    got, true = exact_case(M, (lambda s: A.free_energy(s, 71.)['dG']) if ac else (lambda s: M.free_energy(np.array(s), 71., 41.)[0]['dG']), ac, rng, zz, 71., 41.)
    check(mol, 'made-up system with a known answer', abs(got - true) < .15, f'analysis {got:.3f}, exact {true:.3f} kcal/mol')
    for run in RUNS[mol]:
        water = run.split('_')[0]
        name = f'{mol} {run}'
        if ac:
            rec = json.loads((D / f'acetate/models/explicit_md/outputs/{run}/traces.json').read_text())
            cv = np.array([np.array(s)[len(s) // 5:].reshape(-1, 2) for s in rec['x']])
            res = json.loads((D / f'acetate/models/explicit_md/results/{run}.json').read_text())
            L, walk, folder = None, None, D / 'acetate/models/explicit_md/inputs' / water
        else:
            z = np.load(D / f'{mol}/outputs/{run}/traces.npz')
            a = int(.2 * z['cv'].shape[1])
            cv = z['cv'][:, a:].reshape(len(z['cv']), -1, 3).astype(float)
            res = json.loads((D / f'{mol}/results/{run}.json').read_text())
            L, walk, folder = float(z['volume'][:, a:].mean())**(1 / 3) * 10, z['walkers'], D / mol / 'inputs' / water
        w, eps = M.windows(), A.EPS[water]
        x = cv.reshape(-1, cv.shape[2])
        # steering energy: the formula in the analysis against the force used in the run
        sim, bias = (A.build(folder, 8) if ac else M.build(folder, 'CPU', threads=8))[:2]
        for f in sim.system.getForces():
            f.setForceGroup(0)
        bias.setForceGroup(3)
        sim.context.reinitialize(preserveState=True)
        sh = np.load(HERE / 'inputs/shapes.npz')
        worst = 0.
        for xs, b in zip(sh[f'{mol}_{water}_x'], sh[f'{mol}_{water}_b']):
            sim.context.setPeriodicBoxVectors(*b)
            sim.context.setPositions(xs)
            c = np.array(bias.getCollectiveVariableValues(sim.context))
            c = c * np.array([10, 1, 10][:len(c)])
            for i in range(0, len(w), 7):
                M.set_window(sim.context, w[i])
                e = sim.context.getState(energy=True, groups=1 << 3).getPotentialEnergy()._value / 4.184
                mine = float(M.bias_energy(w[i], c)[0, 0]) * A.RT
                worst = max(worst, abs(e - mine) / max(1, abs(mine)))
        del sim
        check(name, 'steering energy in the analysis = steering in the run', worst < 1e-4, f'largest relative difference {worst:.0e}')
        # MBAR
        N = np.full(len(w), cv.shape[1], float)
        u = M.bias_energy(w, x)
        f, left, P = newton(u, N)
        from scipy.special import logsumexp
        lw = -logsumexp(np.log(N)[:, None] + f[:, None] - u, 0)
        p = np.exp(lw - logsumexp(lw))
        _, p0 = A.mbar([s for s in cv]) if ac else M.mbar(cv)
        r = x[:, 0]
        lo, hi = (9., 11.5) if ac else (10.5, 14.)
        g = np.linspace(lo, hi, 20001)
        W = np.zeros_like(g) if zz == 0 else -332.0637 * zz / eps * (1 / g + (0 if ac else 2 * np.pi / 3 * g**2 / L**3))
        free = np.trapezoid(4 * np.pi * g**2 * np.exp(-W / A.RT), g)

        def dG(p, R=R):
            return -A.RT * np.log(p[r < R].sum() * 6.02214e-4 * free / p[(r > lo) & (r < hi)].sum())
        check(name, 'MBAR equations solved', left < 1e-6, f'second solver leaves {left:.0e}')
        check(name, 'reported binding energy reproduced', abs(dG(p) - res['dG']) < .02, f'second analysis {dG(p):.3f}, reported {res["dG"]:.3f}; project solver on the same weights {dG(p0):.3f}')
        ess = float(1 / (p[r < R]**2).sum() * p[r < R].sum()**2)
        O = (P @ P.T) / N[:, None]                                                    # overlap matrix
        lam = np.sort(np.linalg.eigvals(O).real)[::-1]
        pairs = [(i, i + 1) for i in range(len(w) - 1)] if ac else M.links()
        ov = [O[i, j] for i, j in pairs]
        k = int(np.argmin(ov))
        check(name, 'overlap of neighbouring windows above 0.03', min(ov) > .03, f'smallest {min(ov):.3f} (windows {pairs[k][0]}-{pairs[k][1]}); second eigenvalue {lam[1]:.5f}; effective samples, bound {ess:.0f} of {(r < R).sum()}')
        i_ = dict(ess_bound=ess, smallest_overlap=float(min(ov)), second_eigenvalue=float(lam[1]), dG=float(dG(p)))
        i_['by_cutoff'] = {str(c): float(dG(p, c)) for c in ((3.6, 4.5, 5.5, 6.5, 8.) if ac else (4., 5., 6., 7., 8., 9.))}
        # trips
        if walk is not None:
            far = {i for i in range(len(w)) if w[i][1] > 0 and w[i][0] > 8.1}
            tight = {i for i in range(len(w)) if w[i][1] == 0 and (w[i][2] < 5.2)}
            at = np.empty_like(walk)
            for t in range(walk.shape[1]):
                at[walk[:, t], t] = np.arange(len(walk))
            both, trips = 0, 0
            for row in at:
                s = [1 if v in tight else -1 if v in far else 0 for v in row]
                s = [v for v in s if v]
                c = sum(a != b for a, b in zip(s, s[1:]))
                both += c > 0
                trips += c
            i_['copies_making_trips'], i_['trips'] = both, trips
            check(name, 'at least 10 one-way trips between held (under 5.2 waters) and far', trips >= 10, f'{trips} trips by {both} of {len(w)} copies')
        info[name] = i_
    print('@@' + json.dumps([rows, info]))


def main():
    rows, info = [], {}
    for mol in RUNS:
        q = subprocess.run([sys.executable, __file__, mol], capture_output=True, text=True)
        if q.returncode:
            raise SystemExit(q.stderr[-3000:])
        a, b = q.stdout.split('@@')
        print(a, end='', flush=True)
        r, i = json.loads(b)
        rows += r
        info.update(i)
    (HERE / 'results/analysis.json').write_text(json.dumps(dict(checks=rows, runs=info), indent=1) + '\n')
    bad = sum(not r['ok'] for r in rows)
    (HERE / 'results/analysis.md').write_text('\n'.join([f'# Checks of the analysis: {len(rows) - bad} pass, {bad} do not', '', '| Result | System | Check | Detail |', '|--|--|--|--|']
                                              + [f"| {'pass' if r['ok'] else '**no**'} | {r['system']} | {r['check']} | {r['detail']} |" for r in rows]) + '\n')
    print(len(rows) - bad, 'pass,', bad, 'do not')


if __name__ == '__main__':
    one(sys.argv[1]) if len(sys.argv) > 1 else main()
