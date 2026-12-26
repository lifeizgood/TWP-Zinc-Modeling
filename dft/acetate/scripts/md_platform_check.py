"""Is the graphics chip safe for model 3? Compares it with the CPU and with double precision (Reference).

  python md_platform_check.py precision            which OpenCL precision settings this computer accepts
  python md_platform_check.py energies             saved states of all 44 windows, every water model
  python md_platform_check.py stability            short runs: temperature, energy, volume, and drift without a thermostat
Reads the saved states only; results go to models/explicit_md/benchmark/platform_<name>.json.
"""
import argparse
import json
import multiprocessing as mp
from pathlib import Path

import numpy as np

import md_binding as M

ROOT = Path(__file__).resolve().parents[1] / 'models/explicit_md'
WATERS = ('tip3p', 'spce', 'opc')


def save(name, d):
    (ROOT / f'benchmark/platform_{name}.json').write_text(json.dumps(d, indent=1) + '\n')


def precision():
    out = {}
    for p in ('single', 'mixed', 'double'):
        try:
            sim, _ = M.build(ROOT / 'inputs/tip3p', 1, 'OpenCL', p)
            sim.step(10)
            c = sim.context
            out[p] = 'works, reported as ' + c.getPlatform().getPropertyValue(c, 'Precision')
        except Exception as e:
            out[p] = f'refused: {str(e)[:200]}'
        print(p, '|', out[p], flush=True)
    save('precision', out)


def states(water):
    old = ROOT / f'old_underfilled_boxes/outputs/{water}/states.npz'      # the states these checks were made on
    z = np.load(old if old.exists() else ROOT / f'outputs/{water}/states.npz')
    return int(z['n']), [(z['x'][i], z['v'][i], z['b'][i]) for i in range(len(z['x']))]


def energies():
    from openmm import unit as u
    kcal, w, out = u.kilocalorie_per_mole, M.windows(), {}
    for water in WATERS:
        n, cfg = states(water)
        E, G, r = {}, {}, None
        for p in ('Reference', 'CPU', 'OpenCL'):
            sim, bias = M.build(ROOT / 'inputs' / water, 1, p)
            act = [a.index for a in sim.topology.atoms() if a.residue.name == 'ACT']
            zn = next(a.index for a in sim.topology.atoms() if a.element is not None and a.element.symbol == 'Zn')
            c2 = next(a.index for a in sim.topology.atoms() if a.residue.name == 'ACT' and a.name == 'C2')
            E[p], G[p], r = [], [], []
            for i, c in enumerate(cfg):
                M.put(sim.context, c)
                M.set_window(sim.context, w[i])
                s = sim.context.getState(energy=True, forces=True)
                E[p].append(s.getPotentialEnergy().value_in_unit(kcal))
                f = s.getForces(asNumpy=True).value_in_unit(kcal / u.angstrom)
                d = c[0][c2].astype(float) - c[0][zn]
                for k in (2, 1, 0):
                    d = d - c[2][k] * round(d[k] / c[2][k][k])
                r.append(float(np.linalg.norm(d) * 10))
                G[p].append(float((f[act].sum(0) - f[zn]) @ d / np.linalg.norm(d) / 2))     # push along the zinc-acetate line
        out[water] = {'sweep': n, 'r': r, 'energy': E, 'push': G}
        r = np.array(r)
        for a, b in (('OpenCL', 'CPU'), ('OpenCL', 'Reference'), ('CPU', 'Reference')):
            d = np.array(E[a]) - E[b]
            near, far = d[r < 6.5], d[r > 9]
            se = (near.var(ddof=1) / len(near) + far.var(ddof=1) / len(far))**.5
            g = np.array(G[a]) - G[b]
            o = np.argsort(r)
            work = float(np.trapezoid(g[o], r[o]))
            print(f'{water} {a} - {b}: {len(d)} states, mean {d.mean():+.4f}, sd {d.std(ddof=1):.4f}, largest {d[np.abs(d).argmax()]:+.4f}; '
                  f'bound minus free {near.mean() - far.mean():+.4f} +- {se:.4f}; from forces {work:+.5f} (largest force gap {np.abs(g).max():.5f})', flush=True)
    save('energies', out)


def follow(job):
    """Thermostatted run as in model 3 (ps), then constant-energy run with neither thermostat nor barostat."""
    import openmm as mm
    from openmm import app, unit as u
    water, i, p, ps, nve = job
    _, cfg = states(water)
    sim, _ = M.build(ROOT / 'inputs' / water, 1, p)
    s = sim.system
    dof = 3 * sum(s.getParticleMass(k)._value > 0 for k in range(s.getNumParticles())) - s.getNumConstraints()

    def read(ctx):
        q = ctx.getState(energy=True)
        k = q.getKineticEnergy().value_in_unit(u.kilocalorie_per_mole)
        return 2 * k / (dof * .0019872043), q.getPotentialEnergy().value_in_unit(u.kilocalorie_per_mole), k, q.getPeriodicBoxVolume()._value
    M.put(sim.context, cfg[i])
    M.set_window(sim.context, M.windows()[i])
    a = []
    for _ in range(ps):
        sim.step(250)
        a.append(read(sim.context))
    end = M.snap(sim.context)
    for k in reversed(range(s.getNumForces())):
        if isinstance(s.getForce(k), mm.MonteCarloBarostat):
            s.removeForce(k)
    props = {'CPU': {'Threads': '1'}, 'OpenCL': {'Precision': 'single'}}[p]
    s2 = app.Simulation(sim.topology, s, mm.VerletIntegrator(.004), mm.Platform.getPlatformByName(p), props)
    M.put(s2.context, end)
    M.set_window(s2.context, M.windows()[i])
    b = []
    for _ in range(nve):
        s2.step(250)
        q = read(s2.context)
        b.append(q[1] + q[2])
    return {'water': water, 'window': i, 'platform': p, 'thermostat': a, 'constant_energy': b, 'dof': dof}


def stability(ps, nve):
    out = []
    jobs = [(w, i, p, ps, nve) for w in WATERS for i in (2, 12, 40) for p in ('OpenCL', 'CPU')]
    with mp.Pool(18) as pool:
        for q in pool.imap(follow, jobs, chunksize=1):
            a, b = np.array(q['thermostat']), np.array(q['constant_energy'])
            h = len(a) // 2
            block = [x.mean(0) for x in np.array_split(a[len(a) // 10:], 8)]
            se = np.std(block, axis=0, ddof=1) / 8**.5
            slope = np.polyfit(np.arange(len(b)), b, 1)[0]
            print(f"{q['water']} window {q['window']} {q['platform']}: T {a[:, 0].mean():.2f} +- {se[0]:.2f} K (halves {a[:h, 0].mean():.2f}, {a[h:, 0].mean():.2f}; "
                  f"range {a[:, 0].min():.0f}-{a[:, 0].max():.0f}), potential {a[:, 1].mean():.1f} +- {se[1]:.1f} (halves {a[:h, 1].mean():.1f}, {a[h:, 1].mean():.1f}), "
                  f"volume {a[:, 3].mean():.3f} +- {se[3]:.3f} nm3; constant energy: drift {slope:+.4f} kcal/mol/ps = {slope * 1000 / q['dof'] / M.RT:+.4f} RT per ns per degree of freedom, "
                  f"scatter {b.std():.2f}", flush=True)
            out.append(q)
    save('stability', out)


if __name__ == '__main__':
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument('check', choices=['precision', 'energies', 'stability'])
    a.add_argument('--ps', type=int, default=200)
    a.add_argument('--nve', type=int, default=50)
    a = a.parse_args()
    {'precision': precision, 'energies': energies, 'stability': lambda: stability(a.ps, a.nve)}[a.check]()
