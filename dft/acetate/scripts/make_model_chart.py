"""Chart of every water model tried: computed A1 beside the measured value and the pass limit."""
import json
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
INK, MUTED, GRID, COMPUTED, MEASURED = '#191919', '#666666', '#e6e6e6', '#257de0', '#f47230'
EXP, LIMIT = -2.16, 3.


def step(path):
    return json.loads((ROOT / path).read_text())['steps'][0]['dG'], None


def md(water):
    d = json.loads((ROOT / f'models/explicit_md/results/{water}.json').read_text())
    return d['dG'], d['standard_error']


ROWS = [('First run: implicit water only (IEF-PCM)', step('results/reactions_sp.json')),
        ('Model 1: water layers + IEF-PCM', step('models/cluster_continuum/results/reactions_sp.json')),
        ('Model 2: water layers + SMD', step('models/cluster_continuum/results/reactions_sp_smd.json')),
        ('Model 3: moving water, TIP3P', md('tip3p')),
        ('Model 3: moving water, SPC/E', md('spce')),
        ('Model 3: moving water, OPC', md('opc')),
        ('Model 4: implicit water, CPCM', step('results/reactions_sp_c-pcm.json')),
        ('Model 4: implicit water, COSMO', step('results/reactions_sp_cosmo.json'))]


def num(v, d=1):
    return f'{v:+.{d}f}'.replace('-', '−')


def main():
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10.5})
    fig, ax = plt.subplots(figsize=(10.5, 5.6), facecolor='white')
    n = len(ROWS)
    ax.axvspan(EXP - LIMIT, EXP + LIMIT, color=MEASURED, alpha=.12, lw=0)
    ax.axvline(EXP, color=MEASURED, lw=2, ls=(0, (4, 2)))
    for i, (name, (v, se)) in enumerate(ROWS):
        y = n - 1 - i
        ax.plot([EXP, v], [y, y], color=GRID, lw=2, zorder=1)
        if se:
            ax.plot([v - se, v + se], [y, y], color=COMPUTED, lw=2, zorder=2)
        ax.plot(v, y, 'o', ms=9, color=COMPUTED, mec='white', mew=1.5, zorder=3)
        text = num(v) + (f' ± {se:.1f}' if se else '') 
        ax.text(v, y + .23, text, ha='center', va='bottom', color=INK, fontsize=9.5)
    ax.set_yticks(range(n), [r[0] for r in ROWS][::-1], color=INK)
    ax.set_ylim(-.6, n + .25)
    ax.set_xlim(-18, 1.6)
    ax.text(EXP, n + .32, f'measured {num(EXP)}', ha='center', va='bottom', color=INK, fontsize=9.5)
    ax.set_xticks(range(-18, 1, 3), [num(x, 0) if x else '0' for x in range(-18, 1, 3)])
    ax.set_xlabel('Free energy of zinc + 1 acetate (kcal/mol, 1 M, 25 °C). Further left = tighter binding', color=MUTED)
    ax.grid(axis='x', color=GRID, lw=.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, labelcolor=INK)
    for s in ax.spines.values():
        s.set_visible(False)
    fig.suptitle('No water model passes yet: all bind acetate too strongly', x=.012, ha='left', color=INK, fontsize=14)
    fig.text(.012, .905, 'Shaded: within 3 kcal/mol of the measurement. Model 3 passes only if all three water types land there.',
             color=MUTED, fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, .92))
    fig.savefig(ROOT / 'results/water_models.png', dpi=200)
    for name, (v, se) in ROWS:
        print(f'{name}: {v:.2f}, error {v - EXP:+.2f}')


if __name__ == '__main__':
    main()
