"""Ladder chart: computed free energy of every structure beside the measured levels."""
import json

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt

from common import load_system, parser

INK, MUTED, GRID, SURFACE = '#191919', '#666666', '#e6e6e6', '#ffffff'
COMPUTED, MEASURED = '#257de0', '#f47230'


def spread_labels(ys, gap):
    """Shift label heights so neighbours are at least gap apart."""
    order = sorted(range(len(ys)), key=lambda i: ys[i])
    pos = [ys[i] for i in order]
    for _ in range(500):
        moved = False
        for k in range(len(pos) - 1):
            short = gap - (pos[k + 1] - pos[k])
            if short > 1e-6:
                pos[k] -= short / 2
                pos[k + 1] += short / 2
                moved = True
        if not moved:
            break
    out = [0] * len(ys)
    for k, i in enumerate(order):
        out[i] = pos[k]
    return out


def main():
    p = parser(__doc__)
    p.add_argument('--source', default='sp')
    args = p.parse_args()
    res = json.loads((args.root / f'results/reactions_{args.source}.json').read_text())
    label = next(iter(load_system(args.root)['ligands'].values()))['label']
    rows = res['complexes']
    def num(v):
        return f'{v:+.1f}'.replace('-', '−')
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10})
    fig, ax = plt.subplots(figsize=(11, 7.5), facecolor=SURFACE)
    ax.set_facecolor(SURFACE)
    span = max([0] + [r['dG'] for r in rows]) - min([r['exp_cumulative'] for r in rows] + [r['dG'] for r in rows])
    width, step = .34, 1.55
    ax.plot([-width / 2, width / 2], [0, 0], color=COMPUTED, lw=3, solid_capstyle='round')
    ax.text(0, .015 * span, '[Zn(H₂O)₆]²⁺\n0 (reference)', ha='center', va='bottom', color=INK)
    counts = sorted({r['n_ligands'] for r in rows})
    names = {1: 'one O', 2: 'both O', 0: 'unbound'}
    for n in counts:
        x = n * step
        group = [r for r in rows if r['n_ligands'] == n]
        exp = group[0]['exp_cumulative']
        ax.plot([x - width / 2, x + width / 2], [exp, exp], color=MEASURED, lw=3, ls=(0, (2, 1)))
        ax.text(x - width / 2 - .03, exp, f'measured {num(exp)}', ha='right', va='center', color=INK)
        for r, y in zip(group, spread_labels([r['dG'] for r in group], .036 * span)):
            ax.plot([x - width / 2, x + width / 2], [r['dG']] * 2, color=COMPUTED, lw=3, solid_capstyle='round')
            ax.plot([x + width / 2 + .02, x + width / 2 + .09], [r['dG'], y], color=MUTED, lw=.7)
            c = r['coordination']
            ax.text(x + width / 2 + .11, y, f"{num(r['dG'])}  {' + '.join(names[m] for m in c['modes'])}, "
                    f"{c['waters']} H₂O ({c['cn']} bound O)", va='center', color=INK, fontsize=9)
    ax.set_xticks([0] + [n * step for n in counts],
                  ['Zinc in water'] + [f"+ {n} {label}{'s' if n > 1 else ''}" for n in counts])
    ax.set_xlim(-.45, max(counts) * step + 1.5)
    ax.set_ylim(top=.13 * span)
    ax.set_ylabel('Free energy relative to hydrated zinc (kcal/mol, 1 M, 25 °C)', color=MUTED)
    ax.grid(axis='y', color=GRID, lw=.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, colors=MUTED)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.legend([plt.Line2D([], [], color=COMPUTED, lw=3), plt.Line2D([], [], color=MEASURED, lw=3, ls=(0, (2, 1)))],
              ['Computed (PBE0-D3/def2-TZVP, implicit water)', 'Measured (NIST 46 values via MINTEQ)'],
              loc='upper right', frameon=False)
    err = res['steps'][0]['error']
    ax.set_title(f"How strongly {label} holds zinc: computed ladder and measured values\n", loc='left', color=INK, fontsize=13)
    ax.text(0, 1.015, f'Lower is tighter binding. A1 differs from measurement by {num(err)} kcal/mol.',
            transform=ax.transAxes, color=MUTED)
    fig.tight_layout()
    fig.savefig(args.root / f'results/ladder_{args.source}.png', dpi=200)


if __name__ == '__main__':
    main()
