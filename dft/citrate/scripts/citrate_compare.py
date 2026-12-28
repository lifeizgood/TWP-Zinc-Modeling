"""Combine the repeats of each water type, compare with the published values fixed in ../PLAN.md, and draw the chart.

  python citrate_compare.py            writes ../results/summary.json, ../results/summary.md and ../results/citrate_vs_published.png
Result per water type: mean of the repeats +/- standard error between repeats, as fixed in PLAN.md.
"""
import argparse
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RT10 = 1.3642                                       # kcal/mol per factor of ten at 298.15 K
TARGET, TARGET_ERR, RANGE = -8.98, .5, (-9.45, -8.47)
LIMITS = (2., 3.)
ACETATE = {'tip3p': (-4.57, .25), 'spce': (-3.72, .32)}     # same method, measured -2.16
ACETATE_EXP = -2.16
NAMES = {'tip3p': 'TIP3P', 'spce': 'SPC/E'}
# source, salt, measured dG, dG corrected to zero salt (extended Debye-Hueckel, ours)
PUBLISHED = [('Northover 2022, no salt (their fit)', -8.98, None), ('MINTEQ database, no salt', -8.47, None),
             ('Northover 2022, 0.05 M NaCl', -8.05, -9.45), ('Northover 2022, 0.15 M NaCl', -6.66, -8.71),
             ('Cigala 2015, 0.15 M NaCl', -6.43, -8.47), ('Northover 2022, 0.3 M NaCl', -6.27, -8.78),
             ('Northover 2022, 0.5 M NaCl', -5.88, -8.74), ('Northover 2022, 1.0 M NaCl', -5.74, -9.08),
             ('Cigala 2015, 1.0 M NaNO₃', -5.49, -8.83)]
INK, MUTED, GRID, COMPUTED, MEASURED = '#191919', '#666666', '#e6e6e6', '#257de0', '#f47230'


def num(v, d=1, plus=False):
    return f'{v:{"+" if plus else ""}.{d}f}'.replace('-', '−')


def combine(water):
    d = [json.loads(f.read_text()) for f in sorted((ROOT / 'results').glob(f'{water}_[0-9].json'))]
    x = np.array([q['dG'] for q in d])
    se = x.std(ddof=1) / len(x)**.5
    miss = x.mean() - TARGET
    grips = {}
    for q in d:
        for g, s in q['grips'].items():
            grips[g] = grips.get(g, 0) + s / len(d)
    a, ae = ACETATE[water]
    return {'water': water, 'repeats': x.round(2).tolist(), 'repeat_errors': [round(q['standard_error'], 2) for q in d],
            'dG': round(x.mean(), 2), 'standard_error': round(se, 2), 'spread': round(float(np.ptp(x)), 2), 'miss': round(miss, 2),
            'log10_factor': round(-miss / RT10, 2), 'factor': float(f'{10**(abs(miss) / RT10):.2g}'), 'too': 'strong' if miss < 0 else 'weak',
            'passes': {str(m): bool(abs(miss) <= m) for m in LIMITS},
            'uncertainty_crosses': {str(m): bool(abs(abs(miss) - m) < se) for m in LIMITS},
            'inside_published_range': bool(RANGE[0] <= x.mean() <= RANGE[1]),
            'miss_exceeds_uncertainty': bool(abs(miss) > math.hypot(se, TARGET_ERR)),
            'grips': {g: round(s, 4) for g, s in sorted(grips.items(), key=lambda t: -t[1])[:8]},
            'acetate': a, 'acetate_miss': round(a - ACETATE_EXP, 2), 'stronger_than_acetate_by': round(a - x.mean(), 2)}


def table(res):
    t = ['| Water type | Computed ΔG | Main published value | Difference | Binding too strong or weak by | Within 2? | Within 3? |', '|--|--|--|--|--|--|--|']
    for q in res:
        ok = [('pass' if q['passes'][k] else 'fail') + (' (uncertainty crosses the limit)' if q['uncertainty_crosses'][k] else '') for k in ('2.0', '3.0')]
        t.append(f"| {NAMES[q['water']]} | {num(q['dG'])} ± {q['standard_error']:.1f} | {num(TARGET, 2)} ± {TARGET_ERR} | {num(q['miss'], 1, True)} | "
                 f"about {q['factor']:,.0f} times too {q['too']} | {ok[0]} | {ok[1]} |")
    return '\n'.join(t) + '\n'


def chart(res, path):
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10.5})
    rows = [f"Computed, {NAMES[q['water']]}, no salt" for q in res] + [p[0] for p in PUBLISHED]
    n = len(rows)
    fig, ax = plt.subplots(figsize=(10.5, 6.6), facecolor='white')
    for m, a in ((3., .08), (2., .10)):
        ax.axvspan(TARGET - m, TARGET + m, color=MEASURED, alpha=a, lw=0)
    ax.axvline(TARGET, color=MEASURED, lw=1.5, ls=(0, (4, 2)), zorder=1)
    for i, q in enumerate(res):
        y = n - 1 - i
        ax.plot(q['repeats'], [y] * len(q['repeats']), '|', ms=11, mew=1.5, color=COMPUTED, alpha=.55, zorder=2)
        ax.plot([q['dG'] - q['standard_error'], q['dG'] + q['standard_error']], [y, y], color=COMPUTED, lw=2.5, zorder=3)
        ax.plot(q['dG'], y, 'o', ms=10, color=COMPUTED, mec='white', mew=1.5, zorder=4)
        ax.text(q['dG'], y + .24, f"{num(q['dG'])} ± {q['standard_error']:.1f}", ha='center', va='bottom', color=INK, fontsize=9.5)
    for i, (_, v, c) in enumerate(PUBLISHED):
        y = n - 1 - len(res) - i
        if c is not None:
            ax.plot([v, c], [y, y], color=GRID, lw=2, zorder=1)
            ax.plot(c, y, 'o', ms=8, mfc='white', mec=MEASURED, mew=1.8, zorder=3)
        ax.plot(v, y, 'o', ms=9, color=MEASURED, mec='white', mew=1.5, zorder=3)
        ax.text(v + (.3 if v == TARGET else 0), y + .22, num(v), ha='center', va='bottom', color=INK, fontsize=9)
    ax.axhline(n - .5 - len(res), color=GRID, lw=1)
    ax.set_yticks(range(n), rows[::-1], color=INK)
    ax.set_ylim(-.6, n - .1)
    lo = min(min(q['repeats'] + [q['dG'] - q['standard_error']]) for q in res)
    ax.set_xlim(min(-13.5, lo - .8), -4.5)
    ax.set_xticks(range(math.ceil(ax.get_xlim()[0]), -4), [num(x, 0) for x in range(math.ceil(ax.get_xlim()[0]), -4)])
    ax.set_xlabel('Free energy of zinc + citrate (kcal/mol, 1 M, 25 °C). Further left = tighter binding', color=MUTED)
    ax.grid(axis='x', color=GRID, lw=.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, labelcolor=INK)
    for s in ax.spines.values():
        s.set_visible(False)
    fig.suptitle('Zinc + citrate: computed and published binding energies', x=.012, ha='left', color=INK, fontsize=14)
    fig.text(.012, .875, 'Blue: computed, mean ± standard error; ticks are the separate repeats. Orange: measured at the salt level shown; hollow: the same value\n'
             'corrected to no salt, which is what the simulation matches. Dashed: target. Shaded: within 2 (darker) and 3 (lighter) kcal/mol of it.',
             color=MUTED, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, .89))
    fig.savefig(path, dpi=200)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--out', type=Path, default=ROOT / 'results')
    a = p.parse_args()
    res = [combine(w) for w in ('tip3p', 'spce')]
    (a.out / 'summary.json').write_text(json.dumps(res, indent=1, ensure_ascii=False) + '\n')
    (a.out / 'summary.md').write_text(table(res))
    chart(res, a.out / 'citrate_vs_published.png')
    print(table(res))
    print(json.dumps(res, indent=1, ensure_ascii=False))


if __name__ == '__main__':
    main()
