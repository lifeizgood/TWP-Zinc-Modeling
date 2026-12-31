"""Citrate-phthalate gap against the measured one. Limits: ../PLAN.md. Writes ../results/summary.json and prints a table."""
import json

import numpy as np

from phthalate_binding import ROOT

MEASURED = {'phthalate': -3.97, 'citrate': -8.98, 'citrate_database': -8.47}
STOP = 4.5
KNOWN = {'tip3p': {'acetate': -2.4, 'citrate': -1.9}, 'spce': {'acetate': -1.6, 'citrate': -2.2}}      # model minus measured, kcal/mol


def main():
    res = []
    for w in ('tip3p', 'spce'):
        c = [json.loads((ROOT.parent / f'citrate/results/{w}_{k}.json').read_text())['dG'] for k in (1, 2, 3)]
        p = json.loads((ROOT / f'results/{w}_1.json').read_text())
        sd = float(np.std(c, ddof=1))
        gap, target = float(np.mean(c)) - p['dG'], MEASURED['citrate'] - MEASURED['phthalate']
        res.append({'water': w, 'phthalate': p['dG'], 'phthalate_error': p['dG'] - MEASURED['phthalate'], 'citrate_mean': float(np.mean(c)),
                    'gap': gap, 'gap_uncertainty': float(np.hypot(sd, sd / 3**.5)), 'measured_gap': target, 'gap_error': gap - target,
                    'gap_error_database_citrate': gap - (MEASURED['citrate_database'] - MEASURED['phthalate']),
                    'gap_against_each_citrate_repeat': [v - p['dG'] for v in c], 'second_half': p['second_half'], 'blocks': p['blocks'],
                    'grips': p['grips'], 'acid_distance': p['acid_distance'], 'by_cutoff': p['by_cutoff'], 'by_plateau': p['by_plateau'],
                    'known_errors': KNOWN[w], 'over_limit': bool(abs(gap - target) > STOP),
                    'uncertainty_crosses_limit': bool(abs(abs(gap - target) - STOP) < np.hypot(sd, sd / 3**.5))})
        print(json.dumps(res[-1], indent=1))
    verdict = 'STOP: big miss' if any(r['over_limit'] for r in res) else 'no big miss (not a pass)'
    print(verdict)
    (ROOT / 'results/summary.json').write_text(json.dumps({'runs': res, 'limit': STOP, 'verdict': verdict}, indent=1) + '\n')


if __name__ == '__main__':
    main()
