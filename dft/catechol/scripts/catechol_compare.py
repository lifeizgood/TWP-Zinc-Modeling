"""Catechol in SPC/E against the measurement, phthalate and citrate, and its strength at pH 6 and 6.5. Limits: ../PLAN.md. Writes ../results/summary.json."""
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
F = 1.3642                                                        # kcal/mol per log unit at 298.15 K
MEASURED = {'catechol': -13.51, 'phthalate': -3.97, 'citrate': -8.98}
SECOND = {'catechol_1994': -14.73, 'citrate_database': -8.47}
H1, H2, STOP = 12.489, 21.874, 4.5                                # measured hydrogen constants without salt; limit


def cost(ph):
    return float(np.log10(1 + 10**(H1 - ph) + 10**(H2 - 2 * ph)))


def compare(cat, sd, pht, cit, sd_cit):
    gap = {'phthalate': cat - pht, 'citrate': cat - cit}
    want = {k: MEASURED['catechol'] - MEASURED[k] for k in gap}
    err = {'own': cat - MEASURED['catechol'], **{k: gap[k] - want[k] for k in gap}}
    unc = {'own': sd, 'phthalate': float(np.hypot(sd, max(sd_cit, sd))), 'citrate': float(np.hypot(sd, sd_cit / 3**.5))}
    return {'dG': cat, 'gap': gap, 'measured_gap': want, 'error': err, 'uncertainty': unc,
            'error_1994_catechol': cat - SECOND['catechol_1994'], 'gap_error_database_citrate': gap['citrate'] - (MEASURED['catechol'] - SECOND['citrate_database']),
            'verdict': 'fail' if any(abs(v) > STOP for v in err.values()) else 'pass (no big miss)',
            'uncertainty_crosses_limit': [k for k in err if abs(abs(err[k]) - STOP) < unc[k]],
            'at_pH': {str(p): {'cost_log': cost(p), 'measured_log_K': -MEASURED['catechol'] / F - cost(p), 'computed_log_K': -cat / F - cost(p),
                               'measured_dG': MEASURED['catechol'] + F * cost(p), 'computed_dG': cat + F * cost(p)} for p in (6., 6.5)}}


def main():
    r = json.loads((ROOT / 'results/spce_1.json').read_text())
    c = [json.loads((ROOT.parent / f'citrate/results/spce_{k}.json').read_text())['dG'] for k in (1, 2, 3)]
    p = json.loads((ROOT.parent / 'phthalate/results/spce_1.json').read_text())['dG']
    sd_cit = float(np.std(c, ddof=1))
    sd = max(sd_cit, r['standard_error'])
    out = {'whole_run': compare(r['dG'], sd, p, float(np.mean(c)), sd_cit), 'second_half': compare(r['second_half'], sd, p, float(np.mean(c)), sd_cit),
           'last_quarter': compare(r['blocks'][-1], sd, p, float(np.mean(c)), sd_cit), 'blocks': r['blocks'], 'limit': STOP}
    out.update({k: r[k] for k in ('grips', 'oxygen_distance', 'by_cutoff', 'by_plateau')})
    (ROOT / 'results/summary.json').write_text(json.dumps(out, indent=1) + '\n')
    print(json.dumps(out, indent=1))


if __name__ == '__main__':
    main()
