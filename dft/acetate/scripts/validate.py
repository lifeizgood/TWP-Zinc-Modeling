"""Look for the source of the A1 error without changing the method.

1. Compares the water model's hydration free energy of the free ligand with experiment.
2. Repeats A1 with a second water model (SMD).
3. Adds four explicit waters to the free ligand.
4. Repeats A1 with the statistical (symmetry) term removed.
"""
import json
import math

from common import HARTREE_KCAL, parser
from compute_reactions import RT, analyse, reaction

# 1 M gas -> 1 M solution, kcal/mol
MEASURED_HYDRATION = {
    'acetate': (-77.6, 'Kelly, Cramer & Truhlar 2006, https://pmc.ncbi.nlm.nih.gov/articles/PMC2528251 (Table 9)')}


def main():
    root = parser(__doc__).parse_args().root
    base = analyse(root, 'sp')
    a1 = base['steps'][0]
    sp = base['species']

    def e(tag, key):
        d = json.loads((root / f'outputs/tzvp/{tag}.json').read_text())
        return d[key]['energy'] * HARTREE_KCAL if key in d else None
    out = {'A1': a1['dG'], 'A1_error': a1['error'], 'A2_error': base['steps'][1]['error'], 'hydration': {}}
    for name, (exp, src) in MEASURED_HYDRATION.items():
        tag = f'{name}__c1'
        pcm, smd = (e(tag, k) - e(tag, 'sp_gas') for k in ('sp', 'sp_smd'))
        out['hydration'][name] = {'PCM': pcm, 'SMD': smd, 'measured': exp, 'PCM_error': pcm - exp,
                                  'SMD_error': smd - exp, 'source': src}
    smd = analyse(root, 'sp_smd')
    out['A1_SMD'] = {r['tag']: r['dG'] for r in smd['complexes']}
    water, lig = 'h2o__c1', 'acetate__c1'
    aq = 'acetate_aq4__c1'
    if aq in sp:
        out['acetate_plus_4_waters_dG'] = reaction({lig: 1, water: 4}, {aq: 1}, sp, water)['dG']
        out['A1_with_4_explicit_waters'] = a1['dG'] - min(0., out['acetate_plus_4_waters_dG'])
    sym = {t: sp[t]['sigma'] for t in (*a1['left'], *a1['right'])}
    corr = RT * (sum(n * math.log(sym[t]) for t, n in a1['right'].items())
                 - sum(n * math.log(sym[t]) for t, n in a1['left'].items()))
    out['symmetry_numbers'] = sym
    out['A1_without_symmetry'] = a1['dG'] - corr
    (root / 'results/validation.json').write_text(json.dumps(out, indent=1, default=float))
    print(json.dumps(out, indent=1, default=float))


if __name__ == '__main__':
    main()
