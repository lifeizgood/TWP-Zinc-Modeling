"""Balance the reactions and compute the free energies, with the measured values alongside.

G(X) = E(TZVP) + G_corr(SVP frequencies, 298.15 K, 1 atm) + 1.89 (1 atm -> 1 M)
Water product: + 2.38 (1 M -> 55.5 M). All in kcal/mol.
"""
import json
import math
from collections import Counter

from ase.io import read

from common import HARTREE_KCAL, R_KCAL, T, load_species, load_system, parser
from thermo import STANDARD_STATE, WATER, gibbs_correction

RT = R_KCAL * T
LN10 = math.log(10)


def load(root, source):
    """source: sp, sp_smd or tzopt energy."""
    dup = json.loads((root / 'outputs/svp/duplicates.json').read_text())
    system = load_system(root)
    out = {}
    for s in load_species(root):
        for f in sorted((root / 'outputs/svp').glob(f"{s['name']}__c*.json")):
            tag = f.stem
            tz = root / f'outputs/tzvp/{tag}.json'
            if tag in dup or not tz.exists():
                continue
            d, t = json.loads(f.read_text()), json.loads(tz.read_text())
            if source not in t or d.get('imaginary', ['missing']):
                continue
            a = read(root / f'structures/dft_svp/{tag}.xyz')
            th = gibbs_correction(a, d['frequencies_cm'])
            c = (t[source].get('coordination') if source == 'tzopt' else None) or d['coordination']
            total_w = Counter(a.get_chemical_symbols())
            out[tag] = {
                'name': s['name'], 'kind': s['kind'], 'charge': s['charge'], 'formula': a.get_chemical_formula(),
                'n_ligands': s['n_ligands'], 'waters': s['waters'], 'E_hartree': t[source]['energy'], **th,
                'G': t[source]['energy'] * HARTREE_KCAL + th['G_corr'] + STANDARD_STATE,
                'coordination': c, 'elements': dict(total_w)}
    return out, system


def check_balance(left, right, sp):
    total = []
    for side in (left, right):
        el, q = Counter(), 0
        for tag, n in side.items():
            for e, k in sp[tag]['elements'].items():
                el[e] += n * k
            q += n * sp[tag]['charge']
        total.append((dict(el), q))
    assert total[0] == total[1], f'unbalanced: {total}'


def reaction(left, right, sp, water):
    left = {k: v for k, v in left.items() if v}
    right = {k: v for k, v in right.items() if v}
    check_balance(left, right, sp)
    n = right.get(water, 0) - left.get(water, 0)

    def diff(key):
        return sum(v * sp[k][key] for k, v in right.items()) - sum(v * sp[k][key] for k, v in left.items())
    dE = diff('E_hartree') * HARTREE_KCAL
    dGcorr = diff('G_corr')
    dn = sum(right.values()) - sum(left.values())
    dG = dE + dGcorr + dn * STANDARD_STATE + n * WATER
    return {'left': left, 'right': right, 'waters_released': n, 'dE': dE, 'dG_corr': dGcorr,
            'dG_standard_state': dn * STANDARD_STATE, 'dG_water': n * WATER, 'dG': dG}


def describe(c):
    if not c:
        return ''
    modes = ' + '.join({1: 'one O', 2: 'both O', 0: 'unbound'}[m] for m in c['modes'])
    return f"{modes}, {c['waters']} water" + ('s' if c['waters'] != 1 else '')


def analyse(root, source):
    sp, system = load(root, source)
    exp = json.loads((root / 'inputs/experiment.json').read_text())
    key = next(iter(system['ligands']))
    ref = exp[key]

    def best(name):
        tags = [t for t in sp if sp[t]['name'] == name]
        return min(tags, key=lambda t: sp[t]['G']) if tags else None
    water, lig, acid = best('h2o'), best(ref['free_ligand']), best(ref['acid'])
    aqua = min((t for t in sp if sp[t]['kind'] == 'complex' and sp[t]['n_ligands'] == 0), key=lambda t: sp[t]['G'])
    w0 = sp[aqua]['waters']
    table = []
    for t, s in sp.items():
        if s['kind'] == 'complex' and s['n_ligands']:
            r = reaction({aqua: 1, lig: s['n_ligands']}, {t: 1, water: w0 - s['waters']}, sp, water)
            table.append({'tag': t, 'n_ligands': s['n_ligands'], 'coordination': s['coordination'], **r})
    table.sort(key=lambda r: r['dG'])
    res = {'source': source, 'species': sp, 'aqua': aqua, 'complexes': table, 'steps': []}
    prev, cum_exp = aqua, 0.
    for n, logk in enumerate(ref['logK_steps'], 1):
        rows = [r for r in table if r['n_ligands'] == n]
        if not rows:
            break
        b = rows[0]['tag']
        r = reaction({prev: 1, lig: 1}, {b: 1, water: sp[prev]['waters'] - sp[b]['waters']}, sp, water)
        g_exp = -RT * LN10 * logk
        cum_exp += g_exp
        for x in rows:
            x['exp_cumulative'], x['error'] = cum_exp, x['dG'] - cum_exp
        ens = -RT * math.log(sum(math.exp(-(x['dG'] - rows[0]['dG']) / RT) for x in rows))
        res['steps'].append({'label': f'A{n}', 'exp': g_exp, 'error': r['dG'] - g_exp,
                             'many_shape_correction': ens, **r})
        prev = b
    shift = RT * LN10 * ref['pKa']
    if res['steps']:
        a1 = res['steps'][0]
        res['A3'] = {'dG': a1['dG'] + shift, 'exp': a1['exp'] + shift, 'pKa_term': shift, 'error': a1['error'],
                     'at_pH': {str(p): a1['dG'] + shift - RT * LN10 * p for p in (6., 6.5)},
                     'exp_at_pH': {str(p): a1['exp'] + shift - RT * LN10 * p for p in (6., 6.5)}}
    res['fraction_deprotonated'] = {str(p): 1 / (1 + 10**(ref['pKa'] - p)) for p in (6., 6.5)}
    res['acid'] = acid
    return res


def eq(r):
    side = lambda d: ' + '.join((f'{n} ' if n > 1 else '') + k.split('__')[0] for k, n in d.items())
    return f"{side(r['left'])} -> {side(r['right'])}"


def markdown(res):
    L = [f"### Energies: `{res['source']}`", '',
         '| Rank | Structure | Binding | Bound O | ΔG from [Zn(H₂O)₆]²⁺ | Measured | Error |', '|--|--|--|--|--|--|--|']
    for i, r in enumerate(res['complexes'], 1):
        L.append(f"| {i} | `{r['tag']}` | {describe(r['coordination'])} | {r['coordination']['cn']} | {r['dG']:+.1f} | "
                 f"{r['exp_cumulative']:+.1f} | {r['error']:+.1f} |")
    L += ['', '| Reaction | Balanced equation | ΔE | thermal | 1 M | 55.5 M water | **ΔG** | Measured | Error |',
          '|--|--|--|--|--|--|--|--|--|']
    for s in res['steps']:
        L.append(f"| {s['label']} | {eq(s)} | {s['dE']:+.2f} | {s['dG_corr']:+.2f} | {s['dG_standard_state']:+.2f} | "
                 f"{s['dG_water']:+.2f} | **{s['dG']:+.2f}** | {s['exp']:+.2f} | {s['error']:+.2f} |")
    if 'A3' in res:
        a = res['A3']
        L.append(f"| A3 | A1 + 2.303RT × pKa ({a['pKa_term']:+.2f}) | | | | | **{a['dG']:+.2f}** | {a['exp']:+.2f} | {a['error']:+.2f} |")
    return '\n'.join(L) + '\n'


def main():
    p = parser(__doc__)
    p.add_argument('--source', default='sp', choices=['sp', 'sp_smd', 'sp_c-pcm', 'sp_cosmo', 'tzopt'])
    args = p.parse_args()
    res = analyse(args.root, args.source)
    out = args.root / 'results'
    out.mkdir(exist_ok=True)
    (out / f'reactions_{args.source}.json').write_text(json.dumps(res, indent=1, default=float))
    (out / f'reactions_{args.source}.md').write_text(markdown(res))
    print(markdown(res))


if __name__ == '__main__':
    main()
