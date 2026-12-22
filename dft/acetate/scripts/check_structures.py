"""Check charge, spin, atom counts and close contacts of every species."""
import re

import numpy as np
from ase.data import atomic_numbers
from ase.io import read

from common import load_species, load_system, parser


def main():
    p = parser(__doc__)
    p.add_argument('--stage', default='start')
    args = p.parse_args()
    system = load_system(args.root)
    metal = system['metal']
    bad = 0
    for s in load_species(args.root):
        path = args.root / f"structures/{args.stage}/{s['name']}.xyz"
        shapes = read(path, index=':')
        z = shapes[0].numbers.sum()
        electrons = int(z - s['charge'])
        formula = dict((e, int(n or 1)) for e, n in re.findall(r'([A-Z][a-z]?)(\d*)', s['formula']))
        ok = {
            'formula': all(sum(np.array(a.get_chemical_symbols()) == e) == n for a in shapes for e, n in formula.items())
                       and all(len(a) == s['atoms'] for a in shapes),
            # singlet needs an even electron count; Zn2+ is d10, so no unpaired d electrons
            'spin': (electrons - (s['multiplicity'] - 1)) % 2 == 0,
            'contacts': all((a.get_all_distances() + 9 * np.eye(len(a))).min() > .6 for a in shapes),
        }
        if s['kind'] == 'complex':
            ok['charge'] = s['charge'] == metal['charge'] + sum(
                system['ligands'][x.split(':')[0]]['charge']
                for c in system['complexes'] if c['waters'] == s['waters']
                and sorted(int(y.split(':')[1]) for y in c['ligands']) == [int(m) for m in s['modes'].split()]
                for x in c['ligands'])
        bad += not all(ok.values())
        print(f"{s['name']:16s} q={s['charge']:+d} mult={s['multiplicity']} electrons={electrons:3d}",
              'OK' if all(ok.values()) else f'FAIL {ok}')
    core = atomic_numbers[metal['symbol']] - metal['charge']
    print(f"{metal['symbol']}{metal['charge']}+ has {core} electrons (Ar core 18 + {core - 18} d)")
    raise SystemExit(bad)


if __name__ == '__main__':
    main()
