"""After 'opt': find starts that relaxed into the same DFT shape.

Writes outputs/svp/duplicates.json {tag: tag it equals}; later stages skip these.
"""
import json

import numpy as np
from ase.io import read

from common import HARTREE_KCAL, parser


def main():
    args = parser(__doc__).parse_args()
    items = []
    for f in sorted((args.root / 'outputs/svp').glob('*__c*.json')):
        d = json.loads(f.read_text())
        a = read(args.root / f'structures/dft_svp/{f.stem}.xyz')
        r = np.sort(a.get_all_distances()[np.triu_indices(len(a), 1)])
        items.append((f.stem, a.get_chemical_formula(), d['opt']['energy'], r, d['coordination']))
    dup, kept = {}, []
    for tag, formula, e, r, c in items:
        twin = next((k for k in kept if k[1] == formula and abs(k[2] - e) * HARTREE_KCAL < .1
                     and abs(k[3] - r).max() < .15), None)
        if twin:
            dup[tag] = twin[0]
        else:
            kept.append((tag, formula, e, r))
        c = c or {}
        print(f"{tag:22s} {e:.6f} CN={c.get('cn', '-')} waters={c.get('waters', '-')} modes={c.get('modes', '-')}"
              f" {c.get('distances', '')}{'  = ' + twin[0] if twin else ''}")
    (args.root / 'outputs/svp/duplicates.json').write_text(json.dumps(dup, indent=1))


if __name__ == '__main__':
    main()
