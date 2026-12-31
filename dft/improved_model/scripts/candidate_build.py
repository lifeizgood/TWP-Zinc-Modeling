"""Candidate B: Model 3's 4-methylpyridine system with one number changed, C4 between zinc and the ring nitrogen. Writes ../candidate_b/inputs/spce.

  python candidate_build.py          C4 comes from ../results/screen.json, rounded; the original files are only read
"""
import json
import shutil
from pathlib import Path

import numpy as np
import parmed

HERE = Path(__file__).resolve().parents[1]
OLD = HERE.parent / 'methylpyridine/inputs/spce'
NEW = HERE / 'candidate_b/inputs/spce'


def main():
    c4 = float(round(json.loads((HERE / 'results/screen.json').read_text())['fit']['C4']))
    prm = parmed.load_file(str(OLD / 'system.prmtop'))
    zn = next(a for a in prm.atoms if a.atomic_number == 30)
    n1 = next(a for a in prm.atoms if a.residue.name == 'MPY' and a.name == 'N1')
    same = {a.name for a in prm.atoms if a.nb_idx == n1.nb_idx}
    assert same == {'N1'}, same
    k = prm.parm_data['NONBONDED_PARM_INDEX'][prm.ptr('ntypes') * (zn.nb_idx - 1) + n1.nb_idx - 1] - 1
    before = prm.parm_data['LENNARD_JONES_CCOEF'][k]
    prm.parm_data['LENNARD_JONES_CCOEF'][k] = c4
    NEW.mkdir(parents=True, exist_ok=True)
    parmed.amber.AmberFormat.write_parm(prm, str(NEW / 'system.prmtop'))
    shutil.copy(OLD / 'system.rst7', NEW / 'system.rst7')
    a, b = (parmed.amber.AmberFormat(str(p / 'system.prmtop')).parm_data for p in (OLD, NEW))
    assert a.keys() == b.keys()
    diff = [(f, i, x, y) for f in a for i, (x, y) in enumerate(zip(a[f], b[f])) if x != y]
    assert all(len(a[f]) == len(b[f]) for f in a) and len(diff) == 1 and diff[0][0] == 'LENNARD_JONES_CCOEF', diff[:5]
    print('changed', before, '->', c4, '| only difference between the files:', diff)


if __name__ == '__main__':
    main()
