"""Build Zn2+ + catechol 2- (or catechol alone) in explicit water. Same recipe as citrate_build.py.

  python catechol_build.py --water spce [--alone] [--charges file.json] [--out folder]      (AmberTools / ParmEd environment)
Catechol, both hydrogens off: GAFF (version 1) atom types, bonded and Lennard-Jones terms; charges from inputs/catechol_charges.json. Its oxygens have
the same Lennard-Jones and C4 terms as the acid oxygens of acetate, citrate and phthalate. Nothing is fitted to binding data. No salt is added.
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ION = {'tip3p': 'frcmod.ions234lm_1264_tip3p', 'spce': 'frcmod.ions234lm_1264_spce'}
BOX = {'tip3p': 'TIP3PBOX', 'spce': 'SPCBOX'}
# name: GAFF type. C1 and C2 are the ring carbons that carry O1 and O2. Why ca and o: ../PLAN.md.
TYPES = {'O1': 'o', 'O2': 'o', 'C1': 'ca', 'C2': 'ca', 'C3': 'ca', 'C4': 'ca', 'C5': 'ca',
         'C6': 'ca', 'H3': 'ha', 'H4': 'ha', 'H5': 'ha', 'H6': 'ha'}
BONDS = ['C1 O1', 'C2 O2', 'C1 C2', 'C2 C3', 'C3 C4', 'C4 C5', 'C5 C6', 'C6 C1',
         'C3 H3', 'C4 H4', 'C5 H5', 'C6 H6']


def main():
    os.environ.setdefault('AMBERHOME', str(Path(sys.executable).parents[1]))
    import parmed
    from parmed.tools import HMassRepartition, add12_6_4
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--water', choices=ION, required=True)
    p.add_argument('--alone', action='store_true')
    p.add_argument('--charges', type=Path, default=ROOT / 'inputs/catechol_charges.json')
    p.add_argument('--out', type=Path)
    p.add_argument('--buffer', type=float, default=13.5, help='A of water around the solute')
    args = p.parse_args()
    q = json.loads(args.charges.read_text())
    out = args.out or ROOT / 'inputs' / args.water
    out.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp())
    names = list(TYPES)
    lines = ['@<TRIPOS>MOLECULE', 'CAT', f'{len(names)} {len(BONDS)} 1 0 0', 'SMALL', 'USER_CHARGES', '@<TRIPOS>ATOM']
    for i, n in enumerate(names, 1):
        x, y, z = q['positions'][n]
        lines.append(f"{i} {n} {x:.4f} {y:.4f} {z:.4f} {TYPES[n]} 1 CAT {q['charges'][n]:.6f}")
    lines.append('@<TRIPOS>BOND')
    for i, b in enumerate(BONDS, 1):
        lines.append(f'{i} {" ".join(str(names.index(a) + 1) for a in b.split())} 1')
    (tmp / 'cat.mol2').write_text('\n'.join(lines + ['@<TRIPOS>SUBSTRUCTURE', '1 CAT 1 TEMP 0 **** **** 0 ROOT']) + '\n')
    subprocess.run(['parmchk2', '-i', 'cat.mol2', '-f', 'mol2', '-o', 'cat.frcmod', '-s', 'gaff'], cwd=tmp, check=True)
    # zinc starts 8 A beyond the two oxygens, on the side away from the ring
    import numpy as np
    pos = {n: np.array(v) for n, v in q['positions'].items()}
    mid, ring = (pos['O1'] + pos['O2']) / 2, np.mean([pos[f'C{k}'] for k in range(1, 7)], 0)
    zn = mid + 8 * (mid - ring) / np.linalg.norm(mid - ring)
    (tmp / 'zn.pdb').write_text('HETATM    1 ZN    ZN     2    {:8.3f}{:8.3f}{:8.3f}  1.00  0.00          ZN\nEND\n'.format(*zn))
    (tmp / 'leap.in').write_text(f'''source leaprc.gaff
source leaprc.water.{args.water}
loadamberparams {ION[args.water]}
loadamberparams cat.frcmod
a = loadmol2 cat.mol2
z = loadpdb zn.pdb
s = {'a' if args.alone else 'combine { a z }'}
solvatebox s {BOX[args.water]} {args.buffer} iso
saveamberparm s s.prmtop s.inpcrd
quit
''')
    log = subprocess.run(['tleap', '-f', 'leap.in'], cwd=tmp, capture_output=True, text=True).stdout
    if not (tmp / 's.prmtop').exists():
        raise SystemExit(log[-3000:])
    shutil.copy(tmp / 'cat.frcmod', out / 'catechol_parmchk2.frcmod')
    prm = parmed.load_file(str(tmp / 's.prmtop'), str(tmp / 's.inpcrd'))
    HMassRepartition(prm, 3.024).execute()
    if not args.alone:
        add12_6_4(prm, ':ZN', watermodel=args.water.upper()).execute()
    prm.save(str(out / 'system.prmtop'), overwrite=True)
    prm.save(str(out / 'system.rst7'), overwrite=True)
    shutil.rmtree(tmp)
    print(args.water, len(prm.atoms), 'atoms, charge', round(sum(a.charge for a in prm.atoms), 4), 'box', prm.box[:3])


if __name__ == '__main__':
    main()
