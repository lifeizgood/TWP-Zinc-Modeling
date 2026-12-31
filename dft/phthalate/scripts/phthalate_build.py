"""Build Zn2+ + phthalate 2- (or phthalate alone) in explicit water. Same recipe as citrate_build.py.

  python phthalate_build.py --water tip3p|spce [--alone] [--charges file.json] [--out folder]      (AmberTools / ParmEd environment)
Phthalate: GAFF (version 1) atom types, bonded and Lennard-Jones terms; charges from inputs/phthalate_charges.json. Its acid oxygens have
the same Lennard-Jones and C4 terms as those of acetate and citrate. Nothing is fitted to binding data. No salt is added.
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
# name: GAFF type. C1 and C2 are the ring carbons that carry the acid groups C7 and C8.
TYPES = {'O71': 'o', 'O72': 'o', 'O81': 'o', 'O82': 'o', 'C7': 'c', 'C8': 'c', 'C1': 'ca', 'C2': 'ca', 'C3': 'ca', 'C4': 'ca', 'C5': 'ca',
         'C6': 'ca', 'H3': 'ha', 'H4': 'ha', 'H5': 'ha', 'H6': 'ha'}
BONDS = ['C7 O71', 'C7 O72', 'C8 O81', 'C8 O82', 'C1 C7', 'C2 C8', 'C1 C2', 'C2 C3', 'C3 C4', 'C4 C5', 'C5 C6', 'C6 C1',
         'C3 H3', 'C4 H4', 'C5 H5', 'C6 H6']


def main():
    os.environ.setdefault('AMBERHOME', str(Path(sys.executable).parents[1]))
    import parmed
    from parmed.tools import HMassRepartition, add12_6_4
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--water', choices=ION, required=True)
    p.add_argument('--alone', action='store_true')
    p.add_argument('--charges', type=Path, default=ROOT / 'inputs/phthalate_charges.json')
    p.add_argument('--out', type=Path)
    p.add_argument('--buffer', type=float, default=13.5, help='A of water around the solute')
    args = p.parse_args()
    q = json.loads(args.charges.read_text())
    out = args.out or ROOT / 'inputs' / args.water
    out.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp())
    names = list(TYPES)
    lines = ['@<TRIPOS>MOLECULE', 'PHT', f'{len(names)} {len(BONDS)} 1 0 0', 'SMALL', 'USER_CHARGES', '@<TRIPOS>ATOM']
    for i, n in enumerate(names, 1):
        x, y, z = q['positions'][n]
        lines.append(f"{i} {n} {x:.4f} {y:.4f} {z:.4f} {TYPES[n]} 1 PHT {q['charges'][n]:.6f}")
    lines.append('@<TRIPOS>BOND')
    for i, b in enumerate(BONDS, 1):
        lines.append(f'{i} {" ".join(str(names.index(a) + 1) for a in b.split())} 1')
    (tmp / 'pht.mol2').write_text('\n'.join(lines + ['@<TRIPOS>SUBSTRUCTURE', '1 PHT 1 TEMP 0 **** **** 0 ROOT']) + '\n')
    subprocess.run(['parmchk2', '-i', 'pht.mol2', '-f', 'mol2', '-o', 'pht.frcmod', '-s', 'gaff'], cwd=tmp, check=True)
    # zinc starts 8 A beyond the acid groups, on the side away from the ring
    import numpy as np
    pos = {n: np.array(v) for n, v in q['positions'].items()}
    mid, ring = (pos['C7'] + pos['C8']) / 2, np.mean([pos[f'C{k}'] for k in range(1, 7)], 0)
    zn = mid + 8 * (mid - ring) / np.linalg.norm(mid - ring)
    (tmp / 'zn.pdb').write_text('HETATM    1 ZN    ZN     2    {:8.3f}{:8.3f}{:8.3f}  1.00  0.00          ZN\nEND\n'.format(*zn))
    (tmp / 'leap.in').write_text(f'''source leaprc.gaff
source leaprc.water.{args.water}
loadamberparams {ION[args.water]}
loadamberparams pht.frcmod
a = loadmol2 pht.mol2
z = loadpdb zn.pdb
s = {'a' if args.alone else 'combine { a z }'}
solvatebox s {BOX[args.water]} {args.buffer} iso
saveamberparm s s.prmtop s.inpcrd
quit
''')
    log = subprocess.run(['tleap', '-f', 'leap.in'], cwd=tmp, capture_output=True, text=True).stdout
    if not (tmp / 's.prmtop').exists():
        raise SystemExit(log[-3000:])
    shutil.copy(tmp / 'pht.frcmod', out / 'phthalate_parmchk2.frcmod')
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
