"""Build Zn2+ + citrate 3- (or citrate alone) in explicit water. Same recipe as acetate's md_build.py.

Runs in the AmberTools / ParmEd / OpenMM environment:
  python citrate_build.py --water tip3p|spce [--alone] [--charges file.json] [--out folder]
Citrate: GAFF (version 1) atom types, bonded and Lennard-Jones terms; charges from inputs/citrate_charges.json
(HF/6-31G* potential, the recipe GAFF was made with). Its carboxylate oxygens have the same Lennard-Jones and C4
terms as the acetate oxygens. Zinc: the published 12-6-4 set of each water model. Nothing is fitted to binding data.
No salt is added: the box stands for zero salt, and the uniform PME background balances the -1 charge.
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
# name: GAFF type. C3 is the middle carbon; O7/H7 its alcohol; C6 the middle acid; C1 and C5 the end acids.
TYPES = {'O7': 'oh', 'O61': 'o', 'O62': 'o', 'O11': 'o', 'O12': 'o', 'O51': 'o', 'O52': 'o', 'C3': 'c3', 'C2': 'c3', 'C4': 'c3',
         'C6': 'c', 'C1': 'c', 'C5': 'c', 'H21': 'hc', 'H22': 'hc', 'H41': 'hc', 'H42': 'hc', 'H7': 'ho'}
BONDS = ['O7 C3', 'O7 H7', 'O61 C6', 'O62 C6', 'O11 C1', 'O12 C1', 'O51 C5', 'O52 C5', 'C3 C2', 'C3 C4', 'C3 C6', 'C2 C1', 'C2 H21',
         'C2 H22', 'C4 C5', 'C4 H41', 'C4 H42']


def main():
    os.environ.setdefault('AMBERHOME', str(Path(sys.executable).parents[1]))     # ParmEd reads the ion files there
    import parmed
    from parmed.tools import HMassRepartition, add12_6_4
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--water', choices=ION, required=True)
    p.add_argument('--alone', action='store_true')
    p.add_argument('--charges', type=Path, default=ROOT / 'inputs/citrate_charges.json')
    p.add_argument('--out', type=Path)
    p.add_argument('--buffer', type=float, default=13.5, help='A of water around the solute')
    args = p.parse_args()
    q = json.loads(args.charges.read_text())
    out = args.out or ROOT / 'inputs' / args.water
    out.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp())
    names = list(TYPES)
    lines = ['@<TRIPOS>MOLECULE', 'CIT', f'{len(names)} {len(BONDS)} 1 0 0', 'SMALL', 'USER_CHARGES', '@<TRIPOS>ATOM']
    for i, n in enumerate(names, 1):
        x, y, z = q['positions'][n]
        lines.append(f"{i} {n} {x:.4f} {y:.4f} {z:.4f} {TYPES[n]} 1 CIT {q['charges'][n]:.6f}")
    lines.append('@<TRIPOS>BOND')
    for i, b in enumerate(BONDS, 1):
        lines.append(f'{i} {" ".join(str(names.index(a) + 1) for a in b.split())} 1')
    (tmp / 'cit.mol2').write_text('\n'.join(lines + ['@<TRIPOS>SUBSTRUCTURE', '1 CIT 1 TEMP 0 **** **** 0 ROOT']) + '\n')
    subprocess.run(['parmchk2', '-i', 'cit.mol2', '-f', 'mol2', '-o', 'cit.frcmod', '-s', 'gaff'], cwd=tmp, check=True)
    x, y, z = q['positions']['C3']
    (tmp / 'zn.pdb').write_text('HETATM    1 ZN    ZN     2    {:8.3f}{:8.3f}{:8.3f}  1.00  0.00          ZN\nEND\n'.format(x, y, z + 8.))
    (tmp / 'leap.in').write_text(f'''source leaprc.gaff
source leaprc.water.{args.water}
loadamberparams {ION[args.water]}
loadamberparams cit.frcmod
a = loadmol2 cit.mol2
z = loadpdb zn.pdb
s = {'a' if args.alone else 'combine { a z }'}
solvatebox s {BOX[args.water]} {args.buffer} iso
saveamberparm s s.prmtop s.inpcrd
quit
''')
    log = subprocess.run(['tleap', '-f', 'leap.in'], cwd=tmp, capture_output=True, text=True).stdout
    if not (tmp / 's.prmtop').exists():
        raise SystemExit(log[-3000:])
    shutil.copy(tmp / 'cit.frcmod', out / 'citrate_parmchk2.frcmod')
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
