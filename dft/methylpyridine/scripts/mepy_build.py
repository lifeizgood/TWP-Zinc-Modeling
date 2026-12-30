"""Build Zn2+ + neutral 4-methylpyridine (or 4-methylpyridine alone) in explicit water. Same recipe as citrate_build.py.

  python mepy_build.py --water spce [--alone] [--charges file.json] [--out folder]      (AmberTools / ParmEd environment)
4-Methylpyridine, no hydrogen on the nitrogen: GAFF (version 1) atom types, bonded and Lennard-Jones terms; charges from inputs/mepy_charges.json. The
zinc-nitrogen C4 term is the default for GAFF type nb. Nothing is fitted to binding data. No salt is added.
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
# name: GAFF type, as antechamber assigns them. N1 is the ring nitrogen, C7 the methyl carbon on C4.
TYPES = {'N1': 'nb', 'C2': 'ca', 'C3': 'ca', 'C4': 'ca', 'C5': 'ca', 'C6': 'ca', 'C7': 'c3',
         'H2': 'h4', 'H3': 'ha', 'H5': 'ha', 'H6': 'h4', 'H71': 'hc', 'H72': 'hc', 'H73': 'hc'}
BONDS = ['N1 C2', 'C2 C3', 'C3 C4', 'C4 C5', 'C5 C6', 'C6 N1', 'C4 C7',
         'C2 H2', 'C3 H3', 'C5 H5', 'C6 H6', 'C7 H71', 'C7 H72', 'C7 H73']


def main():
    os.environ.setdefault('AMBERHOME', str(Path(sys.executable).parents[1]))
    import parmed
    from parmed.tools import HMassRepartition, add12_6_4
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--water', choices=ION, required=True)
    p.add_argument('--alone', action='store_true')
    p.add_argument('--charges', type=Path, default=ROOT / 'inputs/mepy_charges.json')
    p.add_argument('--out', type=Path)
    p.add_argument('--buffer', type=float, default=13.5, help='A of water around the solute')
    args = p.parse_args()
    q = json.loads(args.charges.read_text())
    out = args.out or ROOT / 'inputs' / args.water
    out.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp())
    names = list(TYPES)
    lines = ['@<TRIPOS>MOLECULE', 'MPY', f'{len(names)} {len(BONDS)} 1 0 0', 'SMALL', 'USER_CHARGES', '@<TRIPOS>ATOM']
    for i, n in enumerate(names, 1):
        x, y, z = q['positions'][n]
        lines.append(f"{i} {n} {x:.4f} {y:.4f} {z:.4f} {TYPES[n]} 1 MPY {q['charges'][n]:.6f}")
    lines.append('@<TRIPOS>BOND')
    for i, b in enumerate(BONDS, 1):
        lines.append(f'{i} {" ".join(str(names.index(a) + 1) for a in b.split())} 1')
    (tmp / 'mpy.mol2').write_text('\n'.join(lines + ['@<TRIPOS>SUBSTRUCTURE', '1 MPY 1 TEMP 0 **** **** 0 ROOT']) + '\n')
    subprocess.run(['parmchk2', '-i', 'mpy.mol2', '-f', 'mol2', '-o', 'mpy.frcmod', '-s', 'gaff'], cwd=tmp, check=True)
    # zinc starts 8 A beyond the nitrogen, on the side away from the ring
    import numpy as np
    pos = {n: np.array(v) for n, v in q['positions'].items()}
    mid, ring = pos['N1'], np.mean([pos[k] for k in ('N1', 'C2', 'C3', 'C4', 'C5', 'C6')], 0)
    zn = mid + 8 * (mid - ring) / np.linalg.norm(mid - ring)
    (tmp / 'zn.pdb').write_text('HETATM    1 ZN    ZN     2    {:8.3f}{:8.3f}{:8.3f}  1.00  0.00          ZN\nEND\n'.format(*zn))
    (tmp / 'leap.in').write_text(f'''source leaprc.gaff
source leaprc.water.{args.water}
loadamberparams {ION[args.water]}
loadamberparams mpy.frcmod
a = loadmol2 mpy.mol2
z = loadpdb zn.pdb
s = {'a' if args.alone else 'combine { a z }'}
solvatebox s {BOX[args.water]} {args.buffer} iso
saveamberparm s s.prmtop s.inpcrd
quit
''')
    log = subprocess.run(['tleap', '-f', 'leap.in'], cwd=tmp, capture_output=True, text=True).stdout
    if not (tmp / 's.prmtop').exists():
        raise SystemExit(log[-3000:])
    shutil.copy(tmp / 'mpy.frcmod', out / 'mepy_parmchk2.frcmod')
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
