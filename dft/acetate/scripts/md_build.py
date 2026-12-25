"""Build Zn2+ + acetate- in explicit water with the standard 12-6-4 ion parameters.

Runs in an environment with AmberTools, ParmEd and OpenMM (not the PySCF one):
  python md_build.py --root ../models/explicit_md --water tip3p|spce|opc
Acetate has ff14SB atom types and charges fitted to its HF/6-31G* electrostatic potential
(inputs/acetate_charges.json, from acetate_charges.py). Nothing is fitted to binding data:
the zinc C4 terms are the published ones, scaled by atomic polarisability as ParmEd does.
The box holds one Zn2+ and one acetate; the +1 charge is balanced by the uniform PME background,
so that no chloride can compete for zinc. It is the same in every window.
"""
import argparse
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

import parmed
from parmed.tools import HMassRepartition, add12_6_4

ION = {'tip3p': 'frcmod.ions234lm_1264_tip3p', 'spce': 'frcmod.ions234lm_1264_spce', 'opc': 'frcmod.ionslm_1264_opc'}
BOX = {'tip3p': 'TIP3PBOX', 'spce': 'SPCBOX', 'opc': 'OPCBOX'}
TYPES = {'C1': 'CT', 'C2': 'C', 'O1': 'O2', 'O2': 'O2', 'H1': 'HC', 'H2': 'HC', 'H3': 'HC'}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    p.add_argument('--water', choices=ION, required=True)
    p.add_argument('--buffer', type=float, default=12., help='A of water around the solute')
    args = p.parse_args()
    q = json.loads((args.root / 'inputs/acetate_charges.json').read_text())
    out = args.root / 'inputs' / args.water
    out.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp())
    names = list(q['charges'])
    lines = ['@<TRIPOS>MOLECULE', 'ACT', f'{len(names)} 6 1 0 0', 'SMALL', 'USER_CHARGES', '@<TRIPOS>ATOM']
    for i, n in enumerate(names, 1):
        x, y, z = q['positions'][n]
        lines.append(f"{i} {n} {x:.4f} {y:.4f} {z:.4f} {TYPES[n]} 1 ACT {q['charges'][n]:.6f}")
    lines.append('@<TRIPOS>BOND')
    for i, (a, b) in enumerate([('C1', 'C2'), ('C2', 'O1'), ('C2', 'O2'), ('C1', 'H1'), ('C1', 'H2'), ('C1', 'H3')], 1):
        lines.append(f'{i} {names.index(a) + 1} {names.index(b) + 1} 1')
    (tmp / 'act.mol2').write_text('\n'.join(lines + ['@<TRIPOS>SUBSTRUCTURE', '1 ACT 1 TEMP 0 **** **** 0 ROOT']) + '\n')
    x, y, z = q['positions']['C2']      # zinc starts 5 A from the carboxylate carbon, on the oxygen side
    ox = [sum(q['positions'][o][k] for o in ('O1', 'O2')) / 2 - (x, y, z)[k] for k in range(3)]
    s = 5 / sum(v * v for v in ox)**.5
    zn = [(x, y, z)[k] + s * ox[k] for k in range(3)]
    (tmp / 'zn.pdb').write_text('HETATM    1 ZN    ZN     2    {:8.3f}{:8.3f}{:8.3f}  1.00  0.00          ZN\nEND\n'.format(*zn))
    (tmp / 'leap.in').write_text(f'''source leaprc.protein.ff14SB
source leaprc.water.{args.water}
loadamberparams {ION[args.water]}
a = loadmol2 act.mol2
z = loadpdb zn.pdb
s = combine {{ a z }}
check s
solvatebox s {BOX[args.water]} {args.buffer} iso
saveamberparm s s.prmtop s.inpcrd
quit
''')
    log = subprocess.run(['tleap', '-f', 'leap.in'], cwd=tmp, capture_output=True, text=True).stdout
    if not (tmp / 's.prmtop').exists():
        raise SystemExit(log[-3000:])
    prm = parmed.load_file(str(tmp / 's.prmtop'), str(tmp / 's.inpcrd'))
    HMassRepartition(prm, 3.024).execute()     # allows 4 fs steps; does not change free energies
    add12_6_4(prm, ':ZN', watermodel=args.water.upper()).execute()
    prm.save(str(out / 'system.prmtop'), overwrite=True)
    prm.save(str(out / 'system.rst7'), overwrite=True)
    shutil.rmtree(tmp)
    print(args.water, len(prm.atoms), 'atoms, charge', round(sum(a.charge for a in prm.atoms), 4), 'box', prm.box[:3])


if __name__ == '__main__':
    main()
