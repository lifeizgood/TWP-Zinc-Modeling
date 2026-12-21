"""Step 3c: xtb shapes with DFT-length metal-oxygen bonds.

GFN2-xTB makes metal-O bonds too short compared with DFT (PBE0-D3(BJ)/def2-SVP
+ PCM): in the aqua ions Zn-O is 1.99 A vs 2.07 A and Ca-O 2.10 A vs 2.34 A.
At the xtb geometry the DFT energy of Ca(H2O)6 is 33 kcal/mol too high (Zn(H2O)6:
6 kcal/mol), which is larger than most of the differences being ranked.

Fix: for every metal structure, lengthen each metal-O bond by the aqua-ion
offset (DFT - xtb: +0.085 A for Zn, +0.235 A for Ca), hold those bonds fixed,
and re-optimise everything else with GFN2-xTB/ALPB(water). This keeps xtb's
relative differences between donors (carboxylate vs water) while removing the
systematic squeeze. The thermal corrections from run_xtb.py are reused.

Writes dft/structures/xtb_fixed/<name>.xyz and dft/outputs/xtb_fixed/<name>.json.
Run from the repo root:  python dft/scripts/run_xtb_fixed.py [names...]
"""

import csv
import json
import os
import sys
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np  # noqa: E402
from ase.constraints import FixBondLengths  # noqa: E402
from ase.io import read, write  # noqa: E402
from ase.optimize import BFGS  # noqa: E402

DFT = Path(__file__).resolve().parents[1]
SRC = DFT / "structures" / "xtb"
XYZ_OUT = DFT / "structures" / "xtb_fixed"
JSON_OUT = DFT / "outputs" / "xtb_fixed"
TABLE = DFT / "inputs" / "molecules.csv"


def aqua_offset(metal):
    """DFT/def2-SVP minus GFN2-xTB metal-O distance in M(H2O)6."""
    m = metal.lower()
    d = []
    for sub in ("dft_svp", "xtb"):
        a = read(DFT / "structures" / sub / f"{m}_h2o6.xyz")
        dist = a.get_all_distances()[0]
        d.append(np.mean([dist[i] for i in range(len(a)) if a[i].symbol == "O"]))
    return d[0] - d[1]


CUT = {"Zn": 2.6, "Ca": 2.9}


def run(args):
    row, offset = args
    from tblite.ase import TBLite
    name, q, metal = row["name"], int(row["charge"]), row["metal"]
    atoms = read(SRC / f"{name}.xyz")
    s = atoms.get_chemical_symbols()
    m = s.index(metal)
    d = atoms.get_all_distances()[m]
    donors = [i for i in range(len(s)) if s[i] == "O" and d[i] < CUT[metal]]
    # Move each donor O (with the atoms bonded to it moving rigidly is not needed;
    # BFGS relaxes them) out along the M-O line to the target length.
    pos = atoms.get_positions()
    targets = []
    for i in donors:
        v = pos[i] - pos[m]
        r = np.linalg.norm(v)
        t = r + offset
        pos[i] = pos[m] + v / r * t
        # carry the O's hydrogens along so O-H stays sensible
        for h in range(len(s)):
            if s[h] == "H" and np.linalg.norm(atoms.positions[h] - atoms.positions[i]) < 1.15:
                pos[h] += v / r * offset
        targets.append(t)
    atoms.set_positions(pos)
    atoms.set_constraint(FixBondLengths([(m, i) for i in donors], bondlengths=targets))
    atoms.calc = TBLite(method="GFN2-xTB", charge=q, multiplicity=1, verbosity=0,
                        solvation=("alpb", "water"), accuracy=0.2)
    opt = BFGS(atoms, logfile=str(JSON_OUT / f"{name}.opt.log"))
    ok = opt.run(fmax=0.01, steps=1500)
    e = atoms.get_potential_energy()
    final = atoms.get_all_distances()[m]
    write(XYZ_OUT / f"{name}.xyz", atoms,
          comment=f"{name} GFN2-xTB/ALPB(water), metal-O held at xtb+{offset:.3f} A  charge={q:+d}  multiplicity=1")
    o_near = sorted(round(float(final[k]), 3) for k in range(len(s)) if s[k] == "O" and final[k] < CUT[metal] + 0.3)
    out = {"name": name, "offset_A": round(offset, 4), "held_bonds": len(donors),
           "metal_O": o_near, "converged": bool(ok), "steps": opt.nsteps,
           "E_hartree": e / 27.211386245988}
    (JSON_OUT / f"{name}.json").write_text(json.dumps(out, indent=1))
    print(f"{name:24s} held={len(donors)} M-O {o_near[0]:.2f}-{o_near[-1]:.2f} conv={ok} steps={opt.nsteps}", flush=True)


def main():
    XYZ_OUT.mkdir(parents=True, exist_ok=True)
    JSON_OUT.mkdir(parents=True, exist_ok=True)
    names = sys.argv[1:]
    off = {"Zn": aqua_offset("Zn"), "Ca": aqua_offset("Ca")}
    print({k: round(v, 3) for k, v in off.items()})
    with TABLE.open() as fh:
        rows = [r for r in csv.DictReader(fh) if r["metal"] and (not names or r["name"] in names)]
    with Pool(1) as pool:  # 1 core: the DFT job is using the others
        pool.map(run, [(r, off[r["metal"]]) for r in rows], chunksize=1)


if __name__ == "__main__":
    main()
