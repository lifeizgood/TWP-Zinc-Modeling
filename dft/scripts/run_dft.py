"""Step 3: DFT energies (and, for the shape check, DFT geometries).

Level: PBE0-D3(BJ)/def2-TZVP with IEF-PCM implicit water (eps 78.36), in
PySCF, with density fitting (def2-universal-jkfit) to make it affordable.

Modes
  sp   (default) single-point energy on the xtb geometry:
       dft/structures/xtb/<name>.xyz -> dft/outputs/dft/<name>.json
  opt  shape check: re-optimise at PBE0-D3(BJ)/def2-SVP + PCM, then a
       def2-TZVP single point on that geometry:
       -> dft/structures/dft_svp/<name>.xyz and dft/outputs/dft_svp/<name>.json

Each finished molecule is skipped on re-runs, so the job can be restarted.

Run from the repo root:
  python dft/scripts/run_dft.py [names...]               # single points
  python dft/scripts/run_dft.py --opt h2o zn_h2o6 ...    # shape check
  python dft/scripts/run_dft.py --smd h2o zn_h2o6 ...    # SMD solvation check
  python dft/scripts/run_dft.py --geom xtb_fixed         # metal-O-corrected shapes
Needs: numpy, ase, pyscf, pyscf-dispersion
"""

import argparse
import csv
import json
import time
from pathlib import Path

import numpy as np
from ase.io import read, write

DFT = Path(__file__).resolve().parents[1]
TABLE = DFT / "inputs" / "molecules.csv"
HARTREE_EV = 27.211386245988
EPS_WATER = 78.36
XC = "pbe0"


SOLVENT = {"model": "pcm"}  # set to "smd" by --smd


def build_mf(atoms, charge, basis, verbose=0):
    from pyscf import dft, gto
    mol = gto.M(atom=[(s, p) for s, p in zip(atoms.get_chemical_symbols(), atoms.get_positions())],
                charge=charge, spin=0, basis=basis, verbose=verbose)
    mf = dft.RKS(mol, xc=XC).density_fit()
    mf.disp = "d3bj"
    mf.conv_tol = 1e-8
    mf.max_cycle = 200
    mf.grids.level = 3
    if SOLVENT["model"] == "smd":
        mf = mf.SMD()
        mf.with_solvent.solvent = "water"
    else:
        mf = mf.PCM()
        mf.with_solvent.method = "IEF-PCM"
        mf.with_solvent.eps = EPS_WATER
    return mf


def single_point(atoms, charge, basis="def2-tzvp", dm0=None):
    mf = build_mf(atoms, charge, basis)
    t = time.time()
    e = mf.kernel(dm0=dm0)
    if not mf.converged:  # second try with damping and a level shift
        mf.damp, mf.level_shift = 0.5, 0.3
        e = mf.kernel(dm0=mf.make_rdm1())
    return float(e), bool(mf.converged), round(time.time() - t, 1), int(mf.mol.nao)


class PySCFCalc:
    """Minimal ASE calculator around build_mf, reusing the density each step."""

    def __init__(self, charge, basis):
        from ase.calculators.calculator import Calculator, all_changes

        outer = self

        class _C(Calculator):
            implemented_properties = ["energy", "forces"]

            def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
                super().calculate(atoms, properties, system_changes)
                mf = build_mf(self.atoms, charge, basis)
                e = mf.kernel(dm0=outer.dm)
                outer.dm = mf.make_rdm1()
                g = mf.nuc_grad_method().kernel()
                self.results = {"energy": e * HARTREE_EV,
                                "forces": -g * HARTREE_EV / 0.529177210903}
        self.dm = None
        self.calc = _C()


def run_sp(row, src, dst):
    name, q = row["name"], int(row["charge"])
    out = dst / f"{name}.json"
    if out.exists():
        print(f"{name:24s} done earlier", flush=True)
        return
    atoms = read(src / f"{name}.xyz")
    e, conv, sec, nao = single_point(atoms, q)
    res = {"name": name, "charge": q, "multiplicity": 1,
           "method": "PBE0-D3(BJ)/def2-TZVP, " + ("SMD(water)" if SOLVENT["model"] == "smd" else "IEF-PCM(water)")
                     + ", RI-J/K def2-universal-jkfit, PySCF",
           "geometry": str((src / f"{name}.xyz").relative_to(DFT.parent)),
           "E_hartree": e, "scf_converged": conv, "basis_functions": nao, "seconds": sec}
    out.write_text(json.dumps(res, indent=1))
    print(f"{name:24s} E={e:.6f} conv={conv} nbf={nao} {sec:.0f}s", flush=True)


def run_opt(row, start="xtb", max_steps=80):
    from ase.optimize import BFGS
    name, q = row["name"], int(row["charge"])
    xyz_dir, out_dir = DFT / "structures" / "dft_svp", DFT / "outputs" / "dft_svp"
    xyz_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / f"{name}.json"
    if out.exists():
        print(f"{name:24s} done earlier", flush=True)
        return
    src = DFT / "structures" / start / f"{name}.xyz"
    if not src.exists():
        src = DFT / "structures" / "xtb" / f"{name}.xyz"
    atoms = read(src)
    t = time.time()
    if len(atoms) > 1:
        wrap = PySCFCalc(q, "def2-svp")
        atoms.calc = wrap.calc
        opt = BFGS(atoms, logfile=str(out_dir / f"{name}.opt.log"),
                   trajectory=str(out_dir / f"{name}.traj"))
        ok = opt.run(fmax=0.05, steps=max_steps)  # ~1e-3 Hartree/bohr; capped to fit this machine
        steps = opt.nsteps
    else:
        ok, steps = True, 0
    atoms.calc = None
    write(xyz_dir / f"{name}.xyz", atoms,
          comment=f"{name} PBE0-D3(BJ)/def2-SVP + PCM optimised  charge={q:+d}  multiplicity=1")
    e, conv, sec, nao = single_point(atoms, q)
    res = {"name": name, "charge": q, "multiplicity": 1,
           "geometry_method": f"PBE0-D3(BJ)/def2-SVP, IEF-PCM(water), fmax 0.05 eV/A, max {max_steps} steps",
           "start_geometry": str(src.relative_to(DFT.parent)),
           "method": "PBE0-D3(BJ)/def2-TZVP, IEF-PCM(water), PySCF",
           "opt_converged": bool(ok), "opt_steps": steps,
           "E_hartree": e, "scf_converged": conv, "basis_functions": nao,
           "seconds": round(time.time() - t, 1)}
    out.write_text(json.dumps(res, indent=1))
    print(f"{name:24s} opt steps={steps} converged={ok} E={e:.6f} {res['seconds']:.0f}s", flush=True)


def main():
    from pyscf import lib
    ap = argparse.ArgumentParser()
    ap.add_argument("names", nargs="*")
    ap.add_argument("--opt", action="store_true", help="shape check: DFT/def2-SVP optimisation")
    ap.add_argument("--smd", action="store_true",
                    help="SMD water instead of IEF-PCM (single points -> outputs/dft_smd)")
    ap.add_argument("--start", default="xtb", choices=["xtb", "xtb_fixed"],
                    help="starting geometry for --opt")
    ap.add_argument("--max-steps", type=int, default=80)
    ap.add_argument("--geom", default="xtb", choices=["xtb", "xtb_fixed"],
                    help="geometry set for single points (xtb_fixed -> outputs/dft_fixed)")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()
    lib.num_threads(a.threads)
    with TABLE.open() as fh:
        rows = [r for r in csv.DictReader(fh) if not a.names or r["name"] in a.names]
    rows.sort(key=lambda r: int(r["atoms"]))  # smallest first
    if a.opt:
        if a.names:  # keep the order given on the command line
            rows.sort(key=lambda r: a.names.index(r["name"]))
        for r in rows:
            run_opt(r, start=a.start, max_steps=a.max_steps)
    else:
        if a.smd:
            SOLVENT["model"] = "smd"
        dst = DFT / "outputs" / ("dft_smd" if a.smd else "dft_fixed" if a.geom == "xtb_fixed" else "dft")
        dst.mkdir(parents=True, exist_ok=True)
        src = DFT / "structures" / a.geom
        for r in rows:
            if (src / f"{r['name']}.xyz").exists():
                run_sp(r, src, dst)


if __name__ == "__main__":
    main()
