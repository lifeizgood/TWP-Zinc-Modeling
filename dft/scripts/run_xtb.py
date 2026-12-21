"""Step 2: pre-optimise every structure with GFN2-xTB and check its frequencies.

For each molecule in dft/inputs/molecules.csv:
  1. Optimise the start structure with GFN2-xTB in implicit water (ALPB),
     via the tblite library (same method as the xtb program).
  2. Compute harmonic frequencies by finite differences.
  3. If there is an imaginary frequency larger than 30i cm^-1, push the
     structure along that mode and re-optimise (up to 3 times).
  4. Work out the thermal correction to the free energy at 298.15 K, 1 atm,
     with the quasi-harmonic fix (modes below 100 cm^-1 raised to 100 cm^-1).
  5. Check that the metal kept its oxygens and that no proton moved.

Writes dft/structures/xtb/<name>.xyz and dft/outputs/xtb/<name>.json.

Run from the repo root:  python dft/scripts/run_xtb.py [names...] [--jobs 4]
Needs: numpy, ase, tblite
"""

import argparse
import csv
import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")

import numpy as np  # noqa: E402
from ase.io import read, write  # noqa: E402
from ase.optimize import BFGS  # noqa: E402
from ase.thermochemistry import IdealGasThermo  # noqa: E402
from ase.units import invcm, kB  # noqa: E402
from ase.vibrations import VibrationsData  # noqa: E402

DFT = Path(__file__).resolve().parents[1]
START = DFT / "structures" / "start"
XYZ_OUT = DFT / "structures" / "xtb"
JSON_OUT = DFT / "outputs" / "xtb"
TABLE = DFT / "inputs" / "molecules.csv"

T = 298.15
FMAX = 0.01            # eV/A, about 2e-4 Hartree/bohr
IMAG_CUTOFF = 30.0     # cm^-1
QH_FLOOR = 100.0       # cm^-1, quasi-harmonic floor for the vibrational entropy
EV_TO_KCAL = 23.0605
M_O_CUT = {"Zn": 2.6, "Ca": 2.9}


def calc(charge):
    from tblite.ase import TBLite
    return TBLite(method="GFN2-xTB", charge=charge, multiplicity=1, verbosity=0,
                  solvation=("alpb", "water"), accuracy=0.2)


def optimise(atoms, log):
    opt = BFGS(atoms, logfile=log)
    ok = opt.run(fmax=FMAX, steps=1500)
    return ok, opt.nsteps


def hessian(atoms, delta=0.005):
    """Central-difference Hessian (eV/A^2) from analytic gradients."""
    x0 = atoms.get_positions().copy()
    n = len(atoms)
    h = np.zeros((3 * n, 3 * n))
    for i in range(n):
        for k in range(3):
            fs = []
            for s in (1, -1):
                x = x0.copy()
                x[i, k] += s * delta
                atoms.set_positions(x)
                fs.append(atoms.get_forces().ravel())
            h[3 * i + k] = -(fs[0] - fs[1]) / (2 * delta)
    atoms.set_positions(x0)
    h = (h + h.T) / 2
    return VibrationsData.from_2d(atoms, h)


def vib_freqs(vib):
    """Vibrational frequencies in cm^-1 (imaginary ones negative), without the
    six translations/rotations, which are the six closest to zero."""
    e = vib.get_energies()
    f = np.where(np.abs(e.imag) > np.abs(e.real), -np.abs(e.imag), e.real) / invcm
    keep = np.argsort(np.abs(f))[6:]
    return np.sort(f[keep])


def thermal(atoms, vib, name):
    """G(298 K) - E_electronic in eV, quasi-harmonic, ideal gas at 1 atm."""
    freqs = vib_freqs(vib)
    floor = np.maximum(freqs, QH_FLOOR) * invcm
    if len(atoms) == 1:
        geom, vib_e = "monatomic", []
    else:
        geom, vib_e = "nonlinear", floor
    sigma = 2 if name == "h2o" else 1
    th = IdealGasThermo(vib_energies=vib_e, geometry=geom, atoms=atoms,
                        symmetrynumber=sigma, spin=0, potentialenergy=0.0)
    # ZPE must use the real (not floored) frequencies; entropy uses the floor.
    zpe_real = 0.5 * np.sum(np.clip(freqs, 0, None)) * invcm
    zpe_floor = 0.5 * np.sum(floor)
    g = th.get_gibbs_energy(temperature=T, pressure=101325.0, verbose=False)
    return g - zpe_floor + zpe_real


def bonding_report(atoms, start):
    s = atoms.get_chemical_symbols()
    d = atoms.get_all_distances()
    rep = {}
    metals = [i for i, x in enumerate(s) if x in M_O_CUT]
    for m in metals:
        o = sorted((round(float(d[m, k]), 3), k + 1) for k in range(len(s))
                   if s[k] == "O" and d[m, k] < M_O_CUT[s[m]])
        rep["metal_O"] = o
        rep["coordination"] = len(o)
    heavy = [i for i, x in enumerate(s) if x in ("C", "O")]
    d0 = start.get_all_distances()
    owner = lambda dd: [heavy[int(np.argmin(dd[i, heavy]))] for i, x in enumerate(s) if x == "H"]
    rep["proton_moved"] = owner(d0) != owner(d)
    return rep


def run(row):
    name, q = row["name"], int(row["charge"])
    t0 = time.time()
    start = read(START / f"{name}.xyz")
    atoms = start.copy()
    atoms.calc = calc(q)
    log = str(JSON_OUT / f"{name}.opt.log")
    history = []
    if len(atoms) == 1:
        ok, steps = True, 0
    else:
        ok, steps = optimise(atoms, log)
    for attempt in range(4):
        vib = hessian(atoms)
        freqs = vib_freqs(vib)
        imag = [round(float(f), 1) for f in freqs if f < -IMAG_CUTOFF]
        history.append({"steps": steps, "converged": bool(ok), "imaginary_cm": imag})
        if not imag or attempt == 3:
            break
        # Push along the most negative mode and re-optimise.
        modes = vib.get_modes(all_atoms=True)
        e = vib.get_energies()
        j = int(np.argmax(np.abs(e.imag)))
        atoms.set_positions(atoms.get_positions() + 0.15 * modes[j].real / np.abs(modes[j]).max())
        ok, steps = optimise(atoms, log)
    e_el = atoms.get_potential_energy()
    g_corr = thermal(atoms, vib, name)
    write(XYZ_OUT / f"{name}.xyz", atoms, comment=f"{name} GFN2-xTB/ALPB(water) optimised  charge={q:+d}  multiplicity=1")
    out = {
        "name": name, "charge": q, "multiplicity": 1,
        "method": "GFN2-xTB, ALPB(water), tblite",
        "E_hartree": e_el / 27.211386245988,
        "G_corr_hartree": g_corr / 27.211386245988,
        "G_corr_kcal": g_corr * EV_TO_KCAL,
        "temperature_K": T, "pressure": "1 atm", "quasi_harmonic_floor_cm": QH_FLOOR,
        "attempts": history,
        "imaginary_cm_final": history[-1]["imaginary_cm"],
        "lowest_freqs_cm": [round(float(f), 1) for f in freqs[:6]],
        **bonding_report(atoms, start),
        "seconds": round(time.time() - t0, 1),
    }
    (JSON_OUT / f"{name}.json").write_text(json.dumps(out, indent=1))
    flag = "IMAGINARY LEFT" if out["imaginary_cm_final"] else "ok"
    print(f"{name:24s} {flag:15s} redo={len(history) - 1} coord={out.get('coordination', '-')} "
          f"proton_moved={out['proton_moved']} {out['seconds']:.0f}s", flush=True)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("names", nargs="*")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    XYZ_OUT.mkdir(parents=True, exist_ok=True)
    JSON_OUT.mkdir(parents=True, exist_ok=True)
    with TABLE.open() as fh:
        rows = [r for r in csv.DictReader(fh) if not a.names or r["name"] in a.names]
    rows.sort(key=lambda r: -int(r["atoms"]))  # biggest first for better packing
    with Pool(a.jobs) as pool:
        pool.map(run, rows, chunksize=1)


if __name__ == "__main__":
    sys.exit(main())
