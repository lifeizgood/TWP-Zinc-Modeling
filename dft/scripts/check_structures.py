"""Run the step-2 walkthrough checks on every starting structure.

Checks, per file:
  1. Atom count: line 1 equals the number of atom lines and the expected count.
  2. Right hydrogens: formula matches the expected one (catches a missing or
     extra H on -COO- / -COOH / water).
  3. Charge written down: the comment line has charge= and multiplicity=, the
     charge is the expected one, and the electron count fits the multiplicity.
  4. Bond lengths fall in normal ranges (table in the walkthrough).
  5. Nothing too close: no two atoms that are not bonded (and do not share a
     bonded neighbour) are closer than 1.8 A.
  6. The metal has six oxygen neighbours and nothing else close.

Run from the repo root:  python dft/scripts/check_structures.py
Needs: numpy
"""

import re
import sys
from collections import Counter
from pathlib import Path

import numpy as np

START = Path(__file__).resolve().parents[1] / "structures" / "start"

TABLE = Path(__file__).resolve().parents[1] / "inputs" / "molecules.csv"


def load_expected():
    """name -> (formula, charge, multiplicity), from dft/inputs/molecules.csv.

    The formula there is worked out from each SMILES plus the metal and the
    waters, independently of the .xyz geometry, so it is a real check.
    """
    import csv
    with TABLE.open() as fh:
        return {r["name"]: (r["formula"], int(r["charge"]), int(r["multiplicity"]))
                for r in csv.DictReader(fh)}


EXPECTED = load_expected()

Z = {"H": 1, "C": 6, "O": 8, "Ca": 20, "Zn": 30}
COV = {"H": 0.31, "C": 0.76, "O": 0.66}  # covalent radii, metals handled apart
METALS = {"Zn": (1.95, 2.20, 2.3), "Ca": (2.30, 2.50, 2.6)}  # M-O range, neighbour cut-off
TOL = 0.02  # slack on the bond-length ranges

RANGES = {
    "O-H": (0.95, 1.00),
    "C-H": (1.08, 1.10),
    "C-C ring": (1.38, 1.42),
    "C-C single": (1.50, 1.55),
    "C-C sp2-sp2 single": (1.46, 1.51),
    "C-O in -COO-": (1.25, 1.28),
    "C=O in -COOH": (1.20, 1.22),
    "C-OH in -COOH": (1.33, 1.36),
    "C-OH alcohol": (1.40, 1.45),
    "C-OH phenol": (1.35, 1.38),
    "C-O phenolate": (1.28, 1.34),
}


def read_xyz(path):
    lines = path.read_text().splitlines()
    n = int(lines[0].split()[0])
    atoms = [l.split() for l in lines[2:] if l.strip()]
    syms = [a[0] for a in atoms]
    pos = np.array([[float(v) for v in a[1:4]] for a in atoms])
    return n, lines[1], syms, pos


def formula(syms):
    c = Counter(syms)
    order = [m for m in ("Zn", "Ca") if m in c] + [e for e in ("C", "H", "O") if e in c]
    return "".join(f"{e}{c[e] if c[e] > 1 else ''}" for e in order)


def bonds_of(syms, pos):
    """Covalent bonds between non-metal atoms (distance < 1.2 x radii sum)."""
    d = np.linalg.norm(pos[:, None] - pos[None], axis=-1)
    bonds = set()
    for i in range(len(syms)):
        for j in range(i + 1, len(syms)):
            if syms[i] in COV and syms[j] in COV and d[i, j] < 1.2 * (COV[syms[i]] + COV[syms[j]]):
                bonds.add((i, j))
    return bonds, d


def classify(i, j, syms, nbr, ring_c):
    a, b = sorted([i, j], key=lambda k: syms[k])  # C < H < O
    sa, sb = syms[a], syms[b]
    if {sa, sb} == {"O", "H"}:
        return "O-H"
    if (sa, sb) == ("C", "H"):
        return "C-H"
    if (sa, sb) == ("C", "C"):
        if a in ring_c and b in ring_c:
            return "C-C ring"
        if len(nbr[a]) == 4 or len(nbr[b]) == 4:
            return "C-C single"
        return "C-C sp2-sp2 single"
    if (sa, sb) == ("C", "O"):
        c, o = a, b
        o_has_h = any(syms[k] == "H" for k in nbr[o])
        if len(nbr[c]) == 4:
            return "C-OH alcohol"
        if c in ring_c:
            return "C-OH phenol" if o_has_h else "C-O phenolate"
        other_o = [k for k in nbr[c] if syms[k] == "O" and k != o]
        other_has_h = any(syms[k] == "H" for oo in other_o for k in nbr[oo])
        if o_has_h:
            return "C-OH in -COOH"
        return "C=O in -COOH" if other_has_h else "C-O in -COO-"
    return None


def ring_carbons(syms, nbr):
    """Carbons in a ring: those still left after repeatedly pruning chain ends."""
    alive = {i for i, s in enumerate(syms) if s == "C"}
    changed = True
    while changed:
        changed = False
        for i in list(alive):
            if sum(1 for k in nbr[i] if k in alive) < 2:
                alive.discard(i)
                changed = True
    return alive


def check(path):
    name = path.stem
    problems, notes = [], []
    n, comment, syms, pos = read_xyz(path)
    exp_formula, exp_q, exp_mult = EXPECTED[name]

    # 1. atom count
    if n != len(syms):
        problems.append(f"line 1 says {n} atoms but file has {len(syms)}")
    # 2. formula
    if formula(syms) != exp_formula:
        problems.append(f"formula {formula(syms)}, expected {exp_formula}")
    # 3. charge / multiplicity
    mq = re.search(r"charge=([+-]?\d+)", comment)
    mm = re.search(r"multiplicity=(\d+)", comment)
    if not (mq and mm):
        problems.append("comment line lacks charge= or multiplicity=")
    else:
        q, mult = int(mq.group(1)), int(mm.group(1))
        if (q, mult) != (exp_q, exp_mult):
            problems.append(f"charge/mult {q}/{mult}, expected {exp_q}/{exp_mult}")
        electrons = sum(Z[s] for s in syms) - q
        if (electrons % 2 == 0) != (mult % 2 == 1):
            problems.append(f"{electrons} electrons cannot have multiplicity {mult}")
        notes.append(f"{electrons} e-")

    # 4. bond lengths
    bonds, d = bonds_of(syms, pos)
    nbr = {i: set() for i in range(len(syms))}
    for i, j in bonds:
        nbr[i].add(j)
        nbr[j].add(i)
    rings = ring_carbons(syms, nbr)
    for i, j in sorted(bonds):
        kind = classify(i, j, syms, nbr, rings)
        lo, hi = RANGES[kind]
        if not (lo - TOL <= d[i, j] <= hi + TOL):
            problems.append(f"{kind} {syms[i]}{i + 1}-{syms[j]}{j + 1} = {d[i, j]:.3f} A (normal {lo}-{hi})")
    # valence sanity: C has 4 neighbours (3 if sp2), H has 1
    metal_idx = [i for i, s in enumerate(syms) if s in METALS]
    for i, s in enumerate(syms):
        if s == "H" and len(nbr[i]) != 1:
            problems.append(f"H{i + 1} has {len(nbr[i])} bonds")
        if s == "C" and len(nbr[i]) not in (3, 4):
            problems.append(f"C{i + 1} has {len(nbr[i])} bonds")

    # 5. clashes (skip bonded pairs, pairs sharing a neighbour, and metal-donor pairs)
    close = []
    for i in range(len(syms)):
        for j in range(i + 1, len(syms)):
            if (i, j) in bonds or nbr[i] & nbr[j]:
                continue
            if i in metal_idx or j in metal_idx:
                continue  # metal contacts are checked in step 6
            if d[i, j] < 1.8:
                close.append(f"{syms[i]}{i + 1}...{syms[j]}{j + 1} {d[i, j]:.2f} A")
    problems += [f"too close: {c}" for c in close]
    nonmetal = [i for i in range(len(syms)) if i not in metal_idx]
    if len(nonmetal) > 1:
        dd = [d[i, j] for i in nonmetal for j in nonmetal
              if i < j and (i, j) not in bonds and not (nbr[i] & nbr[j])]
        if dd:
            notes.append(f"closest non-bonded {min(dd):.2f} A")

    # 6. metal coordination
    for m in metal_idx:
        lo, hi, cut = METALS[syms[m]]
        o_near = [k for k in range(len(syms)) if syms[k] == "O" and d[m, k] < cut]
        other_near = [k for k in range(len(syms)) if syms[k] != "O" and k != m and d[m, k] < cut + 0.3]
        if len(o_near) != 6:
            problems.append(f"{syms[m]} has {len(o_near)} O within {cut} A, expected 6")
        for k in o_near:
            if not (lo - TOL <= d[m, k] <= hi + TOL):
                problems.append(f"{syms[m]}-O{k + 1} = {d[m, k]:.3f} A (normal {lo}-{hi})")
        if other_near:
            problems.append(f"{syms[m]} too close to " + ", ".join(f"{syms[k]}{k + 1}" for k in other_near))
        mo = sorted(d[m, k] for k in o_near)
        if mo:
            notes.append(f"{syms[m]}-O {mo[0]:.2f}-{mo[-1]:.2f} A")
    return name, problems, notes


def main():
    files = sorted(START.glob("*.xyz"))
    missing = sorted(set(EXPECTED) - {f.stem for f in files})
    failed = 0
    for f in files:
        if f.stem not in EXPECTED:
            print(f"SKIP {f.name}: not in the molecule list")
            continue
        name, problems, notes = check(f)
        status = "PASS" if not problems else "FAIL"
        failed += bool(problems)
        print(f"{status} {name:16s} {'; '.join(notes)}")
        for p in problems:
            print(f"      - {p}")
    for m in missing:
        print(f"MISSING {m}.xyz")
    sys.exit(1 if failed or missing else 0)


if __name__ == "__main__":
    main()
