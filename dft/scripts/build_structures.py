"""Build the starting structures for the DFT competition ladder.

Writes plain .xyz files to dft/structures/start/ and the molecule table
dft/inputs/molecules.csv (name, charge, multiplicity, formula, atoms, what it is).
Each .xyz comment line also states its charge and multiplicity. These are
rough starting shapes; xtb (run_xtb.py) does the real optimisation.

Existing .xyz files are kept as they are (zn_h2o6.xyz was written by hand), so
re-running only adds what is missing.

How structures are made:
  * Metal aqua ions: metal at the origin, six waters on the +/-x, y, z axes,
    Zn-O 2.09 A and Ca-O 2.40 A.
  * Free ligands: SMILES -> RDKit 3D embedding -> MMFF94 (dielectric 80, a
    crude stand-in for water) -> lowest-energy conformer with no internal
    contact under 1.8 A.
  * Complexes: the donor oxygens are marked in the SMILES with atom-map
    numbers (:1, :2, :3). The waters on those octahedral sites are removed.
    - One donor: the ligand's donor O is put on the empty site with its C-O
      bond tilted ~130 degrees from the metal, spun for best clearance.
    - Two or three donors (chelates): many conformers are generated; the one
      whose donors best fit the empty sites without bumping into the waters is
      kept.
    In both cases the ligand is then relaxed: MMFF + springs holding each
    donor at the M-O distance + soft walls keeping other atoms clear of the
    metal and the waters.
  * Ternary biochar-Zn-citrate: citrate on one face (+x, +y, +z), benzoate on
    -x, waters on -y and -z.

Run from the repo root:  python dft/scripts/build_structures.py
Needs: numpy, scipy, rdkit
"""

import csv
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

DFT = Path(__file__).resolve().parents[1]
OUT = DFT / "structures" / "start"
TABLE = DFT / "inputs" / "molecules.csv"

M_O = {"Zn": 2.09, "Ca": 2.40}  # starting metal-oxygen distances (A)
O_H = 0.97
HOH_HALF = np.radians(104.5 / 2)

# Six octahedral sites, in this order: +x, -x, +y, -y, +z, -z.
# (axis the O sits on, axis the two H's spread along, sign)
AXES = [(0, 1, 1), (0, 1, -1), (1, 2, 1), (1, 2, -1), (2, 0, 1), (2, 0, -1)]
SITES_FOR = {1: [0], 2: [0, 2], 3: [0, 2, 4]}  # sites a ligand with n donors takes (all cis)

# key: (SMILES with donor O's atom-mapped, charge, description)
LIGANDS = {
    "h2o": ("O", 0, "water"),
    # Citrate: donors = OH oxygen, central carboxylate O, one terminal carboxylate O.
    "cit3m": ("[O-]C(=O)CC([OH:1])(CC(=O)[O-:3])C(=O)[O-:2]", -3, "citrate 3-"),
    # Extra proton on a terminal carboxylate (the central one is the most acidic).
    "hcit2m": ("[O-:3]C(=O)CC([OH:1])(CC(=O)O)C(=O)[O-:2]", -2, "hydrogen citrate 2-"),
    # Biochar surface-site models.
    "benzcoo": ("[O-:1]C(=O)c1ccccc1", -1, "benzoate (biochar -COO-, 1 ring)"),
    "benzcooh": ("OC(=[O:1])c1ccccc1", 0, "benzoic acid (biochar -COOH, binds via C=O)"),
    "phenolate": ("[O-:1]c1ccccc1", -1, "phenolate (biochar -O-)"),
    "phenol": ("[OH:1]c1ccccc1", 0, "phenol (biochar -OH)"),
    "salm": ("[O-:1]C(=O)c1ccccc1[OH:2]", -1, "salicylate 1- (COO- + phenol OH chelate)"),
    "sal2m": ("[O-:1]C(=O)c1ccccc1[O-:2]", -2, "salicylate 2- (COO- + phenolate chelate)"),
    "phth2m": ("[O-:1]C(=O)c1ccccc1C(=O)[O-:2]", -2, "phthalate 2- (two COO- chelate)"),
    "phthhm": ("[O-:1]C(=O)c1ccccc1C(=O)O", -1, "hydrogen phthalate 1- (one COO-)"),
    "bccoo": ("[O-:1]C(=O)c1ccc2ccccc2c1", -1, "naphthalene-2-carboxylate (biochar -COO-, 2 rings)"),
    "bccooh": ("OC(=[O:1])c1ccc2ccccc2c1", 0, "naphthalene-2-carboxylic acid (biochar -COOH, 2 rings)"),
    "pyrcoo": ("[O-:1]C(=O)c1ccc2ccc3cccc4ccc1c2c34", -1, "pyrene-1-carboxylate (biochar -COO-, 4 rings)"),
}

FREE_NAME = {"bccoo": "bc_coo", "bccooh": "bc_cooh"}  # step-2 file names
COMPLEX_LIGANDS = ["cit3m", "hcit2m", "benzcoo", "benzcooh", "phenolate", "phenol",
                   "salm", "sal2m", "phth2m", "phthhm", "bccoo", "bccooh", "pyrcoo"]
COMPLEX_NAME = {"cit3m": "cit", "hcit2m": "hcit"}  # step-2 file names


# ---------------------------------------------------------------- geometry helpers

def aqua(metal, skip=()):
    """Metal at origin plus six (minus skipped) waters. Returns symbols, coords."""
    d = M_O[metal]
    syms, pos = [metal], [np.zeros(3)]
    for i, (a, b, s) in enumerate(AXES):
        if i in skip:
            continue
        o = np.zeros(3)
        o[a] = s * d
        syms.append("O")
        pos.append(o)
        for t in (1, -1):
            h = o.copy()
            h[a] += s * O_H * np.cos(HOH_HALF)
            h[b] += t * O_H * np.sin(HOH_HALF)
            syms.append("H")
            pos.append(h)
    return syms, np.array(pos)


def site_vec(metal, i):
    a, _, s = AXES[i]
    v = np.zeros(3)
    v[a] = s * M_O[metal]
    return v


def mmff(mol, cid=-1):
    """MMFF94 with dielectric 80, a crude stand-in for water.

    In vacuum (dielectric 1) citrate's three carboxylates push apart,
    stretching C-C bonds to ~1.59 A and forcing tight internal O-H...O
    contacts; screening them gives normal bond lengths.
    """
    props = AllChem.MMFFGetMoleculeProperties(mol)
    props.SetMMFFDielectricConstant(80.0)
    return AllChem.MMFFGetMoleculeForceField(mol, props, confId=cid)


def ligand_confs(smiles, n=1, seed=7):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    cids = list(AllChem.EmbedMultipleConfs(mol, numConfs=n, params=params))
    for cid in cids:
        mmff(mol, cid).Minimize(maxIts=5000)
    return mol, cids


def coords(mol, cid):
    return np.array(mol.GetConformer(cid).GetPositions())


def symbols(mol):
    return [a.GetSymbol() for a in mol.GetAtoms()]


def donors(mol):
    """Donor atom indices, ordered by their atom-map number."""
    found = [(a.GetAtomMapNum(), a.GetIdx()) for a in mol.GetAtoms() if a.GetAtomMapNum()]
    return [i for _, i in sorted(found)]


def clearance(mol, x):
    """Closest approach of atoms three or more bonds apart."""
    pairs = np.argwhere(np.triu(Chem.GetDistanceMatrix(mol) >= 3))
    if not len(pairs):
        return 9.9
    return np.min(np.linalg.norm(x[pairs[:, 0]] - x[pairs[:, 1]], axis=1))


def best_free_conf(smiles):
    """Lowest-energy conformer without internal contacts under 1.8 A."""
    mol, cids = ligand_confs(smiles, n=50)
    scored = [(clearance(mol, coords(mol, c)) < 1.8, mmff(mol, c).CalcEnergy(), c) for c in cids]
    return mol, min(scored)[2]


def rot_to(u, v):
    """Rotation matrix taking direction u onto direction v."""
    u, v = u / np.linalg.norm(u), v / np.linalg.norm(v)
    c = np.dot(u, v)
    if c > 1 - 1e-9:
        return np.eye(3)
    if c < -1 + 1e-9:
        p = np.cross(u, [1, 0, 0])
        if np.linalg.norm(p) < 1e-6:
            p = np.cross(u, [0, 1, 0])
        p /= np.linalg.norm(p)
        return 2 * np.outer(p, p) - np.eye(3)
    w = np.cross(u, v)
    k = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    return np.eye(3) + k + k @ k / (1 + c)


def rot_axis(axis, ang):
    axis = axis / np.linalg.norm(axis)
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(ang) * k + (1 - np.cos(ang)) * k @ k


def min_dist(a, b):
    if len(a) == 0 or len(b) == 0:
        return 9.9
    return np.min(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1))


def kabsch(p, q):
    """Rotation R and translation t minimising |R p + t - q|."""
    pc, qc = p.mean(0), q.mean(0)
    h = (p - pc).T @ (q - qc)
    u, _, vt = np.linalg.svd(h)
    dsign = np.sign(np.linalg.det(vt.T @ u.T))
    r = vt.T @ np.diag([1, 1, dsign]) @ u.T
    return r, qc - r @ pc


def refine(mol, cid, y, don, d0, obstacles):
    """Relax a placed ligand; metal (at origin) and obstacle atoms stay fixed.

    Energy = MMFF94 (ligand only) + springs holding each donor O at d0 from
    the metal + soft walls keeping other ligand atoms >= max(2.9, d0+0.8) A from
    the metal (Zn 2.9 A, Ca 3.2 A)
    and >= 2.4 A (heavy) / 2.0 A (H) from obstacle atoms.
    """
    from scipy.optimize import minimize

    ff = mmff(mol, cid)
    n = len(y)
    others = [i for i in range(n) if i not in don]
    heavy = np.array([mol.GetAtomWithIdx(i).GetSymbol() != "H" for i in range(n)])
    k_spring, k_wall = 200.0, 200.0

    def energy(flat):
        x = flat.reshape(n, 3)
        e = ff.CalcEnergy(flat.tolist())
        g = np.array(ff.CalcGrad(flat.tolist())).reshape(n, 3)
        r = np.linalg.norm(x[don], axis=1)
        e += k_spring * np.sum((r - d0) ** 2)
        g[don] += (2 * k_spring * (r - d0) / r)[:, None] * x[don]
        r = np.linalg.norm(x[others], axis=1)
        v = np.clip(max(2.9, d0 + 0.8) - r, 0, None)
        e += k_wall * np.sum(v ** 2)
        g[others] += (-2 * k_wall * v / r)[:, None] * x[others]
        if len(obstacles):
            diff = x[:, None, :] - obstacles[None, :, :]
            r = np.linalg.norm(diff, axis=-1)
            lim = np.where(heavy, 2.4, 2.0)[:, None]
            v = np.clip(lim - r, 0, None)
            e += k_wall * np.sum(v ** 2)
            g += np.sum((-2 * k_wall * v / r)[:, :, None] * diff, axis=1)
        return e, g.ravel()

    res = minimize(energy, y.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": 5000})
    return res.x.reshape(n, 3)


def place_one(metal, smiles, site, obstacles):
    """Monodentate: donor O on the site, M-O-C ~130 deg, spun for clearance."""
    mol, cid = best_free_conf(smiles)
    x = coords(mol, cid)
    (o,) = donors(mol)
    c = [n.GetIdx() for n in mol.GetAtomWithIdx(o).GetNeighbors() if n.GetSymbol() == "C"][0]
    sv = site_vec(metal, site)
    x = (x - x[o]) @ rot_to(x[o] - x[c], -sv).T + sv
    ref = np.array([0, 0, 1.0]) if abs(sv[2]) < 1e-6 else np.array([1.0, 0, 0])
    best = None
    for tilt_dir in range(12):
        perp = rot_axis(sv, tilt_dir * np.pi / 6) @ np.cross(sv, ref)
        trial = (x - sv) @ rot_axis(perp, np.radians(50)).T + sv
        for k in range(36):
            cand = (trial - sv) @ rot_axis(sv, k * np.pi / 18).T + sv
            others = np.delete(cand, o, axis=0)
            clear = min(min_dist(others, obstacles), min_dist(others, np.zeros((1, 3))) - 0.6)
            if best is None or clear > best[0]:
                best = (clear, cand)
    return mol, refine(mol, cid, best[1], [o], M_O[metal], obstacles)


def place_multi(metal, smiles, sites, obstacles, n_conf=300):
    """Chelate: fit the donors to the empty sites, then relax."""
    mol, cids = ligand_confs(smiles, n=n_conf)
    don = donors(mol)
    tgt0 = np.array([site_vec(metal, s) for s in sites])
    perms = [(0, 1), (1, 0)] if len(don) == 2 else \
        [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]
    best = None
    for cid in cids:
        x = coords(mol, cid)
        for perm in perms:
            tgt = tgt0[list(perm)]
            r, t = kabsch(x[don], tgt)
            y0 = x @ r.T + t
            # Two points leave a free spin about the O-O line: scan it.
            spins = range(36) if len(don) == 2 else [0]
            axis = tgt[1] - tgt[0]
            for k in spins:
                y = (y0 - tgt[0]) @ rot_axis(axis, k * np.pi / 18).T + tgt[0]
                rmsd = np.sqrt(np.mean(np.sum((y[don] - tgt) ** 2, axis=1)))
                rest = np.delete(y, don, axis=0)
                clear = min(min_dist(rest, obstacles), min_dist(rest, np.zeros((1, 3))))
                score = rmsd + max(0.0, 2.2 - clear) * 2
                if best is None or score < best[0]:
                    best = (score, y, cid)
    _, y, cid = best
    return mol, refine(mol, cid, y, don, M_O[metal], obstacles)


# ---------------------------------------------------------------- output

def formula(syms):
    c = Counter(syms)
    order = [m for m in ("Zn", "Ca") if m in c] + [e for e in ("C", "H", "O") if e in c]
    return "".join(f"{e}{c[e] if c[e] > 1 else ''}" for e in order)


def write_xyz(name, syms, pos, comment):
    lines = [str(len(syms)), comment]
    lines += [f"{s:<2} {x:10.5f} {y:10.5f} {z:10.5f}" for s, (x, y, z) in zip(syms, pos)]
    (OUT / f"{name}.xyz").write_text("\n".join(lines) + "\n")
    print(f"wrote {name}.xyz ({len(syms)} atoms)", flush=True)


def expected_formula(metal, ligs, n_water):
    syms = [metal] if metal else []
    for key in ligs:
        syms += symbols(Chem.AddHs(Chem.MolFromSmiles(LIGANDS[key][0])))
    syms += ["O", "H", "H"] * n_water
    return formula(syms), len(syms)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    TABLE.parent.mkdir(parents=True, exist_ok=True)
    rows = []

    def entry(name, metal, ligs, n_water, charge, what, build):
        f, n = expected_formula(metal, ligs, n_water)
        rows.append({"name": name, "charge": charge, "multiplicity": 1, "formula": f,
                     "atoms": n, "metal": metal or "", "ligands": "+".join(ligs),
                     "waters": n_water, "description": what})
        if (OUT / f"{name}.xyz").exists():
            print(f"kept existing {name}.xyz")
            return
        syms, pos = build()
        write_xyz(name, syms, pos, f"{what}  charge={charge:+d}  multiplicity=1  built by build_structures.py")

    for key, (smi, q, what) in LIGANDS.items():
        def build(smi=smi):
            mol, cid = best_free_conf(smi)
            return symbols(mol), coords(mol, cid)
        entry(FREE_NAME.get(key, key), None, [key], 0, q, what, build)

    for metal in ("Zn", "Ca"):
        m = metal.lower()
        entry(f"{m}_h2o6", metal, [], 6, 2, f"{metal}(H2O)6 2+", lambda metal=metal: aqua(metal))
        for key in COMPLEX_LIGANDS:
            smi, q, what = LIGANDS[key]
            nd = len(donors(Chem.MolFromSmiles(smi)))
            sites, n_w = SITES_FOR[nd], 6 - nd
            name = f"{m}_{COMPLEX_NAME.get(key, key)}_h2o{n_w}"

            def build(metal=metal, smi=smi, sites=sites, nd=nd):
                ms, mp = aqua(metal, skip=sites)
                place = place_one if nd == 1 else place_multi
                mol, y = place(metal, smi, sites[0] if nd == 1 else sites, mp[1:])
                return ms + symbols(mol), np.vstack([mp, y])
            entry(name, metal, [key], n_w, 2 + q, f"[{metal}({key})(H2O){n_w}], {what}", build)

    def build_ternary():
        ms, mp = aqua("Zn", skip=(0, 1, 2, 4))
        cmol, cy = place_multi("Zn", LIGANDS["cit3m"][0], [0, 2, 4], mp[1:])
        bmol, by = place_one("Zn", LIGANDS["benzcoo"][0], 1, np.vstack([mp[1:], cy]))
        return ms + symbols(cmol) + symbols(bmol), np.vstack([mp, cy, by])
    entry("zn_cit_benzcoo_h2o2", "Zn", ["cit3m", "benzcoo"], 2, -2,
          "[Zn(cit)(benzoate)(H2O)2]2- ternary biochar-Zn-citrate", build_ternary)

    with TABLE.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print(f"wrote dft/inputs/molecules.csv ({len(rows)} molecules)")


if __name__ == "__main__":
    main()
