"""Build the step-2 starting structures for the DFT competition ladder.

Writes plain .xyz files to dft/structures/start/. Each file's comment line
states its charge and spin multiplicity. These are rough starting shapes;
xtb (step 3) does the real optimisation.

How each kind of structure is made:
  * Metal aqua ions: metal at the origin, six waters on the +/-x, y, z axes.
  * Free ligands: SMILES -> RDKit 3D embedding -> MMFF94 clean-up.
  * Monodentate complexes (biochar -COO- / -COOH): one water removed from the
    aqua ion; the ligand's binding oxygen is put in its place, with the C-O
    bond pointing away from the metal, then the ligand is spun about that
    axis to stay clear of the other waters.
  * Tridentate citrate complexes: the three waters on +x, +y, +z (one face)
    are removed. Many citrate conformers are generated, and the one whose
    three donor oxygens (OH, central COO-, one terminal COO-) best fit those
    three sites without bumping into the remaining waters is used.

Run from the repo root:  python dft/scripts/build_structures.py
Needs: numpy, scipy, rdkit
"""

from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

OUT = Path(__file__).resolve().parents[1] / "structures" / "start"

# Metal-oxygen starting distances (angstrom): typical values in water.
M_O = {"Zn": 2.09, "Ca": 2.40}
O_H = 0.97
HOH_HALF = np.radians(104.5 / 2)

SMILES = {
    "h2o": ("O", "water"),
    "cit3m": ("[O-]C(=O)CC(O)(CC(=O)[O-])C(=O)[O-]", "citrate 3-"),
    # Extra proton on a terminal carboxylate (the central one is most acidic).
    "hcit2m": ("[O-]C(=O)CC(O)(CC(=O)O)C(=O)[O-]", "hydrogen citrate 2-"),
    "bc_coo": ("[O-]C(=O)c1ccc2ccccc2c1", "naphthalene-2-carboxylate (biochar -COO-)"),
    "bc_cooh": ("OC(=O)c1ccc2ccccc2c1", "naphthalene-2-carboxylic acid (biochar -COOH)"),
}

AXES = [(0, 1, 1), (0, 1, -1), (1, 2, 1), (1, 2, -1), (2, 0, 1), (2, 0, -1)]
# Each tuple: (axis the O sits on, axis the H's spread along, sign). Order of
# the six waters: +x, -x, +y, -y, +z, -z.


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


def mmff(mol, cid=-1):
    """MMFF94 force field with dielectric 80, a crude stand-in for water.

    In vacuum (dielectric 1) the three negative carboxylates of citrate push
    each other apart, stretching C-C bonds to ~1.59 A and forcing internal
    O-H...O contacts; screening them gives normal bond lengths.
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


def far_pairs(mol):
    """Atom pairs that are neither bonded nor share a neighbour (1-4 and beyond)."""
    dm = Chem.GetDistanceMatrix(mol)
    return np.argwhere(np.triu(dm >= 3))


def clearance(mol, x):
    pairs = far_pairs(mol)
    return np.min(np.linalg.norm(x[pairs[:, 0]] - x[pairs[:, 1]], axis=1)) if len(pairs) else 9.9


def best_free_conf(smiles):
    """Lowest-energy conformer without internal contacts under 1.8 A."""
    mol, cids = ligand_confs(smiles, n=50)
    scored = []
    for cid in cids:
        x = coords(mol, cid)
        scored.append((clearance(mol, x) < 1.8, mmff(mol, cid).CalcEnergy(), cid))
    return mol, min(scored)[2]


def coords(mol, cid):
    return np.array(mol.GetConformer(cid).GetPositions())


def symbols(mol):
    return [a.GetSymbol() for a in mol.GetAtoms()]


def rot_to(u, v):
    """Rotation matrix taking unit vector u onto unit vector v."""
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
    return np.min(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1))


def kabsch(p, q):
    """Rotation R and translation t minimising |R p + t - q|."""
    pc, qc = p.mean(0), q.mean(0)
    h = (p - pc).T @ (q - qc)
    u, _, vt = np.linalg.svd(h)
    dsign = np.sign(np.linalg.det(vt.T @ u.T))
    r = vt.T @ np.diag([1, 1, dsign]) @ u.T
    return r, qc - r @ pc


def write_xyz(name, syms, pos, comment):
    lines = [str(len(syms)), comment]
    lines += [f"{s:<2} {x:10.5f} {y:10.5f} {z:10.5f}" for s, (x, y, z) in zip(syms, pos)]
    (OUT / f"{name}.xyz").write_text("\n".join(lines) + "\n")
    print(f"wrote {name}.xyz ({len(syms)} atoms)")


def carboxyl_atoms(mol, want):
    """Find carboxyl C and the binding O.

    want='anion': an O- of a -COO- group.
    want='carbonyl': the C=O oxygen of a -COOH group.
    Returns (c_idx, o_idx).
    """
    patt = {"anion": "[CX3](=O)[O-]", "carbonyl": "[CX3](=O)[OX2H1]"}[want]
    c, o_dbl, o_other = mol.GetSubstructMatch(Chem.MolFromSmarts(patt))
    return c, (o_other if want == "anion" else o_dbl)


def monodentate(metal, lig_key, want, name, charge, label):
    msyms, mpos = aqua(metal, skip=(0,))  # drop the +x water
    site = np.array([M_O[metal], 0, 0])
    mol, cid = best_free_conf(SMILES[lig_key][0])
    lpos = coords(mol, cid)
    c, o = carboxyl_atoms(mol, want)
    # Point the C->O bond at the metal (O lands on the empty site).
    r = rot_to(lpos[o] - lpos[c], -site)
    lpos = (lpos - lpos[o]) @ r.T + site
    # Tilt so M-O-C is ~130 deg instead of linear, then spin for best clearance.
    best = None
    for tilt_dir in range(12):
        perp = rot_axis(np.array([1.0, 0, 0]), tilt_dir * np.pi / 6) @ np.array([0, 1.0, 0])
        r_t = rot_axis(np.cross(site, perp), np.radians(50))
        trial = (lpos - site) @ r_t.T + site
        for k in range(36):
            r_s = rot_axis(trial[o] - np.zeros(3), k * np.pi / 18)
            cand = (trial - trial[o]) @ r_s.T + trial[o]
            others = np.delete(cand, o, axis=0)
            clear = min_dist(others, mpos)
            if best is None or clear > best[0]:
                best = (clear, cand)
    write_xyz(name, msyms + symbols(mol), np.vstack([mpos, best[1]]),
              f"{label}  charge={charge:+d}  multiplicity=1  built by build_structures.py")


def citrate_donors(mol):
    """Return (OH oxygen, one central carboxylate O, terminal carboxylate O choices)."""
    oh = mol.GetSubstructMatch(Chem.MolFromSmarts("[CX4]([OX2H1])(C(=O)[O-,OH])"))
    c_quat, o_h = oh[0], oh[1]
    central, terminal = [], []
    for match in mol.GetSubstructMatches(Chem.MolFromSmarts("[CX3](~[OX1,OX2])~[OX1,OX2]")):
        cc = mol.GetAtomWithIdx(match[0])
        neigh_c = [n.GetIdx() for n in cc.GetNeighbors() if n.GetSymbol() == "C"][0]
        os_ = [match[1], match[2]]
        deprot = [i for i in os_ if mol.GetAtomWithIdx(i).GetTotalNumHs() == 0]
        if neigh_c == c_quat:
            central = sorted(set(central) | set(deprot))
        elif len(deprot) == 2:  # only a fully deprotonated end carboxylate binds
            terminal.extend(i for i in deprot if i not in terminal)
    return o_h, central, terminal


def refine(mol, cid, y, donors, d0, fixed):
    """Relax the placed ligand with the metal and remaining waters held fixed.

    Energy = MMFF94 (ligand only) + springs pulling each donor O to d0 from the
    metal (at the origin) + soft walls keeping every other ligand atom at
    least 2.9 A from the metal and 2.4 A (heavy) / 2.0 A (H) from the waters.
    """
    from scipy.optimize import minimize

    ff = mmff(mol, cid)
    n = len(y)
    others = [i for i in range(n) if i not in donors]
    heavy = np.array([mol.GetAtomWithIdx(i).GetSymbol() != "H" for i in range(n)])
    waters = fixed[1:]
    k_spring, k_wall = 200.0, 200.0

    def energy(flat):
        x = flat.reshape(n, 3)
        e = ff.CalcEnergy(flat.tolist())
        g = np.array(ff.CalcGrad(flat.tolist())).reshape(n, 3)
        r = np.linalg.norm(x[donors], axis=1)
        e += k_spring * np.sum((r - d0) ** 2)
        g[donors] += (2 * k_spring * (r - d0) / r)[:, None] * x[donors]
        r = np.linalg.norm(x[others], axis=1)
        v = np.clip(2.9 - r, 0, None)
        e += k_wall * np.sum(v ** 2)
        g[others] += (-2 * k_wall * v / r)[:, None] * x[others]
        diff = x[:, None, :] - waters[None, :, :]
        r = np.linalg.norm(diff, axis=-1)
        lim = np.where(heavy, 2.4, 2.0)[:, None]
        v = np.clip(lim - r, 0, None)
        e += k_wall * np.sum(v ** 2)
        g += np.sum((-2 * k_wall * v / r)[:, :, None] * diff, axis=1)
        return e, g.ravel()

    res = minimize(energy, y.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": 5000})
    return res.x.reshape(n, 3)


def tridentate(metal, lig_key, name, charge, label):
    skip = (0, 2, 4)  # +x, +y, +z: one face of the octahedron
    msyms, mpos = aqua(metal, skip=skip)
    d = M_O[metal]
    sites = np.array([[d, 0, 0], [0, d, 0], [0, 0, d]])
    mol, cids = ligand_confs(SMILES[lig_key][0], n=300)
    o_h, central, terminal = citrate_donors(mol)
    best = None
    for cid in cids:
        x = coords(mol, cid)
        for oc in central:
            for ot in terminal:
                donors = [o_h, oc, ot]
                for perm in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
                    tgt = sites[list(perm)]
                    r, t = kabsch(x[donors], tgt)
                    y = x @ r.T + t
                    rmsd = np.sqrt(np.mean(np.sum((y[donors] - tgt) ** 2, axis=1)))
                    rest = np.delete(y, donors, axis=0)
                    clear = min(min_dist(rest, mpos), min_dist(rest, np.zeros((1, 3))))
                    score = rmsd + max(0.0, 2.2 - clear) * 2
                    if best is None or score < best[0]:
                        best = (score, rmsd, clear, y, cid, donors)
    _, rmsd, clear, y, cid, donors = best
    print(f"  {name}: donor fit RMSD {rmsd:.2f} A, closest other atom {clear:.2f} A")
    y = refine(mol, cid, y, donors, d, mpos)
    dist = np.linalg.norm(y[donors], axis=1)
    print(f"  {name}: after refinement M-O(donor) = " + ", ".join(f"{v:.2f}" for v in dist))
    write_xyz(name, msyms + symbols(mol), np.vstack([mpos, y]),
              f"{label}  charge={charge:+d}  multiplicity=1  built by build_structures.py")


def main():
    OUT.mkdir(parents=True, exist_ok=True)

    # Metal aqua ions. zn_h2o6.xyz was hand-built in the walkthrough; keep it.
    for metal in ("Zn", "Ca"):
        name = f"{metal.lower()}_h2o6"
        if (OUT / f"{name}.xyz").exists():
            print(f"kept existing {name}.xyz")
            continue
        s, p = aqua(metal)
        write_xyz(name, s, p, f"{metal}(H2O)6 2+  charge=+2  multiplicity=1  built by build_structures.py")

    # Free ligands and water.
    charges = {"h2o": 0, "cit3m": -3, "hcit2m": -2, "bc_coo": -1, "bc_cooh": 0}
    for key, (smi, label) in SMILES.items():
        mol, cid = best_free_conf(smi)
        write_xyz(key, symbols(mol), coords(mol, cid),
                  f"{label}  charge={charges[key]:+d}  multiplicity=1  built by build_structures.py")

    for metal in ("Zn", "Ca"):
        m = metal.lower()
        tridentate(metal, "cit3m", f"{m}_cit_h2o3", -1, f"[{metal}(cit)(H2O)3]-")
        tridentate(metal, "hcit2m", f"{m}_hcit_h2o3", 0, f"[{metal}(Hcit)(H2O)3]")
        monodentate(metal, "bc_coo", "anion", f"{m}_bccoo_h2o5", +1,
                    f"[{metal}(H2O)5(naphthalene-2-carboxylate)]+")
        monodentate(metal, "bc_cooh", "carbonyl", f"{m}_bccooh_h2o5", +2,
                    f"[{metal}(H2O)5(naphthalene-2-carboxylic acid)]2+ (bound via C=O)")


if __name__ == "__main__":
    main()
