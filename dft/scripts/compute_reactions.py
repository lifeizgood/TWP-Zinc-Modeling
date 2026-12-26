"""Steps 4-5: reaction free energies for the competition ladder R1-R5 and sweeps.

Free energy of each species (kcal/mol):
    G = E(PBE0-D3(BJ)/def2-TZVP, PCM water) + G_corr(GFN2-xTB, 298 K)
        + 1.89            (1 atm -> 1 mol/L standard state)
        + 2.38 for water  (water is the solvent: 55.3 mol/L, RT ln 55.3)
Reaction dG = sum(products) - sum(reactants).

Reactions (definitions from the Direction 2 plan; M = Zn or Ca; L = a biochar
site; cit = citrate 3-):
  R1  M(H2O)6 + cit       -> M(cit)(H2O)3 + 3 H2O     citrate binding (R1 Zn = validation)
  R2  M(H2O)6 + L         -> M(L)(H2O)6-n + n H2O     biochar-site binding (n donors)
  R3  M(L)(H2O)6-n + cit  -> M(cit)(H2O)3 + L + (3-n) H2O   citrate strips M off biochar
  R4  Zn(benzoate)(H2O)5 + cit -> Zn(cit)(benzoate)(H2O)2 + 3 H2O  ternary biochar-Zn-citrate
  R5  Zn(L)(H2O)6-n + Ca(H2O)6 -> Ca(L)(H2O)6-n + Zn(H2O)6  Ca2+ pushes Zn off biochar
Extras (not one of R1-R5):
  X1  Ca(cit)(H2O)3 + Zn(H2O)6 -> Zn(cit)(H2O)3 + Ca(H2O)6  Zn vs Ca for citrate
  X2  Zn(cit)(H2O)3 + benzoate -> Zn(cit)(benzoate)(H2O)2 + H2O  ternary from the citrate side

R1 is checked against the Zn-citrate stability constant from the MINTEQ v4
database (minteq.v4.dat in usgs-coupled/phreeqc3: Zn+2 + Citrate-3 = Zn(Citrate)-,
log_k 6.21 at zero ionic strength), i.e. dG = -RT ln(10) * 6.21 = -8.47 kcal/mol.

Writes dft/results/dG_all.csv, dft/results/dG_ranked.md and dft/results/summary.json.
Run from the repo root:  python dft/scripts/compute_reactions.py [--source dft|dft_fixed|dft_smd|dft_svp]
"""

import argparse
import csv
import json
import math
from pathlib import Path

DFT = Path(__file__).resolve().parents[1]
RES = DFT / "results"
HARTREE_KCAL = 627.5094740631
R_KCAL = 1.987204e-3
T = 298.15
STD_STATE = R_KCAL * T * math.log(24.4654)   # 1 atm -> 1 M, 1.89 kcal/mol
WATER_CONC = R_KCAL * T * math.log(55.34)     # 2.38 kcal/mol
LOGK_R1 = 6.21   # minteq.v4.dat (usgs-coupled/phreeqc3), Zn+2 + Citrate-3 = Zn(Citrate)-
DG_R1_EXP = -R_KCAL * T * math.log(10) * LOGK_R1

# Biochar sites: key -> (donor count, label, main form at pH 6-6.5?, scaffold, rings)
SITES = {
    "benzcoo": (1, "benzoate -COO-", "yes (pKa 4.2)", "benzoate", 1),
    "benzcooh": (1, "benzoic acid -COOH", "minor (pKa 4.2)", "benzoate", 1),
    "phenolate": (1, "phenolate -O-", "no (pKa 10)", "phenol", 1),
    "phenol": (1, "phenol -OH", "yes (pKa 10)", "phenol", 1),
    "salm": (2, "salicylate 1- (COO- + OH chelate)", "yes", "salicylate", 1),
    "sal2m": (2, "salicylate 2- (COO- + O- chelate)", "no (pKa 13.6)", "salicylate", 1),
    "phth2m": (2, "phthalate 2- (two COO- chelate)", "yes (pKa2 5.4)", "phthalate", 1),
    "phthhm": (1, "hydrogen phthalate 1- (one COO-)", "minor (pKa2 5.4)", "phthalate", 1),
    "bccoo": (1, "naphthoate -COO- (2 rings)", "yes", "naphthalene", 2),
    "bccooh": (1, "naphthoic acid -COOH (2 rings)", "minor", "naphthalene", 2),
    "pyrcoo": (1, "pyrenecarboxylate -COO- (4 rings)", "yes", "pyrene", 4),
}
FREE = {"bccoo": "bc_coo", "bccooh": "bc_cooh"}
CIT = {"cit3m": ("cit", "citrate 3-"), "hcit2m": ("hcit", "citrate 2- (HCit)")}


def load(source):
    xtb = {p.stem: json.loads(p.read_text()) for p in (DFT / "outputs" / "xtb").glob("*.json")}
    # dft: main run. dft_smd / dft_svp: the checks, which cover only the R1
    # species, so only reactions made entirely of those species get a value.
    dft = {p.stem: json.loads(p.read_text()) for p in (DFT / "outputs" / source).glob("*.json")}
    if source == "dft_fixed":  # metal structures re-shaped; ligands and water unchanged
        base = {p.stem: json.loads(p.read_text()) for p in (DFT / "outputs" / "dft").glob("*.json")}
        dft = {**{k: v for k, v in base.items() if not k.startswith(("zn_", "ca_"))}, **dft}
    G = {}
    for name, d in dft.items():
        g = d["E_hartree"] * HARTREE_KCAL + xtb[name]["G_corr_kcal"] + STD_STATE
        if name == "h2o":
            g += WATER_CONC
        G[name] = g
    return G


def dG(G, reactants, products):
    """Each side: list of (coefficient, species). None if a species is missing."""
    try:
        return sum(c * G[s] for c, s in products) - sum(c * G[s] for c, s in reactants)
    except KeyError:
        return None


def fmt(side):
    return " + ".join(f"{c} {s}" if c != 1 else s for c, s in side)


def reactions():
    out = []

    def add(rid, metal, sweep, label, reac, prod, pH_note=""):
        out.append({"id": rid, "metal": metal, "sweep": sweep, "label": label,
                    "reactants": reac, "products": prod, "pH": pH_note})

    for M in ("Zn", "Ca"):
        m = M.lower()
        aq = f"{m}_h2o6"
        for c, (short, lab) in CIT.items():
            add("R1", M, "citrate charge" if c == "hcit2m" else "main",
                f"{M}-water + {lab} -> {M}-citrate",
                [(1, aq), (1, c)], [(1, f"{m}_{short}_h2o3"), (3, "h2o")],
                "yes" if c == "cit3m" else "yes (~70% at pH 6.0)")
        for L, (n, lab, ph, scaf, rings) in SITES.items():
            cplx = f"{m}_{L}_h2o{6 - n}"
            free = FREE.get(L, L)
            add("R2", M, "site", f"{M}-water + {lab} -> {M}-biochar",
                [(1, aq), (1, free)], [(1, cplx), (n, "h2o")], ph)
            for c, (short, clab) in CIT.items():
                prod = [(1, f"{m}_{short}_h2o3"), (1, free)]
                if 3 - n:
                    prod.append((3 - n, "h2o"))
                add("R3", M, "site" if c == "cit3m" else "citrate charge",
                    f"{M} on {lab} + {clab} -> {M}-citrate + free site",
                    [(1, cplx), (1, c)], prod, ph)
    for c, (short, lab) in CIT.items():
        add("X1", "Zn vs Ca", "main" if c == "cit3m" else "citrate charge",
            f"Ca-{lab} + Zn-water -> Zn-{lab} + Ca-water (extra)",
            [(1, f"ca_{short}_h2o3"), (1, "zn_h2o6")], [(1, f"zn_{short}_h2o3"), (1, "ca_h2o6")], "")
    add("R4", "Zn", "main", "Zn on benzoate + citrate 3- -> benzoate-Zn-citrate (ternary)",
        [(1, "zn_benzcoo_h2o5"), (1, "cit3m")], [(1, "zn_cit_benzcoo_h2o2"), (3, "h2o")], "yes")
    for L, (n, lab, ph, _, _) in SITES.items():
        add("R5", "Zn vs Ca", "site", f"Zn on {lab} + Ca-water -> Ca on {lab} + Zn-water",
            [(1, f"zn_{L}_h2o{6 - n}"), (1, "ca_h2o6")], [(1, f"ca_{L}_h2o{6 - n}"), (1, "zn_h2o6")], ph)
    add("X2", "Zn", "main", "Zn-citrate + benzoate -> benzoate-Zn-citrate (ternary, extra)",
        [(1, "zn_cit_h2o3"), (1, "benzcoo")], [(1, "zn_cit_benzcoo_h2o2"), (1, "h2o")], "yes")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", default="dft", choices=["dft", "dft_fixed", "dft_smd", "dft_svp"])
    a = ap.parse_args()
    RES.mkdir(exist_ok=True)
    G = load(a.source)
    rows = []
    for r in reactions():
        val = dG(G, r["reactants"], r["products"])
        rows.append({**r, "dG_kcal": None if val is None else round(val, 2),
                     "equation": f"{fmt(r['reactants'])} -> {fmt(r['products'])}"})
    r1 = next(x for x in rows if x["id"] == "R1" and x["metal"] == "Zn" and x["sweep"] == "main")
    err = None if r1["dG_kcal"] is None else r1["dG_kcal"] - DG_R1_EXP
    summary = {"source": a.source, "R1_dG_calc": r1["dG_kcal"], "R1_dG_exp": round(DG_R1_EXP, 2),
               "logK_ref": LOGK_R1, "R1_error_kcal": None if err is None else round(err, 2),
               "R1_passes_3kcal": None if err is None else abs(err) <= 3.0,
               "std_state_kcal": round(STD_STATE, 2), "water_conc_kcal": round(WATER_CONC, 2),
               "missing": sorted({s for r in rows if r["dG_kcal"] is None
                                  for _, s in r["reactants"] + r["products"] if s not in G})}
    tag = "" if a.source == "dft" else "_" + a.source.split("_")[1]
    with (RES / f"dG_all{tag}.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["id", "metal", "sweep", "label", "dG_kcal_per_mol", "main_form_at_pH6-6.5", "equation"])
        for r in rows:
            w.writerow([r["id"], r["metal"], r["sweep"], r["label"], r["dG_kcal"], r["pH"], r["equation"]])
    (RES / f"summary{tag}.json").write_text(json.dumps(summary, indent=1))

    # Ranked markdown table: most favourable (most negative) first.
    ok = sorted([r for r in rows if r["dG_kcal"] is not None], key=lambda r: r["dG_kcal"])
    e = summary["R1_error_kcal"]
    note = "" if e is None else f" (R1 error {e:+.1f})"
    lines = [f"# Ranked reaction free energies ({a.source})", "",
             f"dG in kcal/mol at 298 K, 1 M standard state, water at 55.3 M. "
             f"R1 check: calculated {summary['R1_dG_calc']} vs measured {summary['R1_dG_exp']} "
             f"(log K {LOGK_R1}, MINTEQ v4); error {e:+.1f} kcal/mol, which applies to every number below.", "",
             f"| Rank | Reaction | Metal | Sweep | dG{note} | Main form at pH 6-6.5? |",
             "| --- | --- | --- | --- | --- | --- |"]
    for i, r in enumerate(ok, 1):
        lines.append(f"| {i} | {r['id']}: {r['label']} | {r['metal']} | {r['sweep']} | "
                     f"{r['dG_kcal']:+.1f} ± {abs(e):.1f} | {r['pH']} |" if e is not None else
                     f"| {i} | {r['id']}: {r['label']} | {r['metal']} | {r['sweep']} | {r['dG_kcal']:+.1f} | {r['pH']} |")
    (RES / f"dG_ranked{tag}.md").write_text("\n".join(lines) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
