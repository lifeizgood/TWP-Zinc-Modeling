"""Step 6: the competition-ladder chart.

Reads dft/results/dG_all.csv and dft/results/summary.json and draws
dft/results/ladder.png with two panels sharing one row per binding partner:
  left   dG of binding to the metal, replacing water (R1 for citrate, R2 for
         biochar sites). More negative = holds the metal tighter. This is the ladder.
  right  dG for citrate 3- to pull the metal off that site (R3). Negative =
         citrate wins.
Zn and Ca are two dots per row. The grey band is +/- the R1 validation error.

Run from the repo root:  python dft/scripts/make_figures.py
Needs: matplotlib
"""

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

DFT = Path(__file__).resolve().parents[1]
RES = DFT / "results"
COL = {"Zn": "#257de0", "Ca": "#f47230"}
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def main():
    rows = list(csv.DictReader((RES / "dG_all.csv").open()))
    s = json.loads((RES / "summary.json").read_text())
    err = abs(s["R1_error_kcal"] or 0)

    bind, strip = {}, {}
    for r in rows:
        if r["dG_kcal_per_mol"] in ("", "None"):
            continue
        v = float(r["dG_kcal_per_mol"])
        if r["id"] == "R1":
            partner = r["label"].split(" + ")[1].split(" ->")[0]
            bind[(partner, r["metal"])] = (v, r["main_form_at_pH6-6.5"])
        elif r["id"] == "R2":
            partner = r["label"].split(" + ")[1].split(" ->")[0]
            bind[(partner, r["metal"])] = (v, r["main_form_at_pH6-6.5"])
        elif r["id"] == "R3" and r["sweep"] == "site":
            partner = r["label"].split(" on ")[1].split(" + citrate")[0]
            strip[(partner, r["metal"])] = v

    partners = sorted({p for p, _ in bind}, key=lambda p: bind.get((p, "Zn"), (99,))[0])
    y = {p: i for i, p in enumerate(reversed(partners))}

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.5, 0.42 * len(partners) + 2.2),
                                 sharey=True, gridspec_kw={"wspace": 0.06})
    for ax, data, title in ((a1, {k: v[0] for k, v in bind.items()},
                             "Binding: replaces water on the metal (R1, R2)"),
                            (a2, strip, "Citrate 3\u2013 pulls the metal off this site (R3)")):
        for p in partners:
            ax.axhspan(y[p] - 0.5, y[p] + 0.5, color="#f7f7f7" if y[p] % 2 else "white", zorder=0)
        for metal in ("Zn", "Ca"):
            pts = [(data[(p, metal)], y[p]) for p in partners if (p, metal) in data]
            for x, yy in pts:
                ax.plot([x - err, x + err], [yy, yy], color=COL[metal], alpha=0.25, lw=4,
                        solid_capstyle="round", zorder=2)
            ax.scatter([x for x, _ in pts], [yy for _, yy in pts], s=64, color=COL[metal],
                       edgecolor="white", linewidth=2, zorder=3, label=f"{metal}\u00b2\u207a")
        ax.axvline(0, color=INK2, lw=1, zorder=1)
        ax.set_title(title, loc="left", fontsize=11, color=INK)
        ax.grid(axis="x", color=GRID, lw=0.8)
        ax.set_axisbelow(True)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
        ax.spines["bottom"].set_color(INK2)
        ax.tick_params(colors=INK2, labelsize=9, left=False)
        ax.set_xlabel("\u0394G (kcal/mol)   \u2190 more favourable", color=INK2, fontsize=9)
    labels = []
    for p in reversed(partners):
        ph = bind.get((p, "Zn"), (0, ""))[1]
        mark = "" if ph.startswith("yes") else "  (not main form at pH 6\u20136.5)"
        labels.append(p + mark)
    a1.set_yticks(range(len(partners)))
    a1.set_yticklabels(labels, fontsize=9, color=INK)
    a1.legend(loc="lower right", frameon=False, fontsize=9)
    fig.suptitle("Zinc competition ladder: who holds Zn\u00b2\u207a (and Ca\u00b2\u207a) tightest in water",
                 x=0.01, ha="left", fontsize=13, color=INK, y=0.995)
    fig.text(0.01, 0.005,
             f"PBE0-D3(BJ)/def2-TZVP + PCM water on GFN2-xTB geometries; 298 K, 1 M. "
             f"Shaded bar = \u00b1{err:.1f} kcal/mol, the error found in the R1 check against Zn\u2013citrate log K = 5 "
             f"(calc {s['R1_dG_calc']:+.1f} vs {s['R1_dG_exp']:+.1f}). Gas-phase-cluster model; trends matter more than absolute values.",
             fontsize=7.5, color=INK2, ha="left", wrap=True)
    fig.savefig(RES / "ladder.png", dpi=200, bbox_inches="tight", facecolor="white")
    print("wrote dft/results/ladder.png")


if __name__ == "__main__":
    main()
