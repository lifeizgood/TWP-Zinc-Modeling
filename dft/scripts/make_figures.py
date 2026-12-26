"""Step 6: the competition-ladder chart.

Reads dft/results/dG_all.csv and dft/results/summary.json and draws
dft/results/ladder.png with two panels sharing one row per binding partner:
  left   dG of binding to the metal, replacing water (R1 for citrate, R2 for
         biochar sites). More negative = holds the metal tighter. This is the ladder.
  right  dG for citrate 3- to pull the metal off that site (R3). Negative =
         citrate wins.
Zinc only by default (calcium is in the "Later, not now" part of the plan;
--with-ca adds Ca as a second dot per row). The R1 validation error is drawn once, as a
scale bar, because it is larger than most of the gaps between rows.

Run from the repo root:  python dft/scripts/make_figures.py [--source dft_fixed]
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
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", default="dft_fixed", choices=["dft", "dft_fixed"])
    ap.add_argument("--with-ca", action="store_true", help="also plot Ca2+ (later work)")
    a = ap.parse_args()
    tag = "" if a.source == "dft" else "_fixed"
    rows = list(csv.DictReader((RES / f"dG_all{tag}.csv").open()))
    s = json.loads((RES / f"summary{tag}.json").read_text())
    err = abs(s["R1_error_kcal"] or 0)

    metals = ("Zn", "Ca") if a.with_ca else ("Zn",)
    bind, strip = {}, {}
    for r in rows:
        if r["dG_kcal_per_mol"] in ("", "None"):
            continue
        v = float(r["dG_kcal_per_mol"])
        lab = r["label"]
        if r["id"] in ("R1", "R2"):
            partner = lab.split("-water + ", 1)[1].rsplit(" -> ", 1)[0]
            bind[(partner, r["metal"])] = (v, r["main_form_at_pH6-6.5"])
        elif r["id"] == "R3" and r["sweep"] == "site":
            partner = lab.split(" on ", 1)[1].rsplit(" + citrate", 1)[0]
            strip[(partner, r["metal"])] = v

    partners = sorted({p for p, _ in bind}, key=lambda p: bind.get((p, "Zn"), (99,))[0])
    y = {p: i for i, p in enumerate(reversed(partners))}

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12.5, 0.42 * len(partners) + 2.2),
                                 sharey=True, gridspec_kw={"wspace": 0.06})
    for ax, data, title in ((a1, {k: v[0] for k, v in bind.items()},
                             "Binding: replaces water on zinc (R1, R2)"),
                            (a2, strip, "Citrate 3\u2013 pulls zinc off this site (R3)")):
        for p in partners:
            ax.axhspan(y[p] - 0.5, y[p] + 0.5, color="#f7f7f7" if y[p] % 2 else "white", zorder=0)
        for metal in metals:
            pts = [(data[(p, metal)], y[p]) for p in partners if (p, metal) in data]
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
    if len(metals) > 1:
        a1.legend(loc="upper left", bbox_to_anchor=(0.0, 1.13), ncol=2, frameon=False, fontsize=9)
    # R1 error as one scale bar above the left panel
    top = len(partners) - 0.35
    x0 = a1.get_xlim()[0] + 1
    a1.annotate("", xy=(x0 + err, top), xytext=(x0, top),
                arrowprops=dict(arrowstyle="|-|", color=INK2, lw=1.2, shrinkA=0, shrinkB=0))
    a1.text(x0 + err / 2, top + 0.25, f"size of the R1 error ({err:.0f} kcal/mol)",
            ha="center", va="bottom", fontsize=8, color=INK2)
    a1.set_ylim(-0.6, len(partners) + 0.4)
    fig.suptitle("Zinc competition ladder: who holds Zn\u00b2\u207a tightest in water" + (" (Ca\u00b2\u207a for comparison)" if a.with_ca else ""),
                 x=0.01, ha="left", fontsize=13, color=INK, y=0.995)
    fig.text(0.01, 0.005,
             f"PBE0-D3(BJ)/def2-TZVP + PCM water on GFN2-xTB geometries; 298 K, 1 M. "
             f"Metal\u2013O bonds held at DFT length. The R1 check against Zn\u2013citrate log K = 6.21 (MINTEQ v4) misses by {err:.1f} kcal/mol "
             f"(calc {s['R1_dG_calc']:+.1f} vs {s['R1_dG_exp']:+.1f}). Gas-phase-cluster model; trends matter more than absolute values.",
             fontsize=7.5, color=INK2, ha="left", wrap=True)
    fig.savefig(RES / f"ladder{tag}.png", dpi=200, bbox_inches="tight", facecolor="white")
    print(f"wrote dft/results/ladder{tag}.png")


if __name__ == "__main__":
    main()
