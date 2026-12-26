# Direction 2: DFT competition ladder for zinc

This folder ranks who holds Zn²⁺ tightest in water: water itself,
citrate, and model biochar surface sites. It then asks whether citrate can
pull zinc off biochar (Hypothesis 2, reaction R3).

**Results and predictions:** [`results/RESULTS.md`](results/RESULTS.md)
(ladder chart, ranked ΔG table, R1 validation; calcium and the dated
predictions are in its "Later, not now" section).

## Layout

| Folder | What is in it |
| --- | --- |
| `inputs/molecules.csv` | The 43 molecules: name, charge, multiplicity, formula, atoms |
| `structures/start/` | Hand-built and script-built starting shapes (`.xyz`) |
| `structures/xtb/` | GFN2-xTB / ALPB(water) optimised shapes |
| `structures/xtb_fixed/` | xtb shapes re-optimised with metal–O bonds held at DFT length (metal structures only) |
| `structures/dft_svp/` | DFT-optimised shapes from the shape check (R1 species) |
| `outputs/xtb/` | xtb energies, frequencies, thermal corrections, bonding checks (`.json`) |
| `outputs/dft/` | DFT single points on the xtb shapes |
| `outputs/dft_fixed/` | DFT single points on the corrected metal shapes (**used for the results**) |
| `outputs/dft_smd/`, `outputs/dft_svp/` | The solvent-model and shape checks |
| `scripts/` | Everything that produced the above (run from the repo root, in this order) |
| `results/` | ΔG tables, chart, summary and predictions |

## How it was run

1. `build_structures.py`: builds every structure from SMILES with the donor
   oxygens marked; `check_structures.py`: six checks on each file.
2. `run_xtb.py`: GFN2-xTB with ALPB water (tblite), optimisation,
   finite-difference frequencies, re-optimisation along any imaginary mode
   over 30i cm⁻¹, and the quasi-harmonic free-energy correction at 298 K.
3. `run_dft.py`: PBE0-D3(BJ)/def2-TZVP with IEF-PCM water in PySCF (density
   fitting). ORCA needs a registered download, so PySCF was used at the same level.
   * `--smd`: the same with SMD water (solvent-model check).
   * `--opt`: PBE0-D3(BJ)/def2-SVP + PCM optimisation (shape check).
   * `--geom xtb_fixed`: single points on the corrected metal shapes.
4. `run_xtb_fixed.py`: holds each metal–O bond at its xtb length plus the
   aqua-ion offset to DFT (+0.084 Å Zn, +0.236 Å Ca) and re-optimises the rest.
5. `compute_reactions.py --source dft_fixed`: ΔG for R1–R5 (as defined in the plan), two extras and the sweeps.
6. `make_figures.py`: the ladder chart.

Free energy of each species: G = E(DFT) + G_corr(xtb, 298 K) + 1.89 kcal/mol
(1 atm → 1 M) + 2.38 kcal/mol for water (55.3 M).

Requirements: Python 3 with numpy, scipy, rdkit, ase, tblite, pyscf,
pyscf-dispersion, matplotlib (`pip install` each).

## What differs from the plan, and why

| Plan | What was done | Why |
| --- | --- | --- |
| Optimise every structure with DFT | DFT energies on xtb shapes; DFT shapes only for the R1 check | On this 4-core machine one DFT optimisation of a 30-atom complex takes 1–4 h; all 43 would take about 100 h |
| DFT frequency check on every structure | xtb frequencies (all real) | One DFT/def2-SVP frequency job on the smallest ion did not finish in 40 min |
| Plain xtb shapes | Metal–O bonds lengthened to DFT values | xtb makes Ca–O 0.24 Å and Zn–O 0.08 Å too short, adding up to 33 kcal/mol of strain |

Run times on this machine are logged in each output `.json` (`seconds`).
