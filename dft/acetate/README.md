# Zinc–acetate ladder: a small test before citrate

Acetate stands in for the –COO⁻ groups on biochar. This folder asks how strongly
one and two acetates hold zinc in water, and whether the DFT method gets a
measured value right before it is used on citrate.

**Outcome:** the method does **not** pass. It binds zinc about 13 kcal/mol too
strongly per acetate. See [`results/RESULTS.md`](results/RESULTS.md).

## Folders

| Folder | Contents |
| --- | --- |
| `inputs/system.json` | The whole study: metal, ligands (SMILES), complexes |
| `inputs/experiment.json` | Measured log K and pKa values with their source |
| `inputs/species.csv` | Charge, spin and formula of every species (generated) |
| `structures/start`, `xtb`, `dft_svp`, `dft_tzvp` | Shapes at each stage (`.xyz`) |
| `outputs/xtb`, `svp`, `tzvp` | Energies, frequencies, Hessians and step-by-step logs |
| `results/` | ΔG tables, chart, validation |
| `scripts/` | Everything needed to repeat the work |

Names: `zn_ac1_ac2_w3` started as zinc with one acetate on one O (`ac1`), one on
both O (`ac2`) and three waters. `__c1`, `__c2` are different shapes. DFT can
change the binding, so the tables show the binding found *after* DFT.

## Method

1. `build_structures.py` makes 40 random starts per complex; `check_structures.py` checks formula, charge, spin and contacts.
2. `run_xtb.py` relaxes them with GFN2-xTB in ALPB water and keeps up to two per complex.
3. `run_dft.py --stage opt`, then `freq`: PBE0-D3(BJ)/def2-SVP with IEF-PCM water. Imaginary modes are followed downhill, then the frequencies are recomputed.
4. `run_dft.py --stage sp`: def2-TZVP energy. `--stage tzopt`: def2-TZVP re-optimisation of the deciding structures.
5. `compute_reactions.py`, `make_figures.py`, `validate.py`.

```
pip install -r dft/acetate/requirements.txt
cd dft/acetate/scripts
python build_structures.py && python check_structures.py
python run_xtb.py
python run_dft.py --stage opt            # add --jobs and --threads to suit the machine
python find_duplicates.py
python run_dft.py --stage freq --jobs 1 --threads 4 --memory 10000
python run_dft.py --stage sp --jobs 1 --threads 4 --memory 12000
python run_dft.py --stage tzopt --jobs 1 --threads 4 --memory 12000 --only h2o,acetate,acetic_acid,zn_w6__c1,zn_ac1_w4__c2,zn_ac1_ac1_w3,zn_ac1_ac2_w2
python compute_reactions.py --source sp
python compute_reactions.py --source tzopt
python make_figures.py
```

`validate.py` also needs gas-phase and SMD energies: `run_dft.py --stage sp --solvent gas`
and `--solvent SMD`, for the species it names. Every stage resumes if stopped.

## Choices to know about

- **PySCF, not ORCA.** ORCA needs a registered download. The functional, basis and type of water model are the ones planned.
- **Frequencies use def2-SVP**, as agreed before the run, at def2-SVP shapes. The def2-TZVP-refined shapes have no frequency check of their own.
- `fast_pcm.py` stores solvent integrals that PySCF otherwise recomputes. `test_fast_pcm.py` shows the same energy, forces and Hessian.
- `delta_opt.py` is a custom optimiser that uses xtb to choose steps. Convergence is judged on DFT forces only (0.02 eV/Å, then usually 0.005 before frequencies).
- Low frequencies use Grimme's quasi-harmonic treatment (100 cm⁻¹).

## Using it for citrate

Make a new study folder with its own `inputs/system.json` and `experiment.json`,
and pass `--root path/to/folder` to each script. Give the donor oxygens
atom-map numbers in the SMILES, as for acetate. Three things need work first:

- a ligand bound through three oxygens (the builder places one or two; `describe` in `compute_reactions.py` labels the same);
- `validate.py`, which names acetate directly;
- the water model, which fails here and should be fixed before any citrate number is trusted.
