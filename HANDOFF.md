# Handoff: zinc + acetate, water model 3

Written 2026-12-26, updated 19:00 UTC. The cloud run was stopped at 18:58 UTC, just after a checkpoint, and will not be restarted. It lets another computer continue the work.

- **Branch:** `claude/project-thread-tnkx82` ([pull request 2](https://github.com/lifeizgood/TWP-Zinc-Modeling/pull/2)). Do not work on `main`.
- **Goal:** find a way to model water that gives the measured binding of zinc + 1 acetate, −2.16 kcal/mol, within 3.
- **Ranked list and log of every model:** [`dft/acetate/models/README.md`](dft/acetate/models/README.md)

> **Update, 2026-12-26 afternoon:** Model 3 was finished on Maithili's MacBook Pro from fresh boxes: TIP3P −4.6, SPC/E −3.7,
> OPC −5.8 against −2.16, not a pass. Model 4 (CPCM −15.4, COSMO −16.5) also fails, so the plan stops here with a recommendation. The log in `dft/acetate/models/README.md` is current;
> the state, time and "continue Model 3" sections below describe the morning before the move and are out of date.

> **Update, 2026-12-27:** at the project owner's request, zinc + citrate (R1) was run with Model 3 in TIP3P and SPC/E, which replaces
> the rule "no citrate until acetate passes" below. Results and conclusion: [`dft/citrate/README.md`](dft/citrate/README.md).
> A quantum-chemistry check of how citrate holds zinc (2026-12-28) came out unclear, just short of confirming a fault: [`dft/citrate/grip_check/README_LARGER.md`](dft/citrate/grip_check/README_LARGER.md).
> Correcting Model 3 with four fitted zinc–oxygen numbers was tested and failed: [`dft/citrate/correction/README.md`](dft/citrate/correction/README.md).
> Options for replacing Model 3, for the owner to decide: [`dft/citrate/MODEL_OPTIONS.md`](dft/citrate/MODEL_OPTIONS.md).
> MACE-POLAR-1 was tested on the 142 shapes: accuracy passes, but full simulations would take decades on this Mac: [`dft/citrate/mace_test/README.md`](dft/citrate/mace_test/README.md).
> Plan for using it to teach Model 3 a zinc correction, nothing run, for the owner to decide: [`dft/citrate/TEACHER_PLAN.md`](dft/citrate/TEACHER_PLAN.md).
> Zinc + phthalate, a stand-in for a biochar acid site (2026-12-28, one run per water type): no big miss in the citrate–phthalate gap, not yet a pass: [`dft/phthalate/README.md`](dft/phthalate/README.md).
> Zinc + catechol, a stand-in for biochar's phenol groups (2026-12-29, one run, SPC/E only): fail. Model 3 holds catechol 2.7 too weakly and ties it with citrate; measured, catechol leads by 4.5: [`dft/catechol/README.md`](dft/catechol/README.md).
> Zinc + 4-methylpyridine, a stand-in for biochar's ring nitrogens (2026-12-29, one run, SPC/E only): fail. In Model 3 the nitrogen does not hold zinc; use the measured log K 1.40: [`dft/methylpyridine/README.md`](dft/methylpyridine/README.md).
> Investigation of Model 3 (finished 2026-12-31): no bug, no improved model passed, original Model 3 stays: [`dft/improved_model/FINAL_REPORT.md`](dft/improved_model/FINAL_REPORT.md).
> Next step is the owner's decision; do not start biochar (R2, R3).

> **One place only.** Do not continue Model 3 anywhere until the project owner says OK *and* the last
> cloud commit is named "Final cloud state of model 3". Two copies running would give two different results.

## Known fault: the boxes started under-filled

`md_build.py` makes boxes at 0.63–0.69 g/cm³ (real water: about 1.0), and `md_binding.py` prepares them for only a
few hundred ps, with no check that the density has settled. The pressure control then closes the gap slowly, during the
counted run. Average density of the 44 windows (last saved snapshot of each):

| Water | Density during the run | Effect |
|--|--|--|
| TIP3P | 0.77 at 1 ns, 0.73–0.81 by window, with an empty bubble 0.6–0.8 nm in radius in all 8 windows examined | −5.4 comes from a faulty box; do not use as a final value |
| SPC/E | 0.85 at 0.125 ns, 0.89 at 0.3, 0.93 at 0.55, 0.96 at 0.825, 0.97 at 1 ns | Most of the run was under-filled; it may explain the drift from −5.6 to −3.3 |
| OPC | 0.94 at 0.075 ns, 0.97 at 0.2, 0.98 at 0.3, 0.99 from 0.425 | Settled since about 0.4 ns; the earlier part should not be counted |

Extending TIP3P and SPC/E from their saved states would carry the fault along. The old files are kept. Whether to redo
them is the project owner's decision; **do not run `run_model3.sh` unchanged before that**, because it continues them.

## Graphics chip checks before continuing

The project owner chose the graphics chip on 2026-12-26, on three conditions: rounding changes the final
binding energy by less than 0.1 kcal/mol, that is also less than the statistical uncertainty, and a short
simulation is stable. If any check fails, use the processor only.

- **Snapshots:** `dft/acetate/models/explicit_md/outputs/{tip3p,spce,opc}/states.npz`, 44 each (`x` in nm, `v` in nm/ps, `b` box).
  The index is the row of `windows()` in `md_binding.py`: 0–4 bound; 5–14 acetate leaving with five waters; 15–16 at 4.4 and
  4.55 Å; 17–25 sixth water entering (exact targets: print `windows()`); 26–33 separated but close; 34–43 far apart.
  Older commits of `states.npz` hold earlier sets.
- Load them with `build()`, `put()` and `set_window()`, so the steering force is included.
- **What matters for the binding energy:** a constant energy offset cancels. Compare the graphics-minus-processor difference in
  bound windows (r < 6.5 Å) with that in separated ones. The final analysis (MBAR) runs in NumPy double precision on any platform.
- **Uncertainty so far:** TIP3P ±0.12, SPC/E ±0.51.
- **Precision:** try `double`, then `mixed`, then `single`, and record the first that works.
- **For the final recheck:** `states.npz` is overwritten at every checkpoint. Copy it aside regularly during the run, or only the
  last 44 snapshots per water will be left.

## Where things stand

| Calculation (zinc + 1 acetate) | State | Result (kcal/mol) | Error |
|--|--|--|--|
| First run, implicit water only | Finished | −15.3 | −13.1, fail |
| Model 1: water layers + IEF-PCM | Finished | −13.6 | −11.4, fail |
| Model 2: water layers + SMD | Finished | −9.2 | −7.1, fail |
| Model 3, TIP3P, 1 ns per window | Finished | −5.4 | −3.2, just outside |
| Model 3, SPC/E, 1 ns per window | Finished, still drifting | −4.6 ± 0.5 | −2.4, inside |
| Model 3, OPC, 1 ns | Stopped at 0.550 ns per window, ready to resume | | |
| Model 3, TIP3P, SPC/E, OPC extended to 2 ns | Not started | | |

About 152 of 264 ns are left. Expected time:

| Where | Speed (ns/day) | Time left |
|--|--|--|
| Cloud, 4 Xeon cores | 193 TIP3P, 180 SPC/E, about 143 OPC (estimate) | 26–30 h |
| MacBook Pro (M5 Pro, 18 cores), CPU | about 630 TIP3P, 1 thread per process | roughly 9–12 h |
| Same Mac, graphics chip (OpenCL, 8 processes) | 2,352 / 2,361 / 2,025 | roughly 2.5–4 h |

The Mac times are estimates from a short timing test.

**After Model 3**
1. Pass rule, fixed before the results: TIP3P, SPC/E **and** OPC must all be within 3 kcal/mol at 2 ns. Do not pick the one that fits.
2. Pass: run zinc + 2 acetates (measured −3.61 in total). This needs a new system; `md_build.py` builds one acetate only.
3. Fail: say why in the log, give a new time estimate, and go to model 4 (CPCM/COSMO) on the ranked list.
4. If all fail, stop and recommend. No citrate until acetate passes. Never tune settings to match the measurement.
5. Update the log, `dft/acetate/results/RESULTS.md` and the chart (`scripts/make_figures.py`), and push, pass or fail.

## Settings of Model 3 (do not change)

- 1 Zn²⁺, 1 acetate, about 600 waters, periodic box, 298.15 K, 1 atm. Net +1 charge on a uniform background.
- 12-6-4 zinc parameters for each water model (Li and Merz), ff14SB acetate types, HF/6-31G* charges.
- PME, 10 Å cut-off, Ewald tolerance 5e-4, bonds to hydrogen fixed, hydrogen mass 3.024, 4 fs steps, friction 1/ps.
- 44 windows on two coordinates, exchange attempts every 5 ps, MBAR analysis, first 20% dropped. All in `scripts/md_binding.py`.

## Software

| Package | Simulation environment | DFT environment (models 1, 2, 4) |
|--|--|--|
| Python | 3.12.16 | 3.13 in the cloud; 3.11 on a Mac, for the conda builds |
| Main program | OpenMM 8.6.1 | PySCF 2.15.1, pyscf-dispersion 1.7.0, tblite 0.8.0 |
| Others | NumPy 2.5.5, SciPy 1.18.1 | NumPy 2.5.5, SciPy 1.18.1, ASE 3.30.0, RDKit 2026.9.3, Matplotlib 3.11.2 |
| Only to build new systems | AmberTools 26.0, ParmEd 4.3.1 | |

No licensed software is used (no ORCA), and no keys are needed.

## Install on an Apple-silicon Mac

```bash
# 1. Micromamba, if conda/mamba is not there yet
"${SHELL}" <(curl -L micro.mamba.pm/install.sh)      # then open a new Terminal window
# 2. The code
git clone -b claude/project-thread-tnkx82 https://github.com/lifeizgood/TWP-Zinc-Modeling.git
cd TWP-Zinc-Modeling
# 3. Simulation environment (all that Model 3 needs)
micromamba create -n md -c conda-forge python=3.12 openmm=8.6.1 numpy=2.5.5 scipy=1.18.1
# 4. DFT environment (for the exact DFT check, and later for model 4)
micromamba create -n dft -c conda-forge python=3.11 pyscf=2.15.1 pyscf-dispersion=1.7.0 tblite-python ase rdkit matplotlib h5py
```

The conda-forge listing has Apple-silicon builds of OpenMM, PySCF and pyscf-dispersion in these versions.
Step 4 has not been tried on a Mac, and may pick slightly older NumPy or SciPy versions than the cloud used. The DFT check below tells whether that matters.

## Check the new computer first

```bash
cd dft/acetate/scripts
micromamba run -n md python md_verify.py --platform OpenCL
micromamba run -n dft python md_verify.py --dft
```

Limit: 0.01 kcal/mol. **If a line says FAIL, stop and report it.** What to expect:

| Check | Can it meet 0.01? |
|--|--|
| DFT energy of (H₂O)₈, repeated | Should: no randomness |
| Finished TIP3P binding energy, recomputed from its saved data (−5.3809) | Should: no randomness |
| Starting energies in double precision (Reference platform) | Should: no randomness |
| Starting energies on the cloud's CPU platform | Yes, within 0.007 here |
| Starting energies on the graphics chip | **Probably not.** The timing test was off by up to 0.1 kJ/mol, about 0.024 kcal/mol |
| A new simulated binding energy | **No.** Sampling is random; repeats differ by a few tenths |

The graphics-chip gap is rounding on a total of about −6,500 kcal/mol. It should be far below the sampling error, but it
is over the limit, so using the chip needs the project owner's explicit OK.

## CPU or graphics chip

The forces, time step, windows and analysis are the same. Two things differ on the graphics chip: numbers are
kept in single precision throughout (OpenMM's CPU platform also uses single precision for most forces, but moves atoms in
double precision), and the random numbers differ. Apple graphics chips have no double precision, so `--precision mixed` is
not expected to work. The saved states are plain positions, velocities and box sizes, so a CPU checkpoint loads on
either platform. If the chip is used, note in the log which part of each run used it.

## Continue Model 3

Only after the "One place only" conditions above are met:

```bash
git pull
cd dft/acetate/scripts
micromamba run -n md --no-capture-output bash run_model3.sh OpenCL 8     # graphics chip, if approved
micromamba run -n md --no-capture-output bash run_model3.sh CPU 18       # or CPU only, no change of platform
```

- It resumes from `models/explicit_md/outputs/<water>/states.npz` and `traces.json`, skips finished work, and commits and pushes after each finished calculation. Git must be able to push from that Mac.
- It keeps the Mac awake with `caffeinate`. Leave the Mac plugged in with the **lid open**.
- Stop with Ctrl-C and start again with the same command. At most five sweeps are lost (about 8 minutes in the cloud, about one minute on the graphics chip).
- See whether a run has settled: `micromamba run -n md python md_check.py --root ../models/explicit_md --water spce`

If acetate looks stuck in a window, read "Method for number 3" in the models README: steering distance alone does not work, zinc's water count must be steered too.

## What is not in git

| Left out | Size | Needed? |
|--|--|--|
| `dft/acetate/scratch/`, `models/cluster_continuum/scratch/` (ignored): error logs, restart points of finished shape searches | 1.6 MB | No, those runs are finished |
| `__pycache__/`, `*.tmp` (ignored) | under 1 MB | No |
| PySCF temporary integral files in the cloud's `/tmp` | about 20 GB in 3 files | No, leftovers that PySCF rebuilds |
| One-off test and helper scripts of the cloud session | under 1 MB | No, the useful ones are now `md_check.py`, `md_verify.py` and `run_model3.sh` |
| Text of a journal article supplied as a PDF | 0.1 MB | No, copyrighted; the paper is linked in the models README |

- **Nothing is over 100 MB**, and nothing needed is missing. The largest needed files are the simulation states, 2 to 3 MB each.
- **No wavefunction or DFT checkpoint files exist.** The DFT scripts save shapes and energies only, so there is nothing to move.
- **No full trajectories exist.** Each run keeps the two steered values every 1 ps, which is all the analysis uses, and the last state of every window.
