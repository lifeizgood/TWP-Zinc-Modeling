# Zinc + benzoate and zinc + salicylate with the original Model 3, SPC/E water only

**These are the "before" results for Stage 2.** Finished 2026-12-30 (Pacific) on Abhinav's Mac. One run each, benzoate first, SPC/E only, as the project owner chose. The targets and limits were fixed in [PLAN.md](PLAN.md) before either run and were not changed.

**Read this first: in salicylate, an acid oxygen touches zinc in only 31% of the bound state.** In the other 69% the two attract each other through a layer of water. For benzoate the touching share is 70%, but it fell to 36% in the last quarter of the run.
So the binding energies below are partly plain attraction between opposite charges, and passing the limits does not show that Model 3 describes the grip correctly.

**Conclusion: both pass this first check ("no big miss").** Benzoate comes out 1.0 kcal/mol too tight and salicylate 0.3 too weak. Salicylate's pass is not secure: its gap to phthalate is within its uncertainty of the limit, and its measured target is weak.

| Term | Meaning |
|--|--|
| ΔG | Binding energy, kcal/mol. More negative is tighter. 1.36 is a factor of ten in strength |
| Benzoate | A carbon ring with one acid group, hydrogen off (charge 1−) |
| Salicylate | Benzoate with an OH group next to the acid group; the OH keeps its hydrogen (charge 1−) |
| Gap | ΔG of one molecule minus ΔG of another |
| Error | Model minus measured. Minus is too tight, plus is too weak. For a gap, plus means the first molecule is too weak compared with the second |
| Bound state | Everything with zinc closer than 8 Å to the acid carbon, touching or not |
| Touching | An acid oxygen closer than 2.6 Å to zinc |
| SPC/E | A published set of rules for how simulated water behaves |
| Window | One of 70 simulations held at different distances or water counts, combined into one ΔG |

## Result

| | Model 3, SPC/E | Measured | Error | Limit | |
|--|--|--|--|--|--|
| **Benzoate ΔG** | **−2.8 ± 0.7** | −1.8 | **−1.0** | 1.8 | inside |
| Benzoate minus phthalate | +4.6 ± 1.1 | +2.2 | +2.5 | 4.5 | inside |
| **Salicylate ΔG** | **−2.2 ± 0.7** | −2.5 (weak) | **+0.3** | 1.8 | inside |
| Salicylate minus phthalate | +5.3 ± 1.1 | +1.5 (weak) | +3.8 | 4.5 | inside, but **within its uncertainty of the limit** |
| Salicylate minus benzoate | +0.6 ± 1.0 | −0.65 (sign uncertain) | +1.3 | not counted | |

- **Benzoate against salicylate: no clear winner.** Model 3 puts benzoate slightly ahead, the listed measurements put salicylate slightly ahead, and both differences are smaller than their uncertainty.
- **Against phthalate:** both are weaker than phthalate, as measured, but by too much. Most of that comes from phthalate itself, which Model 3 holds 3.5 too tightly (−7.4 against −4.0 measured).
- The ± follows the plan: the spread between citrate repeats (0.7) stands in for repeats we did not run. Each run's own block error is smaller (0.3 and 0.1).

**Model 3's errors in SPC/E so far, model minus measured:**

| Acetate | Benzoate | Salicylate | Citrate | Phthalate | 4-methylpyridine | Catechol, both hydrogens off |
|--|--|--|--|--|--|--|
| −1.6 | **−1.0** | **+0.3** | −2.2 | −3.5 | +1.6 | +2.7 |

## If the measured values are off

- **Benzoate:** the second listed value (−2.32) gives errors of −0.5 (own) and +3.0 (gap). Still a pass.
- **Salicylate:** the true value could be anywhere from about −1.5 to −4.8 (see the plan). At −1.5 it still passes. **If the true value is tighter than about −3.2, salicylate fails** on the phthalate gap.

## How zinc is held

| Share of the bound state | Benzoate | Salicylate |
|--|--|--|
| One acid oxygen touching | 61% | 23% |
| Both acid oxygens touching | 9% | 7% |
| **No contact, held through water** | **30%** | **69%** |
| OH oxygen touching | – | **essentially never** |
| ΔG counting only touching shapes | −2.6 | −1.5 |

- When touching, the nearest acid oxygen sits 2.07 Å (benzoate) and 2.10 Å (salicylate) from zinc.
- **Salicylate's OH does not touch zinc.** Some windows pushed the OH onto zinc on purpose, next to the acid group and with four waters left. It got there (2.2 Å), so the grip was tried, but it counts for less than one part in a billion of the bound state. The OH was not tried on its own, without the acid group.
- The measurements do not say how zinc is held, so we cannot check these shares.

## Was it still drifting?

ΔG over four equal stretches of the counted part (after the first 20%), with the touching share:

| | 1 | 2 | 3 | 4 | Second half alone |
|--|--|--|--|--|--|
| Benzoate ΔG | −3.5 | −3.1 | −2.9 | −2.0 | −2.5 |
| Benzoate touching | 82% | 82% | 70% | 36% | |
| Salicylate ΔG | −1.9 | −2.5 | −2.2 | −2.1 | −2.3 |
| Salicylate touching | 23% | 43% | 31% | 26% | |

- **Benzoate: yes, probably.** It loosened in every stretch. The movement is toward the measured value, but we cannot say where it would stop.
- **Salicylate: no steady drift,** only scatter.
- Second half alone: both still pass against phthalate's full-run value.
- **With phthalate's second half too (−8.7, it was still tightening), salicylate's gap error becomes +4.9, over the limit, so its verdict would change to fail.** Benzoate's becomes +4.0 and stays a pass. That change comes from phthalate's drift, not salicylate's.

## Sampling, by the Stage 1 measures

| | Wanted | Benzoate | Salicylate | Phthalate, earlier |
|--|--|--|--|--|
| Trips between held and far | 10 | **3** | **4** | 2 |
| Smallest overlap of neighbouring windows | 0.03 | 0.086 | 0.113 | 0.015 |

Overlap is good. Trips are too few, so the ± and especially the touching shares may be less certain than they look. The slow step is again a water leaving zinc.

## What differed from the earlier SPC/E runs, and why

- **Distance measured to the acid carbon,** because there is only one acid group (as for acetate).
- **Charges 2+ and 1− in the long-range correction,** and a box with net charge 1+, balanced by a uniform background (as for acetate).
- **Window positions.** Salicylate also has windows that try the OH. Positions were adjusted after short uncounted tests, without using their binding energies. The steering is removed in the analysis.
- **Computer:** Abhinav's Mac instead of Maithili's MacBook Pro.

Model 3, run length (2 ns in each of 70 windows), temperature, pressure and analysis are the same.

## Checks

- **Boxes: pass.** Volume at the end −0.06% (benzoate) and −0.01% (salicylate) from expected; largest hole during the runs 0.39 and 0.40 nm; no bubbles.
- **Energies: pass.** Saved shapes, graphics chip against processor and double precision: largest difference 0.038 kcal/mol; bound minus far at most 0.007 in any window ([benzoate](benzoate/results/check_spce_energy.json), [salicylate](salicylate/results/check_spce_energy.json)).
- **Cutoffs: pass.** Counting 6 to 9 Å as bound moves ΔG by at most 0.06 (benzoate) and 0.16 (salicylate). Changing the region that counts as free moves it by at most 0.15.
- **Swaps:** every neighbouring pair swapped, at least 7% of tries.

## What it means

- Model 3 makes no big miss in total strength for these two single-acid molecules. This is a weak test: both bind so loosely that attraction through water alone gives about −2 in these runs.
- One run each in one water type cannot show how much chance or the water model matters.

Nothing more is run until the project owner says so.

Data: `results/summary.json` and `results/spce_1.json` for [benzoate](benzoate/results) and [salicylate](salicylate/results). Code: [`scripts/`](scripts).
