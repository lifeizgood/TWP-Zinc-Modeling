# Investigation of Model 3: final report

Finished 2026-12-31 (Pacific), on Maithili's MacBook Pro. Reference values and pass limits were not changed, and nothing was fitted to a measured binding energy.

## 1. Summary and conclusion

**No improved model passed. Original Model 3 stays, with its limits written down here. It should not be used to rank water, citrate and biochar groups; use the measured values for that.**

- **No coding bug** was found in Model 3.
- **4-Methylpyridine: the cause is found.** Model 3's zinc–nitrogen attraction is too weak compared with quantum chemistry (DFT).
- **A corrected number fixes most of that,** agrees with DFT on new shapes, and changes no other molecule. It still misses the measured binding, so it fails the limits fixed beforehand.
- **Catechol: the cause is not found.** DFT gives no sign that Model 3 holds catechol too weakly.
- **Phthalate is held too tightly,** by DFT and by measurement. We found no defensible correction for it.

| Term | Meaning |
|--|--|
| ΔG | Binding energy, kcal/mol. More negative is tighter. 1.36 is a factor of ten in strength |
| Error | Model minus measured. Minus is too tight, plus too weak |
| C4 | Strength of zinc's extra attraction to an atom, kcal/mol·Å⁴ |
| Candidate B | Model 3 with one changed number: C4 between zinc and the 4-methylpyridine nitrogen, 308 instead of 174.5 |
| Touching / through water | The molecule's own atom on zinc / a layer of water in between |
| Window | One of 70 simulations (acetate 44) held at different distances or water counts, combined into one ΔG |
| SPC/E, TIP3P, OPC | Published rules for how simulated water behaves. Everything new here is SPC/E |

## 2. Stage by stage

| Stage | Outcome | Report |
|--|--|--|
| 1. Implementation | **Passed.** 195 of 195 force-field checks; analysis correct; sampling thin | [verification](../verification/README.md) |
| 2. DFT diagnosis | **Complete.** Error found for 4-methylpyridine and phthalate; inconclusive for catechol and acetate | [diagnosis](../diagnosis/README.md) |
| 3. Correction | **Complete.** Published value rejected; fitted value (B) passed its DFT test. Oxygen numbers: skipped, see 5 | [Stage 3](README.md) |
| 4. Validation | **Complete for B: failed.** No independent repeat was run, because B already misses the limits in two independent estimates | below |

## 3. Bugs and corrections

None in Model 3, so nothing was corrected. Still unexplained: a 2024 paper reports −0.2 for zinc–acetate in SPC/E with the same settings, against our −3.7.

## 4. DFT results

DFT minus Model 3, touching minus far. Negative means DFT holds zinc more tightly. This is a first-order energy difference, not a binding energy.

| Molecule | Main set | Larger cluster | Other DFT method | Verdict |
|--|--|--|--|--|
| 4-Methylpyridine | −5.2 ± 1.0 | −4.3 ± 1.7 | −3.5 ± 3.3 | Error: too weak |
| Phthalate 2− | +11.5 ± 1.6 | +10.7 ± 3.5 | +11.2 ± 3.2 | Error: too tight |
| Catechol 2− | +2.7 ± 2.0 | +5.6 ± 2.0 | +6.1 ± 4.2 | Inconclusive |
| Acetate | +5.1 ± 1.4 | +2.3 ± 1.6 | +1.3 ± 3.7 | Inconclusive |
| **4-Methylpyridine, candidate B, new shapes** | **−0.8 ± 1.0** | **+1.1 ± 2.0** | not run | **Agreement** |

4-Methylpyridine met the rule only after one extra round of shapes, which was allowed beforehand. Citrate was not tested again; its earlier DFT check was unclear.

## 5. Parameter changes and why

- **Published zinc–nitrogen value (472, for imidazole): rejected.** DFT finds it too tight by 6.4 ± 0.9. No published value for pyridine or for phenol oxygen was found.
- **Candidate B (308 ± 27): one number, one condition.** It makes the average DFT difference zero on the Stage 2 shapes. It was then tested on shapes it had not seen.
- **Catechol oxygen: not changed.** Stage 2 did not find an error, and DFT leans the opposite way from the measured miss.
- **Acid oxygen: not changed.** Weakening it is what the [failed citrate correction](../citrate/correction/README.md) tried. The published acetate value would make acids still tighter.

## 6. Binding energies (SPC/E)

| Molecule | Measured | Original Model 3 | Error | Candidate B | Error | Own limit |
|--|--|--|--|--|--|--|
| Catechol 2− | −13.5 | −10.8 | +2.7 | same | +2.7 | 4.5 |
| Citrate 3− | −9.0 | −11.2 ± 0.4 | −2.2 | same | −2.2 | 2 and 3 |
| Phthalate 2− | −4.0 | −7.4 | −3.5 | same | −3.5 | 4.5 |
| Acetate | −2.2 | −3.7 | −1.6 | same | −1.6 | 3 |
| **4-Methylpyridine, all** | −1.9 | −0.3 | +1.6 | **−0.5** | **+1.4** | 1.9 |
| **4-Methylpyridine, touching only** | −1.9 | +6.5 | +8.5 | **+0.7** | **+2.6** | 1.9 |
| Benzoate (extra) | −1.8 | −2.8 | −1.0 | same | −1.0 | 1.8 |
| Salicylate (extra) | −2.5, weak source | −2.2 | +0.3 | same | +0.3 | 1.8 |

- **"Same" by construction:** these molecules contain no nitrogen, so they were not run again.
- Citrate is three runs. All others are one run each, so their true uncertainty is about 0.7 (the citrate spread) or more.
- The extra two come from [Abhinav's Mac](../benzoate_salicylate/README.md). They test the original model, not the nitrogen change.
- **Measured values** are for 25 °C, 1 mol/L reference and no salt, with the molecule fully stripped of its binding hydrogens, which is what the simulations hold.

**4-Methylpyridine's gap to the others, error (limit 4.5):**

| Gap to | Original, all | B, all | Original, touching | B, touching |
|--|--|--|--|--|
| Phthalate | +5.1 over | **+4.9 over** | +11.9 over | **+6.0 over** |
| Citrate | +3.8 | +3.6 | +10.7 over | **+4.8 over** |
| Catechol (does not count) | −1.1 | −1.3 | +5.8 | −0.2 |

**Verdict on B: fails.** It is better than the original and changes no other molecule. But the phthalate gap is over its limit when all bound shapes count, and all three counted limits (own ΔG, phthalate gap, citrate gap) are broken when only touching shapes count. 3.5 of each phthalate gap error is phthalate's own.

## 7. How zinc is held, and the order

| Molecule | Touching share of the bound state | Main grip | Distance to zinc (Å) |
|--|--|--|--|
| Catechol 2− | over 99% | both oxygens | 2.04 |
| Citrate 3− | over 99% | one end acid group; crystals show another grip | 2.04 to 2.08 |
| Phthalate 2− | 99% | one acid oxygen | 2.04 |
| Acetate | about 93% (from distance) | not recorded | not recorded |
| 4-Methylpyridine, original | under 0.1% | none: held through water | 2.20 when touching |
| **4-Methylpyridine, B** | **15%** | nitrogen plus five waters | **2.15** |

- **Measured order, tightest first:** catechol, citrate, phthalate, acetate, 4-methylpyridine.
- **Model 3 and B:** citrate and catechol tie, then phthalate, acetate, 4-methylpyridine. The tie is wrong by 4.9.

## 8. Uncertainty and limits

| Run (SPC/E) | Smallest window overlap (0.03 wanted) | Trips held–far (10 wanted) | Effective samples, bound | Drift |
|--|--|--|--|--|
| Acetate | 0.107 | not recorded | 5,500 | scatter 1.3 |
| Citrate, 3 runs | **0.014 to 0.027** | **0, 0, 1** | 7,800 | towards tighter |
| Phthalate | **0.015** | **2** | 6,300 | towards tighter |
| Catechol | 0.031 | **0** | 8,100 | early only |
| 4-Methylpyridine, original | 0.106 | **5** | 18,100 | slight, tighter |
| 4-Methylpyridine, B | 0.107 | **9** | 24,700 | none clear |

The equations that combine the windows (MBAR) are solved in every run, checked with a second solver.

- **Confirmed:** no bug in what was checked; Model 3's nitrogen is too weak by the DFT rule; B matches DFT on new shapes; B misses the binding limits.
- **Hypothesis:** thin sampling, or the high-pH reference, explains catechol's miss. Not tested.
- **Inconclusive:** DFT on catechol and acetate.
- **DFT cannot settle the nitrogen number exactly.** Its 95% range gives touching ΔG from +2.9 to −1.9. The reference shapes are clusters with fixed charges around them, and the shape-to-shape scatter is about 5.
- **B was tested in SPC/E only,** on one nitrogen molecule. It should not be carried over to other nitrogens.

## 9. Computer time

- **Elapsed:** about 31 hours, from the evening of December 29 to the morning of December 31.
- **New simulation:** 4.2 hours on the graphics chip (candidate B).
- **DFT:** 754 energies, 76 hours added up over calculations that partly ran side by side, plus the short distance curves.
- Stage 1 and the analysis took minutes to an hour at a time and were not logged separately.

## 10. Where things are

| What | Where |
|--|--|
| Original Model 3, unchanged | `dft/{acetate,citrate,phthalate,catechol,methylpyridine}/` |
| Stage 1 scripts and results | `dft/verification/` |
| Stage 2 shapes, energies, scripts | `dft/diagnosis/` |
| Candidate B: rules, scripts, results | `dft/improved_model/` |
| Candidate B: saved states (checkpoints) | `dft/improved_model/candidate_b/outputs/spce_1/` |
| DFT test of B | `dft/improved_model/validation/` |

All on branch `claude/project-thread-tnkx82`. Nothing was merged into main.

## 11. Suggested next steps

| | Step | Cost | Why |
|--|--|--|--|
| 1 | Answer the study question from measured values, at biochar's pH | No simulation | Most reliable answer available now |
| 2 | Repeat catechol with original Model 3 from new starting shapes, one or two runs | About 4 hours each | Shows whether its 2.7 miss is chance |
| 3 | Repeat phthalate, with better-placed windows at the weak spot | About 4 hours each, plus setup | It was still drifting, and it causes most of the gap error |
| 4 | Narrow the nitrogen number with more DFT shapes, under a new plan | Roughly a day | Only useful if a nitrogen model is needed. Must stay blind to the measurement |
| 5 | A model where charges respond to zinc, for the acid oxygens | Large; needs its own plan | One fixed attraction number has already failed for citrate |

**Citrate–biochar competition runs have not been started** and wait for Abhinav's review of this report.

**For the paper:** if candidate B is ever used, the Methods must say its zinc–nitrogen number was fitted to DFT. Results from original Model 3 need no such note.
