# Zinc + 4-methylpyridine with Model 3: first check, SPC/E water only

Finished 2026-12-29 (Pacific) on Maithili's MacBook Pro. One run, SPC/E only, as the project owner chose before any 4-methylpyridine result. The target and limits were fixed in [PLAN.md](PLAN.md) before the run and were not changed.

**Conclusion: fail, and a big miss. Use the measured value, log K 1.40 (ΔG −1.91).** In Model 3 the nitrogen does not hold zinc. The molecule only drifts nearby, with water in between.

**The main number hides this.** Model 3's ΔG of −0.3 is 1.6 from the measurement, just inside the 1.9 limit. But two particles that ignore each other would give about −0.15 by the same definition ("within 8 Å"), so −0.3 means almost no binding. PLAN.md noted this weakness before the counted run.

| Term | Meaning |
|--|--|
| ΔG | Binding energy, kcal/mol. More negative is tighter. 1.36 is a factor of ten in strength |
| log K | Binding strength; ΔG = −1.3642 × log K |
| 4-Methylpyridine | A six-membered ring with one nitrogen. It stands in for the ring nitrogens of biochar. Modelled neutral, with no hydrogen on the nitrogen |
| Gap | ΔG of 4-methylpyridine minus ΔG of the other molecule. Positive means 4-methylpyridine holds zinc more weakly |
| Gap error | Computed gap minus measured gap |
| Effective strength | Strength at a given pH, after allowing for the share that has picked up a hydrogen and cannot bind |
| SPC/E | A published set of rules for how simulated water behaves |
| Window | One of 70 simulations held at different zinc–nitrogen distances or water counts, combined into one ΔG |

## Result

| Compared | Model 3, SPC/E | Measured | Error | Limit | |
|--|--|--|--|--|--|
| 4-Methylpyridine ΔG | −0.3 ± 0.7 | −1.9 | +1.6 | 1.9 | inside |
| Minus phthalate | +7.1 ± 1.1 | +2.1 | **+5.1** | 4.5 | **over** |
| Minus citrate | +10.9 ± 0.8 | +7.1 | +3.8 | 4.5 | inside |
| Minus catechol | +10.5 ± 1.0 | +11.6 | −1.1 | does not count | |

- One of the three counted limits is broken, so the check fails. All three results lie within their uncertainty of the limit, so **these numbers alone would be borderline.** The nitrogen result below is not.
- **Phthalate's own error causes much of its gap error:** 3.5 of the 5.1. The other 1.6 is 4-methylpyridine's.
- **The catechol gap looks good by accident.** Both molecules are held too weakly, by 1.6 and 2.7, and the errors cancel.
- The ± follows the plan: the spread between citrate repeats stands in for the spread 4-methylpyridine repeats would show.

## Is zinc held through the nitrogen?

**No.** The nitrogen touches zinc in less than 0.1% of the "bound" state. The rest is the molecule near zinc but not touching it.

| | Model 3 | Measured | Error |
|--|--|--|--|
| ΔG counting only shapes with the nitrogen on zinc | **+6.5** | −1.9 | **+8.5** |

- Plus means the nitrogen would rather stay in water. The error is about a factor of a million in strength.
- The run did visit the nitrogen-on-zinc shape, because the windows push it there: 2.20 Å from zinc on average. So this is what the model prefers, not a shape it never tried.
- We take the measured log K to describe the nitrogen on zinc, the usual reading for this kind of molecule. The database does not state the shape.

## Strength at pH 6 and 6.5

The hydrogen sits on the same nitrogen that would hold zinc. Measured hydrogen constant: 6.03.

| pH | Share with a hydrogen | Measured: effective ΔG | log K | Model 3: effective ΔG | log K |
|--|--|--|--|--|--|
| 6.0 | 52% | **−1.5** | **1.1** | +0.1 | −0.1 |
| 6.5 | 25% | **−1.7** | **1.3** | −0.1 | 0.1 |

**Use the measured columns.** pH matters little here: it costs 0.4 kcal/mol at pH 6 and 0.2 at pH 6.5.

## Was it still drifting?

**Slightly.** ΔG over four equal stretches of the counted part (after the first 20%):

| | 1 | 2 | 3 | 4 |
|--|--|--|--|--|
| Main ΔG | −0.1 | −0.2 | −0.3 | −0.5 |
| Nitrogen on zinc only | +6.4 | +6.8 | +6.4 | +6.6 |

- The main number crept tighter by 0.4 in total. The second half alone gives −0.4, with gap errors +5.0 and +3.8: the same verdict.
- With phthalate's and citrate's own second halves (−8.7 and −11.7), the gap errors are +6.3 and +4.3: still a fail.
- The nitrogen-on-zinc number shows no steady drift, and its miss is far larger than any of these changes.

## What makes this uncertain

- **One run, one water type.** We cannot say what a repeat or TIP3P would give.
- **Few complete trips.** Of 70 simulated copies, 2 went between nitrogen-on-zinc and far apart.
- **The measured value** is one compiled number whose original paper we did not find. An error of about 0.5 kcal/mol would not be surprising. That could tip the borderline limits, but not an 8.5 miss.

## Checks

- **Boxes: pass.** Volume −0.04% from expected at the end, largest hole 0.40 nm at most, no bubbles.
- **Energies: pass.** Saved shapes, graphics chip against processor and double precision: largest difference 0.030 kcal/mol; bound minus far 0.001 on average, 0.007 in the worst window ([data](results/check_spce_energy.json)).
- **Swaps between neighbouring windows:** at least 5% of tries everywhere.
- **What counts as free:** changing that region moves ΔG by under 0.03.
- **What counts as bound matters, as expected for a weak binder:** 6 Å gives +0.2, 7 Å −0.1, 9 Å −0.5. Drawing the nitrogen-on-zinc line at 2.6, 2.8 or 3.0 Å changes nothing.
- **Run length:** 2 ns per window, the same as phthalate and catechol.

## What it means

- **Model 3 cannot stand in for biochar's ring nitrogens.** It holds acid groups too tightly, and phenol and nitrogen groups too weakly.
- **Likely cause, not tested:** the default zinc–nitrogen attraction is weaker than the zinc–water one (174.5 against 231.2 kcal/mol·Å⁴), so water wins the place on zinc. A published study found the same settings hold imidazole, another ring nitrogen, clearly too weakly ([Li 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11325557/)). The model was not tuned.
- **Repeats would not help.** They narrow the ±, which is far smaller than the miss.

**Recommended next step, not started:** one table ranking water, citrate and the three biochar groups by measured strength at pH 6 and 6.5, with Model 3's result beside each. It needs no new simulations. Nothing more is run until the project owner says so.

Data: [`results/summary.json`](results/summary.json), [`results/spce_1.json`](results/spce_1.json). Code: [`scripts/`](scripts).
