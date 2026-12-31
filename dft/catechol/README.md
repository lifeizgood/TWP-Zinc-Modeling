# Zinc + catechol with Model 3: first check, SPC/E water only

Finished 2026-12-29 (Pacific) on Maithili's MacBook Pro. One run, SPC/E only, as the project owner chose before any catechol result. The target and limits were fixed in [PLAN.md](PLAN.md) before the run and were not changed.

**Conclusion: fail.** Model 3 holds catechol 2.7 kcal/mol too weakly, while it holds the acid molecules (acetate, citrate, phthalate) 1.6 to 3.5 too tightly. The two errors add up in the comparison.
Measured, catechol with both hydrogens off beats citrate by 4.5. In Model 3 they tie.

| Term | Meaning |
|--|--|
| ΔG | Binding energy, kcal/mol. More negative is tighter. 1.36 is a factor of ten in strength |
| log K | Measured binding strength; ΔG = −1.3642 × log K |
| Catechol | A carbon ring with two neighbouring OH groups. It stands in for the phenol groups of biochar. Here both hydrogens are off (charge 2−) |
| Gap | ΔG of catechol minus ΔG of the other molecule. Negative means catechol holds zinc more tightly |
| Gap error | Computed gap minus measured gap. Positive means the model makes catechol's lead too small |
| Effective strength | Strength at a given pH, after paying for the hydrogens that must come off first |
| SPC/E | A published set of rules for how simulated water behaves |
| Window | One of 70 simulations held at different zinc–catechol distances or water counts, combined into one ΔG |

## Result

| Compared | Model 3, SPC/E | Measured | Error | Limit 4.5 |
|--|--|--|--|--|
| Catechol ΔG | −10.8 ± 0.7 | −13.5 | +2.7 | inside |
| Catechol minus phthalate | −3.4 ± 1.0 | −9.5 | **+6.2** | **over** |
| Catechol minus citrate | +0.4 ± 0.8 | −4.5 | **+4.9** | **over**, but within its uncertainty of the limit |

All three had to be inside, so the check fails. The ± follows the plan: the spread between citrate repeats stands in for the spread catechol repeats would show.
With the database citrate value (measured gap −5.0) the citrate gap error is +5.4.

**Model 3's errors in SPC/E, model minus measured:**

| Acetate | Citrate | Phthalate (one run) | Catechol (one run) |
|--|--|--|--|
| −1.6 | −2.2 | −3.5 | **+2.7** |

Minus means too tight, plus means too weak. The sign changes, so no single correction would fix them all.

## Strength at pH 6 and 6.5

Near these pH values catechol still carries both hydrogens. Taking them off costs 13.5 kcal/mol at pH 6 and 12.1 at pH 6.5, from the measured hydrogen constants.

| pH | Measured: effective ΔG | log K | Model 3: effective ΔG | log K |
|--|--|--|--|--|
| 6.0 | 0.0 | 0.0 | +2.7 | −2.0 |
| 6.5 | −1.4 | 1.0 | +1.3 | −1.0 |

Measured, catechol holds zinc only barely at pH 6 and weakly at pH 6.5. The cost cancels nearly all of its very tight grip. Model 3 makes it about 100 times weaker still, because its error of 2.7 carries over in full. **Use the measured row.**
A log K of 0 means half the zinc would be held at 1 mol of free catechol per litre, far more than is realistic.

## How zinc is held

Zinc sits between the two oxygens and touches both, 2.04 Å from each on average, in 99% of the bound state. Four waters fill its other places (six neighbours in all). One oxygen alone: 0.7%.
Shapes with zinc on the flat face of the ring appear only in windows that hardly count in the answer. We have not compared this grip with a measured structure.

## Was it still drifting?

Early on, yes. In the second half it had mostly levelled off. ΔG over eight equal stretches of the counted part (after the first 20%):

| 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|--|--|--|--|--|--|--|--|
| −8.5 | −10.2 | −10.2 | −12.8 | −11.4 | −11.0 | −10.9 | −11.4 |

- **Second half alone: ΔG −11.5.** Error +2.1; gap error +5.5 against phthalate (still over) and +4.3 against citrate (just inside). The verdict stays fail.
- With phthalate's and citrate's own second halves (−8.7 and −11.7), which also moved tighter, the gap errors are +6.8 and +4.7.
- So the miss against phthalate is clear, and the miss against citrate is borderline.

## What makes this uncertain

- **One run, one water type.** Single citrate runs in SPC/E differed by up to 1.4. We cannot say what TIP3P would give.
- **No simulated copy made the whole trip.** Of 70 copies, 4 went between the one-oxygen and two-oxygen grips and 7 between close contact and far apart, but none went from two oxygens to fully free. The stages overlap, so ΔG is defined,
  but the ± may be too small. This is the same weak spot as in the earlier runs: the step where a water leaves zinc.
- **The measured value** could be off by about 1.2. If catechol were really 1.2 weaker, the gap errors would be +5.0 and +3.7: still a fail, on phthalate alone. The 1994 value is 1.2 the other way and makes every error larger.
- **Several shifts together could bring it inside.** For example, a target 1.2 weaker, with the uncertainty of 1.0 in the model's favour, gives +4.0 against phthalate.

## Checks

- **Boxes: pass.** Volume −0.15% from expected at the end, largest hole 0.39 nm (0.42 at most during the run), no bubbles.
- **Energies: pass.** 560 saved shapes, graphics chip against processor and double precision: largest difference 0.028 kcal/mol; bound minus far under 0.001 on average, 0.006 in the worst window ([data](results/check_spce_energy.json)).
- **Cutoffs: pass.** Counting 6 to 9 Å as bound changes ΔG by under 0.001; changing the region that counts as free changes it by under 0.01.
- **Swaps between neighbouring windows:** at least 3% of tries everywhere on the main path.
- **Side branch:** two pairs with fewer than 3 waters on zinc almost never swapped. Leaving out the whole branch changes ΔG by under 0.001.

## What it means

- **Model 3 cannot rank phenol-type groups against citrate or acid groups.** It gets acid against acid roughly right because the errors partly cancel. Here they add up.
- **Likely cause, not tested:** Model 3 gives every atom a fixed charge. The two bare oxygens of catechol probably share electrons with zinc more than acid oxygens do, and fixed charges leave that out.
- **Repeats are not the first thing to try.** They would narrow the ±, but the phthalate gap misses the limit by 1.7, and the later parts of the runs do not close it.

**Recommended next step, not started:** a small quantum-chemistry check, with no new simulations. Compare how strongly zinc is pulled by catechol and by phthalate in shapes already saved from these runs, in Model 3 and in quantum chemistry.
That would show whether the zinc–oxygen description causes the miss. Nothing more is run until the project owner says so.

Data: [`results/summary.json`](results/summary.json), [`results/spce_1.json`](results/spce_1.json). Code: [`scripts/`](scripts).
