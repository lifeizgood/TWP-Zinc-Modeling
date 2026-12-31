# Zinc + phthalate with Model 3: first check

Finished 2026-12-28 (Pacific) on Maithili's MacBook Pro. Target and limits were fixed in [PLAN.md](PLAN.md) before any run and were not changed.

**Conclusion: no big miss, which is not the same as a pass.** Model 3 puts citrate ahead of phthalate by 4.4 (TIP3P) and 3.7 (SPC/E) kcal/mol; the measured gap is 5.0.
Both misses are inside the limit of 4.5. This is one run per water type, and both runs were still drifting towards stronger phthalate binding, which makes the gap smaller.

| Term | Meaning |
|--|--|
| ΔG | Binding energy, kcal/mol. More negative is tighter. 1.36 is a factor of ten in strength |
| Phthalate | A small molecule with two acid groups side by side on a carbon ring. It stands in for an acid site on biochar |
| Gap | ΔG of citrate minus ΔG of phthalate. Negative means citrate holds zinc more tightly |
| Gap error | Computed gap minus measured gap. Positive here means the model makes citrate's lead too small |
| Grip | Which acid oxygens touch zinc (closer than 2.6 Å). "2 + 0" is two from one acid group and none from the other |
| TIP3P, SPC/E | Two published sets of rules for how simulated water behaves |
| Window | One of 70 simulations held at different zinc–phthalate distances or water counts, combined into one ΔG |

## Result

| Water type | Phthalate ΔG | Citrate ΔG (3 repeats) | Computed gap | Measured gap | Gap error | Limit 4.5 |
|--|--|--|--|--|--|--|
| TIP3P | −6.5 | −10.9 ± 0.9 | −4.4 ± 1.8 | −5.0 | +0.6 | inside |
| SPC/E | −7.4 | −11.2 ± 0.4 | −3.7 ± 0.8 | −5.0 | +1.3 | inside |

The ± on the gap follows the plan: the spread between citrate repeats stands in for the spread phthalate repeats would show. In SPC/E the phthalate run's own error estimate is larger (0.9), which would make it ± 0.9 to 1.0.
Against the database citrate value (measured gap −4.5) the gap errors are +0.1 and +0.8.

**Model 3's known errors, each model minus measured (minus = too strong):**

| Water type | Acetate | Citrate | Phthalate (this check, one run) |
|--|--|--|--|
| TIP3P | −2.4 | −1.9 | −2.5 |
| SPC/E | −1.6 | −2.2 | −3.5 |

Every partner comes out too strong by roughly 2 to 3.5. The gap is closer to the measurement than the single values because these errors partly cancel.

## What makes this uncertain

- **Both runs were still drifting.** ΔG over four equal stretches of the counted part (after the first 20%):

  | Water type | 1st | 2nd | 3rd | 4th | Second half of the run | Gap error with that second half |
  |--|--|--|--|--|--|--|
  | TIP3P | −4.4 | −6.3 | −7.6 | −7.4 | −7.2 | +1.3 |
  | SPC/E | −6.2 | −6.1 | −9.0 | −9.2 | −8.7 | +2.5 |

  The last column keeps the full citrate means. With citrate's own second halves (−11.5 and −11.7) it is +0.7 and +2.0. Even the last SPC/E stretch alone gives +3.1, still under 4.5, and citrate stays ahead throughout.
  But the later limit for a full set is 2, and SPC/E could miss it.
- **Likely cause:** the step where a water leaves zinc as phthalate takes its place, the same weak spot as in citrate. In SPC/E one pair of windows there exchanged only 1.4% of the time (TIP3P 11%).
  Only 2 of 70 simulated copies travelled between the bound and the far region in each water type.
- **The two waters disagree on the grip.** TIP3P: one oxygen 41%, both oxygens of one acid group 38%, one from each group 19%. SPC/E: one oxygen 94%.
  We have no measured structure to say which is right.
- **The measured phthalate value is one database entry,** and could be off by about 0.6 ([PLAN.md](PLAN.md)). If phthalate really is 0.6 stronger, the gap errors become about 0.0 and +0.6.

## Checks

- **Boxes: pass.** At the end, volume −0.42% (TIP3P) and −0.06% (SPC/E) from expected, largest hole 0.39 and 0.38 nm, no bubbles.
- **Energies: pass.** Saved shapes, graphics chip against processor and double precision: largest difference 0.036 kcal/mol; bound minus far 0.001 on average, 0.009 in the worst window
  ([TIP3P](results/check_tip3p_energy.json), [SPC/E](results/check_spce_energy.json)).
- **Cutoffs: pass.** Counting 6 to 9 Å as bound changes ΔG by under 0.001; changing the region that counts as free changes it by at most 0.15.
- **Side branch:** in TIP3P its link to the main path almost never exchanged (2 of 1,000), because the main window had moved to a different grip. Leaving out all 13 side windows changes ΔG by about 0.01 in both waters, so it does not affect the result.
- **Pause:** the SPC/E run was stopped at 0.25 ns at the owner's request and resumed from its save about three hours later. Nothing was redone or changed.

## What it means

Both water types give the measured order: citrate holds zinc more tightly than phthalate. This says nothing yet about real biochar, only about one small stand-in for its acid sites.
Nothing more is run until the project owner says so. Recommended next step: the two remaining phthalate repeats in each water type (about 14 hours of running), which the plan needs before it can call a pass or a fail.

Data: [`results/summary.json`](results/summary.json). Code: [`scripts/`](scripts).
