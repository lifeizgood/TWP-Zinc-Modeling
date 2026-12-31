# Stage 3 result: a corrected zinc–nitrogen number

Finished 2026-12-31 (Pacific). Rules were fixed in [PLAN.md](PLAN.md) before the screening. Original Model 3 is unchanged. Whole investigation: [FINAL_REPORT.md](FINAL_REPORT.md).

**Conclusion: the corrected number agrees with quantum chemistry (DFT) on new shapes, but still misses the binding measurement. It is not adopted.** Only one number changed: C4 between zinc and the 4-methylpyridine nitrogen (C4 is the strength of zinc's extra attraction, kcal/mol·Å⁴).

| | Original | A: published | B: fitted to DFT | Measured |
|--|--|--|--|--|
| C4, zinc–nitrogen | 174.5 | 472 | 308 ± 27 | |
| DFT minus model, Stage 2 shapes | −5.2 ± 1.0 | +6.4 ± 0.9 | 0 (fitted) | |
| DFT minus model, new shapes | | | **−0.8 ± 1.0**; larger cluster +1.1 ± 2.0 | |
| ΔG, all of the bound state | −0.3 | −7.6 (estimate) | **−0.5** | −1.9 |
| ΔG, nitrogen on zinc only | +6.5 | −7.6 (estimate) | **+0.7** | −1.9 |
| Verdict | DFT finds an error | Rejected by DFT | Passes DFT, **fails the binding limits** | |

ΔG is the binding energy in kcal/mol; more negative is tighter. "Estimate" means reweighted from the finished original run, not simulated.

- **A** was fitted by others to imidazole, a different ring. On 4-methylpyridine it holds the nitrogen too tightly. The variant 494 fails too.
- **B** had one new simulation from fresh boxes and 125 new DFT energies on shapes the fit never saw. The rule for passing was fixed beforehand.
- **Limits:** ΔG within 1.9 of measurement, both ways of counting, and the gaps to phthalate and citrate within 4.5 (the catechol gap is reported but does not count). B misses nitrogen-on-zinc by 2.6 and the phthalate gap by 4.9. 3.5 of that 4.9 is phthalate's own error.
- **The fit is not sharp enough to settle it.** Its 95% range (257 to 359) gives nitrogen-on-zinc from +2.9 to −1.9. The measurement sits at the edge of what DFT allows.
- No second fit was made, as the plan says. Picking a number inside that range because it matches the measurement would be fitting to the answer.

## Checks of the B run

| Checked | Result |
|--|--|
| Only one number differs from the original files | Pass |
| Graphics chip against double precision | Pass: largest difference 0.02 kcal/mol; bound minus far 0.001 |
| Agrees with the estimate from the independent original run | Pass: −0.5 against −0.6; nitrogen on zinc +0.7 against +0.5 |
| Analysis equations (MBAR) solved, second solver | Pass |
| Overlap of neighbouring windows, 0.03 wanted | Pass: smallest 0.107 |
| Trips between held and far, 10 wanted | Just short: 9 |
| Drift, four stretches | None clear: −0.4, −0.5, −0.7, −0.3 |

## Files

- `candidate_b/` inputs, results, saved states. `validation/` new shapes and energies. `results/screen.json` and `results/validation.json`.
- `scripts/`: `nitrogen_screen.py`, `candidate_build.py`, `candidate_binding.py`, `candidate_check.py`, `validation_shapes.py`, `validation_compare.py`.
