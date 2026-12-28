# Step 1 result: fail

Finished 2026-12-28 (Pacific). Data, fit and pass limit were fixed in [PLAN_STEP1.md](PLAN_STEP1.md) before the fit and were not changed.

**Adjusting four zinc–oxygen numbers does not fix how Model 3 ranks citrate's grips.** The plan stops here. Steps 2 to 7 of
[the proposal](../MODEL3_CORRECTION_PROPOSAL.md) were not started, no simulation was run, and Model 3 is unchanged.

Grips: A = crystal grip (alcohol + middle acid + one end acid), B = one end acid by one oxygen, C = middle acid by both oxygens.
C4 = strength of zinc's extra attraction. Rmin = preferred distance of the 12-6 term.

## Test (kcal/mol): error left between grips, averaged over the three left-out repeats

| Water type | Pair | Before | After | Under 5? | After, each repeat | Average size without signs | Same, one free shift per grip |
|--|--|--|--|--|--|--|--|
| TIP3P | A–B | −13.3 | +1.8 | yes | +10.4, −14.6, +9.6 | 11.5 | 12.7 |
| TIP3P | A–C | −23.4 | −5.3 | **no** | +0.7, −9.0, −7.6 | 5.8 | 3.5 |
| TIP3P | C–B | +10.1 | +7.1 | **no** | +9.7, −5.6, +17.2 | 10.8 | 11.9 |
| SPC/E | A–B | −9.7 | +5.5 | **no** | +11.1, −0.7, +6.0 | 5.9 | 5.1 |
| SPC/E | A–C | −25.8 | −8.1 | **no** | −1.0, −16.5, −6.8 | 8.1 | 6.4 |
| SPC/E | C–B | +16.1 | +13.6 | **no** | +12.1, +15.9, +12.8 | 13.6 | 1.4 |

- Five of the six pairs miss the limit. Some misses are small beside the noise (standard error between repeats 1.2 to 8.2).
- **The clearest failure is SPC/E, C against B:** the repeats agree with each other, and the error barely moves, from 16.1 to 13.6.
- The last column is the best any correction could do with repeats that disagree this much.

## The numbers ended at the edges

| | Alcohol C4 | Alcohol Rmin (Å) | Acid C4 | Acid Rmin (Å) |
|--|--|--|--|--|
| Allowed | 0 to 463 | ± 0.3 from today | 0 to 463 | ± 0.3 from today |
| TIP3P, today → fitted | 102 → 463 (edge) | 3.18 → 2.88 (edge) | 91 → 0 (edge) | 3.12 → 3.19 |
| SPC/E, today → fitted | 102 → 462 (edge) | 3.18 → 3.06 | 91 → 0 (edge) | 3.12 → 3.13 |

The fitted numbers are not usable. They would also pull the alcohol about 0.2 to 0.4 Å closer to zinc and push acid oxygens 0.1 to 0.2 Å away (rough
estimate), although today's distances already match the crystal.

## Did the allowed range cause the failure? (looked at afterwards, not used for pass or fail)

- A wider range (C4 up to 4 times higher, Rmin within 0.6 Å): still fails in both water types.
- No limit on C4: it would pass, but only if zinc's extra attraction to acid oxygens is turned into a repulsion. In the rough estimate, acid
  oxygens then no longer settle near their present distance. That is not physically reasonable.
- A separate search over a dense grid found the same best fit, and the energy formula matches OpenMM on six shapes to 0.0001 kcal/mol.

## What it suggests

Model 3 treats each zinc–oxygen pair on its own. In reality each oxygen on zinc changes how strongly the others are held, because electrons
shift. Leaving that out is a likely reason for the failure, but this test does not prove it. The DFT energies also have limits: shapes
not relaxed, and a scatter of 9 to 12 kcal/mol within a grip.

The zinc + citrate binding energies do not change, and biochar should still wait.

## Recommended next step (not started)

Compare, on paper, the kinds of model that do include this effect, with accuracy and time on the Mac. The 142 DFT energies can then serve as a quick entry
test before any long simulation. Changing the model is the project owner's decision.

## Files

`step1.json`, `step1_limits.json`; scripts `../scripts/correction_step1.py` (with `--check`) and `correction_step1_limits.py`.
