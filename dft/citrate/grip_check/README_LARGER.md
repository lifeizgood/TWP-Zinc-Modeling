# Larger grip check: result

Finished 2026-12-28 (Pacific). Shapes, method and rule were fixed in [PLAN_LARGER.md](PLAN_LARGER.md) before the new energies and were not changed.
Terms (grips A, B, C, correction, penalty) are defined in [README.md](README.md).

**Verdict by the rule: unclear, by a narrow margin.** Confirming a fault needs −10 or lower in both water types. TIP3P gives −23.2.
SPC/E gives −9.7, and its uncertainty reaches across the limit. "No fault found" needed above −5 in both, and neither water type gives that.

## Corrections (kcal/mol, PBE0)

| Water type | Compared | Used by the rule | Correction | From the three repeats | Each repeat | New shapes only |
|--|--|--|--|--|--|--|
| TIP3P | A against C | yes | −23.2 ± 2.7 | ± 1.8 | −19.9, −24.1, −26.1 | −22.2 ± 3.5 |
| SPC/E | A against B | yes | −9.7 ± 2.5 | ± 2.6 | −6.2, −14.8, −8.2 | −13.4 ± 2.6 |
| TIP3P | A against B | no | −13.3 ± 3.0 | ± 6.4 | −6.6, −26.0, −7.2 | −12.8 ± 3.4 |
| SPC/E | A against C | no | −25.8 ± 2.8 | ± 3.3 | −21.1, −32.1, −24.1 | −28.5 ± 2.9 |

Negative means DFT rates the crystal grip better than Model 3 does. ± is the standard error over shapes; the next column is the standard
error from the three repeats. The new shapes alone would pass −10 in both water types, but the rule was set for all shapes together.

## Model 3's penalty plus the correction

| Water type | Model 3's penalty | DFT estimate, A against B | DFT estimate, A against C |
|--|--|--|--|
| TIP3P | 17.6 ± 1.7 | about +4 ± 7 (too close to call) | about −6 ± 3 (A more stable) |
| SPC/E | 21.0 ± 1.2 | about +11 ± 3 (B more stable) | about −5 ± 4 (A probably more stable) |

Model 3's penalty is against all its preferred grips together, so these are rough. ± combines the penalty with the larger of the two uncertainties.

## What it says

- **Which grip is more stable:** the best estimates put B (one end acid, one oxygen) first, the crystal grip second, and C (middle acid, both oxygens) last. B over A is clear only in SPC/E.
- All 12 repeat-by-repeat corrections are negative: Model 3 rates the crystal grip too poorly every time. How much against B is not settled.
- Against C the correction is 20 to 32 kcal/mol in every repeat. Model 3 favours C too much, and C is 57% of the bound shapes in TIP3P (13% in SPC/E).
- So Model 3's ranking of the grips should not be trusted, although the fixed rule stops just short of "fault confirmed".

## Checks and limits

- All 142 energies converged. The first 36 shapes were picked again identically and their energies reused.
- Shapes of the same grip still scatter by 9 to 12 kcal/mol.
- The shapes come from Model 3 and are not relaxed with DFT, so the true error may be larger than the ± shown. More shapes would not fix that.
- One DFT method only. In the first check a second method agreed within 4 kcal/mol, which is more than the 0.3 by which SPC/E misses the limit.
- This gives no new binding energy. The zinc + citrate results do not change.

## Recommended next step (not started)

Do not start biochar with Model 3 as it is. Write a plan for correcting Model 3's zinc–oxygen rules from quantum chemistry only, never from
the measured binding energies, with acetate and citrate rerun as the tests. This changes the method, so it is the project owner's decision.

## Files

`summary_larger.json` (made by `../scripts/grip_compare_larger.py`), `shapes/`, `energies_pbe0/`.
