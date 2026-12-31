# Stage 2: more shapes, added once

Written 2026-12-30, 6 PM Pacific, **after** the first round was seen and **before** any energy below was calculated. [PLAN.md](PLAN.md) allows this once, when a result is inconclusive because of its ±. The rule, states and methods stay as they are.

**First round** (`summary_first_round.json`; correction = DFT − Model 3, contact minus far, kcal/mol):

| Molecule | Main | Larger cluster | Other DFT method | Rule |
|--|--|--|--|--|
| 4-Methylpyridine | −6.3 ± 1.5 | −1.4 ± 3.8 | −3.5 ± 3.3 | Inconclusive: larger cluster under 2 |
| Catechol 2− | +2.9 ± 2.0 | +9.8 ± 5.3 | +6.1 ± 4.2 | Inconclusive: main under 4 |
| Phthalate 2− | +11.5 ± 1.6 | +10.7 ± 3.5 | +11.2 ± 3.2 | Force-field error found |
| Acetate | +5.1 ± 1.4 | −2.3 ± 2.9 | +1.3 ± 3.7 | Inconclusive: checks disagree in sign |

The checks used 8 shapes per state, so their ± is as large as the effect. On the same shapes, the two DFT methods differ by under 1 kcal/mol, so the DFT method is not the problem.

**Added:**

- 4-Methylpyridine and catechol, contact and far: main set from 24 to 48 contact shapes, and to all far shapes that were saved: 33 for 4-methylpyridine, 28 for catechol (61 new). They continue the same fixed order.
- 4-Methylpyridine, catechol and acetate, contact and far: larger cluster on all of the first 24 shapes, or 20 for far acetate (92 new).
- The other DFT method is not extended.

**Then:** the same rule is applied to all shapes together. No third round. If neither 4-methylpyridine nor catechol passes, Stage 3 (changing the force field) is not started for them, and the sampling is examined instead.

**Time:** about 5 hours.
