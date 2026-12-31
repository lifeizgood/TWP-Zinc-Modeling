# Stage 2 result: does Model 3 give the wrong energies?

Finished 2026-12-30 (Pacific). States, methods and rule were fixed in [PLAN.md](PLAN.md) before any energy, and one extra round in [PLAN_MORE_SHAPES.md](PLAN_MORE_SHAPES.md) before its energies. No simulation was run and Model 3 was not changed.

**Conclusion.** Model 3 holds the 4-methylpyridine nitrogen too weakly on zinc and phthalate too tightly, compared with quantum chemistry (DFT). For catechol and acetate the result is inconclusive. An error for 4-methylpyridine is enough to go on to [Stage 3](../improved_model/PLAN.md), for the zinc–nitrogen term only.

**Correction** = average of (DFT − Model 3) with the molecule touching zinc, minus the same average with it far away. kcal/mol; negative means DFT holds zinc more tightly. It is not a binding energy.

| Molecule | Main set (shapes: contact, far) | Larger cluster | Other DFT method | Verdict by the rule |
|--|--|--|--|--|
| 4-Methylpyridine | **−5.2 ± 1.0** (48, 33) | −4.3 ± 1.7 | −3.5 ± 3.3 | **Force-field error found** |
| Phthalate 2− | **+11.5 ± 1.6** (24, 24) | +10.7 ± 3.5 | +11.2 ± 3.2 | **Force-field error found** |
| Catechol 2− | +2.7 ± 2.0 (48, 28) | +6.0 ± 2.1 | +6.1 ± 4.2 | Inconclusive |
| Acetate | +5.1 ± 1.4 (24, 20) | +2.3 ± 1.6 | +1.3 ± 3.7 | Inconclusive |

- **Rule for an error:** main at least 4 and 3 times its ±; both checks the same sign and at least 2. ± is the standard error over saved times.
- One of the 629 energies (catechol, far, larger cluster) was still running when this was written. It cannot change catechol's verdict: the main set, which is complete, is under 4, and the other DFT method is above 4.

## First round and extra round

| Molecule | First round: main / larger cluster / other DFT | Verdict then |
|--|--|--|
| 4-Methylpyridine | −6.3 ± 1.5 / −1.4 ± 3.8 / −3.5 ± 3.3 | Inconclusive |
| Catechol 2− | +2.9 ± 2.0 / +9.8 ± 5.3 / +6.1 ± 4.2 | Inconclusive |
| Phthalate 2− | +11.5 ± 1.6 / +10.7 ± 3.5 / +11.2 ± 3.2 | Error found |
| Acetate | +5.1 ± 1.4 / −2.3 ± 2.9 / +1.3 ± 3.7 | Inconclusive |

**4-Methylpyridine passed only after the extra round.** That round was allowed beforehand, once, and planned after the first result was seen. Its larger-cluster check then moved from −1.4 to −4.3. No third round is run.

## How far it can be trusted

- **The DFT method matters little.** On the same shapes the two methods differ by 0.1 to 0.9 kcal/mol.
- **The cluster size matters more:** 0.3 to 4.5 kcal/mol on the first eight shapes.
- **The error varies a lot from shape to shape** (scatter 4 to 8 kcal/mol). The correction is therefore first order only. The second-order terms are large and uncertain (+7 for 4-methylpyridine, +10 for phthalate, −29 to +26 for the others), so the true change in binding could differ by several kcal/mol.
- Shapes are Model 3's own and were not relaxed with DFT. Outer waters are fixed charges.

## What it says about the measured misses (looked at afterwards, not part of the rule)

- **The two errors found point the same way as the misses:** 4-methylpyridine too weak, phthalate too tight.
- **Catechol does not fit that pattern.** Model 3 binds it 2.7 too weakly, but DFT gives no sign that Model 3 holds it too weakly. If anything it points the other way. Its miss remains unexplained: sampling (no complete trips between bound and far) and the high-pH reference are possible causes, not tested here.
- **It is not one shared zinc–water error,** because the corrections have different signs.

## Distance curves

One molecule or water pulled off a zinc with five waters, no surroundings. Depth relative to 4.5 Å, kcal/mol:

| | Model 3 | DFT |
|--|--|--|
| Water | −36.4 | −22.2 |
| 4-Methylpyridine | −38.9 | −42.6 |
| Acetate | −98.8 | −82.2 |
| Phthalate 2− | −140.7 | −119.0 |

Without surroundings, a nitrogen in place of a water gains about 20 in DFT and 2.5 in Model 3. In solution the difference shrinks to the correction above. Catechol is left out: at 4.5 Å its DFT reference state is unreliable.

## Files

`summary.json` (final), `summary_first_round.json`, `shapes/`, `energies_pbe0/`, `energies_wb97m-v/`, `curves/`. Run `scripts/diag_compare.py` to repeat the table.
