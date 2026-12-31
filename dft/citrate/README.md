# Zinc + citrate (R1) with Model 3: results

Finished 2026-12-27 (Pacific) on Maithili's MacBook Pro. Target, limits and water types were fixed in [PLAN.md](PLAN.md) before any result, and were not changed.

**Conclusion: not good enough to move on to biochar (R2, R3) yet.** The average energies land 1.9 and 2.2 kcal/mol from the
measurement, but citrate holds zinc in a different way than in published crystals, and the repeats do not agree well enough.

**Reaction:** Zn²⁺ + Cit³⁻ ⇌ ZnCit⁻, 298.15 K, 1 M, no salt.

| Term | Meaning |
|--|--|
| ΔG | Binding energy (free energy). More negative is tighter. 1.36 kcal/mol is a factor of ten in strength |
| Repeat | The whole calculation done again from new random numbers and new starting shapes |
| ± | Standard error: how far the average would typically move if everything were done again |
| Salt level | Dissolved salt around the ions. It weakens binding, so measured values must be corrected to no salt before comparing |
| Grip | Which of citrate's oxygens touch zinc (closer than 2.6 Å). Citrate has three acid groups (one middle, two end) and one alcohol group |
| TIP3P, SPC/E | Two published sets of rules for how simulated water behaves |

## Result

| Water type | Computed ΔG | Main published value | Difference | Binding is | Within 2? | Within 3? |
|--|--|--|--|--|--|--|
| TIP3P | −10.9 ± 0.9 | −8.98 ± 0.5 | −1.9 | about 25 times too strong | pass, by 0.09; the uncertainty crosses the limit | pass |
| SPC/E | −11.2 ± 0.4 | −8.98 ± 0.5 | −2.2 | about 42 times too strong | fail; the uncertainty crosses the limit | pass |

kcal/mol. Each value is the mean of three repeats.

![Computed and published values](results/citrate_vs_published.png)

- **Inside the published range (−8.47 to −9.45 at no salt)?** No, neither. Both bind too strongly.
- **Is the miss bigger than the uncertainty?** Yes for both at one standard error (computed and published errors combined: 1.0 for TIP3P, 0.6 for SPC/E). With only three repeats, 95% confidence is much wider: about ± 4.0 for TIP3P and ± 1.7 for SPC/E. So the TIP3P miss is not certain, and neither is either pass at 3.

## Checks

**Do the repeats agree? Not well enough.**

| Water type | Repeat 1 | Repeat 2 | Repeat 3 | Spread | Second half of each run only |
|--|--|--|--|--|--|
| TIP3P | −9.3 | −12.5 | −10.9 | 3.2 | −9.4, −13.3, −11.8 |
| SPC/E | −12.0 | −10.6 | −11.0 | 1.4 | −13.0, −11.0, −11.1 |

- All six runs give stronger binding in their second half, by 0.1 to 1.0. They have not fully settled, and longer runs may move away from the target. The second halves average −11.5 and −11.7, which would fail the limit of 2 in both waters.
- Likely cause: the step where a water leaves zinc as citrate takes its place. Neighbouring windows there (28 and 29) swapped 0 to 6% of the time.

**Does the grip match published structures? No.**

| | Alcohol on zinc | Main grips | Distance to acid oxygens |
|--|--|--|--|
| Crystal, K₄[Zn(citrate)₂] ([paper](https://doi.org/10.1007/s10947-010-0056-5)) | yes, 2.135 Å | alcohol plus acid groups | 2.05 and 2.09 Å |
| TIP3P | under 0.01% of the time | both oxygens of the middle acid 57%, one end acid 43% | 2.11 to 2.13 Å |
| SPC/E | under 0.01% of the time | one end acid 84%, both oxygens of the middle acid 13% | 2.04 to 2.08 Å |

- The crystal grip (alcohol + middle acid + one end acid) was sampled in extra windows. Its distances are right (alcohol 2.15 Å, acids 2.05 Å), but the model puts it 15 to 23 kcal/mol above the grips it prefers. That number is rough, because those windows also swapped rarely, but every repeat gives a large penalty.
- The crystal holds two citrates per zinc and is not dissolved in water, so it is a guide, not proof of the 1:1 form in water. A penalty this large is still a warning that the energy may be close for the wrong reason.

**Does citrate bind more strongly than acetate? Yes, by about the right amount.**

| Water type | Acetate error | Citrate error | Citrate stronger than acetate by |
|--|--|--|--|
| TIP3P | −2.4 | −1.9 | 6.3 ± 1.0 |
| SPC/E | −1.6 | −2.2 | 7.5 ± 0.5 |
| Measured | | | 6.8 |

The errors are about the same size and direction, so they partly cancel when the two are compared.

**Numerical checks: pass.**
- Boxes: volume within 0.5% (TIP3P) and 0.15% (SPC/E) of expected, largest hole at any check 0.42 nm, no bubbles.
- Energies: 420 saved shapes per water type, processor and double precision against the graphics chip. Largest difference 0.026 kcal/mol; bound minus far under 0.001 on average, 0.005 in the worst window ([TIP3P](results/check_tip3p_energy_final.json), [SPC/E](results/check_spce_energy_final.json)).
- Changing the distance that counts as bound (6 to 9 Å) changes nothing, and changing the region that counts as free changes each repeat by at most 0.12.

## Limits of this result

- OPC was left out after we saw it fail for acetate, so this is weaker evidence than three waters would be.
- The acetate values this method gives also differ by more than 3 kcal/mol from a 2024 paper that used similar unfitted parameters. The cause is not known.

## Follow-up: quantum-chemistry check of the grip (2026-12-28)

Quantum chemistry was used to test whether the 15 to 23 kcal/mol penalty is a fault of the model. **The answer is "unclear" by the rule
fixed beforehand, but close to the limit for a fault.** With 142 shapes, it makes the crystal grip 23 kcal/mol better in TIP3P and 9.7 in SPC/E;
the rule needed 10 in both. The model also favours the middle acid held by both oxygens too much. The energies above do not change, and the
conclusion stays the same: not ready for biochar. Details and the recommended next step:
[grip_check/README_LARGER.md](grip_check/README_LARGER.md). R2 and R3 wait for the project owner's decision.

A test of whether adjusting four zinc–oxygen numbers could fix this [failed](correction/README.md).

A ready-made machine-learned model, MACE-POLAR-1, [ranks the grips within our limit but is far too slow on this Mac](mace_test/README.md) for full simulations.

## Files

- `results/{tip3p,spce}_{1,2,3}.json`: each repeat. `summary.json`, `structure.json`: combined results and grips.
- `scripts/run_citrate.sh` runs everything, `citrate_compare.py` makes the table and chart, `citrate_structure.py` the grips.
