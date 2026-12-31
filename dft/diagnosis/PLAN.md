# Stage 2: where does Model 3 go wrong? Quantum-chemistry diagnosis

Written 2026-12-30 (Pacific), before any energy below was calculated. **The states, shapes, methods and rule do not change after this commit.**

**Question.** Does Model 3 give the wrong energy when a nitrogen or oxygen takes a water's place on zinc?

| Term | Meaning |
|--|--|
| DFT | Quantum chemistry: the energy is calculated from the electrons |
| Contact | The molecule touches zinc (closer than 2.6 Å) |
| Water-mediated | Zinc keeps six waters; the molecule sits just behind them |
| Far | Zinc and the molecule are 11 to 14 Å apart |
| Correction | Average of (DFT − Model 3) over contact shapes, minus the same average over far shapes, kcal/mol. To first order, this is how much the binding energy would change if DFT replaced Model 3. Negative: DFT holds zinc more tightly |
| ± | Standard error, treating each saved time as one independent value |

## Known beforehand

- Compared with measurement, Model 3 holds acetate, citrate and phthalate 1.6 to 3.5 too tightly, and catechol 2.7 too weakly. Its nitrogen does not hold zinc: +6.5 against −1.9.
- A published study found default settings of this kind too weak for imidazole. Earlier citrate checks: DFT minus Model 3 scatters by 4 to 16 kcal/mol from shape to shape, and [four adjusted zinc–oxygen numbers did not fix citrate's grips](../citrate/correction/README.md).
- **Measured binding energies are not used by the rule below.**

## Shapes

- 4-Methylpyridine, catechol 2−, phthalate 2− and, as a simple control, acetate. All from the finished SPC/E runs. No new simulation.
- **24 per state and molecule, 284 in total** (only 20 saved shapes of far acetate exist): contact, water-mediated, far. Spread evenly over the saved times after the first 20% (seven times; more for acetate) and over the windows of that state, in a fixed order. Nothing is chosen by energy.
- Zinc always has six neighbours: contact shapes with six minus the touching atoms as waters; water-mediated (nearest binding atom 3.4 to 5.5 Å) and far shapes with six waters.
- Contact means the form Model 3 itself prefers among touching shapes: nitrogen on zinc; both oxygens for catechol; one oxygen for phthalate and acetate.
- **Same atoms in every state of a molecule:** zinc, the molecule and 10 waters: the 6 nearest zinc and then the 4 nearest the molecule's binding atoms. All other waters are fixed point charges, the same in DFT and Model 3. Energies are therefore compared at equal composition and charge.

## Calculations

| Set | Method | Shapes |
|--|--|--|
| Main | PBE0-D3(BJ)/def2-TZVP, as in the citrate checks | all 284 |
| Other DFT method | ωB97M-V/def2-TZVP | 8 per state and molecule, 96 |
| Larger cluster | PBE0, 18 waters (6 + 12) | the same 96 |
| Distance curves | PBE0 and Model 3, one molecule or water pulled off a zinc with five waters, no surroundings | about 8 distances for each of 5 molecules |

The curves show at which distance the error appears. They are not part of the rule.

## Rule, for each molecule

- **Force-field error found:** the correction is 4 kcal/mol or more in size and at least 3 times its ±, and the other DFT method and the larger cluster each give the same sign and at least 2 kcal/mol, each on its own 16 shapes (8 contact, 8 far).
- **Agreement:** the correction is under 2 in size, or under 4 with both checks also under 4 and its ± under 1.5.
- **Inconclusive:** anything else. More shapes are then added once if the ± is the reason.

**Systematic error, Stage 3 justified:** found for 4-methylpyridine (zinc–nitrogen) or for catechol (zinc–phenolate). A correction shared by all four molecules would point to zinc–water instead, and that is said.

## Limits

- The shapes are Model 3's and are not relaxed with DFT, so the correction is first order. If DFT minus Model 3 varies widely, the true change in binding can differ by more than the ±. The second-order term, half the difference in variance divided by RT, is reported as a warning.
- Waters outside the cluster are fixed charges and cannot respond. The larger cluster tests this.
- A correction is not a binding energy and is not presented as one.

## Time

Earlier citrate shapes of 37 atoms took about 45 s each with three running together. Estimate: 4 to 5 h for the main set, 3 h for the other method, 4 h for the larger clusters, under 1 h for the curves. **About 12 hours.**
