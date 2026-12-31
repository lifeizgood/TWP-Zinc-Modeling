# Grip check: result

> **Newer result:** [README_LARGER.md](README_LARGER.md) repeats this with 4 times as many shapes and replaces the numbers below.

Finished 2026-12-28 (Pacific). Question, shapes and rule were fixed in [PLAN.md](PLAN.md) before any comparison and were not changed.

**Verdict by the rule: unclear.** The two water types give opposite answers, so this check neither confirms nor clears a fault in how
Model 3 treats the crystal grip. It does not show which grip is more stable in water.

| Term | Meaning |
|--|--|
| Grip | Which of citrate's oxygens hold zinc |
| Grip A | Crystal grip: alcohol, middle acid and one end acid on zinc |
| Grip B | One end acid on zinc, by one oxygen. Preferred in SPC/E |
| Grip C | Middle acid on zinc, by both oxygens. Preferred in TIP3P |
| Penalty | How much less stable grip A is than the grips the model prefers |
| Correction | How much quantum chemistry (DFT) changes A's energy relative to B or C, compared with Model 3. Negative helps the crystal grip |
| PBE0, ωB97M-V | Two different DFT methods, used to check each other |
| ± | Standard error over shapes |

## Corrections (kcal/mol, 6 shapes per grip and water type)

| Water type | Against | Used by the rule | PBE0 | ωB97M-V |
|--|--|--|--|--|
| TIP3P | C, its preferred grip | yes | −25.9 ± 2.8 | −24.2 ± 3.0 |
| SPC/E | B, its preferred grip | yes | +1.3 ± 5.6 | +2.6 ± 5.7 |
| TIP3P | B | no | −14.6 ± 6.7 | −14.1 ± 6.9 |
| SPC/E | C | no | −17.9 ± 6.7 | −14.2 ± 6.8 |

The rule needs −10 or lower in all four of the "yes" values to confirm a fault, and above −5 in all four to find none. TIP3P gives the
first and SPC/E the second. The SPC/E uncertainty reaches past −5 at two standard errors.

## Model 3's penalty plus the correction

| Water type | Model 3's penalty | DFT estimate, A against C | DFT estimate, A against B |
|--|--|--|--|
| TIP3P | 17.6 ± 1.7 | about −7 (A more stable) | about +3, uncertainty about 7 (too close to call) |
| SPC/E | 21.0 ± 1.2 | about +4, uncertainty about 7 (too close to call) | about +23 (B more stable) |

Averages of the two methods. Model 3's penalty is against all its preferred grips together, so these are rough.

- The crystal grip is not shown to beat grip B in either water type.
- **Seen afterwards, not part of the rule:** both methods in both water types make C less stable relative to B than Model 3 does, by 10 to 11
  (± 7) in TIP3P and 17 to 19 (± 6) in SPC/E. Model 3 may favour the middle acid held by both oxygens too much. This is a lead, not a finding.

## Checks

- All 75 DFT energies converged.
- The two DFT methods agree within 4 kcal/mol on every correction, so the choice of DFT method is not the problem.
- A larger basis (finer description of the electrons), tried on one shape per grip, changes the correction by less than 1 kcal/mol.
- **Shapes of the same grip differ a lot:** the DFT minus Model 3 difference scatters by 4 to 16 kcal/mol. This is the main source of uncertainty.

## Limits

- The shapes come from Model 3 and were not relaxed with DFT. With scatter this large, the first-order estimate can be off by more than the ± shown.
- Water beyond the nearest six is fixed point charges.
- This check gives no new binding energy. The zinc + citrate results do not change.

## Next step: done

The same check was repeated with 4 times as many shapes: [README_LARGER.md](README_LARGER.md).

## Files

- `shapes/*.npz`: the shapes; this check used those numbered 1 and 2. The `.xyz` files there are from an abandoned first attempt and are not used.
- `energies_*/`: DFT energies (PBE0 also holds the later ones). `summary.json`: corrections and verdict.
- `../scripts/grip_shapes.py`, `grip_dft.py`, `grip_compare.py`: the three steps.
