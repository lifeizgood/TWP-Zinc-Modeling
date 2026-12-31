# Zinc + benzoate and zinc + salicylate with Model 3, SPC/E water only. Targets and limits, fixed before running

Written 2026-12-30 (Pacific), before any zinc–benzoate or zinc–salicylate simulation. **Nothing in "Targets", "Limits" or "What is compared" changes after this commit.**

**These are the "before" results for Stage 2.** They use the original, unmodified Model 3. The targets and limits below were set before either result was seen. If Stage 2 produces a changed model, its results on these two molecules are compared with these.

**One run each, SPC/E only,** benzoate first, then salicylate. The project owner chose this beforehand. No TIP3P and no repeats, so these runs cannot show how much the answers depend on the water model or on chance.
A missed target does not stop the work and does not lead to tuning.

| Term | Meaning |
|--|--|
| ΔG | Binding energy, kcal/mol. More negative is tighter. 1.36 is a factor of ten in strength |
| log K | Measured binding strength; ΔG = −1.3642 × log K at 298.15 K |
| Benzoate | A carbon ring with one acid group, hydrogen off (charge 1−) |
| Salicylate | Benzoate with an OH group next to the acid group. Acid hydrogen off, OH hydrogen on (charge 1−) |
| Salt level | Moles of salt per litre in the measurement. "No salt" is the value extrapolated to zero, which is what the simulations describe |
| Gap | ΔG of one molecule minus ΔG of another. Gap error = computed gap minus measured gap |
| SPC/E, TIP3P | Two published sets of rules for how simulated water behaves |

## Form of each molecule at pH 6 to 6.5

From the measured hydrogen constants, no salt, 25 °C (NIST [1]): benzoate 4.20; salicylate 2.97 (acid) and 13.7 (OH).

| | pH 6.0 | pH 6.5 | Modelled as |
|--|--|--|--|
| Benzoate, charge 1− | 98.4% | 99.5% | charge 1− |
| Salicylate, charge 1−, OH hydrogen on | 99.9% | 100.0% | charge 1−, OH hydrogen on |

**Also when zinc is bound.** Zinc can push the OH hydrogen off, but NIST's constant for that (−6.5 at 0.1 M, 20 °C), with the target below, gives 1% of the zinc–salicylate pairs at pH 6 and 4% at pH 6.5. The OH stays on.
Effective strengths at these pH values differ from the targets by less than 0.01 kcal/mol, so no pH table is needed.

## Targets

| | Reaction | log K, no salt, 25 °C | ΔG | Measured at |
|--|--|--|--|--|
| **Benzoate** | Zn²⁺ + Ben⁻ ⇌ ZnBen⁺ | **1.33** | **−1.81** | 0.9 at 0.1 M salt, 25 °C [1], brought to no salt by us |
| **Salicylate** | Zn²⁺ + HSal⁻ ⇌ ZnHSal⁺ | **1.80** | **−2.46** | listed for no salt; original salt level not stated [2] |
| Phthalate, as before | Zn²⁺ + Pht²⁻ ⇌ ZnPht | 2.91 | −3.97 | no salt, 25 °C; now also read directly in [1] |

**Benzoate.**
- NIST's compilation gives 0.9 at 0.1 M (25 °C) and 0.74 at 0.5 M (30 °C). The Davies formula adds 0.43 to go from 0.1 M to no salt.
- Checks: NIST's own acetate values differ by 0.50 between those two salt levels, which would give 1.40. Benzoate then lies a little below acetate (1.57), as expected for a weaker base.
- `minteq.v4.dat` [2] lists **1.70** (ΔG −2.32) for no salt. We do not use it as the main target: it comes from an older data set, gives no conditions, and does not fit the 0.9 measured at 0.1 M. It is shown beside the result as a second value.
- Likely error of the target: about 0.4 log units, 0.5 kcal/mol.

**Salicylate. This target is weak.**
- `minteq.v4.dat` lists Zn²⁺ + Sal²⁻ + H⁺ ⇌ ZnHSal⁺ with log K 15.5, and H⁺ + Sal²⁻ ⇌ HSal⁻ with 13.7. The difference, 1.8, is for zinc joining the 1− form: the right total charge and number of hydrogens. That the hydrogen sits on the OH and zinc at the acid group is the natural reading, not something the database states.
- 13.7 is confirmed in NIST's data as the no-salt, 25 °C value. **15.5 is not:** the database credits it to NIST version 2, but version 8 [1] has no such zinc entry, and we could not find the original measurement.
- One direct measurement of this exact form exists: 3.1 at 0.1 M and 40 °C, by paper electrophoresis [3] (abstract only). With the same salt formula that is about 3.5, or −4.8 kcal/mol. The method seems to read high: the same kind of study gave 2.6 for phthalate where NIST has 2.2.
- In the other direction, magnesium and calcium hold the 1− salicylate slightly more weakly than benzoate. By that pattern zinc would be near 1.1, or −1.5.
- So the true value could lie anywhere from about −1.5 to −4.8. We use 1.80 because it is the only value listed for the right form, 25 °C and no salt. **Whether salicylate really holds zinc more tightly than benzoate is not settled by these measurements.**

## What is compared (SPC/E only)

| Gap | Measured |
|--|--|
| Benzoate minus phthalate | **+2.16** |
| Salicylate minus phthalate | **+1.51** |
| Salicylate minus benzoate | **−0.65** (uncertain in sign, see above) |

Model 3 values used: phthalate −7.4 (error −3.5, one run, still drifting). For context, not counted: acetate −3.7 (error −1.6), citrate −11.2 (error −2.2).

## Limits

Applied to each molecule separately:

| | Own error | Gap error against phthalate |
|--|--|--|
| Benzoate | **1.8 or less** | **4.5 or less** |
| Salicylate | **1.8 or less** | **4.5 or less** |

- Both in either direction. A molecule **passes this first check** if both are inside, which means "no big miss", not a validated model. It **fails** if either is outside.
- 1.8 follows the rule used for 4-methylpyridine: an error as large as the binding itself would let a model with no binding pass. We use benzoate's value for both, so both face the same bar. 4.5 is the gap limit used for every molecule so far.
- The salicylate–benzoate gap is reported but does not count, because the measured gap is smaller than its own uncertainty.
- **A known weakness, stated now.** Opposite charges that attract through water without ever touching would already give about −1.6 by our definition (closer than 8 Å). That is inside the limit for both. So the numbers alone cannot show that zinc is really held.
  The report therefore also gives the share of the bound state in which an acid oxygen touches zinc (closer than 2.6 Å), and ΔG counting only those shapes. If that share is under half, the write-up says so first, whatever the verdict. The measured values do not say how zinc is held, so this does not count.
- Uncertainty as before: the spread between citrate repeats in SPC/E (standard deviation 0.7), or the run's own block error if larger. If it reaches across a limit, that is said.
- Drift is reported from equal stretches of the run. If the second half alone would change a verdict, that is said.
- Sampling is reported with the measures of [Stage 1](../verification/README.md): trips between held and far (10 wanted) and overlap of neighbouring windows (0.03 wanted). These do not count as pass or fail.

After both runs, nothing more is started until the project owner says so.

## Settings: Model 3 as it is

- **Same as the earlier SPC/E runs:** zinc 12-6-4 parameters, GAFF version 1 with charges fitted to the HF/6-31G* potential of ten shapes taken from SPC/E water, box recipe, 298.15 K, 1 atm, 4 fs steps, 70 windows, 2 ns per window, window swaps every 2 ps, first 20% dropped, box limits, bound within 8 Å, analysis. The citrate code is imported unchanged. Nothing is fitted to binding data.
- **Different, and why:**
  - *Distance steered:* zinc to the acid carbon, because there is only one acid group. This is what the acetate runs used.
  - *Long-range attraction:* charges 2+ and 1−. The box has a net charge of 1+, balanced by a uniform background, as for acetate.
  - *Window positions:* the acid group is brought on while one water leaves, both steered together, as for 4-methylpyridine and catechol. Benzoate's side windows cover fewer waters. Salicylate's side windows also bring the OH oxygen onto and off zinc at four waters, so that this grip is tried even if Model 3 does not favour it. MBAR removes all steering.
  - *Computer:* Abhinav's Mac (M5 Max) instead of Maithili's MacBook Pro, graphics chip through OpenCL in single precision as before. Energies are checked against the processor and double precision.
- A short test (0.1 ns per window) comes first for each molecule to check steering and speed; it does not count. **Allowed changes after it:** only window positions, if neighbours do not swap. They would be written here.

1. NIST Standard Reference Database 46, version 8, [doi 10.18434/M32154](https://doi.org/10.18434/M32154) (SQL copy, made by an outside group; NIST does not vouch for the copy)
2. [minteq.v4.dat](https://github.com/usgs-coupled/phreeqc3/blob/master/database/minteq.v4.dat), entries `Zn(Benzoate)+`, `ZnH(Salicylate)+`, `H(Salicylate)-`
3. Singh and others, Z. Phys. Chem. (Leipzig) 264, 464 (1983), [abstract](https://www.osti.gov/etdeweb/biblio/5684398)

## After the short tests (targets, limits and comparison unchanged)

SPC/E, 0.1 ns per window. The tests' binding energies are not used.

**Benzoate,** written 2026-12-30, before its counted run:
- Every neighbouring pair on the main path swaps (12 to 66% of tries). One pair in the side branch swapped 2% of the time, near 4.5 waters. The first side windows there were stiffened and moved closer. Still 70 windows, and MBAR removes all steering.
- Setup checks pass: zinc's terms with the acid oxygens, carbons, hydrogens and water are identical to phthalate's, and those with salicylate's OH to citrate's alcohol. Atom types match those Amber's own tool assigns.
  The steering matches an independent calculation. Box volume −0.05% from expected, largest hole 0.37 nm.
- Speed is about 1,270 ns/day, so about 2.7 h per molecule.

**Salicylate,** written while benzoate was running, before the counted salicylate run and before any benzoate result:
- The main path swaps everywhere (10 to 74%). The side branch did not: four pairs swapped 0 to 2% where the second acid oxygen lands on zinc, and one pair never where the OH lands.
- The side branch now has 22 windows instead of 18, closer together at those two places. To stay at 70, the main path has 48 instead of 52, thinned only where neighbours swapped most. A short check of the side branch alone showed swaps along it except at the OH step, where the windows were moved once more.
  If that step still does not swap early in the counted run, the run is stopped and restarted with better positions, without looking at its binding energy, as was done for phthalate.
