# Zinc + catechol with Model 3: first check, SPC/E water only. Target and limits, fixed before running

Written 2026-12-29 (Pacific), before any zinc–catechol simulation. **Nothing in "Measured value", "Limits", "Strength at pH 6 and 6.5" or "What is compared" changes after this commit.**

**SPC/E only, one run.** The project owner chose this before any catechol result existed. No TIP3P, no repeats, no other molecule. It follows that this check cannot show how much the answer
depends on the water model or on chance: TIP3P and SPC/E differed by 1.0 for phthalate, and single citrate runs in SPC/E differed by up to 1.4.

**Why.** Catechol, a carbon ring with two neighbouring OH groups, stands in for the phenol groups of biochar. Phthalate already stands in for the acid groups.

**Reaction:** Zn²⁺ + Cat²⁻ ⇌ ZnCat, 298.15 K, 1 M standard state, no salt. Cat²⁻ is catechol with both hydrogens off.

| Term | Meaning |
|--|--|
| ΔG | Binding energy, kcal/mol. More negative is tighter. 1.36 is a factor of ten in strength |
| log K | Measured binding strength; ΔG = −1.3642 × log K at 298.15 K |
| Gap | ΔG of catechol minus ΔG of the other molecule. Negative means catechol holds zinc more tightly |
| Gap error | Computed gap minus measured gap |
| Grip | Which oxygens touch zinc (closer than 2.6 Å) |
| Effective strength | Strength at a given pH, after paying for the hydrogens that must come off first |
| SPC/E, TIP3P | Two published sets of rules for how simulated water behaves |

## Measured value: log K 9.904, ΔG −13.51

**13.06 is not a zinc value.** Both papers were read at the source. In Table 1 of the 1994 paper [1] the columns p, q, r, s count zinc, catechol, amino acid and hydrogen. The catechol rows are:

| zinc, catechol, amino acid, hydrogen | log value | What it is |
|--|--|--|
| 0, 1, 0, 1 | **13.061** | catechol taking its first hydrogen: no zinc in it |
| 0, 1, 0, 2 | 22.006 | catechol taking both hydrogens |
| 1, 1, 0, 0 | **9.702** | zinc + catechol, the value we need, at 0.2 M salt |

So the two papers differ by about 1 log unit, not 3 to 4:

| | Northover 2021 [2] | 1994 paper [1] |
|--|--|--|
| Zinc + catechol, log K | 8.89 at 0.15 M, 8.57 at 0.30 M, **9.904 with no salt** | 9.702 at 0.2 M (about 10.8 with no salt, using the salt formula of [2] without its small fitted term) |
| Both hydrogens, log | 21.14 at 0.15 M, 21.06 at 0.30 M, 21.874 with no salt | 22.006 at 0.2 M |
| Zinc pushing both hydrogens off (first row minus second) | −12.25 at 0.15 M, −12.49 at 0.30 M | −12.30 at 0.2 M |

The last row is what a titration sees most directly near pH 6 to 7, and there the papers agree within about 0.1. Their disagreement is in the cost of the hydrogens. The 1994 titration of
catechol stopped at pH 9.5, too low to fix a hydrogen that comes off near pH 12 to 13.

**We use 9.904** because it is given for no salt, like our other targets; it rests on five salt levels; and its hydrogen costs come from the same work. The 1994 value is shown beside it as a second value (−14.7).
Applying the paper's salt formula ourselves to each of its five values gives 9.8 to 10.0.
Weak points: the no-salt value is extrapolated, the paper's own single-salt estimates of it run from 9.05 to 9.97, and the 1994 value sits about 0.9 higher. The target could be off by about 1 log unit, or 1.2 kcal/mol.

## What is compared (SPC/E only)

| | Measured ΔG | Model 3, SPC/E | Model 3 error |
|--|--|--|--|
| Catechol | **−13.51** | this run | this run |
| Citrate | −8.98 | −11.2 ± 0.4, three repeats | −2.2 |
| Phthalate | −3.97 | −7.4, one run, still drifting | −3.5 |
| Acetate | | | −1.6 |

- **Measured gap, catechol minus phthalate: −9.54.**
- **Measured gap, catechol minus citrate: −4.53.** With the database citrate value (−8.47) it is −5.04, reported beside it.

## Limits

The same limit as for phthalate, 4.5 kcal/mol, applied to three numbers: catechol's own error, the gap error against phthalate, and the gap error against citrate.

- **Passes this first check:** all three are 4.5 or less, in either direction. This means "no big miss". It does not mean the model is validated, because it is one run in one water type.
- **Fails:** any of the three is larger than 4.5. For citrate, an error of that size could wipe out the measured difference.
- The gap uncertainty combines the spread between citrate repeats in SPC/E (standard deviation 0.7, or this run's own block error if larger) for each single run. If it reaches across a limit, that is said.
- Drift is reported from four equal stretches of the run. If the second half alone would change the verdict, that is said beside the verdict.

After this check, nothing more is run until the project owner says so.

## Strength at pH 6 and 6.5

Near these pH values catechol still carries both hydrogens, and they must come off before zinc can sit between the two oxygens. With the measured no-salt hydrogen constants of [2] (12.489 for one, 21.874 for both):

log K(effective) = log K − log(1 + 10^(12.489 − pH) + 10^(21.874 − 2 pH))

| pH | Cost, log units | Cost, kcal/mol | Measured effective log K | Effective ΔG |
|--|--|--|--|--|
| 6.0 | 9.87 | 13.47 | 0.03 | −0.04 |
| 6.5 | 8.88 | 12.11 | 1.03 | −1.40 |

The same subtraction is applied to the computed ΔG. Any error in the computed ΔG carries over in full, so a model that binds 2 too strongly will make catechol look about 30 times stronger at pH 6 than it is. The measured row is the better
guide to real strength. With the 1994 set, at 0.2 M salt, the effective log K would be −0.30 and 0.69. This leaves out complexes that keep one hydrogen and zinc binding hydroxide; neither paper needed a one-hydrogen complex.

## Settings: Model 3 as it is

- **Same as phthalate:** zinc 12-6-4 parameters, GAFF version 1 with charges fitted to the HF/6-31G* potential of ten shapes taken from water, box recipe, 298.15 K, 1 atm, 4 fs steps, 70 windows, 2 ns per window,
  window swaps every 2 ps, first 20% dropped, box limits, bound within 8 Å, analysis. The citrate code is imported unchanged. Nothing is fitted to binding data.
- **Different because the molecule is different:** distance is from zinc to the midpoint of the two ring carbons that carry oxygen. The 13 side windows steer the farther of the two oxygens onto and off zinc at four waters, with the
  spacing citrate used for its alcohol oxygen, so holding zinc with one oxygen or with both is tried.
- **Atom types:** oxygens `o`, ring carbons `ca`. The automatic tool treats this ion as a quinone, with two C=O double bonds and alternating single and double bonds in the ring. That is the wrong molecule, so the ring is kept
  aromatic, as in phthalate. All bond and angle terms come straight from GAFF. GAFF's C–O bond here is short (1.24 Å), a known weakness that is left as it is.
- **Ten shapes from SPC/E water.** Phthalate's came from TIP3P. SPC/E is used so that nothing at all runs in TIP3P; the ring is stiff, so this should matter little.
- A short test (0.1 ns per window) comes first to check steering and speed; it does not count. **Allowed changes after it:** only window positions, if neighbours do not swap. They would be written here.

## Time

About 3.5 h for the run at phthalate's speed, plus setup, test and checks.

1. Vaidyan and Bhattacharya, Indian J. Chem. 33A, 1003 (1994), Table 1: [PDF](https://nopr.niscpr.res.in/bitstream/123456789/41149/1/IJCA%2033A(11)%201003-1007.pdf)
2. Northover and others, Sci. Rep. 11, 16704 (2021), Table 1 and supplement Tables S2 and S4: [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8373983/)

## Changes after the short test (measured value, limits and comparison unchanged)

Made 2026-12-29, 1:10 PM Pacific, before the counted run. SPC/E, 0.1 ns per window. Neither test's binding energy was used; the first was meaningless because its windows were not connected.

- **The first short test had gaps.** With phthalate's window positions, two pairs never swapped, one of them where the sixth water leaves zinc. Also, on the way from one oxygen to two, zinc slid onto the flat face of the ring in several windows
  and stayed there. That spot lies about 9 kcal/mol above the two-oxygen grip at four waters (rough, from the test), so it hardly counts in the answer, but it blocked the path.
- **Windows moved, still 70, same form of steering.** Twenty windows now bring the second oxygen on while one water leaves, both steered together. More and stiffer windows sit where the sixth water leaves.
  Ten side windows cover fewer than four waters, in place of the 13 that followed the second oxygen alone. MBAR removes all steering, so this does not favour a result.
- **Second short test:** every pair on the main path swaps (6 to 84% of tries), and the path runs from both oxygens, to one, to none. One pair in the side branch, near 2.7 waters, still did not swap; one of its windows was made stiffer.
  Those shapes were more than 15 kcal/mol above the best ones in the first test, so they do not affect the answer.
- **Checks:** zinc–oxygen terms are identical to phthalate's, the steering distances match an independent calculation, box volume −0.13% from expected, largest hole 0.37 nm.
