# Zinc + phthalate with Model 3: first check. Target and limits, fixed before running

Written 2026-12-28 (Pacific), before any zinc–phthalate simulation. **Nothing in "Target", "Limits" or "What is compared" changes after this commit.**

**Why.** The study asks which partner holds zinc most tightly: water, citrate or biochar. Phthalate, a small molecule with two acid groups side by
side on a carbon ring, stands in for a biochar acid site. Model 3 is used as it is, with its known errors beside every result. This first check is only meant to catch a big miss.

**Reaction:** Zn²⁺ + Pht²⁻ ⇌ ZnPht, 298.15 K, 1 M standard state, no salt. Pht²⁻ is phthalate with both acid groups charged.

| Term | Meaning |
|--|--|
| ΔG | Binding energy, kcal/mol. More negative is tighter. 1.36 is a factor of ten in strength |
| log K | Measured binding strength; ΔG = −1.3642 × log K at 298.15 K |
| Gap | ΔG of citrate minus ΔG of phthalate. Negative means citrate holds zinc more tightly |
| Gap error | Computed gap minus measured gap |
| Grip | Which oxygens touch zinc (closer than 2.6 Å) |
| TIP3P, SPC/E | Two published sets of rules for how simulated water behaves |

## Target

| | log K, no salt | ΔG | Source |
|--|--|--|--|
| Phthalate | 2.91 | **−3.97** | `minteq.v4.dat`, which names NIST 46.2 as its source [1] |
| Citrate, main | 6.583 | **−8.98** | Northover 2022, the target already fixed for R1 [2] |
| Citrate, second | 6.21 | −8.47 | the same database as phthalate [1] |

- **Measured gap: −5.01** (main). With the database citrate value it is −4.50, reported beside it.
- The database is for 25 °C and zero salt by convention; this entry's own temperature and salt line is blank.
- **This is one compiled value, not two independent measurements.** The original paper was not found. A search extract of an electrophoresis study gives about 2.6 at 40 °C and salt 0.1 M; brought to
  25 °C and no salt with our usual formulas that is about 3.35, or −4.6 kcal/mol. We could not open that paper, so it is not used, but it suggests the target could be off by about 0.6.

## What is compared

- One phthalate run per water type, against the mean of the three citrate repeats already finished: −10.9 ± 0.9 (TIP3P) and −11.2 ± 0.4 (SPC/E).
- Main result: the gap and its error in each water type. Beside it: phthalate's own error, and Model 3's known errors
  (acetate −2.4 and −1.6, citrate −1.9 and −2.2 for TIP3P and SPC/E; minus means too strong).

## Limits

- **Stop:** the gap error is larger than 4.5 kcal/mol, in either direction, in either water type (against the main measured gap). An error that size could wipe out the measured difference.
  Then the recommendation is to answer the question from measured values, not to start another correction.
- **No big miss:** 4.5 or less in both. **This is not a pass.** Single citrate runs differed by up to 3.2, so one run cannot show more.
- **For the full set later, only if the owner approves it:** three repeats, gap error 2 or less in both water types, and both water types agree on which partner is stronger.
- If the uncertainty reaches across a limit, that is said. The uncertainty of a single run is taken as the spread seen between citrate repeats
  (1.6 for TIP3P, 0.7 for SPC/E, standard deviations), because the error estimated inside one run is too small.

After this check, nothing more is run until the project owner says so.

## Settings: Model 3 as it is

- **Same as citrate:** zinc 12-6-4 parameters, GAFF version 1 with charges fitted to the HF/6-31G* potential of ten shapes taken from water, water models, box recipe, 298.15 K, 1 atm,
  4 fs steps, 2 ns per window, window swaps every 2 ps, first 20% dropped, box limits. The code is the citrate code, imported unchanged. Nothing is fitted to binding data.
- **Different because the molecule is different:** the distance steered is from zinc to the midpoint of the two acid carbons (citrate: its middle carbon), and everything
  within 8 Å counts as bound, as for citrate. Citrate's 13 extra windows for the alcohol are replaced by 13 that bring the second acid group onto and off zinc at four waters,
  so that holding zinc with one acid group or with both is tried. MBAR removes all steering. The remaining long-range attraction uses charges 2+ and 2−.
- **Order:** TIP3P, then SPC/E. A short test (0.1 ns per window) comes first to check the steering and the speed; it does not count.
- **Allowed changes after the short test:** only window positions, if neighbours do not swap. They would be written here.

## Time

About 3.1 h per run at citrate's speed (1,080 ns/day, 70 windows), plus setup and checks: 6 to 8 h. To be updated after the short test.

## Changes after the short test (target, limits and comparison unchanged)

Made 2026-12-28, 11:30 Pacific, before the counted runs. TIP3P, 0.1 ns per window.

- **Two of 69 neighbouring pairs never swapped:** where the sixth water leaves zinc, and where the second acid group lands on zinc. Two windows on the main path and seven on the side branch were moved or
  stiffened there. Still 70 windows. MBAR removes all steering, so this does not favour a result. If those pairs still do not swap early in the TIP3P run, it is stopped and
  started again with better positions, without looking at its binding energy.
- **That happened once.** The first TIP3P run was stopped at 0.15 ns per window (11:55 Pacific): the water step now swapped, but two pairs of the side branch swapped 0 to 1% of the time.
  The 13 side-branch windows were spaced again. Its binding energy was not calculated. One pair at two to three waters on zinc (windows 4 and 5) also did not swap; it was left as in citrate,
  because the short test put those shapes more than 30 kcal/mol above the best ones.
- **What the test showed:** ΔG −2.8, which is far too short to count and is not used. Box volume 0.40% below expected, largest hole 0.38 nm. Graphics chip against processor and double precision: `results/check_tip3p_energy_test.json`.
- **Time:** 1,000 ns/day, so about 3.5 h per water type, 7 h in total.

1. [minteq.v4.dat](https://github.com/usgs-coupled/phreeqc3/blob/master/database/minteq.v4.dat)
2. [`../citrate/PLAN.md`](../citrate/PLAN.md)
