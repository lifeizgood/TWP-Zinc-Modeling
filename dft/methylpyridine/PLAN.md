# Zinc + 4-methylpyridine with Model 3: first check, SPC/E water only. Target and limits, fixed before running

Written 2026-12-29 (Pacific), before any zinc–4-methylpyridine simulation. **Nothing in "Target", "Limits", "Strength at pH 6 and 6.5" or "What is compared" changes after this commit.**

**SPC/E only, one run.** The project owner chose this before any 4-methylpyridine result existed. No TIP3P and no repeats, so this check cannot show how much the answer depends on the water model or on chance.

**Why.** 4-Methylpyridine, a six-membered ring with one nitrogen and a methyl group opposite it, stands in for the ring nitrogens of biochar. It is modelled neutral, with no hydrogen on the nitrogen: that is the form that can hold zinc.

**Reaction:** Zn²⁺ + L ⇌ ZnL²⁺, 298.15 K, 1 M standard state, no salt. L is neutral 4-methylpyridine (also called 4-picoline).

| Term | Meaning |
|--|--|
| ΔG | Binding energy, kcal/mol. More negative is tighter. 1.36 is a factor of ten in strength |
| log K | Measured binding strength; ΔG = −1.3642 × log K at 298.15 K |
| Gap | ΔG of 4-methylpyridine minus ΔG of the other molecule. Positive means 4-methylpyridine holds zinc more weakly |
| Gap error | Computed gap minus measured gap |
| Effective strength | Strength at a given pH, after allowing for the share of the molecule that has picked up a hydrogen |
| SPC/E, TIP3P | Two published sets of rules for how simulated water behaves |

## Target: log K 1.40, ΔG −1.91

Read in `minteq.v4.dat` [1], which names NIST 46.2 as its source: Zn²⁺ + 4-picoline, log K 1.40; hydrogen + 4-picoline, log K 6.03.

- The database is for 25 °C and zero salt by convention. This entry's own temperature and salt line is blank. Salt should matter little, because the molecule is neutral and the total charge does not change.
- **One compiled value, not two independent measurements.** A search did not turn up the original paper. The same database gives 1.00 for the near-twin 3-methylpyridine, so an error of a few tenths of a log unit (about 0.5 kcal/mol) would not be surprising.

## What is compared (SPC/E only)

| | Measured ΔG | Model 3, SPC/E | Model 3 error | Measured gap to 4-methylpyridine |
|--|--|--|--|--|
| 4-Methylpyridine | **−1.91** | this run | this run | |
| Phthalate | −3.97 | −7.4, one run, drifting | −3.5 | **+2.06** |
| Citrate | −8.98 | −11.2 ± 0.4, three repeats | −2.2 | **+7.07** (+6.56 with the database citrate value) |
| Catechol, both hydrogens off | −13.51 | −10.8, one run, failed | +2.7 | **+11.60** |

## Limits

- **Own error: 1.9 or less, in either direction.** The 4.5 used for phthalate and catechol would be meaningless here: the whole binding energy is only 1.9, so a model with no binding at all would pass. An error above 1.9 means either no binding, or binding more than 25 times too strong.
- **Gap errors against phthalate and citrate: 4.5 or less,** as before.
- **Passes this first check** if all three are inside. That means "no big miss", not a validated model. **Fails** if any is outside.
- The gap to catechol is reported but does not count, because catechol already failed: a miss there could be catechol's.
- **If it fails, the measured value is used instead.** The model is not tuned.
- Uncertainty as before: the spread between citrate repeats in SPC/E (standard deviation 0.7), or this run's own block error if larger. If it reaches across a limit, that is said.
- Drift is reported from equal stretches of the run. If the second half alone would change the verdict, that is said.

After this check, nothing more is run until the project owner says so.

## Strength at pH 6 and 6.5

The hydrogen sits on the same nitrogen that holds zinc, so the share carrying a hydrogen cannot bind. With the measured constant 6.03:

log K(effective) = log K − log(1 + 10^(6.03 − pH))

| pH | Share with a hydrogen | Cost, log units | Cost, kcal/mol | Measured effective log K | Effective ΔG |
|--|--|--|--|--|--|
| 6.0 | 52% | 0.32 | 0.43 | 1.08 | −1.48 |
| 6.5 | 25% | 0.13 | 0.17 | 1.27 | −1.74 |

The same subtraction is applied to the computed ΔG. Zinc binding hydroxide is left out.

## Settings: Model 3 as it is

- **Same as phthalate and catechol:** zinc 12-6-4 parameters, GAFF version 1 with charges fitted to the HF/6-31G* potential of ten shapes taken from water, box recipe, 298.15 K, 1 atm, 4 fs steps, 70 windows, **2 ns per window**,
  window swaps every 2 ps, first 20% dropped, box limits, bound within 8 Å, analysis. The citrate code is imported unchanged. Nothing is fitted to binding data.
- **Different because the molecule is different:** distance is from zinc to the nitrogen. Windows bring the nitrogen on while one water leaves, then cover fewer waters. The molecule has no charge, so nothing is added for long-range attraction.
- **Zinc–nitrogen term:** the default 12-6-4 value for this nitrogen type (GAFF `nb`), not adjusted.
- **"Within 8 Å" for a weak binder:** two particles that ignore each other would still give about −0.2 by this definition. The nitrogen-bound part alone is reported beside the main number.
- A short test (0.1 ns per window) comes first to check steering and speed; it does not count. **Allowed changes after it:** only window positions, if neighbours do not swap. They would be written here.

## Time

About 3.5 h for the run at the earlier speed, plus setup, test and checks.

1. [minteq.v4.dat](https://github.com/usgs-coupled/phreeqc3/blob/master/database/minteq.v4.dat), entries `Four_picoline`

## After the short test (target, limits and comparison unchanged)

Written 2026-12-29, 5:45 PM Pacific, before the counted run. SPC/E, 0.1 ns per window.

- **Windows:** all 69 neighbouring pairs swapped, but one, where the nitrogen has just left zinc, only 2% of the time. The five windows beyond it were moved closer and stiffened slightly. Still 70 windows. MBAR removes all steering.
- **Setup checks:** atom types match those antechamber assigns. The zinc–water and zinc–carbon terms are identical to catechol's. The zinc–nitrogen C4 term is 174.5 kcal/mol·Å⁴ against 231.2 for water, the unadjusted default.
- **A weakness in the limits, noticed only now.** Two particles that ignore each other give about −0.15 by the "within 8 Å" definition. That is an error of +1.8 against the target, just inside the limit of 1.9, so a model whose
  nitrogen never touches zinc could still pass. The short test showed the nitrogen hardly touching zinc. **The limits stay as written,** because changing them after seeing any result would not be fair.
  The write-up will give the verdict by the written limits, and beside it the binding energy with the nitrogen on zinc, the form the measurement is about. If those two disagree, it will say so first.
- **Known beforehand:** a published study found that default 12-6-4 settings bind imidazole, another ring nitrogen, clearly too weakly ([Li 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11325557/)).
