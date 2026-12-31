# Zinc + citrate (R1) with Model 3: target and rules, fixed before running

Written 2026-12-26 (Pacific), before any zinc–citrate binding energy was computed. A timing run had started; its
binding energy had not been looked at. **Nothing in "Target", "Pass limits" or "Water types" changes after this commit.**

**Reaction R1:** Zn²⁺ + Cit³⁻ ⇌ ZnCit⁻, 298.15 K, 1 M standard state. Cit³⁻ is citrate with all three acid groups charged.

| Term | Meaning |
|--|--|
| log K | Measured binding strength. Each extra 1 means 10 times stronger |
| ΔG | The same strength as an energy: ΔG = −RT ln K = −1.3642 × log K kcal/mol at 298.15 K. More negative is stronger |
| 1 M standard state | The agreed reference concentration (1 mol/L) that makes ΔG values comparable |
| Salt level (ionic strength, I) | How much dissolved salt surrounds the ions. Salt weakens zinc–citrate binding |
| Zero-salt value | Measured values extended to no salt by a formula. Written log K⁰ |
| TIP3P, SPC/E, OPC | Three published sets of rules for how simulated water behaves |

## Published values

| Source | Salt (mol/L) | T | log K | ΔG | log K⁰, Davies formula | log K⁰, extended Debye–Hückel | ΔG⁰ (extended) |
|--|--|--|--|--|--|--|--|
| **Northover 2022**, Table 1 [1] | **0 (their fit)** | 298.1 K | **6.583** | **−8.98** | | 6.583 | **−8.98** |
| Northover 2022 | 0.05 NaCl | 298.1 K | 5.9 ± 0.1 | −8.05 | 6.93 | 6.92 | −9.45 |
| Northover 2022 | 0.15 NaCl | 298.1 K | 4.885 ± 0.005 | −6.66 | 6.32 | 6.38 | −8.71 |
| Northover 2022 | 0.3 NaCl | 298.1 K | 4.593 ± 0.006 | −6.27 | 6.21 | 6.43 | −8.78 |
| Northover 2022 | 0.5 NaCl | 298.1 K | 4.310 ± 0.005 | −5.88 | 5.93 | 6.41 | −8.74 |
| Northover 2022 | 1.0 NaCl | 298.1 K | 4.207 ± 0.005 | −5.74 | not valid | 6.65 | −9.08 |
| **MINTEQ** (`minteq.v4.dat`, from NIST 46.2) [2] | 0 | 25 °C | 6.21 | −8.47 | | | −8.47 |
| **Cigala 2015**, Table 3 [3] | 0.15 NaCl | 298.15 K | 4.71 ± 0.01 | −6.43 | 6.14 | 6.21 | −8.47 |
| **Cigala 2015**, Table 3 [3] | 1.0 NaNO₃ | 298.15 K | 4.024 ± 0.006 | −5.49 | not valid | 6.47 | −8.83 |

- Corrections to zero salt are ours: Δz² = 12, A = 0.51. Davies: √I/(1+√I) − 0.3 I. Extended: √I/(1+1.5√I), Northover's own form without its small C·I term. Davies is not meant for salt above about 0.5.
- Checked by us: Table 1 read in the paper's XML, the MINTEQ line in the database file, Cigala's Table 3 in the PDF.
- Things to know about the main source: its fitted curve misses its own points by up to 0.34 log units; its text quotes 4.79 at 0.15 M while Table 1 says 4.885; an earlier data file of the same authors has 4.66. It also reports that two older 0.1 M KNO₃ values differ by 1.36 log units. We could not open those two papers (Capone 1986, Field 1975), so their numbers are not used.
- MINTEQ is a compilation, so it is not a separate experiment. The two Cigala values are separate measurements from one laboratory.

1. Northover and others 2022, [Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9042811/)
2. [minteq.v4.dat](https://github.com/usgs-coupled/phreeqc3/blob/master/database/minteq.v4.dat)
3. Cigala and others 2015, [PDF](https://iris.unime.it/retrieve/handle/11570/3056573/540/Zn-hydroxocarb.pdf)

## Target

**ΔG = −8.98 ± 0.5 kcal/mol** (Northover, log K⁰ = 6.583, zero salt, 298.1 K).

- The simulation holds one zinc, one citrate and water, with no salt, at 298.15 K. So the zero-salt value is the matching one. Values at other salt levels are compared only after correction to zero salt.
- The paper quotes ± 0.009 log units, which is only the fit error. We use ± 0.5 kcal/mol because it covers MINTEQ (−8.47) and all the corrected values above (−8.47 to −9.45).
- Range of published values at zero salt: **−8.47 to −9.45**. "Inside the published range" means inside this.

## Pass limits

Each water type is reported against both: |ΔG − (−8.98)| ≤ **2** and ≤ **3** kcal/mol. The statistical uncertainty is given beside it. If the
uncertainty crosses a limit, that is said.

## Water types: TIP3P and SPC/E, not OPC

OPC is left out because it missed the zinc–acetate limit of 3 (−5.75 against −2.16, off by 3.6). **We chose this after seeing the acetate
results**, so passing here with the two others is weaker evidence than passing with three. The OPC acetate result stays on record in
[`../acetate/models/README.md`](../acetate/models/README.md). TIP3P and SPC/E missed acetate by −2.4 and −1.6, both too strong.

## Settings

- **Zinc:** the published 12-6-4 parameters for each water type, as for acetate.
- **Citrate 3−:** GAFF (general Amber force field, version 1) with charges fitted to the HF/6-31G* electric potential of ten shapes taken from water (two-stage RESP), the recipe GAFF was made with. GAFF was built for TIP3P-type water. We found no citrate set that was tested in both TIP3P and SPC/E; the one validated citrate model we found (Wright 2013) is made for a different force field and a modified TIP3P. The carboxylate oxygens have the same Lennard-Jones and C4 terms as the acetate oxygens. **Nothing is adjusted to match measured binding.**
- **Water box:** about 3,400 waters, side about 4.7 nm, no salt, 298.15 K, 1 atm, same pressure control, density limits, 4 fs step and single precision on the graphics chip as the corrected acetate runs. Larger than for acetate because 2+ and 3− ions attract from further away.
- **Steering:** 54 windows. In the bound ones the number of waters on zinc is lowered from six to two while the distance is free below 7 Å. Which citrate oxygens bind is never steered. The others pull the pair apart to 15 Å. Neighbouring windows swap every 2 ps.
- **Counting:** every form with zinc within 8 Å of citrate's middle carbon counts as bound. The remaining attraction at 11 to 14.5 Å is corrected with each water model's own dielectric constant. First 20% dropped.
- **Repeats:** three independent ones per water type, each with new random numbers and two separate approaches of zinc to citrate. Result: mean of the repeats ± standard error between repeats.

## Time estimate (first timing: 771 ns/day in total on the graphics chip, TIP3P)

| Water type | Simulated | Estimated time |
|--|--|--|
| TIP3P | 3 repeats × 54 windows × 2 ns = 324 ns | about 11 h |
| SPC/E | the same | about 11 h |
| Total | 648 ns | about 22 h, plus about 1 h for the test and the checks |

To be updated after the short test. If the total passes 24 h, the project owner is asked first.

## Changes after the plan (target, limits and water types unchanged)

Made 2026-12-26 after short TIP3P tests of 0.10 to 0.25 ns per window, before the full runs. They change only how the simulation is steered, and MBAR removes all steering.

- **Alcohol grip added:** in the first test citrate never held zinc through its alcohol oxygen, as it does in crystals. Thirteen extra windows bring that oxygen on and off zinc (4.1 to 2.1 Å) at three waters. A first version steered a smooth count, which gives no force at a distance and did nothing; it now steers the distance.
- **Smaller box:** about 2,100 waters, side 4.0 nm, pulling to 14.3 Å instead of 15. The attraction left at 10.5 to 14 Å is corrected as before, now including the small effect of the box repeating itself. Reason: time.
- **Finer steps** where a water joins or leaves zinc, because neighbouring windows there almost never swapped. Windows: 70 in total.
- **Test results (TIP3P):** 0.25 ns per window, box volume 0.50% below expected, largest hole 0.38 nm. Energies on the processor and in double precision differ from the graphics chip by at most 0.018 kcal/mol; bound minus far 0.0007 on average, 0.009 in the worst window (`results/check_tip3p_energy.json`). The test gave −11.0 ± 0.6; it is far too short to count and is not used.
- **Time:** 1,080 ns/day, so about 10 h per water type.
