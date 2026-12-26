# Results: how strongly does acetate hold zinc?

**A1 fails validation.** The model gives −15.28 kcal/mol. The measured value is
−2.16 kcal/mol (log K 1.58), so the error is −13.12 kcal/mol against a limit of 2–3.
The computed ΔG values should not be quoted as real binding strengths. The measured
ones should be used instead.

**Update, 2026-12-26: four other water models were tried and none passes.** The closest is an all-moving-water
simulation: −4.6, −3.7 and −5.8 kcal/mol in TIP3P, SPC/E and OPC water. OPC is outside the limit of 3, and the rule needs
all three. Details and log: [models/README.md](../models/README.md). The rest of this page is about the first run.

![Every water model tried](water_models.png)

![Ladder chart](ladder_sp.png)

## Reactions

All values are in kcal/mol at 25 °C, with solutes at 1 M and water at 55.5 M.

- **A1:** hydrated Zn²⁺ + acetate → zinc with one acetate + waters
- **A2:** zinc with one acetate + acetate → zinc with two acetates + waters
- **A3:** hydrated Zn²⁺ + acetic acid → zinc with one acetate + H⁺ + waters

| Reaction | Balanced equation | ΔE | thermal | 1 M | 55.5 M water | **ΔG** | Measured | Error |
|--|--|--|--|--|--|--|--|--|
| A1 | zn_w6 + acetate → zn_ac1_w4 + 2 h2o | −14.77 | −7.16 | +1.89 | +4.76 | **−15.28** | −2.16 | −13.12 |
| A2 | zn_ac1_w4 + acetate → zn_ac1_ac2_w2 + 2 h2o | −12.17 | −8.05 | +1.89 | +4.76 | **−13.56** | −1.45 | −12.11 |
| A3 | A1 + 2.303RT × pKa (+6.49) | | | | | **−8.79** | +4.33 | −13.12 |

### The math

For each species, G = E(def2-TZVP) + thermal correction (def2-SVP frequencies) + 1.89.
The +1.89 is RT ln(24.46), which moves a gas-style 1 atm reference to 1 M. Each
released water adds RT ln(55.5) = +2.38, because water is far more concentrated than 1 M.

**A1** (2 waters released): −14.77 (energy) −7.16 (thermal) +1.89 (1 M) +4.76 (55.5 M water) = **−15.28**

**A2** (2 waters released): −12.17 (energy) −8.05 (thermal) +1.89 (1 M) +4.76 (55.5 M water) = **−13.56**

A3 is not computed from a proton energy. It is A1 plus the cost of removing the acid's
proton, from the measured pKa of 4.757: 2.303RT × 4.757 = +6.49 kcal/mol.
A3 is for pH 0 (1 M H⁺). At a real pH, subtract 2.303RT × pH:

| pH | Computed A3 | Measured | 
|--|--|--|
| 6.0 | −17.0 | −3.9 |
| 6.5 | −17.7 | −4.5 |

## Ranked structures

ΔG is measured from [Zn(H₂O)₆]²⁺, so it is cumulative for two acetates. "Bound O"
counts the oxygens attached to zinc after DFT. The measured value covers all shapes
with that number of acetates, so it is the same on each row.

| Rank | Structure | Binding | Bound O | ΔG from [Zn(H₂O)₆]²⁺ | Measured | Error |
|--|--|--|--|--|--|--|
| 1 | `zn_ac1_ac2_w2__c1` | one O + both O, 2 waters | 5 | −28.8 | −3.6 | −25.2 |
| 2 | `zn_ac1_ac1_w2__c1` | one O + both O, 2 waters | 5 | −28.8 | −3.6 | −25.2 |
| 3 | `zn_ac1_ac1_w3__c1` | one O + one O, 3 waters | 5 | −28.7 | −3.6 | −25.1 |
| 4 | `zn_ac1_ac1_w4__c1` | one O + one O, 4 waters | 6 | −27.7 | −3.6 | −24.1 |
| 5 | `zn_ac1_ac2_w3__c1` | one O + both O, 3 waters | 6 | −26.8 | −3.6 | −23.2 |
| 6 | `zn_ac2_ac2_w2__c1` | both O + both O, 2 waters | 6 | −26.8 | −3.6 | −23.2 |
| 7 | `zn_ac1_ac2_w3__c2` | one O + both O, 3 waters | 6 | −26.7 | −3.6 | −23.1 |
| 8 | `zn_ac1_ac1_w4__c2` | one O + one O, 4 waters | 6 | −26.7 | −3.6 | −23.1 |
| 9 | `zn_ac1_ac2_w1__c1` | both O + both O, 1 water | 5 | −25.7 | −3.6 | −22.1 |
| 10 | `zn_ac2_ac2_w1__c1` | both O + both O, 1 water | 5 | −25.5 | −3.6 | −21.9 |
| 11 | `zn_ac2_ac2_w0__c1` | both O + both O, 0 waters | 4 | −21.2 | −3.6 | −17.6 |
| 12 | `zn_ac1_w4__c2` | one O, 4 waters | 5 | −15.3 | −2.2 | −13.1 |
| 13 | `zn_ac1_w4__c1` | one O, 4 waters | 5 | −14.9 | −2.2 | −12.7 |
| 14 | `zn_ac1_w5__c1` | one O, 5 waters | 6 | −14.7 | −2.2 | −12.6 |
| 15 | `zn_ac2_w4__c1` | both O, 4 waters | 6 | −13.8 | −2.2 | −11.7 |
| 16 | `zn_ac1_w3__c1` | one O, 3 waters | 4 | −13.3 | −2.2 | −11.1 |
| 17 | `zn_ac2_w3__c1` | both O, 3 waters | 5 | −12.9 | −2.2 | −10.7 |
| 18 | `zn_ac2_w2__c1` | both O, 2 waters | 4 | −7.2 | −2.2 | −5.1 |

Two starting structures, `zn_ac1_ac1_w2` and `zn_ac1_ac2_w1`, were built with four bound
atoms and gained a fifth in DFT. The Binding column shows what they became. Four-bound
zinc with two acetates is therefore represented only by `zn_ac2_ac2_w0`.

Differences under about 1–2 kcal/mol are too small to rank.

## Validation

The measured values are Zn(acetate)⁺ log K = 1.58, Zn(acetate)₂ log β₂ = 2.6434 and acetic acid
pKa = 4.757, all at zero ionic strength and 25 °C. They come from the MINTEQ v4 database
([`minteq.v4.dat`](https://raw.githubusercontent.com/usgs-coupled/phreeqc3/master/database/minteq.v4.dat)),
which lists NIST Standard Reference Database 46.4 as its source. NIST 46 itself was not opened.

### Looking for the cause

| Check | Result |
|--|--|
| Better shapes: re-optimise with def2-TZVP | A1 = −15.30, so not the cause |
| Symmetry terms in the entropy | Removing them gives −15.45, so not the cause |
| Averaging over all shapes found | Changes A1 by −0.4, so not the cause |
| Hydration energy of free acetate | IEF-PCM −68.8, measured −77.6: water holds acetate 8.8 too weakly in the model |
| A different water model (SMD) | Acetate improves to −72.8, but A1 becomes −13.8 with `zn_ac1_w4__c2` and −19.1 with `zn_ac1_w3` (only these two were tried) |
| Four explicit waters around free acetate | A1 = −13.5, a small improvement |

The measured acetate hydration energy is from
[Kelly, Cramer and Truhlar 2006](https://pmc.ncbi.nlm.nih.gov/articles/PMC2528251).

The likely main cause is the implicit water model, which treats water around ions as a
smooth medium. It makes free acetate too unstable, so binding looks too good. That
accounts for up to about 9 of the 13 kcal/mol. The rest is unassigned, and SMD not
fixing A1 means this explanation is not proven. A
[published study of zinc chelation](https://uregina.ca/~eastalla/2022chel.pdf) also blames
the smooth-water model for overestimated binding. The method was not tuned to match.

## What this suggests for biochar at pH 6 to 6.5

- **The groups are available.** With acetate's pKa, 95% of –COOH groups have lost their proton at pH 6 and 98% at pH 6.5.
- **Each single –COO⁻ is a weak holder.** From the measured constants (not the DFT), 10 mM acetate would hold about 29% of dissolved zinc at pH 6 in dilute solution. One isolated group per zinc is easily lost.
- **Zinc probably binds through one oxygen.** The best one-acetate shape uses one oxygen and is 1.4 kcal/mol below the best shape that uses both. That gap is far smaller than the error on A1, so treat it as a hint.
- **A second group adds less than the first** in measurement (−1.45 after −2.16). The DFT shows the same order, but not the right size.

## What acetate cannot tell us about real biochar

- **Neighbouring groups.** Two –COO⁻, or a –COO⁻ next to an –OH, can grip zinc together. Acetate has one group.
- **The carbon sheet.** Rings change the acidity of –COOH and offer phenol and ring sites.
- **Surface charge and pores.** These can concentrate zinc or slow its movement.
- **Minerals.** Ash, carbonate and phosphate can bind or precipitate zinc.
- **Competition.** Ca²⁺ (0.01 M in a CaCl₂ extract), H⁺ and dissolved citrate are absent here.
- **How many groups there are.** That has to be measured on the actual biochar.

## Is the method ready for citrate?

No. The scripts are nearly ready, with the changes listed in the [README](../README.md).
The energy method is not: citrate carries a 3− charge, so the same water-model problem is
likely to be larger. Fix the treatment of water first and repeat A1. Until then, use measured
constants for citrate.
