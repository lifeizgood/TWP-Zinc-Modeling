# Stage 3: can zinc's hold on 4-methylpyridine be corrected?

Written 2026-12-30, about 11:10 PM Pacific, before the screening below was run. Original Model 3 stays unchanged; everything here is a separate copy.

**Why.** Stage 2 found a force-field error for 4-methylpyridine: quantum chemistry (DFT) holds the nitrogen on zinc 5.2 ± 1.0 kcal/mol more tightly than Model 3 does, 4.3 ± 1.7 with the larger cluster and 3.5 ± 3.3 with the other DFT method. Catechol was inconclusive, so its oxygens are not changed. Phthalate also showed an error (+11.5, held too tightly), but weakening zinc–oxygen attraction is what the [failed citrate correction](../citrate/correction/README.md) tried: its fit ran to the edge of the allowed range. That is not repeated.

| Term | Meaning |
|--|--|
| C4 | Strength of zinc's extra attraction to an atom, kcal/mol·Å⁴. Model 3: nitrogen 174.5, water oxygen 231.2 (SPC/E) |
| Correction | DFT minus model, nitrogen-on-zinc shapes minus far shapes, as in [Stage 2](../diagnosis/PLAN.md) |
| Nitrogen-on-zinc ΔG | Binding energy counting only shapes with the nitrogen touching zinc. Model 3: +6.5. Measured: −1.9 |

Only one number changes in any candidate: C4 between zinc and the ring nitrogen.

## Candidate A: published value

- **C4 = 472** (494 as a variant): fitted by others for imidazole nitrogen in SPC/E (Li thesis 2023, table 26). Same atom type and size as here, same water, same 12-6-4 form.
- It was fitted to imidazole's measured zinc binding, not to any molecule of this study. It was not tested on pyridine-type nitrogen.
- No published zinc value was found for pyridine or for phenolate. A 2026 hydroxide set ([J. Chem. Theory Comput. 6c01510](https://pmc.ncbi.nlm.nih.gov/articles/PMC13854380)) covers TIP3P and OPC only, and needs a negative C4 for hydroxide.
- **QM test:** the Stage 2 rule, applied with C4 = 472 on the Stage 2 shapes. *Force-field error found* means rejected. Not blind: a first estimate of about +6 was seen before this plan was written.

## Candidate B: one number fitted to DFT, only if A is rejected

- C4 is set so that the Stage 2 correction (main set, 48 + 33 shapes) becomes zero. One number, one condition, no measured value used.
- Why this is not the citrate attempt again: one atom touches zinc in one way, one number is fitted, and the error passed the Stage 2 rule. The citrate fit had four numbers and had to rank three grips.

## Screening, no new simulation

The change depends only on the zinc–nitrogen distance, so the finished run can be reweighted to any C4. Reported for each candidate: ΔG, nitrogen-on-zinc ΔG, effective number of samples.

- The reweighting counts only if the effective number of nitrogen-on-zinc samples is at least 100.
- **Continue** if the 95% range of the nitrogen-on-zinc ΔG (run and fit uncertainty together) reaches the band −1.9 ± 1.9.
- **Stop** if it lies wholly outside: a full run would then only confirm a miss.

## If B continues

1. A new run with candidate B from the start (same method, 2 ns per window, about 3 to 4 h). No old checkpoint is used.
2. Validation on shapes the fit never saw: the same number of contact and far shapes from the new run, main set and larger cluster. Pass = *agreement* under the Stage 2 rule. If not, B is rejected. **No second fit.**
3. If it passes, Stage 4: nitrogen-on-zinc ΔG and total ΔG each within 1.9 of measurement, gaps to the other molecules within 4.5, limits as before.

The other four molecules contain no nitrogen, so changing this number cannot change their results.
