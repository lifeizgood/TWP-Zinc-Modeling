# Direction 2 results: zinc competition ladder

Computed 2026-12-21. These predictions are dated **2026-12-21** and were made
before the January 2027 incubation.

**Bottom line.** The model ranks citrate as a much stronger zinc binder than
any biochar site present at pH 6–6.5. In every pH-relevant case, citrate 3–
pulls Zn off the site (R3 negative), which supports Hypothesis 2. However,
**R1 fails validation by 31.6 kcal/mol**, which is larger than every R3 value.
So the absolute numbers are not trustworthy, and only the rankings and the
signs that agree with measured stability constants should be used.

![Ladder chart](ladder_fixed.png)

## Method in one paragraph

Structures were pre-optimised with GFN2-xTB in implicit water (ALPB), with
every metal–O bond held at its DFT length (+0.084 Å for Zn, +0.236 Å for Ca)
because xtb makes those bonds too short. Energies are PBE0-D3(BJ)/def2-TZVP
with IEF-PCM water (PySCF), with thermal corrections from xtb frequencies at
298 K. Every xtb structure has only real frequencies. Standard states: 1 M,
with water at 55.3 M. Data: `dG_all_fixed.csv`, `summary_fixed.json`, and the
full ranked list in `dG_ranked_fixed.md`.

## R1 validation: failed

| | ΔG (kcal/mol) |
| --- | --- |
| Measured: Zn²⁺ + citrate³⁻ → ZnCit⁻, log K = 5 (MINTEQ) | −6.8 |
| This model (main run, corrected shapes, PCM) | −38.4 → **error −31.6** |
| Same, plain xtb shapes | −39.8 (error −32.9) |
| Same, SMD water instead of PCM (plain xtb shapes) | −30.7 (error −23.9) |
| DFT-relaxed shapes for all four R1 species (20 steps, def2-SVP) | −39.8 (error −33.0) |

The error comes from the solvent model, not from the shapes. A continuum
alone cannot hold the charge of citrate³⁻ and Zn²⁺ well enough, so pairing
them looks far too favourable. Binding strength in this model tracks the
ligand's charge almost one-for-one. **Every ΔG below carries ±32 kcal/mol**,
and differences between reactions with the same charge pattern are more
reliable than the raw numbers.

## Ranked ΔG for zinc, pH-relevant forms (kcal/mol, ±32)

| Rank | Partner for Zn²⁺ (replacing water) | Reaction | ΔG | Citrate 3⁻ strips Zn off it (R3) |
| --- | --- | --- | --- | --- |
| 1 | citrate 3– | R1 | −38.4 ± 32 | n/a |
| 2 | citrate 2– (HCit) | R1 sweep | −27.6 ± 32 | n/a |
| 3 | phthalate 2– (two-COO⁻ chelate) | R2 | −26.0 ± 32 | −12.4 ± 32 |
| 4 | benzoate –COO⁻ | R2 | −16.6 ± 32 | −21.8 ± 32 |
| 5 | naphthoate –COO⁻ (2 rings) | R2 | −15.1 ± 32 | −23.2 ± 32 |
| 6 | pyrenecarboxylate –COO⁻ (4 rings) | R2 | −10.2 ± 32 | −28.1 ± 32 |
| 7 | salicylate 1– (COO⁻ + OH) | R2 | −1.3 ± 32 | −37.1 ± 32 |
| 8 | phenol –OH | R2 | +7.1 ± 32 | −45.5 ± 32 |

Other reactions (kcal/mol, ±32):

| Reaction | ΔG |
| --- | --- |
| R4: Ca–citrate + Zn–water → Zn–citrate + Ca–water | −36.7 ± 32 (calcium caveat below) |
| R5: Zn on benzoate + citrate 3– → benzoate–Zn–citrate ternary | −27.7 ± 32 |
| R5b: Zn–citrate + benzoate → ternary | −5.9 ± 32 |

## Sweeps (one change at a time, Zn)

| Change | Effect on binding (R1/R2) | Robust? |
| --- | --- | --- |
| Citrate 3– → citrate 2– | 10.8 kcal/mol weaker | Same sign as measured constants (ZnHCit is weaker than ZnCit⁻) |
| –COO⁻ → –COOH (benzoate) | 16.3 kcal/mol weaker (−16.6 → −0.3) | Yes, the same on naphthalene (−15.1 → +7.3) |
| Fragment size: 1 → 2 → 4 rings (–COO⁻) | −16.6 → −15.1 → −10.2 | Small effect; part of the pyrene drop is crowding next to the carboxylate |
| Zn²⁺ → Ca²⁺ | Ca binds every ligand more weakly (R4 −5 to −37) | Sign agrees with measured constants; calcium magnitudes are unreliable |

## Predictions for the January 2027 incubation (dated 2026-12-21)

These are written per reaction, for the wet-lab comparison each one maps to.

- **R1 (citrate vs water):** Citrate will raise extractable zinc in a dose-dependent way, with the clearest rise at 1000 µM and little change at 10 µM.
- **R2 (biochar sites vs water):** Biochar will lower extractable zinc mainly through its deprotonated carboxylate groups, so its effect should be stronger at pH 6.5 than at 6.0 and should track the Boehm-titration carboxyl count rather than the surface area.
- **R3 (Hypothesis 2, citrate vs biochar):** In soil with both biochar and citrate, extractable zinc will be higher than with biochar alone, so biochar's zinc-lowering effect will shrink as the citrate dose rises.
- **R4 (Zn vs Ca for citrate):** Per ion, zinc beats calcium for citrate, but the 10 mM CaCl₂ extract outnumbers zinc about 1000-fold. Calcium will therefore occupy much of the citrate, and the citrate effect will look smaller in the CaCl₂ extract than the zinc-only model suggests. The Visual MINTEQ run (Direction 1) should quantify this.
- **R5 (ternary biochar–Zn–citrate):** Some zinc will stay attached to biochar as a biochar–Zn–citrate complex instead of being released, so citrate will release less zinc from biochar-amended soil than from unamended soil at the same dose.
- **Sweeps:** The effect of citrate will be larger at pH 6.5 (more citrate 3–) than at pH 6.0. Fragment size should not matter much.

## What was guessed or changed

- **R2, R4 and R5 definitions** were inferred; only R1 (validation) and R3 (Hypothesis 2) were spelled out in the plan.
- **ORCA → PySCF**, at the same level of theory, because ORCA needs a registered download.
- **No DFT optimisations or DFT frequencies on every structure.** They would take about 100 h and 300 h on this 4-core machine. Instead the structures use xtb shapes with DFT-length metal–O bonds and xtb frequencies. A DFT shape check on all four R1 species changes Zn R1 by only 1.4 kcal/mol (−38.4 → −39.8).
- **Calcium is unreliable.** Even after the bond fix, DFT relaxation lowers the Ca–citrate energy by a further ~19 kcal/mol (def2-SVP, 20 steps, not fully converged). Treat every Ca number as qualitative.
- **"Best group" on the 4-ring fragment:** –COO⁻ was used. It is the most common acid group on biochar at pH 6 and gives a clean size sweep. The phthalate-type pair binds Zn more strongly but is a specific two-group geometry.
- **Ca hydration:** 6 waters, to match Zn. Ca²⁺ usually has 7–8.
- **Salicylate 1– and phenol** bind through a neutral OH, which is weak. Salicylate 2– and phenolate are not present at pH 6–6.5.

## Next steps to make R1 pass

1. Add explicit waters around citrate's carboxylates (micro-solvation), for example 6–9 waters on cit³⁻ and the same on Zn–citrate. This is the most likely fix for the charge error.
2. Use SMD throughout, which already removes 9 kcal/mol of the error.
3. On a larger machine (Achint's group), run full DFT optimisations and frequencies, especially for the Ca structures.
4. Meanwhile, use the stability constants in Visual MINTEQ for the quantitative predictions, and use this ladder only for the order and the mechanism.
