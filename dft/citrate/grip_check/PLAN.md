# Grip check: is Model 3 wrong about how citrate holds zinc?

Written 2026-12-28 (Pacific), before any difference between grips was worked out. Three PBE0 energies had been computed for timing;
they were not compared with Model 3. **The question, shapes and rule below do not change after this commit.**

**Question.** In crystals citrate holds zinc through its alcohol group and two acid groups. Model 3 puts that grip 15 to 23 kcal/mol
above the acid-only grips it prefers. Is that penalty real, or a fault of Model 3's force rules?

| Term | Meaning |
|--|--|
| Grip A | Crystal grip: alcohol, middle acid and one end acid on zinc |
| Grip B | One end acid on zinc, by one oxygen. Preferred in SPC/E |
| Grip C | Middle acid on zinc, by both oxygens. Preferred in TIP3P |
| Quantum chemistry (DFT) | Energy from the electrons themselves, with no zinc-specific settings fitted by us |
| Correction | How much DFT changes A's energy relative to B or C, compared with Model 3 |

## Method

- **Shapes:** 36 saved shapes from the finished runs: 2 per grip from each of the 6 repeats, latest saved times first.
- **Quantum region:** zinc, citrate and the 6 nearest waters (37 atoms). The other roughly 2,100 waters are fixed point charges, the same in DFT and Model 3.
- **Correction** = average of (DFT − Model 3) over A shapes, minus the same average over B or C shapes. Each water type is done separately.
  To first order, Model 3's penalty plus this correction is the penalty DFT would give.
- **Two DFT methods:** PBE0-D3(BJ)/def2-TZVP (used before in this project) and ωB97M-V/def2-TZVP, a separate check. Nothing is fitted.
- **Basis check:** one A, B and C shape again with ωB97M-V in the larger def2-TZVPD basis.

## Rule

Against the grip each water type prefers (C for TIP3P, B for SPC/E):

- **Fault confirmed:** both methods, in both water types, lower the crystal grip by 10 kcal/mol or more.
- **No fault found:** both methods, in both water types, lower it by less than 5.
- **Unclear:** anything else.

Uncertainty is the standard error over shapes. If it reaches across a limit, that is said.

## Known limits

The shapes come from Model 3, not from DFT, so the correction is first order and may be off by several kcal/mol. That is why the
limits are wide. The check judges the grips; it does not give a new binding energy.

## Time estimate

From timing on the Mac: PBE0 about 25 minutes, ωB97M-V about 80 minutes, basis check and analysis about 15 minutes. **About 2 hours in total.**
