# MACE-POLAR-1 test: plan

Written 2026-12-28 (Pacific), before any energy of this model was calculated. **Shapes, methods and pass limit do not change after this commit.**

| Term | Meaning |
|--|--|
| MACE-POLAR-1 | A ready-made neural network trained on quantum-chemistry energies, including long-range electrostatics |
| DFT | Quantum chemistry: the energy is calculated from the electrons |
| Grip | Which of citrate's oxygens hold zinc: A = crystal grip, B = one end acid by one oxygen, C = middle acid by both oxygens |
| Error of a shape | Model energy minus DFT energy, kcal/mol. A constant shift common to all shapes has no meaning and cancels |

- **Question:** does the model rank the grips as DFT does, and is it fast enough here for full simulations?
- **Shapes:** the same 142 saved shapes as the larger grip check (24 per grip and water type, 23 for C). Each is zinc, citrate and the 6 nearest
  waters, 37 atoms, charge −1, no unpaired electrons. **The surrounding waters are left out** of both model and DFT, because we found no sign that the model accepts them.
- **Reference:** PBE0-D3(BJ)/def2-TZVP, same settings as before, recalculated without the surroundings.
- **Model:** `polar-1-m` (the medium size), as downloaded, on the processor in 64-bit numbers. One model; no other size is tried if it fails.

## Pass limit

For each water type, average the errors over each grip. **Pass:** for all three pairs of grips (A–B, A–C, C–B) in both water types, the
averages differ by less than 5 kcal/mol. **Fail:** any of the six is 5 or more.

With every pair under 5, any pair that DFT separates by more than 5 is automatically ranked in the right order. If the uncertainty (two
standard errors) reaches across the limit, the result is called narrow.

## Also reported, not used by the rule

- The order of the grips by model and by DFT, the scatter of the errors, and each of the three repeats.
- The same comparison with ωB97M-V/def2-TZVP on the 36 shapes of the first check. The model was trained on ωB97M-V, so this shows whether an error comes from the network or from the choice of DFT.
- Speed: time per energy-and-forces step for periodic boxes up to the size of the Model 3 citrate box, on the processor, and on the graphics chip if the software runs there.

## Limits known beforehand

- The energies are for small clusters without surrounding water, so the order of the grips here is **not** their order in water. The test is only whether model and DFT agree.
- Passing would not show that its water, or its binding energies, are right.
- Measured binding energies are not used. Model 3's code and results are not changed. The downloaded model file is not added to GitHub.
