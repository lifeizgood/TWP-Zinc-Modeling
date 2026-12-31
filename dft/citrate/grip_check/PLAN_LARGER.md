# Larger grip check: plan

Written 2026-12-28 (Pacific), after the first check came out unclear ([README.md](README.md)) and before any of the new energies were
calculated. **The shapes, method and rule below do not change after this commit.** Terms are defined in [PLAN.md](PLAN.md).

- **Why:** 6 shapes per grip left uncertainties of 3 to 7 kcal/mol.
- **Shapes:** all 8 saved times of each run instead of the latest 2, chosen by the same script. That is 24 per grip and water type, but
  23 for grip C, because one saved time in one run of each water type has no C shape. 142 in total: the 36 from before plus 106 new.
- **Method:** PBE0-D3(BJ)/def2-TZVP only, with the same settings as before. The two methods agreed within 4 kcal/mol in the first check.
- **Rule, same limits:** against C for TIP3P and B for SPC/E,
  - **Fault confirmed:** the crystal grip is lowered by 10 kcal/mol or more in both water types.
  - **No fault found:** it is lowered by less than 5 in both.
  - **Unclear:** anything else. If the uncertainty reaches across a limit, that is said.
- **Also reported, not used by the rule:** the new shapes alone (the old 36 had already been seen), each repeat alone, and an uncertainty
  from the three repeats, because shapes from the same run are not fully independent.
- **Known limit, unchanged:** the shapes come from Model 3 and are not relaxed with DFT.
- **Time:** about 1.5 hours.
