# Step 1: can four zinc–oxygen numbers fix the ranking of the grips?

Written 2026-12-28 (Pacific), before any fit. The project owner approved step 1 only. **Nothing below changes after this commit.**
Terms are defined in [the proposal](../MODEL3_CORRECTION_PROPOSAL.md). Step 1 changes no simulation and starts none.

- **Data:** the 142 PBE0 energies of the [larger grip check](../grip_check/README_LARGER.md) and nothing else. Measured binding energies are not read by the script.
- **Adjusted, separately for TIP3P and SPC/E:** for zinc with acid oxygens and for zinc with the alcohol oxygen, the C4 term (strength of the extra
  attraction, falls off as 1/distance⁴) and Rmin (preferred distance of the 12-6 term, its depth unchanged). Four numbers. One constant per
  water type is also fitted, because DFT and Model 3 count energy from different zeros. It cannot change any ranking.
- **Allowed range:** C4 from 0 to twice the zinc–water value, Rmin within 0.3 Å of today's. A number that ends at an edge is reported.
- **Fit:** plain least squares on DFT minus corrected Model 3, every shape counted equally.
- **Test:** leave out one repeat, fit to the other two, predict the one left out. For each pair of grips, take the error left between them in that
  repeat, then average over the three repeats with their signs.
- **Pass:** that average is under 5 kcal/mol in size for all three pairs (A–B, A–C, C–B) in both water types. **Fail:** anything else.

**Known before the fit.** An average with signs tests whether four numbers *can* describe the grips. It is weak on how well they predict a single
repeat, because the repeats themselves disagree (A–B in TIP3P: −6.6, −26.0, −7.2). So these are also reported, not used for pass or fail: the
error of each repeat, its average size without signs, and the same for the best any correction could do (one free shift per grip).

**Also reported:** the final numbers, how far they move between fits, and roughly how far zinc–oxygen distances would shift. A large shift would mean
the correction works only on these fixed shapes. Step 4 of the proposal is where distances must pass a limit.
