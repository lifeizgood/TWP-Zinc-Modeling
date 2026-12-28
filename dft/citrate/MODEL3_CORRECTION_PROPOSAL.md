# Proposal: correct Model 3's zinc–oxygen rules from quantum chemistry

**Status: stopped. Step 1 was approved and run on 2026-12-28, and it failed: [result](correction/README.md). Steps 2 to 7 were not approved or started.** Written 2026-12-28 (Pacific). It changes the method, so the project owner
decides. If approved, the limits below are fixed in a commit before the first calculation.

**Why.** Model 3 rates citrate's crystal grip too poorly and favours the middle acid held by both oxygens too much
([grip check](grip_check/README_LARGER.md)). It also binds acetate and citrate 1.6 to 2.4 kcal/mol too strongly. Biochar has the same kinds of oxygen groups.

| Term | Meaning |
|--|--|
| DFT | Quantum chemistry: the energy is calculated from the electrons |
| Zinc–oxygen rules | The few numbers in Model 3 that set how strongly, and at what distance, zinc attracts each kind of oxygen |
| Grips A, B, C | A: crystal grip (alcohol + middle acid + one end acid). B: one end acid, one oxygen. C: middle acid, both oxygens |
| Grip O | Zinc keeps all six waters and sits next to citrate without touching it |
| Repeat | One of the three independent simulations per water type |

## What would change, and what would not

- **Changed, separately for TIP3P and SPC/E:** strength and preferred distance for zinc with acid oxygens, and the same two for zinc with the alcohol oxygen. Four numbers per water type.
- **Not changed:** zinc–water rules, charges, citrate's and acetate's own rules, water models, temperature, windows, run length.
- **Fitted to:** DFT energies only. The measured binding energies (acetate −2.16, citrate −8.98) are never used to choose a number.
- **Honest limit on the test:** we already know how Model 3 misses both measurements, so they are not a fully blind test. That is why the numbers are fixed in a commit before any new binding energy is calculated.
- **Not used:** published zinc–acetate settings that were [fitted to the measured acetate binding](https://aminer.org/pub/65a6eef8939a5f4082f52802/thermodynamics-of-metal-acetate-interactions), because that would break the rule above. (Only the abstract was read.)

## Steps and stopping points

| Step | What | Go on only if | Mac time |
|--|--|--|--|
| 1. Can it work? | Fit the four numbers to the 142 DFT energies we already have, leaving out one repeat at a time and predicting it | For the left-out repeats, the average remaining error between any two grips is under 5 kcal/mol in both water types | about 0.5 h |
| 2. Add grip O | DFT on 24 shapes per water type where zinc has let go of citrate. Without these, the fit could fix the ranking but not the overall strength | All energies converge | about 0.5 h |
| 3. Remove the known weakness | Let DFT relax 3 shapes of each grip (A, B, C, O) per water type, 24 in all, with the surrounding water fixed | One shape is timed first. If this step would pass 15 h, ask the owner | about 11 h, a guess |
| 4. Final numbers | Fit to all of it, then fix the numbers in a commit | Same 5 kcal/mol limit, and zinc–oxygen distances within 0.05 Å of the relaxed DFT shapes | about 1 h |
| 5. Acetate test | 3 repeats per water type, 2 ns per window | Within 2 kcal/mol of −2.16 in both water types | about 6 h |
| 6. Citrate test | 3 repeats per water type, as before | See below | about 19 h |
| 7. Grip check again | DFT (PBE0) on 24 new shapes per grip and water type | See below | about 1.5 h |

**Total: about 40 h of Mac time**, plugged in with the lid open. It can be split between steps. Steps 1, 2 and 7 are based on the grip checks (3 shapes
in about 100 s), 5 and 6 on measured speeds (about 1,900 and 1,080 ns/day). Step 3 has never been timed.

If a step fails its limit, stop, report it and ask. Do not loosen a limit or add more adjustable numbers.

## When the corrected model would count as ready for biochar

All three, in both water types:

1. Acetate and citrate are each within 2 kcal/mol of the measured value. If the uncertainty crosses the limit, that is said.
2. The new grip check finds no error of 5 kcal/mol or more between any two grips.
3. The three citrate repeats differ by no more than 2 kcal/mol (last time 3.2 in TIP3P and 1.4 in SPC/E).

Even then, biochar starts only when the project owner says so.

## Risks

- **Step 1 may fail.** Four numbers may be too few to raise A and lower C together. That would point to a different kind of model, a separate decision. It costs about half an hour to find out.
- The ranking can improve while the binding energies get worse. That would be reported as a fail.
- Model 3's shapes shift once its rules change. Step 7 is there to catch that.
- Biochar also has phenol groups (an alcohol attached to a carbon ring). Citrate does not test those, so they would need their own DFT check.

## Decision needed

Approve the whole plan, approve step 1 only, or leave Model 3 as it is. **Recommended: step 1 only**, because it is short and shows whether the rest is worth doing.
