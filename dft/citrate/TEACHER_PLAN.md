# Plan: teach Model 3 a zinc correction with MACE-POLAR-1

**Status: plan only, waiting for the project owner. Nothing in it has been run, installed or trained.** Written 2026-12-28 (Pacific).
If a step is approved, its limits are fixed in a commit before it starts. Model 3's existing code and results stay as they are; the corrected version would be a separate copy with its own name.

**Idea.** Model 3 is fast but ranks citrate's grips wrongly. MACE-POLAR-1 agrees with quantum chemistry within our limit but is
[far too slow here](mace_test/README.md). So the slow model (the teacher) scores saved snapshots, and a small, fast formula learns the difference
between the two. Model 3 plus that formula then runs the simulations.

| Term | Meaning |
|--|--|
| DFT | Quantum chemistry: the energy is calculated from the electrons. PBE0 is the kind used as our reference |
| Teacher | MACE-POLAR-1, a ready-made neural network trained on DFT |
| Correction | Teacher energy minus Model 3 energy, kcal/mol |
| Grips A, B, C | A: crystal grip (alcohol + middle acid + one end acid). B: one end acid, one oxygen. C: middle acid, both oxygens |
| Shell | The waters nearest to zinc and citrate that are included in the teacher's calculation |
| Contact count | A smooth count of how many oxygens of one kind touch zinc |

## The main difficulty: the surrounding water

Our saved energies already show that the surroundings cannot be left out. This is how much each grip should gain against another, compared with Model 3 (kcal/mol):

| Water | Pair | DFT, surrounding water included | DFT, only the 6 nearest waters | Teacher, only the 6 nearest waters |
|--|--|--|--|--|
| TIP3P | A − B | −13.3 ± 3.0 | −1.8 ± 3.0 | −1.3 ± 3.0 |
| TIP3P | A − C | −23.2 ± 2.7 | −18.3 ± 2.8 | −15.2 ± 2.8 |
| SPC/E | A − B | −9.7 ± 2.5 | +1.3 ± 2.6 | +1.4 ± 2.6 |
| SPC/E | A − C | −25.8 ± 2.8 | −23.9 ± 2.6 | −19.7 ± 2.6 |

With only 6 waters, teacher and DFT agree, but **both miss about 11 kcal/mol of the A − B correction**. A formula taught that way would leave the crystal
grip too weak against grip B. (From saved energies, `scripts/surroundings_effect.py`.)

**Proposed solution:** give the teacher a shell of real waters, and take the shell's own energy away again:

> correction = [teacher(zinc + citrate + shell) − teacher(shell alone)] − [the same from Model 3]

This removes the large, irrelevant differences in how the two models describe water with water. Waters beyond the shell stay with Model 3. Whether it works is not known, so it is tested first.

## What the fast formula looks like

- It depends only on four contact counts around zinc: alcohol, middle acid, end acids, water. It includes products of them, so that one oxygen can change
  how strongly the others are held. That is the effect the [failed four-number fit](correction/README.md) could not describe.
- At most 12 fitted numbers per water type, chosen by leaving out one repeat at a time. No more are added after a failure.
- It is zero when zinc touches neither citrate nor acetate, so long-range attraction stays exactly as in Model 3.
- It can be written with tools Model 3's program already has, so we expect it to run on this graphics chip. Its speed is not measured.
- Fallback, only with a new approval: a small neural network. It is more flexible but would slow each step more.

**Fitted only to the teacher's energies.** DFT checks it. The measured binding energies (−2.16 and −8.98 kcal/mol) are never used to choose a number.

## Steps, pass limits and time

If a step fails, stop, report and ask. Limits are not loosened.

| Step | What | Pass limit | Mac time |
|--|--|--|--|
| **1. Can the teacher handle surrounding water?** | Score the 142 snapshots with shells of 30, 60 and 100 waters, and 200 saved snapshots where zinc is not touching citrate | See below | **about 2 h** |
| 2. Teacher data | Score about 3,000 saved citrate snapshots, covering all grips and the steps between them, and 200 acetate ones | All energies finish; no repeat is missing | about 6 h |
| 3. Fit the formula | Fit on two repeats, predict the third, three times over | For left-out repeats, average error between any two grips: under 3 against the teacher, and under 5 against DFT with surroundings. Contact against no contact: under 3 against the teacher, for citrate and for acetate | about 1 h |
| 4. Build and check | Add it to a copy of Model 3 | Energies match the formula to 0.01 kcal/mol; forces match energy differences; at least half of Model 3's speed | about 1 h |
| 5. Short trial | 0.25 ns per window, then score 300 new snapshots with the teacher. One refit allowed, followed by one more trial | Same limits as step 3 on the new snapshots | about 2 h, or 4 h with a refit |
| 6. Freeze | Commit the final numbers. Nothing changes after this | – | – |
| 7. Acetate | 3 repeats per water type, 2 ns per window | Within 2 of −2.16 in both water types | about 6 to 12 h |
| 8. Citrate | The same | Within 2 of −8.98 in both; repeats differ by no more than 2 | about 19 to 38 h |
| 9. New grip check | DFT with surroundings on 24 new snapshots per grip and water type | No error of 5 or more between any two grips | about 1.5 h |

**Total: about 40 to 65 h of Mac time**, plugged in with the lid open; steps 1 to 6 are about 12 to 14 h. The range depends on whether the formula slows Model 3
to as little as half speed.

**Step 1 passes only if all three hold, in both water types:**

1. **Right:** with 100 waters, the teacher's correction is within 5 kcal/mol of DFT with surroundings for all three pairs of grips.
2. **Settled:** going from 60 to 100 waters changes none of them by 2 or more.
3. **Ends:** with zinc not touching citrate, the average correction changes by less than 3 between close (5 to 7 Å) and far (9 to 11 Å) snapshots,
   100 snapshots in total per water type. If it does not end, a formula based on contacts cannot be right, and the plan stops.

Condition 1 is not blind: the DFT values above are known. The teacher's values with shells are not.

## When it would count as ready for biochar

Steps 7, 8 and 9 all pass in both water types. If an uncertainty crosses a limit, that is said. Biochar still starts only when the project owner says so.

## Risks

- **Condition 3 is the one I trust least.** Model 3 leaves out how electrons in water weaken the pull between charges, and
  [published work](https://arxiv.org/pdf/2311.11404) ties that to overestimated calcium–carboxylate binding. If the teacher shows it at long range too, contacts alone are not enough.
- **Limits add up.** The teacher may be off by up to 5 and the formula by 3 more. That is why steps 3 and 9 compare directly with DFT.
- **DFT itself is not exact.** PBE0 and ωB97M-V differ by up to about 4 on these grips.
- **Snapshots scatter a lot** (6 to 8 kcal/mol within a grip just from the surroundings). An average correction can miss how the structure relaxes. Step 5 is there to catch it.
- **The measurements are not a blind test**, because we know how Model 3 misses them. Freezing the numbers in step 6 is the safeguard.
- **Biochar's phenol groups** (an alcohol on a carbon ring) are not in citrate or acetate and would need their own check.
- The teacher's licence is academic and non-commercial. I have not checked what it means for a formula trained on its output; this should be checked before publishing or sharing that formula.

## Where the times come from

- **Measured:** teacher speed (about 9 ms per atom and step in 32-bit numbers), simulation speed (about 1,900 ns/day for acetate and 1,080 for citrate), DFT with surroundings (about 100 s per 3 snapshots).
- **Assumed:** the teacher takes twice as long in 64-bit numbers for these shells, step 2 uses 60 waters, and steps 3 and 4 are guesses. Step 1 will show the real teacher speed, and the later times would then be updated.
- We found no published example of exactly this setup for zinc in one short search. The general approach, a learned correction on top of a classical model, [has been used for water](https://arxiv.org/pdf/2206.04254).

## Decision needed

Approve step 1 only, approve steps 1 to 6, or stop here. **Recommended: step 1 only.** It takes about 2 hours, needs no training and nothing new installed, and tests the part most likely to fail.
