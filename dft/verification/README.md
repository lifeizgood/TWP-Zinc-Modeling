# Stage 1: is Model 3 implemented correctly?

Finished 2026-12-30 (Pacific). Energies of fixed shapes and re-analysis of finished runs only. No simulation, no parameter changed, nothing fitted.

**Conclusion: no implementation bug found.** The charges, distances and energies are what the published settings say, and the analysis solves its equations correctly. Model 3 stays as it is, and Stage 2 follows.
**The runs themselves are thinly sampled,** most of all for citrate and catechol. That is a weakness of the simulations, not a coding error.

| Term | Meaning |
|--|--|
| C4 | Strength of zinc's extra attraction (kcal/mol·Å⁴), falling off as 1/distance⁴ |
| Exclusions | Pairs of atoms within three bonds, whose direct forces are switched off or reduced |
| MBAR | The step that combines all windows and removes the steering |
| Overlap | How much two neighbouring windows visit the same shapes. We ask for 0.03 or more |
| Trip | One simulated copy going from held by zinc to far away, or back |

## Force field: 195 of 195 checks pass

All nine boxes: acetate (TIP3P, SPC/E, OPC), citrate and phthalate (TIP3P, SPC/E), catechol and 4-methylpyridine (SPC/E). Full list: [results/checks.md](results/checks.md).

| Asked | Result |
|--|--|
| Atom types, 4-methylpyridine | **Pass.** Identical to Amber's own typing tool: `nb` ring nitrogen, `ca` ring carbons, `c3` methyl, `h4` hydrogens next to nitrogen, `ha`, `hc` |
| Atom types, catechol 2− | **Pass, with a limitation.** Oxygens and hydrogens match the tool. The tool types the ring as a quinone (`c`, `cc`, `cd`), which is the wrong molecule, so the ring is kept aromatic (`ca`). This changes no zinc term. GAFF has no type of its own for a bare phenol oxygen, so it shares the acid oxygen's |
| Charges, Lennard-Jones, C4 in the built files | **Pass.** Equal to the fitted charges and to the published files, atom by atom. Values: [results/parameters.json](results/parameters.json) |
| Atom order, units, groups, exclusions, double counting | **Pass.** One 12-6 and Coulomb force, one C4 force acting once between zinc and every other atom |
| Zinc–ligand and zinc–water energies at 8 distances (1.8 to 7 Å) | **Pass.** Separate calculation and OpenMM agree within 0.001 kcal/mol, within 0.02 with the runs' own precision setting |
| Whole boxes against Amber's own program | **Pass.** Within 0.05 kcal/mol of about 7,000 to 27,000 |
| Can the checks fail? | **Yes.** Five deliberate faults (C4 doubled, missing, in the wrong unit, on the wrong atom; zinc–water excluded) are all caught |

Zinc's settings in SPC/E:

| Zinc with | Charge | Rmin/2 (Å) | Well depth | C4 |
|--|--|--|--|--|
| Water oxygen | −0.848 | 1.777 | 0.1553 | 231.2 |
| 4-Methylpyridine nitrogen | −0.666 | 1.824 | 0.1700 | 174.5 |
| Catechol oxygen | −0.872 | 1.661 | 0.2100 | 91.1 |
| Acid oxygen (acetate, citrate, phthalate) | −0.80 to −0.91 | 1.661 | 0.2100 | 91.1 |

## Analysis: no error found

| Checked | Result |
|--|--|
| Steering removed by the analysis = steering applied in the run | Pass, all 13 runs |
| MBAR equations | Pass. A second solver reproduces all 13 reported binding energies within 0.02 |
| Made-up systems with a known answer, through the same code | Pass: within 0.1 for four molecules. Catechol's windows give −7.8 ± 0.2 over five tries, exact −8.0; single tries scatter by 0.35 even with perfect sampling |
| Standard state (1 M) and the correction for attraction left at long range | Pass, part of the test above |
| What counts as bound | Changing 8 Å to anything from 6 to 9 Å moves the four charged molecules by under 0.1. **For 4-methylpyridine it matters:** +0.2 at 6 Å, −0.5 at 9 Å, because it is not held |
| Overlap of neighbouring windows | **Weak** for citrate (all six runs, lowest 0.007) and phthalate (both, lowest under 0.001 at the join to the side branch in TIP3P). Fine for acetate, catechol and 4-methylpyridine |
| Trips, at least 10 wanted | **Too few in every run where they were recorded:** citrate 0 to 3, phthalate 1 and 2, catechol 0, 4-methylpyridine 5. Not recorded for acetate |

With so few trips, a run can settle on a value that depends on how it started, and its own ± is then too small. This fits the 1.4 to 3.2 kcal/mol spread between citrate repeats. It cannot explain 4-methylpyridine's 8.5 miss: its overlap is good and its drift small.

The limits 0.03 and 10 trips were chosen for this check. They are not part of the project's pass limits.

## The acetate difference

With standard settings, a 2024 paper reports −0.2 for zinc–acetate in SPC/E; ours is −3.7. **Not explained by any bug found here.** We use the same C4 numbers as the paper: its published C4 and polarisability values lead back exactly to ours (231.2 for water, 91.1 for the oxygen).
Possible causes, not tested: different acetate charges (ours come from one shape, without the restraint used for the later molecules; the paper does not list its own), and how the paper turns its profile into a binding energy, which it does not state.

## Files

`scripts/verify_model3.py` (1 minute, runs from the repository alone), `scripts/verify_analysis.py` (needs the finished runs on the Mac), `scripts/make_shapes.py`, `results/`. While writing the scripts, five early failures were traced to the scripts themselves (box sides taken as equal, a wrong pair of carbons, Amber's coarse default grid, a slightly different Coulomb constant, a test system its windows could not follow). None was in Model 3.
