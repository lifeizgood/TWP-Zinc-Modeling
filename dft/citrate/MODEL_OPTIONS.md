# Which kind of model could replace Model 3?

> **Update, later on 2026-12-28:** the test of option A was approved and run. [It passed on accuracy but is far too slow on this Mac](mace_test/README.md). The text below was written before the test.

**Status: comparison for the project owner to decide on. No calculation was run, nothing was installed, and Model 3 is unchanged.**
Written 2026-12-28 (Pacific).

**Why.** Model 3 treats each zinc–oxygen pair on its own. It ranks citrate's grips wrongly, and [refitting four numbers did not fix it](correction/README.md).
The likely missing effect is that each oxygen on zinc changes how strongly the others are held.

| Term | Meaning |
|--|--|
| DFT | Quantum chemistry: the energy is calculated from the electrons |
| Polarizable model | Atoms' charges shift in response to their neighbours |
| Machine-learned model | A neural network trained to reproduce DFT energies |
| Grip | Which of citrate's oxygens hold zinc |
| Fine-tuning | Training a ready-made network a little more on our own DFT data |

## Comparison

| | Includes the missing effect? | What is published | Main problem for us | Time on this Mac |
|--|--|--|--|--|
| **A. Ready-made machine-learned model with long-range electrostatics (MACE-POLAR-1, 2026)** | Yes, learned from DFT | Protein–ligand binding, some of it charged: error about 3.5 kcal/mol, against 29.9 for its version without long-range electrostatics [1]. Nothing found on zinc with acid or alcohol groups | Liquid water comes out about 8 to 10% too dense [2]. Academic, non-commercial licence [3] | Unknown. No speed is published in what we read, and Apple graphics support is not stated. Likely far slower than Model 3 |
| **B. Model 3 plus a learned correction around zinc** | Yes, from our own DFT | Done for zinc in proteins (DP/MM), whose abstract claims DFT-level accuracy near normal simulation speed [4]. Neural networks have also been used for zinc with amino-acid side-chain analogues in water [5] | Most work. A magnesium study used about 2,500 DFT training structures [6]. New groups on biochar need new training data | About 23 h for 2,500 PBE0 energies at our measured speed; forces, training and simulation come on top and are untimed |
| **C. AMOEBA (polarizable)** | Yes, by a physical formula | Zinc has been extended to organic molecules and protein side chains [7]. For zinc on a small carboxylate molecule, errors were 6 to 12 kcal/mol, against 9 to 24 for the best ordinary model [8] | Those errors are above our limit of 5. Citrate would need new parameters | Unknown. The installed OpenMM has an AMOEBA file for this graphics chip, but its manual names only NVIDIA (CUDA) |
| **D. Drude (polarizable)** | Yes, by a physical formula | For calcium with short peptides it beat ordinary models, but it broke down at short calcium–carboxylate distances [9]. We found no zinc–carboxylate settings | We would have to build the zinc rules ourselves | Not worked out |
| **E. DFT at every step** | Yes, directly | The reference for all the others | Far too slow | One energy takes about 33 s when three run together, so 1 ps (1,000 steps) is about 9 h. We need 840,000 ps |
| **F. Fast approximate quantum chemistry** | Partly | For the same zinc molecule as in C, the best older method was off by 5.6 [8]. We found no zinc–carboxylate test of the newer GFN2-xTB | Accuracy probably too low | Not timed |

Other ready-made machine-learned models are left out: three of them (UMA, MACE-OMol, ORB-OMol) had errors of 8.5 to 22.9 kcal/mol for charged pairs in a 2026
test [10]. Part of that error came from the shapes used, not only from the models. That test did not include MACE-POLAR-1, so it is also a warning for A.
In a magnesium study, networks without long-range electrostatics got the energy of putting the ions into water badly wrong [6].

## Recommendation: test A first, on fixed shapes only

- It is the only option that is ready-made, needs no new citrate or biochar rules, and includes the missing effect.
- Its water is not good enough to take on trust, so passing would not mean "simulate everything with it". If it ranks the grips well but is too slow or
  poor for water, it can serve as the starting point for B, which would need less training data. That saving is our expectation, not a published result.
- If it fails, B with our own DFT data is the next candidate.

**A correction to what was said earlier.** The 142 DFT energies cannot screen this model as they are. They include the pull of about 2,000
surrounding waters as fixed charges, and we found no sign that this model accepts those. The 142 *shapes* can be reused, but their DFT energies must be
recalculated without the surroundings.

### What the test would be (not started)

| Step | Time |
|--|--|
| Install the software and download one model file (33 to 130 MB), after accepting its academic licence | about 0.5 h, a guess |
| PBE0 energies of the 142 shapes without the surrounding water | about 1.3 h, from our measured speed |
| Model energies of the same shapes, and a short speed test on a water box | about 1 h, a guess |
| **Total** | **about 3 h** |

- **Pass:** average error between any two grips under 5 kcal/mol, the same limit as before, for the shapes of both water types. The scatter is also reported. This test is
  sharper than step 1, because model and DFT are compared on exactly the same shapes.
- The rule would be fixed in a commit first. Measured binding energies would not be used.
- The speed test decides whether a full simulation is realistic. No time for a full citrate run can be given before it.
- The model file would not be added to GitHub.

**Biochar:** none of these options is ready for it. Whatever is chosen must first pass the grip test, then acetate and citrate.

## How far to trust this comparison

- Only [3] was read in full or nearly so. For [1], [2] and [6], part of the text was read and the rest was summarised by a tool. For [8] and [10], we read the abstract
  or the relevant passages. For [4], [5], [7] and [9], only abstracts or search extracts.
- The errors in the table come from different tests, so they do not rank the options against each other. In [8] they are errors in comparing shapes of one molecule, not binding energies.

## Sources

1. [MACE-POLAR-1](https://arxiv.org/abs/2602.19411), its [manual](https://mace-docs.readthedocs.io/en/latest/guide/polar_mace.html) and [files](https://github.com/ACEsuit/mace-foundations/releases)
2. [Water benchmark of machine-learned models](https://arxiv.org/html/2612.31292)
3. [Academic Software Licence](https://github.com/gabor1/asl)
4. [DP/MM for zinc in proteins](https://www.biorxiv.org/content/10.1101/2023.09.29.560253)
5. [Divalent ions and amino-acid side-chain analogues with neural networks](https://pure.ecnu.edu.cn/en/publications/interaction-of-divalent-cations-and-amino-acids-in-bulk-water-mol/)
6. [Neural networks for magnesium in water](https://arxiv.org/abs/2606.20105)
7. [Zinc coordination with AMOEBA](https://pubs.acs.org/doi/10.1021/ct200812y)
8. [Acetyl-histidine with zinc, benchmark of methods](https://arxiv.org/abs/1810.10596)
9. [Force fields for calcium and peptides against DFT](https://doi.org/10.1063/5.0020768)
10. [Machine-learned models fail for charged systems](https://arxiv.org/abs/2611.33830)
