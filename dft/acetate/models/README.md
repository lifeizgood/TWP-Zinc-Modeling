# Water models: ranking and log

The first acetate run bound zinc 13.1 kcal/mol too strongly. This page ranks other
ways to model the water and logs every one tried. **Rules, fixed before the first
result:** a model passes if A1 lands within 3 kcal/mol of the measured −2.16 kcal/mol,
every species in a reaction gets the same treatment, and nothing is adjusted to
match the measurement. Citrate waits until acetate passes.

## Ranked options

Run times are for one test of zinc + 1 acetate on this machine (4 cores, 15 GB, no GPU).
They are our estimates. The errors are the papers' own, mostly for other molecules, so they show
what to hope for and do not predict our error.

| Rank | Water model | Error reported | Our software | Est. time |
|--|--|--|--|--|
| 1 | **Cluster-continuum:** 18 explicit waters around zinc, 8 around free acetate, implicit water (IEF-PCM) outside | Cu²⁺ hydration: 27 kcal/mol with 6 waters, 2 with 18 [1]. Divalent metals in a cage ligand: 25–39 with implicit water only, 5–6 with 16 explicit waters, before a pKa correction [2] | Yes (PySCF + xtb) | ~21 h |
| 2 | **Same clusters with SMD outside** | Zn²⁺, Cd²⁺, Hg²⁺, Cu²⁺ and small anions: standard deviation 2.3, mean error 0.9, with 8–10 waters and MP2 energies [3] | Yes | ~3 h, reusing the shapes from 1 |
| 3 | **All-explicit-water simulation** with a standard ion force field (12-6-4) | Zinc + acetate itself, before fitting: +1.4, +2.0 or −4.3, depending on the water model (TIP3P, SPC/E, OPC). The older 12-6 form: −4.3 to −6.3. After fitting to this same measurement: within 0.2 [8]. Off by about 4–5 at nitrogen sites before fitting [4]. Cd²⁺ and Ni²⁺ with diamines: under 1 with purpose-made parameters [5] | OpenMM installs from pip; setup not yet tested | ~1–2 days |
| 4 | **CPCM or COSMO, no explicit water** | Same tests as 1: 25–39 for divalent metals [2]. Zinc chelation: solvation term too weak by about 6–12 [6] | Yes | ~2 h |
| 5 | **COSMO-RS** | In [6], among the models that missed the zinc solvation term. Its main metal-binding papers could not be opened | Only partly | Not estimated |
| 6 | **DFT simulation of the whole liquid** | No paper opened with a binding free energy to compare | Too slow for 4 cores | Weeks or more |

Already tried: IEF-PCM with only the inner waters, SMD with only the inner waters, and four waters around free acetate.

### Why number 1 comes first

The papers point to the missing second layer of water as the largest error for small 2+ ions, and
adding it is the fix that worked best. It also keeps our DFT method, so any change comes from
the water. It avoids fitting: the most accurate force fields were tuned to measured
binding, which would make our test circular [8].

A warning: in [6], up to 28 explicit waters changed a zinc chelation energy by about 1 kcal/mol or less.
So this may not work. That ligand set was also different from acetate.

### Papers (each one opened and read, as full text or abstract)

1. Bryantsev, Diallo and Goddard 2008, [abstract](https://authors.library.caltech.edu/records/tqwx9-khj61)
2. Computational predictions of metal–macrocycle stability constants, [full text](https://par.nsf.gov/servlets/purl/10310191). Zinc itself was left out of the paper's average error
3. Riccardi and others 2013, [abstract](https://impact.ornl.gov/en/publications/cluster-continuum-calculations-of-hydration-free-energies-of-anio/) and [highlight](https://www.esd.ornl.gov/programs/rsfa/documents/highlights/20121126_Riccardi_highlight.pdf)
4. Panteva, Giambaşu and York 2015, [full text](https://theory.rutgers.edu/resources/pdfs/Panteva_JChemPhysB_2015_v119_p15460.pdf)
5. Simulating metal complex formation in water 2025, [full text](https://arxiv.org/html/2504.20818)
6. Mukadam and East 2022, [full text](https://uregina.ca/~eastalla/2022chel.pdf)
7. Ca²⁺ and Na⁺ with acetate by explicit-water simulation, [full text](https://arxiv.org/pdf/1801.05888). Best results were within about 30% of experiment, and the answer depended on the force field
8. Jafari and others 2024, "Thermodynamics of Metal–Acetate Interactions", [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12203879/), read from a PDF supplied by the project owner after the ranking was first posted

### What paper 8 changes

- It lists the same measured value for zinc + acetate that we use, −2.16 kcal/mol.
- It is the only paper here that tests zinc + acetate directly, so it is the best guide to option 3.
- The unfitted results run from −0.2 to −6.5 depending only on the water model. Two of the three would pass our limit, but choosing one because it passes would be picking the answer. If option 3 is needed, all three water models get run and reported.
- The fitted version matches because it was fitted to this number, so matching it again proves nothing. It would need a test on something it was not fitted to, such as zinc + 2 acetates.
- In its simulations acetate holds zinc through one oxygen at least 98% of the time, as in our first run.

The order stays the same: option 1 was already running and option 2 reuses its shapes.

## Method for number 1

- A1: Zn(H₂O)₁₈²⁺ + CH₃COO⁻(H₂O)₈ → Zn(CH₃COO)(H₂O)₁₈⁺ + (H₂O)₈
- A2: Zn(CH₃COO)(H₂O)₁₈⁺ + CH₃COO⁻(H₂O)₈ → Zn(CH₃COO)₂(H₂O)₁₈ + (H₂O)₈
- Both sides have the same number of molecules and explicit waters, so most hydrogen-bond errors cancel.
- (H₂O)₈ stands for eight molecules of liquid water. Its correction is RT ln(55.5/8) = +1.15 kcal/mol.
- Zinc with one acetate is tried bound through one oxygen (5 or 6 bound atoms), through both, and with acetate in the second water layer. The measured constant includes all of these.
- Shapes: xtb dynamics followed by slow cooling (`microsolvate.py`), DFT ranking (`rank_pool.py`), then PBE0-D3(BJ)/def2-SVP optimisation. Energy: PBE0-D3(BJ)/def2-TZVP. IEF-PCM throughout.
- **Cheaper than before:** thermal terms come from xtb frequencies, because DFT frequencies on 62 atoms would take most of a day each. On the small complexes, xtb and DFT differ by 0.1 kcal/mol for a reaction that frees one water (A2) and by 2.4–2.5 for A1. Here no free waters are released, but this is still a 1–2 kcal/mol uncertainty.
- **Main weakness:** a 62-atom cluster has very many shapes, and only the best few found are used.

## Log of models tried

| Model | A1 | Error | Result |
|--|--|--|--|
| IEF-PCM, inner waters only | −15.3 | −13.1 | Fail |
| SMD, inner waters only (two shapes tried) | −13.8 to −19.1 | −11.7 to −17.0 | Fail |
| IEF-PCM, 4 waters around free acetate only | −13.5 | −11.3 | Fail |
| 1. Cluster-continuum, 18 + 8 waters, IEF-PCM | −13.6 | −11.4 | Fail |
| 2. Same clusters, SMD | −9.2 | −7.1 | Fail |
| 3. Explicit-water simulation, TIP3P | −4.6 ± 0.2 (2 ns per window) | −2.4 | Inside the limit |
| 3. Explicit-water simulation, SPC/E | −3.7 ± 0.3 (2 ns per window) | −1.6 | Inside the limit |
| 3. Explicit-water simulation, OPC | −5.8 ± 0.2 (2 ns per window) | −3.6 | Outside the limit |
| 4. Implicit water only, CPCM | −15.4 | −13.2 | Fail |
| 4. Implicit water only, COSMO | −16.5 | −14.4 | Fail |
| **3. Verdict, by the rule set beforehand** | | | **Not a pass:** two of three are inside, so the answer depends on the water model |

The earlier Model 3 values (TIP3P −5.4, SPC/E −4.6) came from faulty boxes and are withdrawn; see "Method for number 3".

Models 1 and 2 by binding shape (zinc has six bound atoms in both). The lowest value counts:

| Acetate bound through | Model 1 | Model 2 |
|--|--|--|
| One oxygen | −11.2 | −6.8 |
| Both oxygens | −13.6 | −9.2 |

The two remaining shapes (five bound atoms, and acetate in the second water layer) were not run. They could only
make binding stronger, so they cannot turn a fail into a pass.

**Was it luck in the shape search?** An independent second search for the free zinc cluster
(`cluster_continuum_search2/`) found one shape 2.0 kcal/mol lower than the first search (quick DFT energies, before
relaxation). Using it would weaken binding by about 2, to roughly −11.6 and −7.2. Both models still fail. The zinc–acetate
clusters were not searched again; a better shape there would push the other way. So the shape search leaves an
uncertainty of at least 2 kcal/mol, and we quote the values from the first search, which treated every cluster alike.

Model 2 uses 302 surface points per atom, as IEF-PCM does, because PySCF's SMD default of 590 did not fit
in memory for the zinc clusters. On free (H₂O)₈ and acetate the difference is 0.1–0.2 kcal/mol.

## Method for number 3

- One Zn²⁺ and one acetate in a periodic box of about 600 water molecules, 298 K and 1 atm, in OpenMM.
- Forces: zinc has the published 12-6-4 parameters for each water model. Acetate has ff14SB types with charges from HF/6-31G*. No parameter is fitted to binding data.
- 44 windows, 1 ns each at first, then 2 ns each to see whether the answer has settled. They steer the zinc–acetate distance (2.4 to 11.7 Å) and, near contact, the number of waters on zinc. Neighbouring windows swap places to improve sampling.
- The water count was added after a first try that steered only the distance. Zinc must lose one water to bind acetate, and that swap was too slow, so some windows stayed stuck in the wrong state and the data were unusable. This was a sampling fault found before any result was accepted; the forces are unchanged. The steering is removed exactly at the end (MBAR).
- The distance profile gives the binding constant at 1 M. All distances below 6.5 Å count as bound; other cut-offs are reported too. A small correction accounts for the attraction still present at 9–11.5 Å.
- **Fault found on 2026-12-26:** the starting boxes were too empty (0.63–0.69 g/cm³) and nothing checked that the density settled before counting began. TIP3P was still at 0.77 after 1 ns; SPC/E rose from 0.85 to 0.97 during its run; OPC has been at 0.99 since about 0.4 ns. Details in [HANDOFF.md](../../../HANDOFF.md). Models 1 and 2 use no water box and are not affected.
- **Cause and fix (2026-12-26):** the count of waters on zinc was coded as bonds from zinc to every water. OpenMM then treated the whole box as one molecule, so the pressure control (barostat) could not move waters closer together. It is now a pair force with the same function. On 33 saved states the energies and forces are identical in double precision, and the TIP3P bubble closes within about 25 ps. The forces, windows, steps and analysis are unchanged. This fault affected all three water models, OPC included.
- **Box limits, set before any result from the refilled boxes:** each start is settled for at least 0.4 ns (0.1 ns at 1000 bar, then 1 atm until two successive 0.1 ns averages of the volume differ by less than 1%). Counting starts only if no point of any box is more than 0.45 nm from a heavy atom (no bubble). Every 0.25 ns the run stops itself if the average volume is more than 2% from expected, if any window is more than 3% off, or if a hole appears. Expected volume: the waters at their published density (TIP3P 0.982, SPC/E 0.998, OPC 0.997 g/cm³) plus 14 cm³/mol for the ions. Volume is recorded every 1 ps.
- **Old runs** are kept in `explicit_md/old_underfilled_boxes/` and are not used. The TIP3P and SPC/E replacements start from scratch and run 2 ns per window.
- TIP3P, SPC/E and OPC water are all run and all reported. **Rule set before the first result:** the model passes only if all three land within 3 kcal/mol. A mixed result counts as "depends on the water model", not as a pass.

### Results of number 3 (2026-12-26)

| Water | ΔG (kcal/mol) | Error against −2.16 | Four quarters of the counted run | Box volume, whole run |
|--|--|--|--|--|
| TIP3P | −4.57 ± 0.25 | −2.41 | −4.06, −4.73, −5.18, −4.29 | within 1.1% of expected in every window |
| SPC/E | −3.72 ± 0.32 | −1.56 | −3.16, −4.04, −3.23, −4.45 | within 0.8% |
| OPC | −5.75 ± 0.17 | −3.59 | −5.42, −5.56, −6.20, −5.59 | within 0.6% |

- ± is the standard error from the four quarters, so it is itself rough. OPC misses the limit by 0.6, more than three standard errors.
- All three bind acetate too strongly, by 1.6 to 3.6. No bubble and no box outside the limits at any check.
- **Computer:** MacBook Pro (Mac17,9), Apple M5 Pro, 18 CPU cores, 20 graphics cores, 48 GB, macOS 27.2.1. OpenMM 8.6.1, OpenCL on the graphics chip, 8 processes, about 1,900 to 2,450 ns/day.
- **Precision:** single, the most precise setting this chip accepts (mixed and double are refused; `benchmark/platform_precision.json`).
- **Check before the run,** 132 saved states, graphics minus CPU: average +0.004, largest +0.012 kcal/mol in total energy. Estimated effect on binding about 0.002. Nine short runs of 250 ps were stable (298.7 K on average, target 298.15 K; CPU 299.1 K). Files `platform_energies.json`, `platform_stability.json`.
- **Check after the run** (`scripts/md_recheck.py`, `results/<water>_recheck.json`): 352 saved snapshots per water, energies recomputed on the CPU and in double precision, then the binding energy reweighted.

| Water | CPU minus graphics, average | Largest | Change in binding energy, CPU | Change, double precision |
|--|--|--|--|--|
| TIP3P | −0.0033 | −0.016 | +0.0014 | +0.0017 |
| SPC/E | −0.0036 | −0.014 | −0.0001 | +0.0004 |
| OPC | −0.0050 | −0.022 | +0.0002 | +0.0002 |

All are far below the 0.1 kcal/mol limit. This tests rounding in the energies of the sampled shapes. It does not repeat the sampling on the CPU.

### Number 4: CPCM and COSMO (2026-12-26)

![Every water model tried](../results/water_models.png)

- Same 25 shapes, frequencies, functional and basis as the first run; only the implicit water changes. PySCF's C-PCM and COSMO, ε = 78.3553, def2-TZVP energies at the def2-SVP (IEF-PCM) shapes. The shapes were not re-optimised.
- The best shape is the same as in the first run (acetate through one oxygen, four waters). CPCM changes A1 by −0.1 and COSMO by −1.3. That is expected: at water's high dielectric constant the three methods are nearly the same.
- Run on the MacBook Pro's CPU with PySCF 2.15.1 (Python 3.11.18, NumPy 2.4.6, SciPy 1.17.1). Four finished IEF-PCM energies repeated to within 0.00001 kcal/mol of the cloud values. Results: `../results/reactions_sp_c-pcm.md` and `reactions_sp_cosmo.md`.

### Where this leaves the list

Models 1 to 4 have been tried and none passes. COSMO-RS (5) is only partly available in our software, and simulating the
whole liquid with DFT (6) would take weeks or more. By the plan, we stop here and do not start zinc + 2 acetates or citrate.

## Was it something other than the water?

Checked with `scripts/method_checks.py`, on the first run's shapes:

| Possible cause | Finding | Verdict |
|--|--|--|
| No diffuse functions in def2-TZVP | def2-TZVPD changes A1 by −0.3 (−15.3 to −15.6) | Not the cause |
| The DFT functional | In the gas phase, ωB97M-V and MP2 bind acetate 2.1 and 1.9 less strongly than PBE0-D3 | A small part, about 2 of the 13 |
| The 55.5 M water correction | It makes binding weaker by 4.8. Removing it would increase the error. Releasing 1, 2 or 3 waters gives −14.7, −15.3 and −13.3 | Not the cause |
| Implicit water's energy for one water molecule | −6.8, against −6.3 measured | Not the cause |
| Unbalanced reaction | Atoms and charge are checked in code for every reaction | Balanced |

In the gas phase A1 is −199 kcal/mol. The water model has to cancel about 185 of that, so
an error of a few percent in the ions' hydration is enough to produce the miss.
The PBE0 functional is kept for the next runs so that only the water model changes.
