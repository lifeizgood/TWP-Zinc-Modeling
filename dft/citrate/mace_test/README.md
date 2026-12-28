# MACE-POLAR-1 test: result

2026-12-28 (Pacific). Limit and shapes were fixed beforehand in [PLAN.md](PLAN.md), where the terms are defined.

**Accuracy: pass. Speed: far too slow on this Mac for full binding-energy simulations.**

## Does it rank the grips as DFT does?

142 shapes against PBE0. "Gap" is the average energy of the first grip minus the second, kcal/mol; negative means the first is more stable. The limit for the error is 5.

| Water | Pair | DFT gap | Model gap | Error | Error in each repeat |
|--|--|--|--|--|--|
| TIP3P | A − B | −29.6 | −29.1 | +0.5 ± 0.3 | 1.0, 0.0, 0.5 |
| TIP3P | A − C | −31.6 | −28.4 | +3.2 ± 0.4 | 3.4, 2.0, 4.3 |
| TIP3P | C − B | +2.0 | −0.7 | −2.7 ± 0.4 | −2.4, −1.9, −3.8 |
| SPC/E | A − B | −27.3 | −27.2 | +0.2 ± 0.4 | 0.0, 0.6, −0.1 |
| SPC/E | A − C | −34.1 | −29.9 | +4.2 ± 0.3 | 2.9, 5.4, 4.4 |
| SPC/E | C − B | +6.8 | +2.7 | −4.1 ± 0.4 | −2.9, −4.8, −4.5 |

- All six are under 5, so the test is passed. Errors scatter by only 0.9 to 1.5 kcal/mol from shape to shape.
- Two are not far below the limit (4.2 and 4.1), and one repeat alone (5.4) is above it. By the plan's own definition, two standard errors, none is
  "narrow". Judged by the spread between the three repeats instead, both would be (4.2 ± 0.7 and 4.1 ± 0.6).
- The crystal grip comes out clearly best in both. The one difference in order is C against B in TIP3P, where DFT itself puts them only 2 apart.
- **Against ωB97M-V, the kind of DFT the model was trained on, the largest of the six errors is 1.4** (36 shapes). So most of the error above is a disagreement
  between the two kinds of DFT, not a failure of the network.

## What this does not show

- These clusters have no surrounding water, which exaggerates how much zinc gains from more oxygens. **The 27 to 34 kcal/mol advantage of the crystal grip
  is not its advantage in water**, and it does not change the "unclear" verdict of the [larger grip check](../grip_check/README_LARGER.md).
- Without surrounding water, the DFT electrons are also loosely held (gap of 0.3 to 3.8 eV between filled and empty levels), so the reference is itself less certain than it would be in water.
- The shapes come from Model 3. The model's own water, its preferred shapes and its binding energies were not tested.

## How fast is it here?

Seconds for one energy-and-forces step of a periodic box, 32-bit numbers, nothing else running. A step moves the simulation by about 1 fs
(a millionth of a nanosecond).

| Box side | Atoms | Graphics chip | Processor | Memory (chip / processor) |
|--|--|--|--|--|
| 12 Å | 169 | 0.69 s | 1.6 s | 12 / 6 GB |
| 16 Å | 424 | 1.6 s | 4.0 s | 31 / 10 GB |
| 18 Å | 598 | 2.7 s | not run | 35 GB / – |
| 20 Å | 814 | out of memory | 7.4 s | – / 16 GB |
| 25 Å | 1,591 | – | 14.7 s | – / 27 GB |
| 44 Å, the Model 3 box | 6,328 | – | about 58 s, extrapolated | – / about 100 GB, extrapolated; this Mac has 48 |

- Time grows in step with the number of atoms. 12 or 18 processor threads are no faster than 6 (4.0 and 4.2 s against 4.0 at 16 Å).
- The time goes into the network itself (each atom has about 90 neighbours), not into a setting we could change.
- The makers list only NVIDIA chips and processors. On the Apple chip it ran after sending one small matrix step to the processor; for a saved shape
  the largest force agrees with the processor's to about 0.05%.

## Time estimate for full simulations on this Mac

Same number of windows and length as Model 3 (44 windows for acetate, 70 for citrate, 2 ns each), 1 fs steps. The model brings its own water,
so there is one set, not one per water type.

| | 25 Å box, 5.9 ps per day | Model 3 box, about 1.5 ps per day |
|--|--|--|
| Zinc + acetate, one repeat (88 ns) | about 41 years | about 160 years, and does not fit in memory |
| Zinc + citrate, one repeat (140 ns) | about 65 years | about 260 years, and does not fit in memory |

Three repeats take three times as long. A tenth of the length would still take years, and the 25 Å box is barely large enough for the 11.7 Å separation the method needs.
**So the full simulations should not be started on this Mac.** NVIDIA hardware was not timed.

## Recommended next step

Use the model as a teacher instead of as the simulator: Model 3 keeps doing the fast work, and a learned correction around zinc is trained on
MACE-POLAR-1 energies and forces, checked against our own DFT (option B in [MODEL_OPTIONS.md](../MODEL_OPTIONS.md)). One 37-atom shape takes this model about 1 s against about
60 s of machine time for PBE0. The open problem is how to include the surrounding water. The plan is in [TEACHER_PLAN.md](../TEACHER_PLAN.md) and waits for the project owner; nothing has been started.
Biochar still waits.

## Files

- `summary.json`: all comparisons. `model_energies.json`, `energies_pbe0/` (142), `energies_wb97m-v/` (36): energies. `speed_cpu.json`, `speed_mps.json`: timings.
- Scripts in `../scripts/`: `mace_dft.py`, `mace_energy.py`, `mace_compare.py`, `mace_speed.py`.
- Setup: Python 3.12, `mace-torch` 0.3.17, `graph_longrange` 0.4.4, `torch` 2.9.1 (2.16 does not work with it). On the Apple chip, set `PYTORCH_ENABLE_MPS_FALLBACK=1`.
- The model file (MACE-POLAR-1-M, 68 MB, academic non-commercial licence) is not in this repository; `mace_energy.py` checks its fingerprint.
- Setup checks: turning a shape changes the energy by 0.0003 eV (0.007 kcal/mol); forces on zinc match energy differences to 0.000002 eV/Å.
