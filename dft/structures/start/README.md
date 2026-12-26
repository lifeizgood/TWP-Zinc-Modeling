# Starting structures (step 2)

Rough starting geometries for the DFT competition ladder. Every file's comment
line gives its charge and spin multiplicity. All are closed-shell singlets
(multiplicity 1, `xtb --uhf 0`). These are **not optimised**: xtb (step 3)
does that.

| File | Molecule | Charge | Multiplicity | Atoms |
| --- | --- | --- | --- | --- |
| `h2o.xyz` | water | 0 | 1 | 3 |
| `zn_h2o6.xyz` | [Zn(H2O)6]2+ | +2 | 1 | 19 |
| `ca_h2o6.xyz` | [Ca(H2O)6]2+ | +2 | 1 | 19 |
| `cit3m.xyz` | citrate 3- (main form at pH 6-6.5) | -3 | 1 | 18 |
| `hcit2m.xyz` | hydrogen citrate 2- | -2 | 1 | 19 |
| `bc_coo.xyz` | naphthalene-2-carboxylate (biochar -COO-) | -1 | 1 | 20 |
| `bc_cooh.xyz` | naphthalene-2-carboxylic acid (biochar -COOH) | 0 | 1 | 21 |
| `zn_cit_h2o3.xyz` | [Zn(cit)(H2O)3]- | -1 | 1 | 28 |
| `zn_hcit_h2o3.xyz` | [Zn(Hcit)(H2O)3] | 0 | 1 | 29 |
| `zn_bccoo_h2o5.xyz` | [Zn(H2O)5(O2C-naphthyl)]+ | +1 | 1 | 36 |
| `zn_bccooh_h2o5.xyz` | [Zn(H2O)5(HO2C-naphthyl)]2+, bound via C=O | +2 | 1 | 37 |
| `ca_cit_h2o3.xyz` | [Ca(cit)(H2O)3]- | -1 | 1 | 28 |
| `ca_hcit_h2o3.xyz` | [Ca(Hcit)(H2O)3] | 0 | 1 | 29 |
| `ca_bccoo_h2o5.xyz` | [Ca(H2O)5(O2C-naphthyl)]+ | +1 | 1 | 36 |
| `ca_bccooh_h2o5.xyz` | [Ca(H2O)5(HO2C-naphthyl)]2+, bound via C=O | +2 | 1 | 37 |

Citrate binds tridentate: hydroxyl O, central carboxylate O and one terminal
carboxylate O, replacing three waters on one face of the octahedron. In
`*_hcit_*` the protonated terminal carboxylate does not bind.

`zn_h2o6.xyz` was written by hand. The rest come from
`dft/scripts/build_structures.py`; `dft/scripts/check_structures.py` runs the
walkthrough checks (all 15 pass).

Starting distances: Zn-O 2.09 A, Ca-O 2.40 A (typical values in water).

Choices to confirm with Achint: biochar fragment size (naphthalene for now;
pyrene or coronene later) and Ca hydration number (6 here, to match Zn; Ca2+
in water usually has 7-8).
