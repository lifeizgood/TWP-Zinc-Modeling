# Automated checks: 195 pass, 0 fail

| Result | System | Check | Detail |
|--|--|--|--|
| pass | methylpyridine | bond list matches the shape | 14 close pairs, 14 bonds; ring flat to 0.010 A |
| pass | catechol | bond list matches the shape | 12 close pairs, 12 bonds; ring flat to 0.013 A |
| pass | methylpyridine | atom types equal antechamber's | nb ring nitrogen, ca ring carbons, c3 methyl, h4 next to N, ha other ring H, hc methyl H |
| pass | catechol | oxygen and hydrogen types equal antechamber's | O o/o, H ha/ha |
| pass | catechol | ring carbons typed aromatic (ca), not quinone | antechamber gives {'C1': 'c', 'C2': 'c', 'C3': 'cc', 'C4': 'cd', 'C5': 'cd', 'C6': 'cc'}; Lennard-Jones and C4 the same either way: True |
| pass | acetate spce | ligand charges = fitted charges | largest difference 1.8e-09 e, sum -1.00000 |
| pass | acetate spce | zinc 2+, water charges published, all waters alike | O -0.8476, H 0.4238, 635 waters |
| pass | acetate spce | Lennard-Jones = published | largest difference 3.0e-10 |
| pass | acetate spce | zinc pairs follow the Lorentz-Berthelot rule | largest relative difference 3.9e-09 |
| pass | acetate spce | C4 = zinc-water C4 x polarisability ratio, each atom | largest difference 3.3e-07; water 231.2, CT 169.9, C 216.5, O2 91.1, HC 62.0 |
| pass | acetate spce | C4 zero for every pair without zinc | 36 type pairs |
| pass | acetate spce | ligand bonds and angles = published | 6 bonds, 9 angles |
| pass | acetate spce | one 12-6 + Coulomb force and one C4 force | CMMotionRemover, CustomCVForce, CustomNonbondedForce, HarmonicAngleForce, HarmonicBondForce, MonteCarloBarostat, NonbondedForce, PeriodicTorsionForce |
| pass | acetate spce | atom order equals the file, zinc found | 1913 atoms, zinc is number 7 |
| pass | acetate spce | charge, sigma, epsilon in OpenMM units | largest difference 0e+00 e, 6e-17 nm, 0e+00 kJ/mol |
| pass | acetate spce | C4 per atom, kcal A^4 to kJ nm^4 | largest difference 0e+00 kJ nm^4 |
| pass | acetate spce | C4 group: zinc with every other atom, once | 1 group, 1 x 1912 |
| pass | acetate spce | exclusions = pairs within 3 bonds; 1-4 scaled 1/1.2 and 1/2 | 1926 pairs, 6 of them 1-4; mismatches 0 |
| pass | acetate spce | zinc excluded from nothing | both forces share one exclusion list |
| pass | acetate spce | water geometry | O-H 1.0000 1.0000, H-H 1.6330 A |
| pass | acetate spce | cutoffs 10 A and particle-mesh Ewald | Ewald tolerance 0.0005 |
| pass | acetate spce | zinc-ligand energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0055 with the run's Ewald setting; at 2.0 A -190.94 against -190.94 |
| pass | acetate spce | zinc-water energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0026 with the run's Ewald setting; at 2.0 A -66.32 against -66.32 |
| pass | acetate spce | C4 energy of the whole box | largest difference 4.1e-05 kcal/mol, 3 shapes |
| pass | acetate spce | steered distance and water count | largest difference 2.6e-07 |
| pass | acetate spce | total energy against Amber's own engine (sander) | OpenMM minus sander [-0.023, -0.024, -0.023] kcal/mol of about -7780 |
| pass | acetate tip3p | ligand charges = fitted charges | largest difference 1.8e-09 e, sum -1.00000 |
| pass | acetate tip3p | zinc 2+, water charges published, all waters alike | O -0.8340, H 0.4170, 635 waters |
| pass | acetate tip3p | Lennard-Jones = published | largest difference 3.1e-10 |
| pass | acetate tip3p | zinc pairs follow the Lorentz-Berthelot rule | largest relative difference 3.3e-09 |
| pass | acetate tip3p | C4 = zinc-water C4 x polarisability ratio, each atom | largest difference 3.3e-07; water 231.6, CT 170.2, C 216.8, O2 91.3, HC 62.1 |
| pass | acetate tip3p | C4 zero for every pair without zinc | 36 type pairs |
| pass | acetate tip3p | ligand bonds and angles = published | 6 bonds, 9 angles |
| pass | acetate tip3p | one 12-6 + Coulomb force and one C4 force | CMMotionRemover, CustomCVForce, CustomNonbondedForce, HarmonicAngleForce, HarmonicBondForce, MonteCarloBarostat, NonbondedForce, PeriodicTorsionForce |
| pass | acetate tip3p | atom order equals the file, zinc found | 1913 atoms, zinc is number 7 |
| pass | acetate tip3p | charge, sigma, epsilon in OpenMM units | largest difference 0e+00 e, 6e-17 nm, 0e+00 kJ/mol |
| pass | acetate tip3p | C4 per atom, kcal A^4 to kJ nm^4 | largest difference 0e+00 kJ nm^4 |
| pass | acetate tip3p | C4 group: zinc with every other atom, once | 1 group, 1 x 1912 |
| pass | acetate tip3p | exclusions = pairs within 3 bonds; 1-4 scaled 1/1.2 and 1/2 | 1926 pairs, 6 of them 1-4; mismatches 0 |
| pass | acetate tip3p | zinc excluded from nothing | both forces share one exclusion list |
| pass | acetate tip3p | water geometry | O-H 0.9572 0.9572, H-H 1.5136 A |
| pass | acetate tip3p | cutoffs 10 A and particle-mesh Ewald | Ewald tolerance 0.0005 |
| pass | acetate tip3p | zinc-ligand energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0054 with the run's Ewald setting; at 2.0 A -194.33 against -194.33 |
| pass | acetate tip3p | zinc-water energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0012 with the run's Ewald setting; at 2.0 A -65.25 against -65.25 |
| pass | acetate tip3p | C4 energy of the whole box | largest difference 3.2e-05 kcal/mol, 3 shapes |
| pass | acetate tip3p | steered distance and water count | largest difference 1.6e-07 |
| pass | acetate tip3p | total energy against Amber's own engine (sander) | OpenMM minus sander [-0.017, -0.018, -0.017] kcal/mol of about -6733 |
| pass | acetate opc | ligand charges = fitted charges | largest difference 1.8e-09 e, sum -1.00000 |
| pass | acetate opc | zinc 2+, water charges published, all waters alike | O 0.0000, H 0.6791, 630 waters |
| pass | acetate opc | Lennard-Jones = published | largest difference 4.7e-10 |
| pass | acetate opc | zinc pairs follow the Lorentz-Berthelot rule | largest relative difference 1.6e-09 |
| pass | acetate opc | C4 = zinc-water C4 x polarisability ratio, each atom | largest difference 1.6e-07; water 225.0, CT 165.3, C 210.7, O2 88.7, HC 60.3 |
| pass | acetate opc | C4 zero for every pair without zinc | 49 type pairs |
| pass | acetate opc | ligand bonds and angles = published | 6 bonds, 9 angles |
| pass | acetate opc | one 12-6 + Coulomb force and one C4 force | CMMotionRemover, CustomCVForce, CustomNonbondedForce, HarmonicAngleForce, HarmonicBondForce, MonteCarloBarostat, NonbondedForce, PeriodicTorsionForce |
| pass | acetate opc | atom order equals the file, zinc found | 2528 atoms, zinc is number 7 |
| pass | acetate opc | charge, sigma, epsilon in OpenMM units | largest difference 0e+00 e, 6e-17 nm, 0e+00 kJ/mol |
| pass | acetate opc | C4 per atom, kcal A^4 to kJ nm^4 | largest difference 0e+00 kJ nm^4 |
| pass | acetate opc | C4 group: zinc with every other atom, once | 1 group, 1 x 2527 |
| pass | acetate opc | exclusions = pairs within 3 bonds; 1-4 scaled 1/1.2 and 1/2 | 3801 pairs, 6 of them 1-4; mismatches 0 |
| pass | acetate opc | zinc excluded from nothing | both forces share one exclusion list |
| pass | acetate opc | water geometry | O-H 0.8724 0.8724, H-H 1.3712 A |
| pass | acetate opc | cutoffs 10 A and particle-mesh Ewald | Ewald tolerance 0.0005 |
| pass | acetate opc | zinc-ligand energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0078 with the run's Ewald setting; at 2.0 A -192.85 against -192.85 |
| pass | acetate opc | zinc-water energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0028 with the run's Ewald setting; at 2.0 A -69.29 against -69.29 |
| pass | acetate opc | C4 energy of the whole box | largest difference 1.7e-05 kcal/mol, 3 shapes |
| pass | acetate opc | steered distance and water count | largest difference 2.8e-07 |
| pass | acetate opc | total energy against Amber's own engine (sander) | OpenMM minus sander [-0.033, -0.042, -0.04] kcal/mol of about -8393 |
| pass | citrate spce | ligand charges = fitted charges | largest difference 2.6e-09 e, sum -3.00000 |
| pass | citrate spce | zinc 2+, water charges published, all waters alike | O -0.8476, H 0.4238, 2102 waters |
| pass | citrate spce | Lennard-Jones = published | largest difference 3.0e-10 |
| pass | citrate spce | zinc pairs follow the Lorentz-Berthelot rule | largest relative difference 3.9e-09 |
| pass | citrate spce | C4 = zinc-water C4 x polarisability ratio, each atom | largest difference 3.3e-07; water 231.2, oh 102.0, o 91.1, c3 169.9, c 216.5, hc 62.0, ho 0.0 |
| pass | citrate spce | C4 zero for every pair without zinc | 49 type pairs |
| pass | citrate spce | ligand bonds and angles = published | 17 bonds, 28 angles |
| pass | citrate spce | one 12-6 + Coulomb force and one C4 force | CMMotionRemover, CustomCVForce, CustomNonbondedForce, HarmonicAngleForce, HarmonicBondForce, MonteCarloBarostat, NonbondedForce, PeriodicTorsionForce |
| pass | citrate spce | atom order equals the file, zinc found | 6325 atoms, zinc is number 18 |
| pass | citrate spce | charge, sigma, epsilon in OpenMM units | largest difference 0e+00 e, 6e-17 nm, 0e+00 kJ/mol |
| pass | citrate spce | C4 per atom, kcal A^4 to kJ nm^4 | largest difference 0e+00 kJ nm^4 |
| pass | citrate spce | C4 group: zinc with every other atom, once | 1 group, 1 x 6324 |
| pass | citrate spce | exclusions = pairs within 3 bonds; 1-4 scaled 1/1.2 and 1/2 | 6390 pairs, 39 of them 1-4; mismatches 0 |
| pass | citrate spce | zinc excluded from nothing | both forces share one exclusion list |
| pass | citrate spce | water geometry | O-H 1.0000 1.0000, H-H 1.6330 A |
| pass | citrate spce | cutoffs 10 A and particle-mesh Ewald | Ewald tolerance 0.0005 |
| pass | citrate spce | zinc-ligand energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0109 with the run's Ewald setting; at 2.0 A -258.06 against -258.06 |
| pass | citrate spce | zinc-water energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0008 with the run's Ewald setting; at 2.0 A -65.88 against -65.88 |
| pass | citrate spce | C4 energy of the whole box | largest difference 3.0e-06 kcal/mol, 3 shapes |
| pass | citrate spce | steered distance and water count | largest difference 3.0e-08 |
| pass | citrate spce | total energy against Amber's own engine (sander) | OpenMM minus sander [-0.007, -0.007, -0.006] kcal/mol of about -24219 |
| pass | citrate tip3p | ligand charges = fitted charges | largest difference 2.6e-09 e, sum -3.00000 |
| pass | citrate tip3p | zinc 2+, water charges published, all waters alike | O -0.8340, H 0.4170, 2103 waters |
| pass | citrate tip3p | Lennard-Jones = published | largest difference 3.1e-10 |
| pass | citrate tip3p | zinc pairs follow the Lorentz-Berthelot rule | largest relative difference 3.3e-09 |
| pass | citrate tip3p | C4 = zinc-water C4 x polarisability ratio, each atom | largest difference 3.3e-07; water 231.6, oh 102.2, o 91.3, c3 170.2, c 216.8, hc 62.1, ho 0.0 |
| pass | citrate tip3p | C4 zero for every pair without zinc | 49 type pairs |
| pass | citrate tip3p | ligand bonds and angles = published | 17 bonds, 28 angles |
| pass | citrate tip3p | one 12-6 + Coulomb force and one C4 force | CMMotionRemover, CustomCVForce, CustomNonbondedForce, HarmonicAngleForce, HarmonicBondForce, MonteCarloBarostat, NonbondedForce, PeriodicTorsionForce |
| pass | citrate tip3p | atom order equals the file, zinc found | 6328 atoms, zinc is number 18 |
| pass | citrate tip3p | charge, sigma, epsilon in OpenMM units | largest difference 0e+00 e, 6e-17 nm, 0e+00 kJ/mol |
| pass | citrate tip3p | C4 per atom, kcal A^4 to kJ nm^4 | largest difference 0e+00 kJ nm^4 |
| pass | citrate tip3p | C4 group: zinc with every other atom, once | 1 group, 1 x 6327 |
| pass | citrate tip3p | exclusions = pairs within 3 bonds; 1-4 scaled 1/1.2 and 1/2 | 6393 pairs, 39 of them 1-4; mismatches 0 |
| pass | citrate tip3p | zinc excluded from nothing | both forces share one exclusion list |
| pass | citrate tip3p | water geometry | O-H 0.9572 0.9572, H-H 1.5136 A |
| pass | citrate tip3p | cutoffs 10 A and particle-mesh Ewald | Ewald tolerance 0.0005 |
| pass | citrate tip3p | zinc-ligand energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0109 with the run's Ewald setting; at 2.0 A -260.17 against -260.17 |
| pass | citrate tip3p | zinc-water energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0025 with the run's Ewald setting; at 2.0 A -64.71 against -64.71 |
| pass | citrate tip3p | C4 energy of the whole box | largest difference 4.0e-05 kcal/mol, 3 shapes |
| pass | citrate tip3p | steered distance and water count | largest difference 3.9e-07 |
| pass | citrate tip3p | total energy against Amber's own engine (sander) | OpenMM minus sander [0.006, 0.004, 0.008] kcal/mol of about -20902 |
| pass | phthalate spce | ligand charges = fitted charges | largest difference 1.9e-09 e, sum -2.00000 |
| pass | phthalate spce | zinc 2+, water charges published, all waters alike | O -0.8476, H 0.4238, 2335 waters |
| pass | phthalate spce | Lennard-Jones = published | largest difference 4.5e-10 |
| pass | phthalate spce | zinc pairs follow the Lorentz-Berthelot rule | largest relative difference 3.4e-09 |
| pass | phthalate spce | C4 = zinc-water C4 x polarisability ratio, each atom | largest difference 9.4e-08; water 231.2, o 91.1, c 216.5, ca 216.5, ha 62.0 |
| pass | phthalate spce | C4 zero for every pair without zinc | 25 type pairs |
| pass | phthalate spce | ligand bonds and angles = published | 16 bonds, 24 angles |
| pass | phthalate spce | one 12-6 + Coulomb force and one C4 force | CMMotionRemover, CustomCVForce, CustomNonbondedForce, HarmonicAngleForce, HarmonicBondForce, MonteCarloBarostat, NonbondedForce, PeriodicTorsionForce |
| pass | phthalate spce | atom order equals the file, zinc found | 7022 atoms, zinc is number 16 |
| pass | phthalate spce | charge, sigma, epsilon in OpenMM units | largest difference 0e+00 e, 6e-17 nm, 0e+00 kJ/mol |
| pass | phthalate spce | C4 per atom, kcal A^4 to kJ nm^4 | largest difference 0e+00 kJ nm^4 |
| pass | phthalate spce | C4 group: zinc with every other atom, once | 1 group, 1 x 7021 |
| pass | phthalate spce | exclusions = pairs within 3 bonds; 1-4 scaled 1/1.2 and 1/2 | 7074 pairs, 29 of them 1-4; mismatches 0 |
| pass | phthalate spce | zinc excluded from nothing | both forces share one exclusion list |
| pass | phthalate spce | water geometry | O-H 1.0000 1.0000, H-H 1.6330 A |
| pass | phthalate spce | cutoffs 10 A and particle-mesh Ewald | Ewald tolerance 0.0005 |
| pass | phthalate spce | zinc-ligand energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0099 with the run's Ewald setting; at 2.0 A -305.86 against -305.86 |
| pass | phthalate spce | zinc-water energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0013 with the run's Ewald setting; at 2.0 A -65.87 against -65.87 |
| pass | phthalate spce | C4 energy of the whole box | largest difference 1.3e-05 kcal/mol, 3 shapes |
| pass | phthalate spce | steered distance and water count | largest difference 7.5e-08 |
| pass | phthalate spce | total energy against Amber's own engine (sander) | OpenMM minus sander [-0.004, -0.004, -0.004] kcal/mol of about -26595 |
| pass | phthalate tip3p | ligand charges = fitted charges | largest difference 1.9e-09 e, sum -2.00000 |
| pass | phthalate tip3p | zinc 2+, water charges published, all waters alike | O -0.8340, H 0.4170, 2335 waters |
| pass | phthalate tip3p | Lennard-Jones = published | largest difference 4.5e-10 |
| pass | phthalate tip3p | zinc pairs follow the Lorentz-Berthelot rule | largest relative difference 3.7e-09 |
| pass | phthalate tip3p | C4 = zinc-water C4 x polarisability ratio, each atom | largest difference 3.3e-07; water 231.6, o 91.3, c 216.8, ca 216.8, ha 62.1 |
| pass | phthalate tip3p | C4 zero for every pair without zinc | 25 type pairs |
| pass | phthalate tip3p | ligand bonds and angles = published | 16 bonds, 24 angles |
| pass | phthalate tip3p | one 12-6 + Coulomb force and one C4 force | CMMotionRemover, CustomCVForce, CustomNonbondedForce, HarmonicAngleForce, HarmonicBondForce, MonteCarloBarostat, NonbondedForce, PeriodicTorsionForce |
| pass | phthalate tip3p | atom order equals the file, zinc found | 7022 atoms, zinc is number 16 |
| pass | phthalate tip3p | charge, sigma, epsilon in OpenMM units | largest difference 0e+00 e, 6e-17 nm, 0e+00 kJ/mol |
| pass | phthalate tip3p | C4 per atom, kcal A^4 to kJ nm^4 | largest difference 0e+00 kJ nm^4 |
| pass | phthalate tip3p | C4 group: zinc with every other atom, once | 1 group, 1 x 7021 |
| pass | phthalate tip3p | exclusions = pairs within 3 bonds; 1-4 scaled 1/1.2 and 1/2 | 7074 pairs, 29 of them 1-4; mismatches 0 |
| pass | phthalate tip3p | zinc excluded from nothing | both forces share one exclusion list |
| pass | phthalate tip3p | water geometry | O-H 0.9572 0.9572, H-H 1.5136 A |
| pass | phthalate tip3p | cutoffs 10 A and particle-mesh Ewald | Ewald tolerance 0.0005 |
| pass | phthalate tip3p | zinc-ligand energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0048 with the run's Ewald setting; at 2.0 A -289.02 against -289.02 |
| pass | phthalate tip3p | zinc-water energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0021 with the run's Ewald setting; at 2.0 A -64.72 against -64.72 |
| pass | phthalate tip3p | C4 energy of the whole box | largest difference 9.3e-05 kcal/mol, 3 shapes |
| pass | phthalate tip3p | steered distance and water count | largest difference 1.3e-06 |
| pass | phthalate tip3p | total energy against Amber's own engine (sander) | OpenMM minus sander [0.009, 0.009, 0.008] kcal/mol of about -22984 |
| pass | catechol spce | ligand charges = fitted charges | largest difference 2.4e-09 e, sum -2.00000 |
| pass | catechol spce | zinc 2+, water charges published, all waters alike | O -0.8476, H 0.4238, 2264 waters |
| pass | catechol spce | Lennard-Jones = published | largest difference 4.5e-10 |
| pass | catechol spce | zinc pairs follow the Lorentz-Berthelot rule | largest relative difference 3.4e-09 |
| pass | catechol spce | C4 = zinc-water C4 x polarisability ratio, each atom | largest difference 9.4e-08; water 231.2, o 91.1, ca 216.5, ha 62.0 |
| pass | catechol spce | C4 zero for every pair without zinc | 25 type pairs |
| pass | catechol spce | ligand bonds and angles = published | 12 bonds, 18 angles |
| pass | catechol spce | one 12-6 + Coulomb force and one C4 force | CMMotionRemover, CustomCVForce, CustomNonbondedForce, HarmonicAngleForce, HarmonicBondForce, MonteCarloBarostat, NonbondedForce, PeriodicTorsionForce |
| pass | catechol spce | atom order equals the file, zinc found | 6805 atoms, zinc is number 12 |
| pass | catechol spce | charge, sigma, epsilon in OpenMM units | largest difference 0e+00 e, 6e-17 nm, 0e+00 kJ/mol |
| pass | catechol spce | C4 per atom, kcal A^4 to kJ nm^4 | largest difference 0e+00 kJ nm^4 |
| pass | catechol spce | C4 group: zinc with every other atom, once | 1 group, 1 x 6804 |
| pass | catechol spce | exclusions = pairs within 3 bonds; 1-4 scaled 1/1.2 and 1/2 | 6843 pairs, 21 of them 1-4; mismatches 0 |
| pass | catechol spce | zinc excluded from nothing | both forces share one exclusion list |
| pass | catechol spce | water geometry | O-H 1.0000 1.0000, H-H 1.6330 A |
| pass | catechol spce | cutoffs 10 A and particle-mesh Ewald | Ewald tolerance 0.0005 |
| pass | catechol spce | zinc-ligand energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0024 with the run's Ewald setting; at 2.0 A -286.76 against -286.76 |
| pass | catechol spce | zinc-water energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0019 with the run's Ewald setting; at 2.0 A -65.89 against -65.89 |
| pass | catechol spce | C4 energy of the whole box | largest difference 4.5e-06 kcal/mol, 3 shapes |
| pass | catechol spce | steered distance and water count | largest difference 6.1e-08 |
| pass | catechol spce | total energy against Amber's own engine (sander) | OpenMM minus sander [-0.004, -0.006, -0.003] kcal/mol of about -25951 |
| pass | methylpyridine spce | ligand charges = fitted charges | largest difference 1.4e-09 e, sum -0.00000 |
| pass | methylpyridine spce | zinc 2+, water charges published, all waters alike | O -0.8476, H 0.4238, 2348 waters |
| pass | methylpyridine spce | Lennard-Jones = published | largest difference 4.5e-10 |
| pass | methylpyridine spce | zinc pairs follow the Lorentz-Berthelot rule | largest relative difference 3.9e-09 |
| pass | methylpyridine spce | C4 = zinc-water C4 x polarisability ratio, each atom | largest difference 3.8e-07; water 231.2, nb 174.5, ca 216.5, c3 169.9, h4 62.0, ha 62.0, hc 62.0 |
| pass | methylpyridine spce | C4 zero for every pair without zinc | 64 type pairs |
| pass | methylpyridine spce | ligand bonds and angles = published | 14 bonds, 22 angles |
| pass | methylpyridine spce | one 12-6 + Coulomb force and one C4 force | CMMotionRemover, CustomCVForce, CustomNonbondedForce, HarmonicAngleForce, HarmonicBondForce, MonteCarloBarostat, NonbondedForce, PeriodicTorsionForce |
| pass | methylpyridine spce | atom order equals the file, zinc found | 7059 atoms, zinc is number 14 |
| pass | methylpyridine spce | charge, sigma, epsilon in OpenMM units | largest difference 0e+00 e, 6e-17 nm, 0e+00 kJ/mol |
| pass | methylpyridine spce | C4 per atom, kcal A^4 to kJ nm^4 | largest difference 0e+00 kJ nm^4 |
| pass | methylpyridine spce | C4 group: zinc with every other atom, once | 1 group, 1 x 7058 |
| pass | methylpyridine spce | exclusions = pairs within 3 bonds; 1-4 scaled 1/1.2 and 1/2 | 7103 pairs, 23 of them 1-4; mismatches 0 |
| pass | methylpyridine spce | zinc excluded from nothing | both forces share one exclusion list |
| pass | methylpyridine spce | water geometry | O-H 1.0000 1.0000, H-H 1.6330 A |
| pass | methylpyridine spce | cutoffs 10 A and particle-mesh Ewald | Ewald tolerance 0.0005 |
| pass | methylpyridine spce | zinc-ligand energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0022 with the run's Ewald setting; at 2.0 A -66.04 against -66.04 |
| pass | methylpyridine spce | zinc-water energy at 8 distances | largest difference 0.0000 kcal/mol, 0.0027 with the run's Ewald setting; at 2.0 A -65.89 against -65.89 |
| pass | methylpyridine spce | C4 energy of the whole box | largest difference 2.0e-05 kcal/mol, 3 shapes |
| pass | methylpyridine spce | steered distance and water count | largest difference 2.6e-07 |
| pass | methylpyridine spce | total energy against Amber's own engine (sander) | OpenMM minus sander [-0.005, -0.006, -0.003] kcal/mol of about -26881 |
| pass | self-test | five deliberate faults are all caught | no fault 0.0000; C4 counted twice 14.4, C4 left out 14.4, C4 in the wrong unit (factor 4.184) 45.9, C4 one atom off 10.1, zinc and water excluded 215.4 kcal/mol |
