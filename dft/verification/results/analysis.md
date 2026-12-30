# Checks of the analysis: 48 pass, 19 do not

| Result | System | Check | Detail |
|--|--|--|--|
| pass | acetate | made-up system with a known answer | analysis -5.946, exact -5.992 kcal/mol |
| pass | acetate tip3p | steering energy in the analysis = steering in the run | largest relative difference 3e-15 |
| pass | acetate tip3p | MBAR equations solved | second solver leaves 1e-10 |
| pass | acetate tip3p | reported binding energy reproduced | second analysis -4.566, reported -4.566; project solver on the same weights -4.566 |
| pass | acetate tip3p | overlap of neighbouring windows above 0.03 | smallest 0.119 (windows 1-2); second eigenvalue 0.99812; effective samples, bound 5378 of 51295 |
| pass | acetate spce | steering energy in the analysis = steering in the run | largest relative difference 2e-15 |
| pass | acetate spce | MBAR equations solved | second solver leaves 2e-15 |
| pass | acetate spce | reported binding energy reproduced | second analysis -3.723, reported -3.723; project solver on the same weights -3.723 |
| pass | acetate spce | overlap of neighbouring windows above 0.03 | smallest 0.107 (windows 11-12); second eigenvalue 0.99813; effective samples, bound 5477 of 51397 |
| pass | acetate opc | steering energy in the analysis = steering in the run | largest relative difference 9e-15 |
| pass | acetate opc | MBAR equations solved | second solver leaves 6e-11 |
| pass | acetate opc | reported binding energy reproduced | second analysis -5.752, reported -5.752; project solver on the same weights -5.752 |
| pass | acetate opc | overlap of neighbouring windows above 0.03 | smallest 0.106 (windows 11-12); second eigenvalue 0.99815; effective samples, bound 5267 of 51382 |
| pass | citrate | made-up system with a known answer | analysis -10.422, exact -10.321 kcal/mol |
| pass | citrate tip3p_1 | steering energy in the analysis = steering in the run | largest relative difference 2e-15 |
| pass | citrate tip3p_1 | MBAR equations solved | second solver leaves 4e-11 |
| pass | citrate tip3p_1 | reported binding energy reproduced | second analysis -9.305, reported -9.305; project solver on the same weights -9.305 |
| **no** | citrate tip3p_1 | overlap of neighbouring windows above 0.03 | smallest 0.009 (windows 28-29); second eigenvalue 0.99910; effective samples, bound 6592 of 96592 |
| **no** | citrate tip3p_1 | at least 10 one-way trips between held (under 5.2 waters) and far | 3 trips by 3 of 70 copies |
| pass | citrate tip3p_2 | steering energy in the analysis = steering in the run | largest relative difference 2e-15 |
| pass | citrate tip3p_2 | MBAR equations solved | second solver leaves 1e-11 |
| pass | citrate tip3p_2 | reported binding energy reproduced | second analysis -12.502, reported -12.502; project solver on the same weights -12.502 |
| **no** | citrate tip3p_2 | overlap of neighbouring windows above 0.03 | smallest 0.008 (windows 28-29); second eigenvalue 0.99905; effective samples, bound 6624 of 96604 |
| **no** | citrate tip3p_2 | at least 10 one-way trips between held (under 5.2 waters) and far | 0 trips by 0 of 70 copies |
| pass | citrate tip3p_3 | steering energy in the analysis = steering in the run | largest relative difference 2e-15 |
| pass | citrate tip3p_3 | MBAR equations solved | second solver leaves 1e-12 |
| pass | citrate tip3p_3 | reported binding energy reproduced | second analysis -10.866, reported -10.866; project solver on the same weights -10.866 |
| **no** | citrate tip3p_3 | overlap of neighbouring windows above 0.03 | smallest 0.007 (windows 28-29); second eigenvalue 0.99904; effective samples, bound 6979 of 96590 |
| **no** | citrate tip3p_3 | at least 10 one-way trips between held (under 5.2 waters) and far | 1 trips by 1 of 70 copies |
| pass | citrate spce_1 | steering energy in the analysis = steering in the run | largest relative difference 1e-15 |
| pass | citrate spce_1 | MBAR equations solved | second solver leaves 3e-15 |
| pass | citrate spce_1 | reported binding energy reproduced | second analysis -11.962, reported -11.962; project solver on the same weights -11.962 |
| **no** | citrate spce_1 | overlap of neighbouring windows above 0.03 | smallest 0.027 (windows 4-5); second eigenvalue 0.99913; effective samples, bound 7752 of 96596 |
| **no** | citrate spce_1 | at least 10 one-way trips between held (under 5.2 waters) and far | 0 trips by 0 of 70 copies |
| pass | citrate spce_2 | steering energy in the analysis = steering in the run | largest relative difference 1e-15 |
| pass | citrate spce_2 | MBAR equations solved | second solver leaves 8e-12 |
| pass | citrate spce_2 | reported binding energy reproduced | second analysis -10.610, reported -10.610; project solver on the same weights -10.610 |
| **no** | citrate spce_2 | overlap of neighbouring windows above 0.03 | smallest 0.014 (windows 28-29); second eigenvalue 0.99910; effective samples, bound 7807 of 96595 |
| **no** | citrate spce_2 | at least 10 one-way trips between held (under 5.2 waters) and far | 0 trips by 0 of 70 copies |
| pass | citrate spce_3 | steering energy in the analysis = steering in the run | largest relative difference 1e-15 |
| pass | citrate spce_3 | MBAR equations solved | second solver leaves 4e-12 |
| pass | citrate spce_3 | reported binding energy reproduced | second analysis -10.997, reported -10.997; project solver on the same weights -10.997 |
| **no** | citrate spce_3 | overlap of neighbouring windows above 0.03 | smallest 0.022 (windows 28-29); second eigenvalue 0.99912; effective samples, bound 7849 of 96724 |
| **no** | citrate spce_3 | at least 10 one-way trips between held (under 5.2 waters) and far | 1 trips by 1 of 70 copies |
| pass | phthalate | made-up system with a known answer | analysis -7.981, exact -7.981 kcal/mol |
| pass | phthalate tip3p_1 | steering energy in the analysis = steering in the run | largest relative difference 7e-16 |
| pass | phthalate tip3p_1 | MBAR equations solved | second solver leaves 3e-15 |
| pass | phthalate tip3p_1 | reported binding energy reproduced | second analysis -6.478, reported -6.478; project solver on the same weights -6.478 |
| **no** | phthalate tip3p_1 | overlap of neighbouring windows above 0.03 | smallest 0.000 (windows 17-57); second eigenvalue 0.99876; effective samples, bound 7739 of 96458 |
| **no** | phthalate tip3p_1 | at least 10 one-way trips between held (under 5.2 waters) and far | 1 trips by 1 of 70 copies |
| pass | phthalate spce_1 | steering energy in the analysis = steering in the run | largest relative difference 3e-15 |
| pass | phthalate spce_1 | MBAR equations solved | second solver leaves 3e-15 |
| pass | phthalate spce_1 | reported binding energy reproduced | second analysis -7.442, reported -7.442; project solver on the same weights -7.442 |
| **no** | phthalate spce_1 | overlap of neighbouring windows above 0.03 | smallest 0.015 (windows 4-5); second eigenvalue 0.99892; effective samples, bound 6317 of 96540 |
| **no** | phthalate spce_1 | at least 10 one-way trips between held (under 5.2 waters) and far | 2 trips by 2 of 70 copies |
| **no** | catechol | made-up system with a known answer | analysis -7.698, exact -7.981 kcal/mol |
| pass | catechol spce_1 | steering energy in the analysis = steering in the run | largest relative difference 4e-15 |
| pass | catechol spce_1 | MBAR equations solved | second solver leaves 2e-15 |
| pass | catechol spce_1 | reported binding energy reproduced | second analysis -10.799, reported -10.799; project solver on the same weights -10.799 |
| pass | catechol spce_1 | overlap of neighbouring windows above 0.03 | smallest 0.031 (windows 66-67); second eigenvalue 0.99916; effective samples, bound 8113 of 96625 |
| **no** | catechol spce_1 | at least 10 one-way trips between held (under 5.2 waters) and far | 0 trips by 0 of 70 copies |
| pass | methylpyridine | made-up system with a known answer | analysis -3.298, exact -3.303 kcal/mol |
| pass | methylpyridine spce_1 | steering energy in the analysis = steering in the run | largest relative difference 2e-15 |
| pass | methylpyridine spce_1 | MBAR equations solved | second solver leaves 4e-15 |
| pass | methylpyridine spce_1 | reported binding energy reproduced | second analysis -0.305, reported -0.305; project solver on the same weights -0.305 |
| pass | methylpyridine spce_1 | overlap of neighbouring windows above 0.03 | smallest 0.106 (windows 62-63); second eigenvalue 0.99905; effective samples, bound 18137 of 96337 |
| **no** | methylpyridine spce_1 | at least 10 one-way trips between held (under 5.2 waters) and far | 5 trips by 4 of 70 copies |
