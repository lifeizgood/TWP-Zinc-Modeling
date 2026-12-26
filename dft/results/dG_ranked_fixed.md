# Ranked reaction free energies (dft_fixed)

dG in kcal/mol at 298 K, 1 M standard state, water at 55.3 M. R1 check: calculated -38.37 vs measured -8.47 (log K 6.21, MINTEQ v4); error -29.9 kcal/mol, which applies to every number below.

| Rank | Reaction | Metal | Sweep | dG (R1 error -29.9) | Main form at pH 6-6.5? |
| --- | --- | --- | --- | --- | --- |
| 1 | R3: Zn on naphthoic acid -COOH (2 rings) + citrate 3- -> Zn-citrate + free site | Zn | site | -45.7 ± 29.9 | minor |
| 2 | R3: Zn on phenol -OH + citrate 3- -> Zn-citrate + free site | Zn | site | -45.5 ± 29.9 | yes (pKa 10) |
| 3 | R1: Zn-water + citrate 3- -> Zn-citrate | Zn | main | -38.4 ± 29.9 | yes |
| 4 | R3: Zn on benzoic acid -COOH + citrate 3- -> Zn-citrate + free site | Zn | site | -38.1 ± 29.9 | minor (pKa 4.2) |
| 5 | R3: Zn on salicylate 1- (COO- + OH chelate) + citrate 3- -> Zn-citrate + free site | Zn | site | -37.1 ± 29.9 | yes |
| 6 | X1: Ca-citrate 3- + Zn-water -> Zn-citrate 3- + Ca-water (extra) | Zn vs Ca | main | -36.7 ± 29.9 |  |
| 7 | R2: Zn-water + salicylate 2- (COO- + O- chelate) -> Zn-biochar | Zn | site | -36.0 ± 29.9 | no (pKa 13.6) |
| 8 | R3: Zn on naphthoic acid -COOH (2 rings) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -34.9 ± 29.9 | minor |
| 9 | R3: Zn on phenol -OH + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -34.7 ± 29.9 | yes (pKa 10) |
| 10 | R3: Ca on salicylate 1- (COO- + OH chelate) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | -28.4 ± 29.9 | yes |
| 11 | R3: Zn on pyrenecarboxylate -COO- (4 rings) + citrate 3- -> Zn-citrate + free site | Zn | site | -28.1 ± 29.9 | yes |
| 12 | R4: Zn on benzoate + citrate 3- -> benzoate-Zn-citrate (ternary) | Zn | main | -27.7 ± 29.9 | yes |
| 13 | R1: Zn-water + citrate 2- (HCit) -> Zn-citrate | Zn | citrate charge | -27.6 ± 29.9 | yes (~70% at pH 6.0) |
| 14 | R3: Zn on benzoic acid -COOH + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -27.3 ± 29.9 | minor (pKa 4.2) |
| 15 | R3: Zn on salicylate 1- (COO- + OH chelate) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -26.3 ± 29.9 | yes |
| 16 | R2: Zn-water + phthalate 2- (two COO- chelate) -> Zn-biochar | Zn | site | -26.0 ± 29.9 | yes (pKa2 5.4) |
| 17 | R2: Zn-water + hydrogen phthalate 1- (one COO-) -> Zn-biochar | Zn | site | -24.0 ± 29.9 | minor (pKa2 5.4) |
| 18 | R3: Ca on salicylate 1- (COO- + OH chelate) + citrate 3- -> Ca-citrate + free site | Ca | site | -23.9 ± 29.9 | yes |
| 19 | R3: Ca on benzoic acid -COOH + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | -23.3 ± 29.9 | minor (pKa 4.2) |
| 20 | R3: Zn on naphthoate -COO- (2 rings) + citrate 3- -> Zn-citrate + free site | Zn | site | -23.2 ± 29.9 | yes |
| 21 | R3: Zn on phenolate -O- + citrate 3- -> Zn-citrate + free site | Zn | site | -21.8 ± 29.9 | no (pKa 10) |
| 22 | R3: Zn on benzoate -COO- + citrate 3- -> Zn-citrate + free site | Zn | site | -21.8 ± 29.9 | yes (pKa 4.2) |
| 23 | X1: Ca-citrate 2- (HCit) + Zn-water -> Zn-citrate 2- (HCit) + Ca-water (extra) | Zn vs Ca | citrate charge | -21.5 ± 29.9 |  |
| 24 | R3: Ca on phenol -OH + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | -21.2 ± 29.9 | yes (pKa 10) |
| 25 | R3: Ca on naphthoic acid -COOH (2 rings) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | -20.9 ± 29.9 | minor |
| 26 | R3: Ca on benzoic acid -COOH + citrate 3- -> Ca-citrate + free site | Ca | site | -18.8 ± 29.9 | minor (pKa 4.2) |
| 27 | R3: Zn on pyrenecarboxylate -COO- (4 rings) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -17.4 ± 29.9 | yes |
| 28 | R3: Ca on phenol -OH + citrate 3- -> Ca-citrate + free site | Ca | site | -16.8 ± 29.9 | yes (pKa 10) |
| 29 | R2: Zn-water + benzoate -COO- -> Zn-biochar | Zn | site | -16.6 ± 29.9 | yes (pKa 4.2) |
| 30 | R2: Zn-water + phenolate -O- -> Zn-biochar | Zn | site | -16.5 ± 29.9 | no (pKa 10) |
| 31 | R3: Ca on naphthoic acid -COOH (2 rings) + citrate 3- -> Ca-citrate + free site | Ca | site | -16.4 ± 29.9 | minor |
| 32 | R2: Zn-water + naphthoate -COO- (2 rings) -> Zn-biochar | Zn | site | -15.1 ± 29.9 | yes |
| 33 | R3: Zn on hydrogen phthalate 1- (one COO-) + citrate 3- -> Zn-citrate + free site | Zn | site | -14.3 ± 29.9 | minor (pKa2 5.4) |
| 34 | R3: Zn on naphthoate -COO- (2 rings) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -12.5 ± 29.9 | yes |
| 35 | R3: Zn on phthalate 2- (two COO- chelate) + citrate 3- -> Zn-citrate + free site | Zn | site | -12.4 ± 29.9 | yes (pKa2 5.4) |
| 36 | R3: Zn on phenolate -O- + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -11.1 ± 29.9 | no (pKa 10) |
| 37 | R3: Zn on benzoate -COO- + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -11.0 ± 29.9 | yes (pKa 4.2) |
| 38 | R2: Ca-water + hydrogen phthalate 1- (one COO-) -> Ca-biochar | Ca | site | -10.8 ± 29.9 | minor (pKa2 5.4) |
| 39 | R2: Zn-water + pyrenecarboxylate -COO- (4 rings) -> Zn-biochar | Zn | site | -10.2 ± 29.9 | yes |
| 40 | R2: Ca-water + benzoate -COO- -> Ca-biochar | Ca | site | -7.3 ± 29.9 | yes (pKa 4.2) |
| 41 | R3: Ca on phenolate -O- + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | -7.1 ± 29.9 | no (pKa 10) |
| 42 | R2: Ca-water + naphthoate -COO- (2 rings) -> Ca-biochar | Ca | site | -6.6 ± 29.9 | yes |
| 43 | R1: Ca-water + citrate 2- (HCit) -> Ca-citrate | Ca | citrate charge | -6.1 ± 29.9 | yes (~70% at pH 6.0) |
| 44 | X2: Zn-citrate + benzoate -> benzoate-Zn-citrate (ternary, extra) | Zn | main | -5.9 ± 29.9 | yes |
| 45 | R3: Ca on phthalate 2- (two COO- chelate) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | -5.2 ± 29.9 | yes (pKa2 5.4) |
| 46 | R2: Ca-water + pyrenecarboxylate -COO- (4 rings) -> Ca-biochar | Ca | site | -5.0 ± 29.9 | yes |
| 47 | R3: Ca on salicylate 2- (COO- + O- chelate) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | -4.3 ± 29.9 | no (pKa 13.6) |
| 48 | R3: Zn on hydrogen phthalate 1- (one COO-) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -3.5 ± 29.9 | minor (pKa2 5.4) |
| 49 | R3: Ca on phenolate -O- + citrate 3- -> Ca-citrate + free site | Ca | site | -2.6 ± 29.9 | no (pKa 10) |
| 50 | R3: Zn on salicylate 2- (COO- + O- chelate) + citrate 3- -> Zn-citrate + free site | Zn | site | -2.4 ± 29.9 | no (pKa 13.6) |
| 51 | R2: Ca-water + salicylate 2- (COO- + O- chelate) -> Ca-biochar | Ca | site | -1.9 ± 29.9 | no (pKa 13.6) |
| 52 | R1: Ca-water + citrate 3- -> Ca-citrate | Ca | main | -1.6 ± 29.9 | yes |
| 53 | R3: Zn on phthalate 2- (two COO- chelate) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -1.6 ± 29.9 | yes (pKa2 5.4) |
| 54 | R2: Zn-water + salicylate 1- (COO- + OH chelate) -> Zn-biochar | Zn | site | -1.3 ± 29.9 | yes |
| 55 | R3: Ca on pyrenecarboxylate -COO- (4 rings) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | -1.1 ± 29.9 | yes |
| 56 | R2: Ca-water + phthalate 2- (two COO- chelate) -> Ca-biochar | Ca | site | -0.9 ± 29.9 | yes (pKa2 5.4) |
| 57 | R3: Ca on phthalate 2- (two COO- chelate) + citrate 3- -> Ca-citrate + free site | Ca | site | -0.7 ± 29.9 | yes (pKa2 5.4) |
| 58 | R2: Zn-water + benzoic acid -COOH -> Zn-biochar | Zn | site | -0.3 ± 29.9 | minor (pKa 4.2) |
| 59 | R3: Ca on salicylate 2- (COO- + O- chelate) + citrate 3- -> Ca-citrate + free site | Ca | site | +0.2 ± 29.9 | no (pKa 13.6) |
| 60 | R3: Ca on naphthoate -COO- (2 rings) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | +0.5 ± 29.9 | yes |
| 61 | R2: Ca-water + phenolate -O- -> Ca-biochar | Ca | site | +1.0 ± 29.9 | no (pKa 10) |
| 62 | R3: Ca on benzoate -COO- + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | +1.1 ± 29.9 | yes (pKa 4.2) |
| 63 | R3: Ca on pyrenecarboxylate -COO- (4 rings) + citrate 3- -> Ca-citrate + free site | Ca | site | +3.4 ± 29.9 | yes |
| 64 | R3: Ca on hydrogen phthalate 1- (one COO-) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | +4.7 ± 29.9 | minor (pKa2 5.4) |
| 65 | R3: Ca on naphthoate -COO- (2 rings) + citrate 3- -> Ca-citrate + free site | Ca | site | +5.0 ± 29.9 | yes |
| 66 | R5: Zn on pyrenecarboxylate -COO- (4 rings) + Ca-water -> Ca on pyrenecarboxylate -COO- (4 rings) + Zn-water | Zn vs Ca | site | +5.2 ± 29.9 | yes |
| 67 | R3: Ca on benzoate -COO- + citrate 3- -> Ca-citrate + free site | Ca | site | +5.6 ± 29.9 | yes (pKa 4.2) |
| 68 | R2: Zn-water + phenol -OH -> Zn-biochar | Zn | site | +7.1 ± 29.9 | yes (pKa 10) |
| 69 | R2: Zn-water + naphthoic acid -COOH (2 rings) -> Zn-biochar | Zn | site | +7.3 ± 29.9 | minor |
| 70 | R5: Zn on naphthoic acid -COOH (2 rings) + Ca-water -> Ca on naphthoic acid -COOH (2 rings) + Zn-water | Zn vs Ca | site | +7.5 ± 29.9 | minor |
| 71 | R5: Zn on phenol -OH + Ca-water -> Ca on phenol -OH + Zn-water | Zn vs Ca | site | +8.0 ± 29.9 | yes (pKa 10) |
| 72 | R3: Zn on salicylate 2- (COO- + O- chelate) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | +8.4 ± 29.9 | no (pKa 13.6) |
| 73 | R5: Zn on naphthoate -COO- (2 rings) + Ca-water -> Ca on naphthoate -COO- (2 rings) + Zn-water | Zn vs Ca | site | +8.5 ± 29.9 | yes |
| 74 | R3: Ca on hydrogen phthalate 1- (one COO-) + citrate 3- -> Ca-citrate + free site | Ca | site | +9.1 ± 29.9 | minor (pKa2 5.4) |
| 75 | R5: Zn on benzoate -COO- + Ca-water -> Ca on benzoate -COO- + Zn-water | Zn vs Ca | site | +9.3 ± 29.9 | yes (pKa 4.2) |
| 76 | R5: Zn on hydrogen phthalate 1- (one COO-) + Ca-water -> Ca on hydrogen phthalate 1- (one COO-) + Zn-water | Zn vs Ca | site | +13.3 ± 29.9 | minor (pKa2 5.4) |
| 77 | R2: Ca-water + naphthoic acid -COOH (2 rings) -> Ca-biochar | Ca | site | +14.8 ± 29.9 | minor |
| 78 | R2: Ca-water + phenol -OH -> Ca-biochar | Ca | site | +15.1 ± 29.9 | yes (pKa 10) |
| 79 | R2: Ca-water + benzoic acid -COOH -> Ca-biochar | Ca | site | +17.1 ± 29.9 | minor (pKa 4.2) |
| 80 | R5: Zn on benzoic acid -COOH + Ca-water -> Ca on benzoic acid -COOH + Zn-water | Zn vs Ca | site | +17.4 ± 29.9 | minor (pKa 4.2) |
| 81 | R5: Zn on phenolate -O- + Ca-water -> Ca on phenolate -O- + Zn-water | Zn vs Ca | site | +17.5 ± 29.9 | no (pKa 10) |
| 82 | R2: Ca-water + salicylate 1- (COO- + OH chelate) -> Ca-biochar | Ca | site | +22.2 ± 29.9 | yes |
| 83 | R5: Zn on salicylate 1- (COO- + OH chelate) + Ca-water -> Ca on salicylate 1- (COO- + OH chelate) + Zn-water | Zn vs Ca | site | +23.5 ± 29.9 | yes |
| 84 | R5: Zn on phthalate 2- (two COO- chelate) + Ca-water -> Ca on phthalate 2- (two COO- chelate) + Zn-water | Zn vs Ca | site | +25.1 ± 29.9 | yes (pKa2 5.4) |
| 85 | R5: Zn on salicylate 2- (COO- + O- chelate) + Ca-water -> Ca on salicylate 2- (COO- + O- chelate) + Zn-water | Zn vs Ca | site | +34.1 ± 29.9 | no (pKa 13.6) |
