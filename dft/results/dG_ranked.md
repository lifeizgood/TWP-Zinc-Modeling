# Ranked reaction free energies (dft)

dG in kcal/mol at 298 K, 1 M standard state, water at 55.3 M. R1 check: calculated -39.76 vs measured -8.47 (log K 6.21, MINTEQ v4); error -31.3 kcal/mol, which applies to every number below.

| Rank | Reaction | Metal | Sweep | dG (R1 error -31.3) | Main form at pH 6-6.5? |
| --- | --- | --- | --- | --- | --- |
| 1 | R3: Zn on phenol -OH + citrate 3- -> Zn-citrate + free site | Zn | site | -47.2 ± 31.3 | yes (pKa 10) |
| 2 | R3: Zn on naphthoic acid -COOH (2 rings) + citrate 3- -> Zn-citrate + free site | Zn | site | -46.8 ± 31.3 | minor |
| 3 | R1: Zn-water + citrate 3- -> Zn-citrate | Zn | main | -39.8 ± 31.3 | yes |
| 4 | X1: Ca-citrate 3- + Zn-water -> Zn-citrate 3- + Ca-water (extra) | Zn vs Ca | main | -38.4 ± 31.3 |  |
| 5 | R2: Zn-water + salicylate 2- (COO- + O- chelate) -> Zn-biochar | Zn | site | -38.3 ± 31.3 | no (pKa 13.6) |
| 6 | R3: Zn on benzoic acid -COOH + citrate 3- -> Zn-citrate + free site | Zn | site | -38.0 ± 31.3 | minor (pKa 4.2) |
| 7 | R3: Zn on salicylate 1- (COO- + OH chelate) + citrate 3- -> Zn-citrate + free site | Zn | site | -37.8 ± 31.3 | yes |
| 8 | X1: Ca-citrate 2- (HCit) + Zn-water -> Zn-citrate 2- (HCit) + Ca-water (extra) | Zn vs Ca | citrate charge | -37.0 ± 31.3 |  |
| 9 | R3: Zn on phenol -OH + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -35.8 ± 31.3 | yes (pKa 10) |
| 10 | R3: Zn on naphthoic acid -COOH (2 rings) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -35.3 ± 31.3 | minor |
| 11 | R3: Zn on pyrenecarboxylate -COO- (4 rings) + citrate 3- -> Zn-citrate + free site | Zn | site | -29.0 ± 31.3 | yes |
| 12 | R2: Zn-water + phthalate 2- (two COO- chelate) -> Zn-biochar | Zn | site | -28.7 ± 31.3 | yes (pKa2 5.4) |
| 13 | R1: Zn-water + citrate 2- (HCit) -> Zn-citrate | Zn | citrate charge | -28.3 ± 31.3 | yes (~70% at pH 6.0) |
| 14 | R4: Zn on benzoate + citrate 3- -> benzoate-Zn-citrate (ternary) | Zn | main | -28.3 ± 31.3 | yes |
| 15 | R3: Zn on benzoic acid -COOH + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -26.6 ± 31.3 | minor (pKa 4.2) |
| 16 | R3: Zn on salicylate 1- (COO- + OH chelate) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -26.4 ± 31.3 | yes |
| 17 | R2: Zn-water + hydrogen phthalate 1- (one COO-) -> Zn-biochar | Zn | site | -26.2 ± 31.3 | minor (pKa2 5.4) |
| 18 | R2: Ca-water + hydrogen phthalate 1- (one COO-) -> Ca-biochar | Ca | site | -21.4 ± 31.3 | minor (pKa2 5.4) |
| 19 | R3: Zn on naphthoate -COO- (2 rings) + citrate 3- -> Zn-citrate + free site | Zn | site | -21.1 ± 31.3 | yes |
| 20 | R3: Ca on salicylate 1- (COO- + OH chelate) + citrate 3- -> Ca-citrate + free site | Ca | site | -21.1 ± 31.3 | yes |
| 21 | R3: Zn on phenolate -O- + citrate 3- -> Zn-citrate + free site | Zn | site | -20.9 ± 31.3 | no (pKa 10) |
| 22 | R3: Zn on benzoate -COO- + citrate 3- -> Zn-citrate + free site | Zn | site | -20.3 ± 31.3 | yes (pKa 4.2) |
| 23 | R3: Ca on benzoic acid -COOH + citrate 3- -> Ca-citrate + free site | Ca | site | -19.8 ± 31.3 | minor (pKa 4.2) |
| 24 | R2: Zn-water + benzoate -COO- -> Zn-biochar | Zn | site | -19.5 ± 31.3 | yes (pKa 4.2) |
| 25 | R2: Ca-water + phthalate 2- (two COO- chelate) -> Ca-biochar | Ca | site | -19.4 ± 31.3 | yes (pKa2 5.4) |
| 26 | R2: Zn-water + phenolate -O- -> Zn-biochar | Zn | site | -18.9 ± 31.3 | no (pKa 10) |
| 27 | R2: Zn-water + naphthoate -COO- (2 rings) -> Zn-biochar | Zn | site | -18.6 ± 31.3 | yes |
| 28 | R3: Zn on pyrenecarboxylate -COO- (4 rings) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -17.5 ± 31.3 | yes |
| 29 | R2: Ca-water + benzoate -COO- -> Ca-biochar | Ca | site | -17.3 ± 31.3 | yes (pKa 4.2) |
| 30 | R2: Ca-water + naphthoate -COO- (2 rings) -> Ca-biochar | Ca | site | -16.9 ± 31.3 | yes |
| 31 | R2: Ca-water + salicylate 2- (COO- + O- chelate) -> Ca-biochar | Ca | site | -15.5 ± 31.3 | no (pKa 13.6) |
| 32 | R2: Ca-water + pyrenecarboxylate -COO- (4 rings) -> Ca-biochar | Ca | site | -15.4 ± 31.3 | yes |
| 33 | R3: Ca on naphthoic acid -COOH (2 rings) + citrate 3- -> Ca-citrate + free site | Ca | site | -15.3 ± 31.3 | minor |
| 34 | R3: Zn on hydrogen phthalate 1- (one COO-) + citrate 3- -> Zn-citrate + free site | Zn | site | -13.6 ± 31.3 | minor (pKa2 5.4) |
| 35 | R3: Zn on phthalate 2- (two COO- chelate) + citrate 3- -> Zn-citrate + free site | Zn | site | -11.0 ± 31.3 | yes (pKa2 5.4) |
| 36 | R3: Ca on salicylate 1- (COO- + OH chelate) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | -11.0 ± 31.3 | yes |
| 37 | R2: Zn-water + pyrenecarboxylate -COO- (4 rings) -> Zn-biochar | Zn | site | -10.8 ± 31.3 | yes |
| 38 | R3: Ca on benzoic acid -COOH + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | -9.8 ± 31.3 | minor (pKa 4.2) |
| 39 | R3: Zn on naphthoate -COO- (2 rings) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -9.7 ± 31.3 | yes |
| 40 | R3: Ca on phenol -OH + citrate 3- -> Ca-citrate + free site | Ca | site | -9.5 ± 31.3 | yes (pKa 10) |
| 41 | R2: Ca-water + phenolate -O- -> Ca-biochar | Ca | site | -9.4 ± 31.3 | no (pKa 10) |
| 42 | R3: Zn on phenolate -O- + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -9.4 ± 31.3 | no (pKa 10) |
| 43 | R3: Zn on benzoate -COO- + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -8.8 ± 31.3 | yes (pKa 4.2) |
| 44 | X2: Zn-citrate + benzoate -> benzoate-Zn-citrate (ternary, extra) | Zn | main | -8.0 ± 31.3 | yes |
| 45 | R3: Ca on naphthoic acid -COOH (2 rings) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | -5.3 ± 31.3 | minor |
| 46 | R5: Zn on pyrenecarboxylate -COO- (4 rings) + Ca-water -> Ca on pyrenecarboxylate -COO- (4 rings) + Zn-water | Zn vs Ca | site | -4.6 ± 31.3 | yes |
| 47 | R3: Zn on hydrogen phthalate 1- (one COO-) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | -2.1 ± 31.3 | minor (pKa2 5.4) |
| 48 | R2: Zn-water + salicylate 1- (COO- + OH chelate) -> Zn-biochar | Zn | site | -1.9 ± 31.3 | yes |
| 49 | R2: Zn-water + benzoic acid -COOH -> Zn-biochar | Zn | site | -1.7 ± 31.3 | minor (pKa 4.2) |
| 50 | R3: Zn on salicylate 2- (COO- + O- chelate) + citrate 3- -> Zn-citrate + free site | Zn | site | -1.4 ± 31.3 | no (pKa 13.6) |
| 51 | R1: Ca-water + citrate 3- -> Ca-citrate | Ca | main | -1.4 ± 31.3 | yes |
| 52 | R3: Zn on phthalate 2- (two COO- chelate) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | +0.4 ± 31.3 | yes (pKa2 5.4) |
| 53 | R3: Ca on phenol -OH + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | +0.5 ± 31.3 | yes (pKa 10) |
| 54 | R5: Zn on phenol -OH + Ca-water -> Ca on phenol -OH + Zn-water | Zn vs Ca | site | +0.7 ± 31.3 | yes (pKa 10) |
| 55 | R5: Zn on naphthoate -COO- (2 rings) + Ca-water -> Ca on naphthoate -COO- (2 rings) + Zn-water | Zn vs Ca | site | +1.7 ± 31.3 | yes |
| 56 | R5: Zn on benzoate -COO- + Ca-water -> Ca on benzoate -COO- + Zn-water | Zn vs Ca | site | +2.2 ± 31.3 | yes (pKa 4.2) |
| 57 | R5: Zn on hydrogen phthalate 1- (one COO-) + Ca-water -> Ca on hydrogen phthalate 1- (one COO-) + Zn-water | Zn vs Ca | site | +4.8 ± 31.3 | minor (pKa2 5.4) |
| 58 | R5: Zn on naphthoic acid -COOH (2 rings) + Ca-water -> Ca on naphthoic acid -COOH (2 rings) + Zn-water | Zn vs Ca | site | +7.0 ± 31.3 | minor |
| 59 | R2: Zn-water + naphthoic acid -COOH (2 rings) -> Zn-biochar | Zn | site | +7.0 ± 31.3 | minor |
| 60 | R2: Zn-water + phenol -OH -> Zn-biochar | Zn | site | +7.5 ± 31.3 | yes (pKa 10) |
| 61 | R3: Ca on phenolate -O- + citrate 3- -> Ca-citrate + free site | Ca | site | +8.1 ± 31.3 | no (pKa 10) |
| 62 | R2: Ca-water + phenol -OH -> Ca-biochar | Ca | site | +8.2 ± 31.3 | yes (pKa 10) |
| 63 | R1: Ca-water + citrate 2- (HCit) -> Ca-citrate | Ca | citrate charge | +8.7 ± 31.3 | yes (~70% at pH 6.0) |
| 64 | R5: Zn on phthalate 2- (two COO- chelate) + Ca-water -> Ca on phthalate 2- (two COO- chelate) + Zn-water | Zn vs Ca | site | +9.3 ± 31.3 | yes (pKa2 5.4) |
| 65 | R5: Zn on phenolate -O- + Ca-water -> Ca on phenolate -O- + Zn-water | Zn vs Ca | site | +9.4 ± 31.3 | no (pKa 10) |
| 66 | R3: Zn on salicylate 2- (COO- + O- chelate) + citrate 2- (HCit) -> Zn-citrate + free site | Zn | citrate charge | +10.0 ± 31.3 | no (pKa 13.6) |
| 67 | R2: Ca-water + naphthoic acid -COOH (2 rings) -> Ca-biochar | Ca | site | +13.9 ± 31.3 | minor |
| 68 | R3: Ca on pyrenecarboxylate -COO- (4 rings) + citrate 3- -> Ca-citrate + free site | Ca | site | +14.0 ± 31.3 | yes |
| 69 | R3: Ca on salicylate 2- (COO- + O- chelate) + citrate 3- -> Ca-citrate + free site | Ca | site | +14.1 ± 31.3 | no (pKa 13.6) |
| 70 | R3: Ca on naphthoate -COO- (2 rings) + citrate 3- -> Ca-citrate + free site | Ca | site | +15.5 ± 31.3 | yes |
| 71 | R3: Ca on benzoate -COO- + citrate 3- -> Ca-citrate + free site | Ca | site | +16.0 ± 31.3 | yes (pKa 4.2) |
| 72 | R3: Ca on phthalate 2- (two COO- chelate) + citrate 3- -> Ca-citrate + free site | Ca | site | +18.0 ± 31.3 | yes (pKa2 5.4) |
| 73 | R3: Ca on phenolate -O- + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | +18.1 ± 31.3 | no (pKa 10) |
| 74 | R2: Ca-water + benzoic acid -COOH -> Ca-biochar | Ca | site | +18.5 ± 31.3 | minor (pKa 4.2) |
| 75 | R2: Ca-water + salicylate 1- (COO- + OH chelate) -> Ca-biochar | Ca | site | +19.7 ± 31.3 | yes |
| 76 | R3: Ca on hydrogen phthalate 1- (one COO-) + citrate 3- -> Ca-citrate + free site | Ca | site | +20.0 ± 31.3 | minor (pKa2 5.4) |
| 77 | R5: Zn on benzoic acid -COOH + Ca-water -> Ca on benzoic acid -COOH + Zn-water | Zn vs Ca | site | +20.2 ± 31.3 | minor (pKa 4.2) |
| 78 | R5: Zn on salicylate 1- (COO- + OH chelate) + Ca-water -> Ca on salicylate 1- (COO- + OH chelate) + Zn-water | Zn vs Ca | site | +21.6 ± 31.3 | yes |
| 79 | R5: Zn on salicylate 2- (COO- + O- chelate) + Ca-water -> Ca on salicylate 2- (COO- + O- chelate) + Zn-water | Zn vs Ca | site | +22.8 ± 31.3 | no (pKa 13.6) |
| 80 | R3: Ca on pyrenecarboxylate -COO- (4 rings) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | +24.0 ± 31.3 | yes |
| 81 | R3: Ca on salicylate 2- (COO- + O- chelate) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | +24.1 ± 31.3 | no (pKa 13.6) |
| 82 | R3: Ca on naphthoate -COO- (2 rings) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | +25.6 ± 31.3 | yes |
| 83 | R3: Ca on benzoate -COO- + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | +26.0 ± 31.3 | yes (pKa 4.2) |
| 84 | R3: Ca on phthalate 2- (two COO- chelate) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | +28.0 ± 31.3 | yes (pKa2 5.4) |
| 85 | R3: Ca on hydrogen phthalate 1- (one COO-) + citrate 2- (HCit) -> Ca-citrate + free site | Ca | citrate charge | +30.0 ± 31.3 | minor (pKa2 5.4) |
