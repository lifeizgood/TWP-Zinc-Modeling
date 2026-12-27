# Biochar–zinc–citrate three-way complex: is modeling it new, and can we do it?

Literature review, 27 December 2026. Computer-only project, calcium left out. **No modeling was run.** The only new numbers are short arithmetic on published constants, marked "our arithmetic".

## Verdict

- **Make it a side question** in the larger zinc–citrate–biochar model, not the main project.
- **Novelty: medium.** We found no study of this complex with zinc on biochar, but the same idea has been studied on minerals, including with zinc, and for copper and fulvic acid on a biochar.
- **Viability: low as a main project.** Its binding strength has not been measured as far as we found, and our own energy methods failed a simpler test. As a "what if" inside a soil chemistry model it is workable.

**Research question to use:** *At a fixed pH between 5 and 7, without calcium, can any realistic binding strength for a biochar–zinc–citrate complex make a little citrate raise the zinc held by biochar and a lot lower it, or is another cause needed?*

## Words used here

| Term | Meaning |
|--|--|
| **Three-way (ternary) complex** | Surface, metal and citrate joined together |
| **Zinc in the middle** | surface–zinc–citrate. This is the complex Abhinav asked about |
| **Citrate in the middle** | surface–citrate–zinc. Also three-way, but a different structure. Papers disagree on which one is "type A" and which is "type B", so this report avoids those labels |
| **log K** | Measured binding strength. One step is a 10-fold change |
| **DFT** | Density functional theory: computing shapes and energies from quantum physics |
| **EXAFS** | An X-ray method that measures distances from a metal atom to its neighbours |
| **Surface complexation model** | A soil chemistry calculation that treats surface spots as binding partners with their own log K |
| **PHREEQC / MINTEQ** | A free soil and water chemistry program / a database of measured log K values |
| **Goethite, ferrihydrite, hematite; kaolinite; alumina** | Iron oxide minerals; a clay; aluminium oxide |

**How much we read:** [full] full text; [part] part of the text; [abstract]; [preview] abstract plus fragments on the publisher's page. Several full texts were read through a page-reading tool that extracts answers, so check a number against the paper before quoting it in a submission.

---

## 1. The five sources you listed

| Source | Read | What it did | What it found | Use for the three-way complex |
|--|--|--|--|--|
| [PHREEQC's `minteq.v4.dat`](https://github.com/usgs-coupled/phreeqc3/blob/master/database/minteq.v4.dat) | [full] zinc–citrate and zinc–iron oxide entries, read in the file | Lists measured constants | Zinc + citrate 6.21; zinc + 2 citrates 7.40; zinc + citrate + H 10.20. Zinc on iron oxide: 0.99 (strong spots), −1.99 (weak spots) | The starting constants. **It has no biochar surface and no three-way complex**; both would have to be added |
| [PHREEQC zinc example](https://hydrochemistry.eu/exmpls/zn_sor.html) | [full] web page; not the linked input file | Zinc sticking to ferrihydrite at different pH | Sticking rises with pH, then falls to near zero at pH 13. More zinc shifts the curve to higher pH | A template for the calculation. No citrate or other organic acid |
| [Northover and others 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9042811/), the "root-zone zinc study" | [full] | Measured zinc with citrate and with a siderophore (a strong binder made by microbes) at several salt levels, then modeled rice-soil water | Zinc–citrate log K 6.58 at zero salt, weaker as salt rises. At pH 6 the share of zinc held by citrate falls from 0.81 to 0.07 between 0.01 and 1 M salt | Best source for zinc–citrate and salt corrections. It has no surface binding, and it argues a zinc complex with *both* its binders is unlikely |
| [Bertoli and others 2015](https://www.sciencedirect.com/science/article/abs/pii/S0020169314006495), zinc–citrate DFT | [preview] | Mass spectrometry plus computed shapes (B3LYP/LANL2DZ and PM6) | Saw 1:1 and 2:1 zinc–citrate complexes. The visible text gives heats of formation (ΔH), not binding strengths checked against measurement | Starting shapes only. No surface |
| [Islam and others 2022](https://link.springer.com/article/10.1007/s13762-021-03185-6), the citric acid paper | [abstract] | Cadmium, lead and zinc in polluted soil with 5% rice husk biochar and citric acid | A little citric acid (2 mmol/kg) with biochar held metals best; high doses released them | The pattern to explain. The abstract gives **no pH, no cause and no mention of a three-way complex** |

---

## 2. Closer work

### a. On biochar and other carbon

| Study | Read | System | Finding | Three-way complex? |
|--|--|--|--|--|
| [Uchimiya 2014](https://doi.org/10.1021/sc5002269) | [abstract] | **Cadmium + citrate** on pecan-shell biochar | A little citrate "dramatically" raised cadmium uptake on 300–500 °C biochar, more citrate lowered it. **No citrate effect on 700 °C biochar** | Suggests citrate in the middle. It also lists other causes: pH held near 7, and dissolved carbon released from the biochar |
| [Copper + fulvic acid on manganese-modified algal biochar, 2026](https://www.sciencedirect.com/science/article/abs/pii/S1385894726058432) | [preview] | Lab tests, DFT, machine learning | 10 mg/L fulvic acid raised copper uptake, 20 mg/L lowered it | **Yes, claimed, with DFT support, copper in the middle.** Closest modeling study. Different metal and acid, and a manganese-coated biochar |
| [Copper + dissolved organic matter on biochar, 2017](https://www.nature.com/articles/s41598-017-07507-y) | [full] | Humic and fulvic acid pre-loaded on biochar | 50 mg/L humic acid raised copper uptake from 18.8 to 29.9 mg/g; fulvic acid lowered it to 15.2 | Proposed for humic acid, not shown directly |
| [Copper + citric acid on carbon from sewage solids, 2022](https://doi.org/10.1007/s11356-022-21020-4) | [abstract] | Seven sorbents, 100 mM citric acid | Copper removal rose on **only one of seven** (64.0 to 93.5%), a plain activated carbon, best at pH 3 | Not named in the abstract |
| [Liu and others 2024/25, cadmium + organic acids on biochar](https://www.sciencedirect.com/science/article/pii/S2590182624000444) | [full] | Citric, malic, tartaric acid | Citric acid slowed uptake and removed cadmium already held | Evidence against: suggests cadmium–citrate stays in the water |
| [Yang and others 2026](https://doi.org/10.1007/s10653-026-03192-x) | [abstract] | Cadmium, arsenic, manganese-modified biochar | Organic acids mostly **lowered** cadmium uptake | No |
| [Qian and others 2019](https://doi.org/10.1016/j.jhazmat.2018.09.034) (from [PR 3](https://github.com/lifeizgood/TWP-Zinc-Modeling/pull/3)) | [abstract, read for PR 3] | **Zinc** and cadmium on wheat-straw biochar | 1 mM citric acid could release most of both | Evidence against for zinc, though acid and citrate were not separated |
| [Liu and others 2025](https://doi.org/10.1016/j.watres.2025.123652) | [abstract] | Nickel–citrate on biochar, with DFT | Biochar broke nickel–citrate apart, then held the nickel | No, the complex is destroyed |
| [Wu, Islam and others 2025](https://doi.org/10.1016/j.jes.2025.03.005) | [abstract] | Cadmium, 1 mM citric acid, maize biochar, **alkaline** soil | Citric acid alone raised mobile cadmium 9.38%; with 2% biochar the two together cut it 27.40%, against 26.84% for biochar alone | Not named in the abstract. The gain over biochar alone is very small |
| [Xu and others 2025](https://doi.org/10.1007/s10653-025-02596-5) | [abstract] | Cadmium, citric acid, biochars made at 300–700 °C, soil | Citric acid made cadmium **more** mobile, blamed on the acid (H⁺) | No. Supports pH as the cause |

### b. On minerals and soil

| Study | Read | System | Finding | Three-way complex? |
|--|--|--|--|--|
| [Stietiya 2010, dissertation](https://repository.lsu.edu/gradschool_dissertations/3592/), pages 48–70 | [part] | **Zinc + citrate** on ferrihydrite, with EXAFS | Citrate raised zinc uptake at pH 5.5 from 23 to 50% in a day and from 40 to 77% in a week | EXAFS (pH 7.5) rules out citrate in the middle. **Zinc in the middle is "plausible"**, based on zinc–oxygen distance growing from 1.94 to 2.00 Å (uncertainty 0.03). Not proof |
| Same dissertation, pages 97–101 | [part] | **Zinc + citrate** on kaolinite, with EXAFS | Citrate cut zinc uptake above pH 5.5 | **No evidence** of either structure |
| [Ha and others 2009](https://doi.org/10.1021/la802895a) | [abstract] | **Zinc + oxalate** on hematite, pH 5.5, EXAFS and infrared | Results depend on particle size and on the zinc-to-oxalate ratio | **Best direct evidence for zinc in the middle**, on the larger particles. On the small ones, no evidence at one ratio and a solid precipitate at the other |
| [Schwab and others 2004](https://ascelibrary.com/doi/10.1061/%28ASCE%290733-9372%282004%29130%3A10%281180%29) | [abstract] | **Zinc + citrate** (0–10 mM), two soils, with a model | Uptake rose to 2 mM citrate, then fell in the pH 5.8 soil but not in the pH 4.8 soil | Credits a held zinc–citrate complex. No structure measured |
| [Stietiya and Wang 2014](https://doi.org/10.2134/jeq2013.07.0263) | [abstract] | **Zinc**, cadmium + citrate on alumina nanoparticles, pH 6.5 | Citrate **lowered** zinc uptake by 25% when zinc was alone, and raised it in the other mixtures | Suggested as one possible cause |
| [Perelomov and others 2011](https://link.springer.com/article/10.1134/S1064229311010091) | [abstract] | Copper, lead, **zinc** + citric acid on goethite | Organic acids raised uptake up to a certain metal-to-acid ratio, then it fell | Suggests acids stick to the surface and change it |
| [Li, Zhao and Gu 2022](https://doi.org/10.1016/j.envpol.2022.119462) | [abstract and highlights] | Cadmium, nickel + citric acid on goethite, modeled | Citrate raised cadmium uptake; nickel rose, then fell at high citrate | **Yes: two complexes in the model**, one of each structure |
| [Lackovic and others 2004, goethite](https://doi.org/10.1016/j.jcis.2003.08.041) | [preview] | Cadmium + citric acid, infrared and model | Uptake rose above pH 4 | Needs loosely held three-way species. **Neither data nor model supported a tightly bonded one** |
| [Lackovic and others 2004, clays](https://doi.org/10.1016/j.jcis.2003.09.009) | [abstract] | Cadmium + citric acid on kaolinite and illite | Slight rise below pH 5, strong drop from pH 5 to 8 | Loosely held, and only at some pH values |
| [Kantar and others 2009](https://doi.org/10.1016/j.jconhyd.2009.09.003) | [abstract] | Cadmium + citrate on soils, model | Citrate lowered uptake, most at pH 5–7 | Two in the model, but the authors say it **does not accurately represent** the real molecular mechanisms |
| [Boily and Fein 1996](https://repository.geologyscience.ru/items/36d21027-7b28-4bee-9826-a85f51ec7351/full) | [abstract] and a thesis copy [part] | Cadmium + citrate on alumina, model | Citrate raised uptake at mildly acidic to neutral pH, lowered it at higher pH | Yes, citrate in the middle, with a fitted constant |
| [Collins and others 1999](https://research-information.bris.ac.uk/en/publications/effect-of-inorganic-and-organic-ligands-on-the-mechanism-of-cadmi/) | [abstract] | Cadmium + citrate or oxalate on goethite, EXAFS | Higher uptake came with a cadmium solid (precipitate) | **No.** Shows how a precipitate can look like a three-way complex |
| [Redden and others, uranium](https://infoscience.epfl.ch/record/111489/files/redden.pdf) | [full] | Uranium + citrate on goethite, EXAFS | Extra citrate raised uptake at pH 5 and below | Yes, with no iron neighbour seen, so probably citrate in the middle |
| [Buerge-Weirich and others 2003](https://doc.rero.ch/record/313965/files/10498_2004_Article_5252314.pdf) | [full] | Copper, nickel, cadmium + three other acids on goethite | Three-way complexes improved some fits, not all | Yes, fitted constants (below) |

### c. Measured or fitted binding strengths

| What | log K | Comment |
|--|--|--|
| Biochar–zinc–citrate | **None found** | |
| Zinc–citrate three-way complex on any surface | **None found** | Schwab 2004 has a model. We have not seen its constants |
| Goethite–metal–acid, metal in the middle | 8 to 10 | Copper with oxalate or salicylate, cadmium with salicylate (Buerge-Weirich 2003). Fitted for an iron oxide and built from different starting pieces, so **not transferable to biochar** |
| Cadmium–citrate on goethite, alumina, clays | Exist in the papers | Full texts needed (Li 2022, Lackovic 2004). Not zinc, not carbon |
| **Second citrate joining zinc–citrate** | **1.19** (7.40 − 6.21, our arithmetic) | Nearest measured stand-in we have: something with acid groups joining zinc that already holds citrate |
| Zinc with one biochar-like acid group (benzoate) | 1.70 (MINTEQ, from PR 3) | The simple zinc–biochar bond, for comparison |
| Zinc on vetiver-root biochar | −4.90, for ≡XOH + Zn²⁺ → ≡XOZn⁺ + H⁺ | [2026 study](https://www.frontiersin.org/journals/environmental-chemistry/articles/10.3389/fenvc.2026.1912197/full) [part]. **Usable, but weak:** fitted, with the number of sites borrowed from another biochar. The authors call the model exploratory |
| Zinc on five biochars | Exist, values not seen | [Alam 2018](https://doi.org/10.1021/acs.est.7b06261) [abstract]. Supported by titration and EXAFS, so the better source |

### d. Earlier models of three-way complexes

- **Soil chemistry programs:** several for cadmium, nickel or copper on minerals (table b). One for zinc–citrate in soil (Schwab 2004). None found on biochar.
- **DFT:** one on biochar, copper with fulvic acid (2026). None found for citrate with zinc on any surface.
- **Moving-molecule simulations:** none found for citrate, one of these metals and a surface together.

One paper on zinc and graphene oxide (Nanomaterials 2018, 8, 806) came up in the search. It is marked **retracted**, so we did not use it.

---

## 3. Novelty

**Zinc on biochar: no study found.** Nothing we opened names, measures or models a biochar–zinc–citrate complex.

- **Closest experiment:** Uchimiya 2014 (cadmium, citrate, biochar).
- **Closest model:** the 2026 copper–fulvic acid–biochar study.
- **Closest for zinc itself:** Stietiya 2010 (citrate, ferrihydrite) and Ha 2009 (oxalate, hematite).

**Is the gap important, or skipped for a good reason?** Some of both, in our judgment.

*Why it matters:* it is one possible reason a little citrate helps biochar hold metals.

*Good reasons it may have been skipped:*

1. **Iron oxides attract citrate; biochar mostly should not.** Citrate is negative and sticks to positive iron oxide. Biochar's acid groups are also negative near neutral pH, and so is zinc–citrate.
2. **Hotter biochars showed no effect.** Uchimiya saw none at 700 °C. The biochar named in our plan was made at about 600 °C, between the range that worked and the one that did not.
3. **It is hard to prove.** Even X-ray studies on minerals gave "plausible", "no evidence" or a precipitate.
4. **Simpler causes exist:** pH change, dissolved carbon, citrate alone sticking to the surface, or a precipitate.

---

## 4. Viability

| | a. DFT or simulations | b. PHREEQC "what if" | c. Both |
|--|--|--|--|
| **What it could tell us** | Whether the complex can hold together, its likely shape, and perhaps which of two similar shapes is more stable. **Not** its log K | How strong the complex would have to be to matter, at which pH and citrate level | A shape to go with the "what if" |
| **Data needed** | Starting shapes; measured distances | Zinc–citrate, citrate–acid and zinc–biochar constants; number of biochar sites; the unknown constant as a range | Both lists |
| **Does the data exist?** | Shapes, yes. Distances for zinc–citrate and for zinc on minerals, yes. For this complex, no | Zinc–citrate, yes. Zinc–biochar, partly (one weak set; Alam 2018 is probably better). Three-way constant, no | Same gaps |
| **Computer time (our estimate)** | Days per method on the 4-core cloud machine: zinc with one small acetate was estimated at 21 hours with added waters, and this complex is larger | Seconds per run, minutes for a full range | Days |
| **How to check it** | Zinc–oxygen distances against EXAFS (2.04–2.07 Å in solid zinc citrate, 2.00 Å with citrate on ferrihydrite). Energies: only against known zinc complexes, a test we have failed | First reproduce zinc–citrate alone and zinc–biochar alone. Then compare the *direction* of change with Uchimiya 2014 and Schwab 2004 | Both. DFT **cannot** supply the missing constant |
| **Verdict** | Illustration only | **Best choice** | Not worth the extra time now |

### The two problems

**No measured value.** We cannot say the complex exists or how much forms. We can say what strength it *would need*, then compare that with measured zinc complexes. If we picked a strength because it matched Islam 2022, we would have shown nothing.

**None of our four models passed the zinc–acetate test.** They missed by 1.6 to 14.3 kcal/mol, which means binding strengths wrong by about 15 times to 30 billion times. Our earlier value for benzoate joining zinc–citrate, −5.9 ± 30 kcal/mol ([PR 1](https://github.com/lifeizgood/TWP-Zinc-Modeling/pull/1)), cannot even tell us whether it binds. No computed energy should go into the soil model.

### What simple arithmetic already shows

Assume fixed pH, little zinc, plenty of free biochar sites and no charge effects. Then:

1. **The complex raises zinc uptake only if zinc–citrate grips biochar more strongly than bare zinc does.** The usual measured pattern is the opposite: the second partner binds more weakly than the first (citrate 6.21, then 1.19).
2. **On its own, it does not produce a rise followed by a fall.** More citrate moves uptake steadily from one level to another. A later fall needs something extra, such as a second citrate joining zinc, citrate blocking sites, or a pH drop.
3. **The second-citrate route needs about 65 mM citrate or more** (1 ÷ 10^1.19, at zero salt), far above the 2 mM turning point in Schwab 2004.

<details><summary>The algebra</summary>

Let S be free sites, L free citrate, Ks zinc–site binding, Kc zinc–citrate binding, Kt binding of zinc–citrate to a site, and B2 the constant for zinc with two citrates.

Held ÷ dissolved zinc = S × (Ks + Kc·Kt·L) ÷ (1 + Kc·L + B2·L²)

- With no citrate this is S·Ks. Without the B2 term it moves steadily towards S·Kt as L grows, so it rises only if Kt > Ks.
- The B2 term takes over when L is about Kc ÷ B2 = 10^(6.21 − 7.40) M = 65 mM. At pH 5–7 some citrate carries H⁺, which pushes this higher.
</details>

So the likely result is that this complex **alone cannot explain the switch**. That is a real, checkable finding, but too small for a whole project. It also changes the plan in PR 3: getting the switch in a model that includes this complex would not, by itself, point to the complex.

### Can we make a claim a reviewer would trust?

**Yes, if it is conditional.**

- **Defensible:** "At fixed pH, a biochar–zinc–citrate complex would need a log K above X to raise zinc uptake. Comparable measured zinc complexes are weaker (or stronger) than that."
- **Not defensible:** "The complex forms on biochar", "its binding strength is X", or "it causes the pattern in Islam 2022".
- **Must be stated:** the zinc-in-the-middle and citrate-in-the-middle structures can fit the same data, so the model cannot tell them apart. Leaving out calcium limits the result to low-calcium water, because calcium also binds citrate.

---

## 5. What would change our mind

| Finding | New decision |
|--|--|
| X-ray evidence of zinc–citrate held on biochar, or uptake that rises with citrate at a **controlled** pH for zinc on biochar | Make it the main project |
| A measured constant for zinc held by citrate and a biochar-like acid group together | Raise viability to medium or high |
| Islam 2022 or Uchimiya 2014 full text shows pH explains the rise and fall | Drop it |
| The required strength is far above any comparable zinc complex | Report it as ruled out under our assumptions, then drop it |
| Someone has already modeled zinc, citrate and biochar with a three-way complex | Drop it as a novelty claim |

---

## 6. Papers we could not open in full

Most useful first. If you can only get three, get the first three.

1. **Islam and others 2022**, Int. J. Environ. Sci. Technol. 19. [10.1007/s13762-021-03185-6](https://doi.org/10.1007/s13762-021-03185-6). Did pH change? Do the authors explain the switch?
2. **Uchimiya 2014**, ACS Sustainable Chem. Eng. [10.1021/sc5002269](https://doi.org/10.1021/sc5002269). Was pH controlled when citrate raised uptake?
3. **Alam and others 2018**, Environ. Sci. Technol., **with its supporting information**. [10.1021/acs.est.7b06261](https://doi.org/10.1021/acs.est.7b06261). Zinc–biochar constants.
4. **Schwab and others 2004**, J. Environ. Eng. 130(10), 1180. [ASCE page](https://ascelibrary.com/doi/10.1061/%28ASCE%290733-9372%282004%29130%3A10%281180%29). Zinc–citrate surface constants.
5. **Copper–fulvic acid–biochar DFT, 2026**, [publisher page](https://www.sciencedirect.com/science/article/abs/pii/S1385894726058432). How the three-way complex was modeled.
6. **Li, Zhao and Gu 2022**, Environ. Pollut. 307, 119462. [10.1016/j.envpol.2022.119462](https://doi.org/10.1016/j.envpol.2022.119462). Three-way constants with citrate.
7. **Ha and others 2009**, Langmuir. [10.1021/la802895a](https://doi.org/10.1021/la802895a). Zinc-in-the-middle X-ray evidence.
8. **Bertoli and others 2015**, Inorg. Chim. Acta 425, 164. [Publisher page](https://www.sciencedirect.com/science/article/abs/pii/S0020169314006495). Lowest priority.

The other papers marked [abstract] or [preview] above were also not opened in full, but are less likely to change the verdict.

---

## 7. How we searched, and its limits

**General web search**, main terms:
- ternary surface complex, zinc, citrate, goethite, EXAFS, ligand-bridged, metal-bridged
- ternary complex, biochar, citrate, cadmium / copper / lead / zinc, low molecular weight organic acids, bridging
- activated carbon, copper / zinc / cadmium, citrate or EDTA, ternary surface complex, surface complexation model
- humic acid, metal, citrate, mixed ligand, stability constant
- DFT or molecular dynamics, ternary, citrate or oxalate, graphene oxide / biochar / kaolinite / goethite
- zinc, biochar, surface complexation, log K, PHREEQC, FITEQL
- mixed-ligand zinc citrate, stability constant, potentiometric
- titles and authors of the papers above

**Europe PMC**, title and abstract, number of results:

| Search | Results |
|--|--|
| biochar + (citrate, citric acid, organic acids, oxalate, tartrate or malate) + (ternary complex or bridging terms) | 2, neither on metals held this way |
| biochar + the same acids + (EXAFS or XANES) + metal | 1, not on this topic |
| (activated carbon, graphene oxide or carbon nanotubes) + the same acids + ternary terms | 0 |
| minerals + citrate + ternary terms + metal | 2 |
| humic substances + citrate + ternary terms + metal | 3 |
| (DFT or molecular dynamics) + citrate + ternary terms + metal | 1, not on this topic |
| surface complexation + citrate + metal | 7 |
| biochar + citrate + metal + (enhanced or increased) + adsorption | 8 |
| zinc + organic acids + EXAFS + adsorption | 2 |

**OpenAlex**, title and abstract: twelve short searches combining biochar, activated carbon or graphene oxide with citrate, ternary, surface complexation and DFT. None gave a biochar–metal–citrate three-way complex. We also scanned titles of papers citing Islam 2022, Schwab 2004 and Li 2022, and title-filtered lists of those citing Uchimiya 2014 and Alam 2018.

**Limits.** One day, mostly English, mostly titles and abstracts. No Web of Science, Scopus, SciFinder or theses databases. A three-way complex may be discussed inside a paper whose abstract never mentions it. "No study found" is not proof that none exists.
