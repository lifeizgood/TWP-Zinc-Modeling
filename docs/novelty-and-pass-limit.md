# Is the project new, and is 3 kcal/mol a fair pass limit?

Literature search, 26 December 2026. **Updated 27 December 2026** with Islam and others 2022 and three related papers, which changed sections 1a, 1c and 1e and the next step. No new modeling was run. The only new numbers are simple arithmetic on published values and on results already in this repository.

## Summary

Most single pieces of this project have been published, but we found no study that puts tire-derived zinc, citrate and biochar together, so the project should go ahead only with a changed focus. How the citrate dose changes zinc in soil with biochar is **not** new: a lab study has already shown that a little citric acid helps hold zinc and a lot releases it. The limit of 3 kcal/mol is too loose for our question, because zinc holds acetate by only 2.16 kcal/mol, and we recommend 2 kcal/mol instead. None of our four models passes at 2 or at 3, so the next version should rest on measured binding strengths and not on our own computed ones.

## Words used here

| Term | Meaning |
|--|--|
| **Binding energy (ΔG)** | How strongly two things stick together in water, in kcal/mol. More negative is stronger |
| **log K** | The measured version. One step of log K is a 10-fold change in binding strength, or 1.36 kcal/mol at 25 °C |
| **DFT** | Density functional theory: computing energies from quantum physics |
| **Implicit water** | Water treated as a smooth background, with no separate molecules |
| **Added (explicit) water** | Some real water molecules placed around the zinc |
| **Moving-water simulation** | Hundreds of water molecules moving by simple force rules (molecular dynamics). TIP3P, SPC/E and OPC are three sets of rules for water |
| **Fitted** | Adjusted until it matches the measurement, so matching it afterwards proves nothing |
| **Mean absolute error** | The average size of the miss, ignoring direction |
| **Biochar groups** | Acidic spots on charcoal that hold metals. Small molecules stand in for them: benzoate for one acid group, phthalate for two side by side |
| **Three-way (ternary) complex** | Biochar, zinc and citrate all joined together |
| **Speciation model** | A calculation of where zinc ends up (water, citrate, biochar), using measured log K values |

Each paper below is marked **[full text]**, **[part]** or **[abstract]** for how much of it we could read.

---

# Question 1: Is it new, and can we do it?

## a and b. The closest papers

| Paper | What they did | Method | What they found | What is left open |
|--|--|--|--|--|
| [Zhao and others 2020](https://research.polyu.edu.hk/en/publications/mechanisms-of-pb-andor-zn-adsorption-by-different-biochars-biocha/) [abstract] | Lead and zinc on six biochars | Lab tests plus quantum chemistry | Lead binds –OH and –COOH groups more strongly than zinc does | The abstract mentions no citrate and no check against measured binding energies |
| [Qiao and others 2021](https://pubs.rsc.org/en/content/articlehtml/2021/ra/d1ra05636k) [full text; not its supplement] | Zinc on fish-waste biochar | Lab tests plus DFT on small stand-in molecules, including phthalic acid | Computed zinc binding of 424.5 (phthalic acid) and 430.5 kcal/mol (catechol) | The main text names no water model and compares nothing with measured binding. No citrate |
| [Alam and others 2018](https://doi.org/10.1021/acs.est.7b06261) [abstract] | Nickel and zinc on five biochars | Titration, X-ray, heat measurements and a surface-binding model | Zinc binds mainly at –COOH and –OH groups | No citrate in the abstract. Its binding constants could be an input for us |
| [Qian and others 2019](https://doi.org/10.1016/j.jhazmat.2018.09.034) [abstract] | Zinc and cadmium held on wheat-straw biochar | Lab release tests | **Most of the zinc and cadmium could be released by 1 mM citric acid** | Does not separate the effect of acid (low pH) from that of citrate itself. No modeling |
| [Islam and others 2022](https://doi.org/10.1007/s13762-021-03185-6) (online 2021) [abstract] | Cadmium, lead and zinc in polluted soil with 5% rice husk biochar and citric acid | Lab incubation; metals sorted by how tightly they are held | **The dose reverses the effect.** Biochar with a little citric acid (2 mmol per kg of soil) held the metals best. High doses (the abstract says "> 5─20 mmol/kg") released them | The abstract gives no soil pH, no cause for the switch, no exact switching dose and no model. The soil was not described as holding tire particles |
| [Schwab and others 2004](https://ascelibrary.com/doi/10.1061/%28ASCE%290733-9372%282004%29130%3A10%281180%29) [abstract] | Zinc and citrate (0–10 mM) on two soils, no biochar | Lab tests plus an adsorption model | Zinc uptake **rose** up to 2 mM citrate in both soils. Above that it fell in the pH 5.8 soil but kept rising in the pH 4.8 soil. The authors credit a zinc–citrate complex sticking to the soil | No biochar, no tire zinc |
| [Uchimiya 2014](https://doi.org/10.1021/sc5002269) [abstract] | Cadmium, citrate and pecan-shell biochar | Lab tests | A little citrate **increased** cadmium uptake on 300–500 °C biochar; more citrate reduced it. On 700 °C biochar at pH 3–7, citrate made no difference | Suggests held citrate offers new sites for cadmium, a possible three-way complex. Zinc not tested |
| [Liu and others 2025](https://doi.org/10.1016/j.watres.2025.123652) [abstract] | Removing nickel–citrate from water with biochar | Lab tests plus DFT | Biochar broke the nickel–citrate apart, then held the nickel | A different metal, and a chemical breakdown instead of a simple swap |
| [Sutton and others 2017](https://doi.org/10.1002/slct.201602011) [abstract] | Citrate with zinc ions and tiny zinc oxide clusters | DFT with SMD implicit water | Citrate grips zinc ions through several acid groups, but holds zinc oxide clusters weakly | The abstract covers bonding and infrared spectra. It gives no binding energy checked against experiment |
| [Smolders and Degryse 2002](https://lirias.kuleuven.be/retrieve/39be5939-07d6-4fa6-920f-d99bb90c075c) [full text] | Tire debris in two soils, 11 months outdoors | Field columns | 10–40% of tire zinc became exchangeable, but rising soil pH limited how much moved | No citrate, no biochar |

Also relevant:

- [Islam and others 2022, second paper](https://doi.org/10.1080/09593330.2021.1883743) [abstract, read in a [library record](https://katalog.dhi-paris.fr/vufind/Record/NLM320738205/Description)]: the same dose switch with tartaric acid. Oxalic acid released the metals at every dose tested.
- [Wu, Islam and others 2025](https://ouci.dntb.gov.ua/works/4LYaovEV) **[title only]**: "Impact of citric acid on cadmium immobilization in soil amended with biochar". We could not open its abstract, so we draw nothing from it.
- [Bertoli and others 2015](https://www.sciencedirect.com/science/article/abs/pii/S0020169314006495) [abstract] computed zinc–citrate structures and energies.
- [Northover and others 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9042811/) [full text] **measured** zinc–citrate at five salt levels: log K = 6.58 with no added salt.
- [Alozie and others 2018](https://doi.org/10.1016/j.scitotenv.2018.02.319) [abstract]: with 0.01 M organic acids, biochar did not re-capture positively charged metals from soil.
- [Liu and others 2025, cadmium](https://www.sciencedirect.com/science/article/pii/S2590182624000444) [full text]: organic acids slowed cadmium uptake and also removed cadmium already on biochar.
- [Rahimi and others 2026](https://doi.org/10.1016/j.chemosphere.2026.145126) [abstract]: high calcium cut zinc removal by biochar by about half.
- [Kitjaruwankul and others 2026](https://doi.org/10.1021/acsomega.6c05111) [abstract]: DFT with six water molecules **got the measured order of chromium and zinc wrong** on a graphene-oxide material. This is a direct warning for a ranking study like ours.
- [Polukarova and others 2026](https://doi.org/10.1186/s43591-026-00237-x) [abstract]: tire particles, metals and biochar in road-ditch soil. The abstract gives no zinc numbers.
- [Rubber ash and corn study, about 2024](https://jspi.iut.ac.ir/article-1-1666-en.html) [abstract]: citric acid and EDTA raised zinc in corn grown with tire **ash**, which is not the same as wear particles.

## c. What is new, part by part

| Part of our project | Verdict | Why |
|--|--|--|
| Strength of zinc–citrate binding | **Already done** | Measured many times; also computed |
| Zinc on biochar-type groups, by modeling | **Already done** | Zhao 2020, Qiao 2021. Checking such energies against measurement is still rare in what we read |
| Zinc released from tire particles in soil | **Already done** | Smolders and Degryse 2002 |
| Citrate pulling zinc off biochar, in the lab | **Partly done** | Done with citric acid on biochar alone (Qian 2019) and in soil with biochar (Islam 2022). We did not find it with citrate at a fixed soil-like pH |
| Low against high citric acid, for zinc in soil with biochar | **Already done** | Islam 2022: low dose holds zinc, high dose releases it |
| **Why** the dose effect switches: the acid or the citrate itself | **Partly done** | Schwab 2004 gives a cause for soil without biochar. We found no study that separates the two with biochar |
| Citrate pulling zinc off biochar, by modeling | **No study found** | The nearest is a zinc–citrate model for soil without biochar (Schwab 2004) |
| Water, citrate and biochar groups ranked for zinc with one method | **No study found** | But measured values already give the order for our stand-in molecules (section d) |
| Biochar–zinc–citrate three-way complex | **No study found for zinc** | Indirect signs for cadmium (Uchimiya 2014). Islam 2022's low-dose result could also fit one, but its abstract does not say so |
| Citrate acting on zinc from tire **wear particles** | **No study found** | Related work exists on tire ash, and on citrate with zinc oxide |
| Tire zinc, citrate and biochar together | **No study found** | Islam 2022 has the citric acid and biochar, but its abstract mentions no tire particles |

**A claim to correct.** The plan document says no published study appears to have calculated how citrate pulls zinc out of the forms found in tire rubber. Sutton 2017 did model citrate on zinc oxide, a form used in rubber. The safer wording is: "we found no study that calculated the energy of citrate removing zinc from tire rubber."

**"No study found" does not prove it is new.** We searched titles and abstracts, mostly in English, on one day. We did not have Web of Science, Scopus, SciFinder or theses databases. Several papers were behind paywalls. **Islam 2022 is the closest paper to our project, and we have read only its abstract.** Its full text may report pH, a cause or a model, any of which could change this table. It should be read before anyone claims novelty.

<details><summary>Databases and search terms used</summary>

**Europe PMC** (title and abstract; number of results)
- biochar + (citrate or citric acid) + zinc: 13
- biochar + (surface complexation, PHREEQC, MINTEQ or speciation) + (citrate, citric acid or organic acids) + (zinc or cadmium): 10. Judged by title
- biochar + (surface complexation, speciation model, PHREEQC or MINTEQ) + (zinc or cadmium): 148. We looked at the titles of about 30 only
- ternary + (biochar, graphene oxide, activated carbon or carbon nanotubes) + (citrate, citric acid, organic acid or EDTA) + metal: 0
- (biochar, graphene oxide or carbon surface) + zinc + (DFT, molecular dynamics or quantum chemistry) + adsorption + functional groups: 5
- (tire, tyre or crumb rubber) + zinc + (citrate, citric acid, organic acids or exudates): 2, neither on this topic
- (tire, tyre or crumb rubber) + zinc + (DFT or molecular dynamics): 1, on making rubber
- (tire, tyre or crumb rubber) + zinc + biochar: 1
- tire particles + zinc + soil + (release, leaching, bioavailability or dissolution): 9
- (stability constants, binding free energies or complexation) + DFT + zinc + (kcal, accuracy or mean absolute) + water: 4
- zinc + (acetate or carboxylate) + (binding free energy or binding constants) + molecular dynamics: 11
- "transition metal" + "chemical accuracy" + "3 kcal" (plus two named papers): 3

**OpenAlex** (title and abstract)
- biochar + (citrate or citric acid) + metal + (desorption, release, mobilization or competition): 33
- biochar + (citrate or organic acids) + DFT: 6
- citrate + zinc + density functional + aqueous: 7
- tire wear + zinc + (citrate, organic acids or exudates): 0
- tire wear + zinc + (DFT or molecular dynamics): 1, on making rubber
- (tire wear or crumb rubber) + biochar: 31
- ternary + biochar + (citrate, citric acid or organic acids): 2, neither on this topic

**General web search:** 18 searches combining zinc, biochar, citrate, tire wear, root exudates, ternary, DFT, stability constants, 12-6-4, TIP3P, SPC/E, OPC and "chemical accuracy".

**Added 27 December:** 8 web searches on low against high citric acid with biochar, biochar with organic acids in soil, and speciation or surface-binding models of zinc with citrate, including searches for the papers above by title.

</details>

## d. Can we do it with our computers and methods?

**Computing the binding energies ourselves: not reliably, at present.** The four water models miss zinc–acetate by 1.6 to 14.3 kcal/mol. Citrate should be harder, because it carries three negative charges and acetate carries one. The December run missed zinc–citrate by 29.9.

**Ranking the stand-in molecules: this is already known from measurement.** These come from one database, [MINTEQ v4](https://github.com/usgs-coupled/phreeqc3/blob/master/database/minteq.v4.dat), at zero salt:

| Zinc with | log K | ΔG (kcal/mol) | Gap to citrate |
|--|--|--|--|
| Water (starting point) | 0 | 0 | 8.5 |
| Acetate | 1.58 | −2.16 | 6.3 |
| Benzoate (one biochar acid group) | 1.70 | −2.32 | 6.2 |
| Phthalate (two acid groups) | 2.91 | −3.97 | 4.5 |
| Citrate | 6.21 | −8.47 | – |

So citrate is the strongest of these at equal concentrations. In real soil, the amount of each partner, the pH and competing calcium also decide the outcome. Real biochar is also not the same as a benzoate molecule.

**Speciation modeling with measured constants: yes.** Free programs (PHREEQC, Visual MINTEQ) run this on a laptop. The one uncertain input is a set of zinc–biochar constants, because we read only the abstract of Alam 2018. If the model includes a three-way complex, that needs one more constant, and we found no measured value for it.

## e. Verdict: change the focus

Our opinion: do not stop, and do not carry on with computed binding energies as the main result.

1. **Recommended question (revised 27 December).** *At a fixed soil-like pH (5 to 7), can citrate itself, without the acid, explain why a little helps biochar hold zinc and a lot releases it? At what citrate level does it switch, and which unknown matters most?*
   - **Why we changed it.** The first version asked only how much citrate moves zinc off biochar. Islam 2022 already showed in the lab that the dose matters and that the effect reverses, so "more citrate releases zinc" is no longer a new finding.
   - **What is still open, as far as we found:** the cause, the switching level at a known pH, and any model of it with biochar.
   - **How to test it.** Compare two versions of a speciation model built on measured constants. In version A, citrate only pulls zinc into water, so more citrate can only release more zinc at a fixed pH. In version B, a zinc–citrate complex can also stick to the biochar. If only B gives the switch, that points to the three-way complex, though it would not prove it.
   - **What to compare with:** the low and high pattern in Islam 2022, the 1 mM result in Qian 2019 and the pH 5.8 result in Schwab 2004. None of these is our own data.
   - **Limits.** The three-way constant is unknown, so we would try a range and report it as an assumption, not fit it and call that a success. Islam's doses are per kg of soil, not per litre of water, so they cannot be compared directly with ours until we know the soil's water content. Soil itself also holds zinc and citrate, and microbes eat citrate, which a simple model leaves out.
   - Tire zinc enters as the source, with its release rate from published soil data. Calcium must be included, because it competes for both citrate and biochar.
2. **Backup question.** *How far off are common computer models when zinc swaps between partners with known measured values?*
   - Turns our failed models into the finding, using benzoate, phthalate and citrate as tests.
   - It is less new: Gutten and Rulíšek 2013 and Jafari 2024 (below) already did close versions. It also needs more modeling.

---

# Question 2: Is 3 kcal/mol a reasonable limit?

## a. How far off are published methods?

**DFT with implicit water**

| Paper | Test | Error (kcal/mol) |
|--|--|--|
| [Metal–cage study 2021](https://par.nsf.gov/servlets/purl/10310191) [part] | Calcium, strontium and lead in a cage molecule | Mean 25 or 39, depending on the DFT version |
| [Mukadam and East 2022](https://uregina.ca/~eastalla/2022chel.pdf) [full text] | Zinc swapping four ammonias for two larger partners | 6.8 at first; 3.2 with another water model; 0.1–1.8 after a correction made for these molecules |
| [Gutten and Rulíšek 2013](https://doi.org/10.1021/ic401037x) [abstract] | Eight 2+ metals, including zinc, with partners **including acetate**. Most complexes included a few water molecules | 2–4 for relative values; absolute values generally worse |

**DFT with added water molecules**

| Paper | Test | Error (kcal/mol) |
|--|--|--|
| [Metal–cage study 2021](https://par.nsf.gov/servlets/purl/10310191) [part] | Same cage, 16 waters | Mean 4.8–6.4; 3.2–4.2 after an acidity correction |
| [Riccardi and others 2013](https://doi.org/10.1021/ct300296k) [abstract] | Holding of water by zinc, cadmium, mercury, copper and small negative ions | Spread of 3.3 with DFT and 2.3 with a costlier method |
| [Bryantsev and others 2008](https://authors.library.caltech.edu/records/tqwx9-khj61) [abstract] | Holding of water by copper | 27 with 6 waters, 2 with 18 |
| [Mukadam and East 2022](https://uregina.ca/~eastalla/2022chel.pdf) [full text] | Zinc swap, 8–28 waters | Added water changed the answer by about 1.1 at most, so it did not fix the error |

**Moving-water simulations.** The first two rows are for "12-6-4" force rules that were **not** fitted to the binding being tested.

| Paper | Test | TIP3P | SPC/E | OPC |
|--|--|--|--|--|
| [Jafari and others 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC12203879/) [full text] | **Zinc–acetate**, error | +1.4 | +2.0 | −4.3 |
| Same paper | Nine 2+ metals with acetate, mean error (our arithmetic from its tables) | 1.5 | 2.1 | 3.2 |
| [Bhowmik and others 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13854380/) [full text] | Zinc–hydroxide, error | −15.4 | not tested | −14.8 |

- After fitting, Jafari reports errors under 0.35 for all three waters. That is not an independent test.
- [Panteva and others 2015](https://theory.rutgers.edu/resources/pdfs/Panteva_JChemPhysB_2015_v119_p15460.pdf) [full text], in a fourth water model, TIP4P-Ew: four 2+ metals including zinc were off by 4–5 at nitrogen sites before fitting.

**A warning about our Model 3.** It uses the same type of force rules as Jafari's unfitted test, yet ours give −4.6, −3.7 and −5.8, while theirs give −0.75, −0.2 and −6.45. For TIP3P and SPC/E that is a gap of more than 3 kcal/mol between two versions of the same kind of calculation. We do not know why. It should be explained before Model 3 is used for anything.

## b. What limits do other researchers use?

| Limit (kcal/mol) | Who | Why |
|--|--|--|
| 0.1 | [Panteva 2015](https://theory.rutgers.edu/resources/pdfs/Panteva_JChemPhysB_2015_v119_p15460.pdf) | A target for *fitting* force rules, not for testing them |
| 0.25 | [Bhowmik 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13854380/) | Also a fitting target |
| 1 | [Sagresti and others 2025](https://arxiv.org/html/2504.20818) [full text] | The usual "chemical accuracy". Their cadmium and nickel force rules were partly tuned to experiment |
| about 2 | [Mukadam and East 2022](https://uregina.ca/~eastalla/2022chel.pdf) | Aim for their zinc swap. The measured value is itself only −2.3 |
| 2 | [Gutten and Rulíšek 2013](https://doi.org/10.1021/ic401037x) | Average accuracy they say is reachable for choosing *between metals* at one site |
| 3 | [DeYonker and others 2007](https://doi.org/10.1021/jp0715023) [abstract] | A first goal for transition metals **in gas**, because the measurements were also uncertain |
| 4 | [Reyna-Luna and others 2020](https://doi.org/10.1021/acs.jpcb.9b10687) [abstract] | Zinc–acetate, but **in ethanol**. The abstract gives no reason |

There is no agreed limit for zinc in water. Published choices for testing run from 1 to 4.

## c. What does each error mean?

At 25 °C, binding strength is wrong by this factor:

| Error | Binding strength wrong by | Example | Enough for our ranking? |
|--|--|--|--|
| 1 | 5 times | 10% bound could really be 2% or 38% | Yes |
| 2 | 29 times | 10% could be 0.4% or 76% | Yes for citrate against either biochar group. Not for benzoate against phthalate |
| 3 | 160 times | 10% could be 0.07% or 95% | No. It is bigger than the whole zinc–acetate or zinc–benzoate binding |
| 4 | 860 times | 10% could be 0.01% or 99% | No |

The percentages assume plenty of the binding partner, so that zinc does not use it up.

## d. Recommendation: lower the limit to 2 kcal/mol

Our reasoning, from what the study needs:

1. **The error must be smaller than the thing measured.** Zinc–acetate is −2.16. With a limit of 3, a model could say zinc and acetate do *not* bind (+0.8) and still pass. This caps the limit at about 2.2.
2. **Two errors can add up when comparing two partners.** The smallest gap that matters to us is citrate against phthalate, 4.5. If each value can be off by the limit, the limit must be under half of that, 2.25.
3. **The papers support 2 as hard but possible.** It is the aim in Mukadam and East, and the best average in Gutten and Rulíšek.
4. **Going to 1 would ask for more than we need.** Measured zinc–citrate values also differ from each other: log K of 6.21 and 6.58 are 0.5 kcal/mol apart.

What 2 does **not** allow: ranking benzoate against phthalate (1.65 apart), or predicting amounts of zinc. A pass means only "good enough to say citrate beats biochar groups".

**Do swaps need a different limit? A separate test, with the same number.**

- A swap is zinc moving from one partner to another, such as benzoate to citrate. It is our real question, so the swap should be tested directly against its measured value, also within 2.
- Do not assume errors cancel. Gutten and Rulíšek found that errors tied to the partner cancel when *metals* are swapped at one site. We swap *partners*, so those errors stay.
- Our own December results show it. Measured swaps are the differences in the table in section 1d:

| Swap | Computed | Measured | Error |
|--|--|--|--|
| Benzoate → citrate | −21.8 | −6.15 | −15.7 |
| Phthalate → citrate | −12.4 | −4.50 | −7.9 |

The swap errors are smaller than the 29.9 for citrate alone, but far outside any limit here.

**Suggested rule:** pass both tests, single binding and swap, within 2 kcal/mol; report the statistical uncertainty; and require all three waters to pass for moving-water models. If the uncertainty crosses the limit, call it "undecided".

## e. How our four models score

The limit was set from sections b to d. Measured zinc–acetate is −2.16. The computed values and the original verdicts below are unchanged.

| Model | Computed | Error | Original limit, 3 | New limit, 2 |
|--|--|--|--|--|
| 1. DFT, 18 + 8 added waters, IEF-PCM | −13.6 | −11.4 | Fail | Fail |
| 2. Same, with SMD | −9.2 | −7.0 | Fail | Fail |
| 3. Moving water, TIP3P | −4.6 ± 0.25 | −2.4 | Inside | Outside |
| 3. Moving water, SPC/E | −3.7 ± 0.3 | −1.6 | Inside | Undecided: inside, but the uncertainty (two standard errors) reaches 2.2 |
| 3. Moving water, OPC | −5.8 ± 0.2 | −3.6 | Outside | Outside |
| **3. Verdict (all three waters must pass)** | | | **Fail** | **Fail** |
| 4. Implicit water only, CPCM | −15.4 | −13.2 | Fail | Fail |
| 4. Implicit water only, COSMO | −16.5 | −14.3 | Fail | Fail |

- **To be open about it:** a limit of 4 would have made Model 3 pass. We do not recommend 4, because it is nearly twice the binding being tested.
- We knew these scores before choosing the limit, so the choice was not blind. That is why each reason in section d uses measured gaps and papers, which anyone can check.
- None of the models has been tested on a swap with measured values. Only the December run has, and it fails.
- Original records: [zinc–acetate models](https://github.com/lifeizgood/TWP-Zinc-Modeling/blob/claude/project-thread-tnkx82/dft/acetate/models/README.md) and [December results](https://github.com/lifeizgood/TWP-Zinc-Modeling/blob/claude/project-thread-u4kq8h/dft/results/RESULTS.md). This report does not change either file.

---

# The one next step

Approve the change of focus to the revised question 1. The first task would then be a short reading check, before any modeling: can usable zinc–biochar binding constants be taken from Alam 2018 or a similar paper, and does the full text of Islam 2022 already answer our question? A library or the authors may be able to supply that text. If either check goes badly, we would come back to this choice.

**Nothing further will start until Abhinav says OK.**
