# Assay-ready bench validation package for the test-first CDG nutrient and cofactor hypotheses

Version 1, 20 November 2026.
Every hypothesis in this package is a hypothesis and nothing more.
None of it is a treatment recommendation and none of it is clinical advice.
Doses given for human beings are reported as the cited studies reported them, with their limits, and are never presented as safe.
Every number, concentration, duration and sample size carries a source id that resolves in `sources.csv`, and the verbatim supporting quote is in `claim_traceability.csv`.
Where no open source gave a number, the text says "no published value found" and proposes a pilot that would establish it.

## 1. What this package covers

The pipeline that produced the shortlist is computational.
It scored gene-intervention pairs with a metabolic model, a cofactor sweep, perturbation signatures and a prior-art search.
This package converts the pairs that the shortlist ranks highest into experiments that a cell-biology laboratory could start, and it states in advance what result would kill each hypothesis.

Test-first pairs, taken from `BRIEF.md` and the shortlist tiers A to C:

- GFPT1 with D-galactose, N-acetyl-D-glucosamine (GlcNAc), D-glucosamine (GlcN) and N-acetylneuraminic acid (Neu5Ac), with N-acetylmannosamine (ManNAc) as the sialic-acid precursor arm.
- GNPNAT1 with GlcNAc and Neu5Ac.
- CAD with cytidine and uracil.
- SLC39A8 with efavirenz, where the safety question is addressed before the efficacy question.

Established control pairs that belong in every plate: MPI with mannose (positive), PMM2 with mannose (nominal negative, with a serious caveat in section 7), PGM1 with galactose, CAD with uridine, SLC35A2 with galactose, SLC35C1 with fucose, SLC39A8 with manganese.

Step 2 of the run plan, whether manganese is limiting before any manganese supplementation, is in `manganese_plan.md`.

## 2. The shared platform

### 2.1 Cell models that exist without special access

Primary patient fibroblasts are the workhorse of CDG cell biology, and most of the control pairs in this package were established in them.
PGM1 patient fibroblasts supplemented with galactose showed, in the words of the source, that "Fibroblasts supplemented with galactose showed restoration of protein glycosylation and no evidence of glycogen accumulation" (S33).
SLC35A2-CDG work used four patient fibroblast lines and seven control lines (S12).
Patient-derived fibroblasts come from clinical biobanks and from the Coriell and NIGMS-style repositories through a material transfer agreement; this package assumes a standard agreement and no privileged access.

Commercial and published knockout lines cover the genes where patient cells are scarce.

- CAD: a CAD-knockout U2OS line exists and grows only with uridine in the medium (S01).
  A patient-derived induced pluripotent stem cell line, BCHNCi001-A, from a uridine-responsive CAD-deficient boy, is published (S53).
- SLC39A8: a ZIP8 (SLC39A8) knockout HeLa line made with CRISPR/Cas9 is published, and the same study re-expressed the disease variants G38R, C113S, G204C and S335T in it (S21).
  A HEK293-T-REx line with inducible SLC39A8 expression, plus transient expression of CDG variants in HEK293T, is the system in which efavirenz potentiation was shown (S22).
- SPCA1 (ATP2C1): a SPCA1-deficient HAP1 line was used to show that TMEM165 abundance depends on SPCA1 manganese pumping (S43).
  HAP1 knockouts are the readiest near-isogenic human option for genes where no patient line is available.
- GFPT1: primary myoblasts from three GFPT1-CMS patients and two healthy controls were characterised by glycomics (S11), and Gfpt1-deficient mouse C2C12 myoblasts were the in vitro model for the galactose rescue (S10).
- GNPNAT1: no human GNPNAT1-deficient cell line is described in the records read here.
  The published disorder reports describe three individuals with rhizomelic skeletal dysplasia and no therapy (S50, S51, S52), and the only functional model is siRNA knockdown of Gnpnat1 in primary rat chondrocytes (S50).
  This is the largest model gap in the package, and section 4 proposes building the line as the first deliverable rather than assuming one.

Known to be missing, stated plainly: no GFPT1-CMS patient myotube line with a documented glycosylation phenotype (the published myoblasts show none, S11); no human GNPNAT1-deficient line; no CAD patient fibroblast line that the open literature reports as distributed, although patient fibroblasts were assayed in the published functional test (S01) and an iPSC line exists (S53).

### 2.2 Culture conditions that decide the answer

Three media variables decide whether a supplement can show an effect at all, and all three have sources.

Glucose.
GlcNAc salvage into the hexosamine pathway in a GNA1-deficient parasite worked "only in the absence of Glc" (S09), and in the Aspergillus GFAT-null the optimal rescue medium "contained 5 mM GlcN or 5 mM GlcNAc but no glucose" (S08).
High glucose therefore competes with the exact bypass this package is testing.
The SLC35A2 and PGM1 metabolic work used a low-glucose formulation, "depleted DMEM (Gibco) supplemented with 5.5 mM D-glucose, 2 mM L-glutamine, 10% dialyzed FBS" (S12), and the PGM1 tracer study used the same 5.5 mM glucose base (S13).
This package adopts 5.5 mM glucose as the standard condition and adds a 25 mM glucose arm only as a pre-specified sensitivity check for the hexosamine pairs.

Serum.
Serum carries the very nutrients and metals under test.
In TMEM165 knockout cells the glycosylation defect "mainly depends on fetal bovine serum, particularly its manganese level" (S15), measured by ICP-MS with a limit of quantification of 0.2 micrograms per litre (S15).
For the CAD work the authors dialysed serum themselves: "50 ml of heat-inactivated FBS were dialyzed against 1 L of tap water for 1 day at 4 degrees C using SpectraPor #3 dialysis tubing with a molecular weight cutoff of 3500 Da" (S01).
Rule for this package: dialysed serum for every nutrient and metal experiment, one lot for the whole study, with the lot number recorded and the manganese, zinc and iron content measured by ICP-MS before the study starts.

Sugars already present.
Galactose at 2 mM is not an arbitrary dose: it is the "concentration found in serum of individuals supplemented with galactose therapy at 1 g/kg/day" (S12).
Uridine is in the CAD medium by necessity at 30 micromolar, because without it the knockout does not grow (S01), so a uridine-free or uridine-limited arm has to be designed deliberately.

### 2.3 Readouts, each with a precedent

- Lectin staining by flow cytometry.
  L-PHA staining on day 5 of culture was the branching readout in the hexosamine salvage study (S07).
  It is cheap, per-cell and the natural primary readout for the GFPT1 and GNPNAT1 pairs.
- Targeted LC-MS of nucleotide sugars.
  Extraction and detection methods for sugar nucleotides are reviewed in a dedicated methods chapter (S54).
  SLC35A2 fibroblast work quantified central carbon metabolites and nucleotide sugars with technical replicates of 3 to 12 per line (S12), and PGM1 work resolved hexose phosphates by LC-MS with stable-isotope tracers (S13).
  Sialic acid species were quantified in HEK293T by LC-MS/MS "using 13C-Neu5Ac as internal standard" (S46).
- N-glycan profiling and glycoprotein isoforms.
  Transferrin isoelectric focusing or HPLC is the clinical standard and was the monitoring readout in the long-term mannose study (S31).
  Note the time constant: the authors point out that correction of the transferrin pattern in MPI-CDG took 11 months, "a time frame much longer than the biological half-life of the marker protein transferrin (app. 2 weeks)" (S31).
  In cells, LAMP2 and TGN46 glycoform western blots were the TMEM165 readout (S14).
- Glycosphingolipids.
  In SLC35A2-CDG, protein glycosylation was "only minimally disturbed" in patient fibroblasts while lipid glycosylation was significantly impaired (S12).
  This is a warning for every pair in this package: the protein readout can be flat while the real defect sits in the lipid arm.
- Proliferation and nucleotide-pool rescue for CAD.
  CAD-knockout cells "are unable to grow in absence of uridine, but proliferate at similar rate as WT cells in media supplemented with 30 uM exogenous uridine" (S01), and the rescued doubling time is about one day (S01).
- Intracellular manganese.
  ICP-MS after 100 micromolar MnCl2 exposure distinguished ZIP8 knockout from parental HeLa (S21).
  Non-lethal alternatives are the MESMER ionophore assay, validated against ICP-MS (S19), and the lysis-based CFMEA with DNA normalisation (S20).

### 2.4 Statistics, randomisation and blinding, fixed in advance

Unit of analysis: the independent donor line or clone, never the technical well.
Published cell-level CDG work runs at three independent experiments (S14) and at three to twelve technical replicates per line (S12), which sets the realistic floor, not the target.

This package pre-specifies, for every primary comparison:

- at least three independent patient or knockout lines (or three independently derived clones where only one genotype exists) and three control lines;
- three independent passages per line, each with three technical wells, with the passage mean as the analysis unit;
- plate position randomised by a seeded script, with the seed stored;
- treatment codes held by a person who does not run the readout, and unblinding only after the analysis script has been run on coded data;
- a pre-registered analysis plan with the primary endpoint named, a mixed model with line as a random effect, and Holm correction across the supplements within a pair;
- a go rule that requires both statistical significance after correction and an effect at least as large as the pre-specified minimum.

Sample size.
No published variance estimate for L-PHA mean fluorescence intensity or for nucleotide-sugar ratios in CDG patient fibroblasts was found in the sources read here, so there is no honest way to compute n from the literature: no published value found.
The design therefore runs a variance pilot first (section 8), and the planning arithmetic below is explicit about its assumption.
With a coefficient of variation of 20 percent between donor lines, a two-sided alpha of 0.05 and 80 percent power, detecting a 40 percent increase in the primary readout requires about 6 lines per group under a two-sample t-test approximation; a 60 percent increase requires about 3 to 4 per group.
These two numbers are arithmetic from the stated assumption and are not taken from any publication; the pilot replaces the assumption with a measured value before the confirmatory run.

## 3. GFPT1

### 3.1 Hypothesis and logic

Hypothesis: in GFPT1-deficient human cells, supplying a hexosamine downstream of the GFPT1 step (GlcN or GlcNAc), or feeding the Leloir route that can regenerate UDP-GlcNAc through GALE (galactose), restores UDP-GlcNAc and the glycosylation that depends on it.

The logic is a bypass.
GFPT1 is the rate-limiting entry into the hexosamine pathway, and GFAT1 deficiency "diminishes UDP-GlcNAc, increases oligomannose-type N-glycans, and increases unfolded protein response (UPR) and the integrated stress response (ISR)" (S06).
GlcN and GlcNAc enter the pathway distal to the GFPT1 reaction (S06), so they should not need the missing enzyme.
Galactose is a different route: the galactose rescue of Gfpt1-deficient models is proposed to run through GALE converting UDP-GalNAc to UDP-GlcNAc, and galactose "activated the Leloir pathway and rescued protein O-GlcNAcylation in Gfpt1-deficient C2C12 myoblasts" and rescued neuromuscular deficits in a muscle-specific Gfpt1 knockout mouse (S10).

Sialic acid belongs to this pair only weakly: Neu5Ac supplies a terminal sugar, not the UDP-GlcNAc supply, so it addresses a product rather than the deficit.
It is included as a mechanistic contrast arm, not as a leading candidate.

### 3.2 What would falsify it

- UDP-GlcNAc does not rise in treated patient or knockout cells, measured by LC-MS, at any tolerated concentration.
- UDP-GlcNAc rises but the functional readout (L-PHA branching, O-GlcNAcylation, AChR subunit glycoforms) does not move.
- The rescue appears only in a medium condition that cannot exist in a patient, for example only in glucose-free medium, as the parasite result warns (S09).
- The effect is present in control lines to the same degree, which would make it a pharmacological artefact rather than a bypass of the defect.

A specific prior-art warning: patient myoblasts from three GFPT1-CMS patients showed that "all samples exhibited broadly similar levels of branching" and no global N-glycan defect (S11).
If the baseline defect is not detectable in the chosen model, no rescue can be measured, so the package requires a demonstrated baseline deficit before any supplement arm is run.

### 3.3 Models

Primary: GFPT1-CMS patient myoblasts, differentiated to myotubes, since the disease is neuromuscular and the published glycomics used exactly this material (S11).
Secondary: Gfpt1-deficient C2C12 myoblasts, the model in which galactose worked (S10).
Tertiary: a GFPT1 knockout or knockdown in a human line with a measurable glycosylation phenotype, built if the patient myoblasts show no baseline defect.

### 3.4 Concentrations, exposure and dose-response

Galactose: 0.5, 1, 2, 5 mM.
Anchors: 1 to 5 mM and 24 to 72 hours were effective and were explored as a range in TMEM165 cells, where the effect held "whatever the concentration (from 1 to 5 mM) or the incubation time with D-Gal (from 24 to 72 h)" (S14), and 2 mM is the human serum level at 1 g/kg/day (S12).
No open-access concentration for the galactose treatment of Gfpt1-deficient C2C12 myoblasts was retrievable (the full text is not open), so the in vitro dose for the direct precedent is: no published value found.

GlcNAc: 1, 5, 10, 20, 40 mM, with an 80 mM arm only in the tolerability pilot.
Anchors: "concentrations of 40-80 mM are required to raise N-glycan branching in T cells in vitro" because GlcNAc lacks a surface transporter and enters by macropinocytosis (S07); the dose series used there was 0, 5, 10, 20, 40 and 80 mM over 5 days (S07); 10 mM was the parasite salvage dose (S09); 5 mM was optimal in the fungal GFAT-null, and the grid tested was 1, 5, 20 and 50 mM (S08).
The osmotic load of 40 to 80 mM of a sugar is substantial, so the tolerability pilot measures osmolality and viability at every point, and a mannitol osmotic control is run at the top two concentrations.

GlcN: 1, 2.5, 5, 10 mM.
Anchor: thymic lobes were cultured "in complete DMEM supplemented with 5 mM GlcN alone or together with 10 mM DKG" (S06); in the fungal model 5 mM GlcN was sufficient (S08).
In vivo the mice drank "water containing GlcN and DKG (100 mM each)" for a month (S06), which is an animal exposure and is not transferable to a human dose.

Neu5Ac and ManNAc: 0.5 and 5 mM, at 24 hours and at 8 days.
Anchors: HEK293T were "supplemented with 1 mM Neu5Ac, Neu5Gc, KDN, or KDO for 24 h" for LC-MS/MS (S46); in GNE-deficient cells 0.5 mM ManNAc had no effect while 5 mM "restored polysialylation to wild type levels", and only long-term treatment of 8 days restored sialylation with Neu5Ac and not with ManNAc (S47).

Cytotoxicity ceilings reported in sources: per- and bi-acetylated GlcNAc "led to toxicity in T cells" whereas 6-mono-acetylation did not (S07), which is a reason to use plain GlcNAc and not an acetylated prodrug in the first pass.
For plain GlcNAc, GlcN, galactose and Neu5Ac no cytotoxic ceiling in human myoblasts was found in the sources read here: no published value found, and the tolerability pilot establishes it.

Design: 5 concentrations plus vehicle, 3 time points (24, 48, 72 hours) for the nucleotide-sugar and lectin readouts, plus a day 5 and a day 8 arm for the sialic acid and differentiation readouts, following the precedents at day 5 (S07) and day 8 (S47).

### 3.5 Readouts

Primary: UDP-GlcNAc by targeted LC-MS (S54), expressed per cell and as a ratio to UDP-Glc.
Co-primary functional: L-PHA flow cytometry (S07).
Secondary: total O-GlcNAcylation by western blot, the glycoform pattern of the acetylcholine receptor delta subunit (the protein whose glycosylation status galactose preserved in the mouse, S10), N-glycan profiling by mass spectrometry as in the patient myoblast study (S11), and a glycosphingolipid panel, because in another CDG the lipid arm carried the defect while protein glycosylation looked almost normal (S12).

### 3.6 Go and no-go

Go to the next stage only if, in at least 3 independent patient lines or clones, with 3 passages each, a concentration at or below the tolerability ceiling raises UDP-GlcNAc by at least 50 percent over vehicle and moves the functional co-primary by at least 30 percent toward the control mean, with Holm-corrected significance across supplements, and with no more than 20 percent loss of viability.
No-go if the nucleotide-sugar response is absent, if the functional readout does not follow, or if the effect size in control lines is as large as in patient lines.

### 3.7 Safety and interpretation limits

Nothing here says any of these sugars is safe for a person at any dose.
Galactose is restricted, not given, in generalised GALE deficiency (shortlist contra note for P45), and a GALE-dependent mechanism in GFPT1 is exactly the mechanism that makes galactose unsafe in that other disorder.
High millimolar sugar exposure carries an osmotic artefact risk, addressed by the mannitol control.
Combination arms (galactose plus GlcNAc) are deferred to a second stage, because a combination that works tells you less than two single agents that do.

## 4. GNPNAT1

### 4.1 Hypothesis and logic

Hypothesis: GlcNAc fed to GNPNAT1-deficient cells is salvaged by the GlcNAc kinase and phosphoacetylglucosamine mutase route and restores UDP-GlcNAc without the missing N-acetyltransferase step; Neu5Ac is the downstream contrast arm.

The logic is attractive on paper, since GNPNAT1 performs the acetylation of glucosamine-6-phosphate, and GlcNAc enters already acetylated (S06).
The strongest available test of exactly this logic is negative.
In Toxoplasma, "GNA1 is critical for T. gondii replication and invasion and cannot be bypassed by GlcNAc salvage" and salvage was efficient "only in the absence of Glc" (S09).
The fungal ortholog result points the other way for the upstream enzyme (S08), but that is GFAT, not GNA1.

### 4.2 What would falsify it

- UDP-GlcNAc does not rise in GNPNAT1-deficient human cells at any tolerated GlcNAc concentration in 5.5 mM glucose medium.
- Rescue is seen only in glucose-free medium, which reproduces the parasite caveat (S09) and has no physiological counterpart.
- Neu5Ac raises sialylation without touching UDP-GlcNAc, which would mean the arm is cosmetic rather than corrective.

### 4.3 Models, and the honest statement of the gap

No human GNPNAT1-deficient cell line is described in the records read here.
Published patients carry homozygous missense variants: c.226G>A p.(Glu76Lys) in the index family (S50), c.77T>G p.(Phe26Cys) in an Egyptian patient (S51), and the same p.(Glu76Lys) in a second unrelated individual (S52), which the latter calls a potential hotspot (S52).
The only functional model is siRNA knockdown of Gnpnat1 in primary rat chondrocytes, where knockdown "decreased cellular proliferation and expression of chondrocyte differentiation markers collagen type 2 and alkaline phosphatase" (S50).

The first deliverable of this pair is therefore a model, not a dose-response.
Build a GNPNAT1 knockout and a p.Glu76Lys knock-in in a human line with a measurable hexosamine phenotype (HAP1 or HEK293 are the pragmatic choices; a SPCA1 knockout HAP1 line exists in the literature as proof that such lines are obtainable, S43), confirm a UDP-GlcNAc deficit by LC-MS, and only then run supplements.
If no baseline UDP-GlcNAc deficit can be produced, the pair stops there and that is a result worth recording.

### 4.4 Concentrations, exposure, readouts and go rule

GlcNAc: the same ladder as for GFPT1 (1, 5, 10, 20, 40 mM), with 10 mM as the anchored mid-point (S09) and a pre-specified paired glucose condition at 5.5 mM and glucose-free, which is the single most informative contrast given the parasite result (S09).
Neu5Ac: 0.5 and 5 mM at 24 hours and 8 days (S46, S47).
Readouts, go rule, replication and blinding: as in section 3.6, with UDP-GlcNAc by LC-MS as primary.
Added pre-specified rule: a rescue seen only in glucose-free medium is recorded as mechanistic information and explicitly does not count as a go.

### 4.5 Limits

The disorder is a skeletal dysplasia with immunodeficiency in one report (S51), and fibroblast or HEK readouts do not represent cartilage.
A positive cell result would need a chondrocyte or iPSC-chondrocyte follow-up before it means anything for the phenotype.

## 5. CAD with cytidine and uracil

### 5.1 Hypotheses

Cytidine: in CAD-deficient cells, exogenous cytidine is converted to uridine nucleotides by cytidine salvage and rescues pyrimidine supply as uridine does.
Uracil: in CAD-deficient human cells, exogenous uracil enters the pyrimidine pool and rescues growth and glycosylation.

The established comparator is strong.
Uridine supplementation in CAD deficiency "led to immediate cessation of seizures in both" surviving children (S02), and the cell-based test exists: CAD-knockout cells grow only with uridine, and the functional assay for variant classification is published (S01).

The uracil evidence is thin and indirect.
The only record is a virology study where "Inhibition of FMDV replication by deletion of the ACTase domain of CAD in host cells could be reversed by supplementation with uracil" (S04), in BHK-21 hamster cells, with viral protein level as the readout, not a disease model.
No uracil concentration is reported in the retrieved open text: no published value found.

There is a strong, specific mechanistic reason to expect uracil to fail in human cells.
Uracil salvage to UMP requires uracil phosphoribosyltransferase, and the human candidate protein could not be shown to have the activity: "The protein was purified by Ni-NTA affinity chromatography, but UPRTase activity could not be detected by spectrophotometry", and the authors conclude that proteins above C. elegans "which lacked two amino acids in the uracil-binding region, had no UPRTase activity" (S05).
This package therefore demotes uracil from a candidate to a mechanistic control, and the shortlist's E3 grade for the pair, which is an automatic classification from a single virology record, is downgraded here after reading the paper.
Cytidine keeps its place, because cytidine salvage through uridine-cytidine kinase and cytidine deaminase is a standard route, although no fetched record tests cytidine in CAD deficiency: the shortlist's E0 grade is correct and the rationale remains inferred.

### 5.2 What would falsify them

- Cytidine does not restore proliferation of CAD-knockout cells in uridine-free medium at concentrations up to 10 times the uridine dose that does work.
- Cytidine restores proliferation only in cells with intact cytidine deaminase, which would make the bypass genotype-dependent and would need a deaminase-competence check in any patient cell used.
- Uracil does not restore proliferation at any tolerated concentration, which is the predicted outcome from S05 and would close the arm.

### 5.3 Model, medium and design

Model: the published CAD-knockout U2OS line (S01), plus patient fibroblasts and, if available, the published patient iPSC line BCHNCi001-A (S53).
Medium: the exact uridine-withdrawal system of S01, which uses dialysed serum prepared as quoted in section 2.2 and 30 micromolar uridine as the permissive condition (S01).
The assay is a uridine-withdrawal rescue: wash out uridine, add the test compound, follow proliferation against the 30 micromolar uridine positive control and the no-addition negative control.

Concentrations: uridine at 30 micromolar as the anchored positive control (S01); cytidine and uracil at 3, 10, 30, 100 and 300 micromolar, that is a half-log ladder bracketing the effective uridine concentration by one log in each direction.
The ladder spacing is a design choice; only the 30 micromolar anchor is from a source (S01).
Time points: 24, 48, 72 and 96 hours, since the rescued doubling time is about one day (S01), so four days gives roughly four doublings and a clear separation.

Readouts: proliferation or confluence as primary (S01); UTP, CTP and UDP-GlcNAc pools by LC-MS as the mechanistic secondary (S54); transferrin or cellular glycoprotein glycoforms, because the original CAD description linked the defect to nucleotide sugars, "precursors for glycoprotein synthesis" (S01).

### 5.4 Go and no-go

Go if cytidine restores at least 70 percent of the uridine-rescued growth rate in at least 3 independent clones or lines, with a dose-response, and raises the UTP pool.
The 70 percent threshold is a design choice and is not taken from a source; it is set from the observation that the uridine control restores growth to approximately the wild-type rate (S01), so a partial bypass worth pursuing should recover most of that span.
No-go for uracil unless it rescues growth, which S05 predicts it will not.

### 5.5 Limits

Pyrimidine supplementation in a proliferation assay is a growth test, and growth rescue is not by itself glycosylation rescue; the nucleotide-sugar and glycoform readouts are what connect the two.
Human dose statements are out of scope here: uridine, uridine triacetate and related agents are used clinically in CAD deficiency per the cited reports (S02, S03), and this package does not state that cytidine is safe or effective in any person.

## 6. SLC39A8 with efavirenz

### 6.1 Hypothesis, and why safety comes first

Hypothesis: efavirenz potentiates residual SLC39A8 transporter function in cells carrying hypomorphic SLC39A8 variants, raising intracellular manganese and restoring manganese-dependent galactosylation.

The source is a single 2025 study.
It shows direct potentiation in cells: "EFV (20 uM) increased the apparent maximal uptake rate (Vmax) while slightly reducing Cd affinity (Km)" (S22), and "EFV increased the function of each disease-relevant variant" (S22).
The same study is explicit that cadmium was the assay surrogate: "We selected cadmium (Cd) as a surrogate for Mn uptake because this metal is a substrate for SLC39A8" (S22).

That is the safety problem, and the shortlist flags it.
A potentiator of this transporter potentiates cadmium uptake as well as manganese uptake, so the first experiment is the cadmium experiment, not the glycosylation experiment.
A potentiator also requires residual transporter protein, so it cannot help a complete loss-of-function genotype; this is inference, not a cited result.

### 6.2 What would falsify it, and the kill criterion

- Efavirenz does not raise intracellular manganese (by ICP-MS, S21, or MESMER, S19) in cells expressing the patient's variant.
- It raises manganese only at concentrations above the human exposure range (section 6.4), which would make it pharmacologically irrelevant.
- The cadmium-to-manganese uptake ratio does not improve relative to raising extracellular manganese alone, which is the decisive comparison: if the simple intervention (more manganese) achieves the same glycosylation gain with less cadmium, the potentiator has no advantage.
- A pre-specified kill criterion: if efavirenz raises cadmium uptake proportionally more than manganese uptake at every tested concentration, the arm stops.

### 6.3 Models

ZIP8 knockout HeLa with re-expression of the variants, following the published system that compared G38R, C113S, G204C and S335T (S21), and the inducible HEK293-T-REx SLC39A8 line used for the potentiation work (S22).
Patient fibroblasts where available; SLC39A8-CDG patients have blood manganese below the detection limit and a type II transferrin pattern (S38).

### 6.4 Concentrations and the human exposure anchor

Cell concentrations: 1, 3, 10, 20 and 30 micromolar efavirenz, 24 hours, matching the published formats of 10 micromolar in the chronic-treatment setting and 20 micromolar in the uptake and monolayer experiments (S22).

Human exposure, reported as the study reported it and not as a safety statement: plasma efavirenz concentrations in 130 treated patients "ranged from 125 to 15230 microg/l (median 2188)", and "CNS toxicity was approximately three times more frequent in patients with high efavirenz levels (> 4000 microg/l)" (S23).
With the PubChem molecular weight of 315.67 g/mol for efavirenz (S57), 4000 micrograms per litre is about 12.7 micromolar and the median of 2188 micrograms per litre is about 6.9 micromolar; these two conversions are arithmetic performed here, not quotations.
This matters directly: the 20 micromolar concentration at which potentiation was demonstrated (S22) sits above the plasma concentration associated with more frequent CNS toxicity in that cohort (S23).

Cytotoxicity ceilings from the literature: in human hepatic cells, efavirenz at "10, 25 and 50 microM" reduced proliferation and viability in a concentration-dependent manner (S25); in primary rat cortical neurons efavirenz "consistently reduced viability (at 50 uM) and induced dendritic simplification (at 20 uM)", and "20 uM efavirenz decreased excitability in ex vivo slice culture whereas 2 uM had no effect" (S24).
The ceiling for this package is therefore 30 micromolar in non-neuronal cells, with viability and mitochondrial membrane potential measured at every concentration, and any neuronal model capped at 10 micromolar with excitability monitored.

### 6.5 Readouts, in order

1. Cadmium uptake and intracellular cadmium at every efavirenz concentration, by ICP-MS, with 1 micromolar CdCl2 as the published exposure (S21).
2. Intracellular manganese by ICP-MS after 100 micromolar MnCl2, the published condition that separated knockout from parental HeLa (S21), and non-lethal MESMER for time courses (S19).
3. Only if the manganese gain exceeds the cadmium gain: glycosylation readouts, meaning LAMP2 or TGN46 glycoforms (S14), transferrin-type glycoprotein isoforms and a galactosylation-sensitive lectin panel.
4. Viability, mitochondrial membrane potential and oxidative stress in parallel, because those are the documented efavirenz liabilities (S25).

### 6.6 Go and no-go

Go only if, in at least 3 independent variant-expressing clones, efavirenz at or below 10 micromolar raises intracellular manganese by at least 50 percent with a cadmium increase no larger in relative terms, and improves a glycosylation readout, with no viability loss beyond 20 percent.
No-go if the effective concentration exceeds the human plasma range implied by S23, or if cadmium rises proportionally more than manganese.

### 6.7 Interpretation limits

A single paper supports the whole arm (S22), and the shortlist's own note says no SLC39A8-CDG patient-cell test is described there.
Manganese itself is the established therapy for SLC39A8-CDG: two patients were treated with "15 and 20 mg MnSO4/kg bodyweight per day" and all measured enzyme dysfunctions resolved, with the authors adding that "Close therapy monitoring by glycosylation assays and blood manganese measurements is necessary to prevent manganese toxicity" (S39).
Any potentiator therefore competes against an existing, cheaper intervention, and must be judged on the cadmium question.

## 7. The control pairs

Controls are what make the test pairs interpretable, so each one is specified with its anchored condition.

MPI with mannose, positive control.
Mannose is the established therapy of MPI-CDG (S32), and 1 mM mannose raised GDP-mannose in MPI-deficient fibroblasts "from 4.6 pmol/10(6) cells to 24.6 pmol/10(6) cells" (S27).
Condition: 1 mM mannose, 24 to 72 hours, dialysed serum.
Ceiling: in Mpi-null mouse fibroblasts mannose caused a concentration- and time-dependent accumulation of Man-6-P and "ATP decreased by more than 70% after 24 h" (S29), so a viability and ATP measurement runs alongside.

PMM2 with mannose, nominal negative control, and the most important caveat in this package.
The run plan treats this pair as the negative control, and in patients that is defensible: intravenous mannose at 0.8 g/kg/day for 5 months produced no biochemical or clinical improvement (S30).
At the cell level it is not defensible.
Adding 1 mM mannose "increased the GDP-Man level in PMM-deficient cells to approximately 15.5 pmol/10(6) cells" from 2.3 to 2.7 pmol per million cells (S27), and mannose corrects N-glycosylation in CDG type I fibroblasts (S26).
A long-term retrospective of 20 PMM2-CDG patients on 1 to 2 g mannose/kg/day further reports that "After a mean time period of more than 1 year the majority of patients showed significant improvements in protein glycosylation" (S31).
Recommendation: do not use PMM2 plus mannose as the in-cell negative control.
Use instead a nutrient-gene mismatch with no mechanistic route, for example fucose on a PMM2 or GFPT1 line, and keep PMM2 plus mannose as an interpretive reference with its discordance documented.
A useful nuance for dose selection: 500 micromolar mannose "did not increase Man-6-P pools in human fibroblasts from controls or from patients" (S28), so 1 mM is the anchored concentration, not 0.5 mM.

PGM1 with galactose.
Galactose restored glycosylation in patient fibroblasts (S33); oral dosing escalated 0.5, 1.0 and 1.5 g/kg/day over 18 weeks with a maximum of 50 g/day (S34); the plasma galactose peak after a dose "reached a maximum of 0.7 mM at 50 minutes" (S33).
Cell condition: 1 to 2 mM galactose, 24 to 72 hours, which brackets both the measured plasma peak (S33) and the steady-state serum level at 1 g/kg/day (S12).

CAD with uridine: 30 micromolar in dialysed-serum medium (S01), as in section 5.

SLC35A2 with galactose: 2 mM in low-glucose, dialysed-serum medium (S12); ten patients received escalating oral doses up to 1.5 g/kg/day for 18 weeks (S35).
Include a glycosphingolipid readout, since that is where the defect showed (S12).

SLC35C1 with fucose: 0.1 to 10 mM in patient fibroblasts (S36), 10 mM for 5 days increased fucosylated structures (S36), 5 mM raised intracellular GDP-fucose (S36), and a knockout cell model with variant re-expression exists (S37).

SLC39A8 with manganese: 1 to 2.5 micromolar MnCl2 for 24 hours is the anchored Golgi-rescue condition from TMEM165 work (S14), 100 nanomolar was sufficient in an earlier experiment (S15), and 100 micromolar is the ICP-MS uptake condition (S21).
Use the low micromolar range for rescue and the high condition only for uptake measurement; the difference between the two is the heart of `manganese_plan.md`.

## 8. The pilot that must run first

Before any confirmatory experiment, run a four-week pilot:

1. Serum qualification: one dialysed serum lot, manganese, zinc, iron and copper by ICP-MS, with the limit of quantification reported as in the precedent (S15).
2. Baseline phenotype: for every line, show the baseline deficit in the primary readout; drop any line that has none, with the GFPT1 myoblast precedent as the reason (S11).
3. Variance: three passages of three lines per genotype, each with three wells, to measure between-line and between-passage variance for the primary readout, replacing the assumed 20 percent coefficient of variation in section 2.4.
4. Tolerability: full concentration ladders with viability, osmolality and, for efavirenz, mitochondrial membrane potential, to fix each ceiling empirically.

Only then does the confirmatory run start, with the analysis plan frozen.

## 9. What this package cannot see

- It cannot see tissue context: fibroblasts, HEK and HeLa are not muscle, cartilage or neurons, and three of the four test pairs are diseases of muscle, bone or brain.
- It cannot see whole-organism pharmacology: uptake, first-pass metabolism, renal handling and the microbiome are all outside a dish.
- It cannot see allele-specific residual activity unless the lines are genotyped and the residual protein measured, which the efavirenz arm in particular requires.
- It cannot see combination effects, deliberately, since combinations are deferred to a second stage.
- It cannot convert any of this into a statement about human safety or benefit, and it does not try.

## 10. Where the shortlist grades were changed after reading

- CAD with uracil: the shortlist gives E3 from a single virology record (S04).
  After reading S04 and S05, this package treats uracil as a mechanistic control and not a candidate, because human uracil phosphoribosyltransferase activity could not be demonstrated (S05).
- GFPT1 with sialic acid and GNPNAT1 with sialic acid: kept as contrast arms only, since the sugar is downstream of the deficit; the shortlist already called the rationale inferred.
- PMM2 with mannose: re-classified from negative control to discordant reference, on S26, S27 and S31.
- SLC39A8 with efavirenz: kept, with the order of experiments reversed so that the cadmium question is answered first (S22).
- GNPNAT1 with GlcNAc: kept, but the first deliverable is the cell model, since none exists in the records read here (S50, S51, S52).
