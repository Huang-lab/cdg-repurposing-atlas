# Step 2: is manganese limiting, before any manganese supplementation

This plan answers one question and refuses to skip it: in a given patient cell line, is manganese actually limiting for Golgi glycosylation, or is it merely annotated as a cofactor of the enzyme that is deficient.
Source ids resolve in `sources.csv`, quotes in `claim_traceability.csv`.
Nothing here is a treatment recommendation, and no manganese dose is stated as safe for a person.

## 1. Why the question is not rhetorical

UniProt lists Mn2+ as a cofactor for many glycosyltransferases, and the cofactor sweep in the first program produced seven manganese pairs on that basis alone.
A listed cofactor is not a limiting one.
The literature shows both outcomes in the same disease family.

Manganese is limiting in some settings.
In TMEM165-deficient cells, the glycosylation defect results from a Golgi manganese homeostasis defect, and "Mn(2+) supplementation could restore a normal glycosylation" in yeast and mammalian cells (S17).
In SLC39A8-CDG, blood manganese is below the detection limit and the galactosyltransferase-dependent defect follows (S38), and high-dose manganese sulfate corrected the biochemistry in two patients (S39).

Manganese is not limiting in others, and the amount already present in the medium can decide the result.
In TMEM165 knockout HEK cells the observed defect "mainly depends on fetal bovine serum, particularly its manganese level" (S15), and in an earlier experiment "only 100nM Mn2+ supplementation could rescue the observed LAMP2 glycosylation defects" (S15).
A defect that disappears when the serum lot changes was never a manganese-independent defect, and an experiment that does not quantify serum manganese cannot tell the two apart.

Excess manganese actively harms the Golgi machinery.
TMEM165 itself "was degraded in lysosomes" when cells were exposed to high Mn2+ concentrations (S16), and the cis-Golgi protein GPP130 is degraded at 100 micromolar manganese in HeLa and in GABAergic cells (S18).
So the window between too little and too much can be narrow, and it must be measured rather than assumed.

## 2. The measurement plan

### 2.1 What to measure

1. Total cellular manganese, per patient line and per matched control line, in the same serum lot and passage window.
2. Medium manganese, in the exact serum lot used, before the experiment.
3. A Golgi-proximal manganese indicator, since total cellular manganese can be normal while the Golgi pool is not: GPP130 abundance and localisation, which responds to manganese in the low to mid micromolar range (S18), and TMEM165 abundance, which falls with manganese excess (S16).
4. The glycosylation phenotype in the same wells, so that the metal measurement and the phenotype come from one experiment: LAMP2 and TGN46 glycoforms (S14).

### 2.2 How to measure it

ICP-MS is the reference method.
It separated ZIP8 knockout from parental HeLa after exposure to 100 micromolar MnCl2 (S21), and it was the method used to quantify manganese in different serum lots, with a limit of quantification of 0.2 micrograms per litre and serum diluted 50-fold in 1.5 percent nitric acid (S15).

Two non-ICP-MS options, both published, allow time courses on small samples.
MESMER uses a manganese-selective ionophore and was validated against ICP-MS, with the advantage that it maintains cell viability and reduces the required material to 25 percent of the comparable lysis-based assay (S19).
The lysis-based cellular fura-2 manganese extraction assay (CFMEA) quantifies cellular manganese after MnCl2 exposure, with normalisation to double-stranded DNA (S20).

Recommended combination: ICP-MS for the definitive per-line baseline, MESMER (S19) for time courses and dose-response, GPP130 and TMEM165 western blots for the Golgi-proximal readout (S16, S18).

### 2.3 Controls

- Genotype controls: at least three patient lines and three matched control lines, analysis at the line level, as in section 2.4 of `validation_package.md`.
- Positive control for manganese responsiveness: a TMEM165 knockout line, where low micromolar manganese rescues glycosylation; the anchored conditions are 1 micromolar MnCl2 for 8 to 24 hours and 2.5 micromolar with or without 1 mM galactose for 24 hours (S14), and 5 micromolar for 72 hours in a manganese-poor serum (S15).
- Positive control for manganese excess: 100 micromolar manganese, which degrades GPP130 (S18), to show that the Golgi indicator responds in the expected direction in the hands running the assay.
- Negative control for the metal: an equimolar zinc or magnesium arm, to show that a response is manganese-specific and not a generic divalent-cation effect.
- Serum control: the same experiment in two serum lots with different measured manganese content, which is the direct replication of the observation that drove the TMEM165 reinterpretation (S15).

### 2.4 The toxicity ceiling

Three independent anchors bracket the ceiling for cultured cells.

- 100 micromolar manganese degrades the Golgi protein GPP130 in HeLa and AF-5 cells (S18), so 100 micromolar is already a perturbation of the compartment being studied.
- 500 micromolar manganese for 0 to 24 hours is the standard GPP130 degradation condition (S18), and 500 micromolar for 24 hours is an acute exposure in zebrafish larvae (S41).
- In a 14-day CHO batch culture, manganese was screened at 0.1, 0.25, 0.5 and 1.0 mM, and the conclusion was that "low concentrations of Fe3+ and Mn2+ promote cell proliferation" while the high concentrations of other metals inhibited growth (S45).

The ceiling adopted here for rescue experiments is 10 micromolar, an order of magnitude below the GPP130 degradation threshold (S18), with every experiment above 10 micromolar labelled an excess-exposure experiment and read as such.
The rescue range to test is 0.1, 0.5, 1, 2.5, 5 and 10 micromolar, anchored on the 100 nanomolar rescue (S15) at the low end and the 2.5 micromolar rescue condition (S14) in the middle.
Exposure: 8, 16, 24 hours (S14), extended to 72 hours where the serum is manganese-poor (S15).

## 3. The transporter axis, and what it changes

Manganese homeostasis in human cells is set by an axis of uptake, efflux and compartment pumps, and a patient line belongs somewhere on it before any supplementation is considered.

- SLC39A8 (ZIP8) is the uptake arm.
  Loss causes manganese deficiency and a type II CDG with impaired beta-1,4-galactosyltransferase (S38), treated with high-dose manganese under monitoring (S39).
- SLC39A14 (ZIP14) loads manganese into liver and other tissues; loss-of-function causes manganese overload with childhood-onset parkinsonism-dystonia, and "Chelation with disodium calcium edetate lowers blood manganese levels in patients and can lead to striking clinical improvement" (S41).
- SLC30A10 is the efflux arm; whole-body deficient mice "developed severe Mn excess and impaired systemic and biliary Mn excretion" (S42), and in patients blood manganese can be extraordinarily elevated, "up to 20 times normal" (S40).
- ATP2C1 (SPCA1) pumps manganese from the cytosol into the Golgi lumen; the human pump complements the yeast PMR1 manganese phenotypes, and "high affinity Mn2+ transport is a unique feature of the secretory pathway Ca2+-ATPases" (S44).
- TMEM165 regulates Golgi manganese; its loss causes a CDG rescued by manganese (S17), it is degraded by manganese excess (S16), and its abundance depends on SPCA1 function, since "A nearly complete loss of TMEM165 was observed in SPCA1-deficient Hap1 cells" (S43).

Consequence for the plan: a glycosylation defect that responds to manganese tells you where on this axis the cell sits, and the same supplement is corrective at one position and toxic at another.
Mn neurotoxicity is visible as T1 hyperintensity in the globus pallidus on MRI in all clinical forms (S40), which is why the clinical literature insists on monitoring (S39) and why no cell result in this package implies a human dose.

## 4. What counts as evidence that manganese is limiting

All four of the following must hold, pre-specified:

1. Baseline cellular manganese in patient lines is lower than in matched control lines in the same serum lot, measured by ICP-MS, with at least 3 lines per group and the line as the analysis unit.
2. The Golgi-proximal indicator agrees: GPP130 or TMEM165 abundance shifts in the direction expected for low Golgi manganese (S16, S18).
3. Supplementation at or below 10 micromolar, with the ladder in section 2.4, corrects the glycosylation readout with a dose-response, and the correction is not reproduced by an equimolar zinc or magnesium arm.
4. The effect survives a serum swap: it is present in both a manganese-poor and a manganese-replete serum lot, or, if it is present only in the manganese-poor lot, that fact is reported as the primary result, following S15.

If only criteria 3 and 4 hold while cellular manganese is normal, the honest conclusion is that manganese supplementation raises a Golgi pool that was not globally depleted, which is a different and weaker claim than "manganese is limiting".
If criterion 1 fails, the pair is recorded as "cofactor listed, not shown to be limiting", which is exactly the tier F label the shortlist assigns to seven such pairs.

## 5. What this plan cannot settle

- It cannot distinguish cytosolic from Golgi manganese by ICP-MS alone; the Golgi indicators are proxies, not compartment measurements.
- It cannot rule out that a manganese response is secondary to a change in another metal, which is why the zinc and magnesium arms and a full ICP-MS panel are part of the design.
- It cannot say anything about human dosing; the only human manganese doses quoted here are those reported in SLC39A8-CDG patients with the authors' own monitoring caveat (S39).
