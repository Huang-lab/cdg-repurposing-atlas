**DRAFT for human authors.**
**This is a design proposal, not a regulatory document, not a clinical protocol and not a treatment recommendation.**
It has not been reviewed by a statistician, an ethics committee, a regulator or patient representatives.

# Outline of a controlled responder study of D-galactose in SLC35A2-related disease

Authors: [AUTHOR NAMES - placeholder]

Affiliations: [AFFILIATIONS - placeholder]

Funding: [FUNDING - placeholder]

## 0. How numbers are used in this outline

Every number in this outline is either taken from a row of the SLC35A2 literature ledger, cited with the ledger's key such as [@52], or is an explicit design assumption labelled A1, A2 and so on.
Assumptions are listed in section 9 and must be replaced by the study team with justified values.
Registry information comes from the project's trial-check table and is marked as registry context.

## 1. Rationale from the evidence gaps

No study in the ledger provides a controlled efficacy estimate for galactose (C18).
The constitutional pilot was open-label, in 10 patients over 18 weeks, and its change in mean NPCRS from 28.7 to 24.6 is an uncontrolled change confounded by developmental maturation and co-treatment [@52].
The MOGHE pilot was postoperative, open-label and without placebo, and its seizure result was 3 of 6 ongoing-seizure cases with a reduction of at least 50% [@258].
The seven-year report showed heterogeneous outcomes in a selected cohort of 1 index patient plus 8 comparators [@280].
Unique patients across studies are not estimable, and no population response rate has been estimated (ledger receipt).
Normal transferrin cannot exclude disease, and spontaneous normalisation complicates treatment biomarkers (C02).
Constitutional and brain-confined disease require separate interpretation (C01).
A controlled design is therefore needed to separate a treatment effect from maturation, co-treatment, regression to the mean and surgical effect, and to find out whether some patients respond while others do not.

A registered phase 2 study of AVTX-801 against placebo in SLC35A2-CDG (NCT05402384) is listed as not yet recruiting, with an estimated enrolment of 10 and an estimated completion of 2028-03 (registry context).
Its design details beyond these fields are not in the ledger, and the study team should check its protocol before planning, to avoid duplication and to align endpoints (not in the ledger).

## 2. Objectives

Primary objective: to estimate, within patients, the effect of D-galactose against placebo on a pre-specified primary endpoint that is chosen separately for each disease context (section 5).

Secondary objectives:

- to identify individual responders with a pre-specified, blinded responder rule;
- to estimate effects on seizures, EEG, development, quality of life and a glycosylation biomarker as separate endpoints, never as one composite;
- to describe safety and tolerability across dose levels;
- to explore, without claiming validation, whether constitutional versus mosaic disease, variant class or residual protein modify the effect (C10).

## 3. Populations and strata

The study has two separate cohorts that are analysed separately and never pooled (C01).

**Cohort A, constitutional SLC35A2-CDG.**
Participants with a constitutional or blood-detectable mosaic SLC35A2 variant.
Diagnosis must not depend on abnormal transferrin, because transferrin can be normal in affected individuals [@273] [@293].

**Cohort B, brain-confined mosaic disease, including MOGHE.**
Participants with a brain somatic SLC35A2 variant, usually identified in resected tissue, with or without ongoing seizures after surgery.
In the MOGHE pilot all participants were postoperative and 6 of 12 were variant-positive [@258], so the study team must decide whether variant-negative MOGHE is eligible (see `OPEN_QUESTIONS.md`).

**Stratification factors within each cohort** (randomisation of sequence is stratified, analysis is descriptive by stratum):

- variant class, for example missense with retained protein versus truncating; missense lines retained protein in fibroblasts [@271], but no genotype-response rule is validated (C10);
- for Cohort A, constitutional versus blood-detectable mosaic;
- for Cohort B, seizure status at baseline (ongoing versus seizure-free after surgery) and time since surgery;
- age band, because maturation confounds change in children [@52] (band boundaries are assumption A1).

VAF is recorded but is not used as a predictor of brain burden from blood, because blood mosaicism must not be extrapolated to brain burden (C01), and the one within-person VAF association came from a single patient [@289].

## 4. Design options

The choice among the following designs depends on the endpoint and the cohort.
All designs are randomised, double-blind and placebo-controlled.

### 4.1 Randomised n-of-1 series (preferred for seizures in Cohort B and for symptomatic seizure endpoints in Cohort A)

Each participant receives several randomised pairs of active and placebo periods, with the order within each pair randomised.
Period length, washout and number of pairs are assumptions A2 to A4.
This design suits outcomes that can change and return within weeks, such as seizure frequency from diaries.
It yields an individual effect estimate for each participant and, through a pre-specified hierarchical model, a population estimate.
It is not suited to outcomes that change slowly or irreversibly, such as development.
Whether galactose effects reverse within a washout period is not in the ledger and is a key uncertainty (assumption A3).

### 4.2 Two-period crossover (option for biomarker and short-term clinical endpoints)

Participants are randomised to the sequence active then placebo, or placebo then active, with a washout between.
This design halves the sample size compared with a parallel design for a given within-patient variability, but it depends on the absence of carry-over (assumption A3).

### 4.3 Randomised withdrawal (option for participants already on galactose)

Participants who are already taking galactose under specialist care enter an open-label stabilisation phase, then are randomised to continue galactose or switch to placebo under blinding, with pre-specified rescue criteria.
The primary outcome is time to a pre-specified loss of response.
This design addresses the clinical question raised by long-term use, such as the seven-year index patient [@280], and avoids withholding a treatment from participants who appear to benefit.
Its weakness is that it enriches for apparent responders, so it does not estimate a population effect.

### 4.4 Parallel-group randomised design (option for developmental endpoints)

Developmental change over many months cannot be tested in crossover or n-of-1 designs, because development is cumulative.
A parallel-group comparison against placebo over a fixed period is the only design in this list that can test developmental outcomes, and it needs larger numbers (section 7).
The 18-week duration of the constitutional pilot [@52] and the six-month endpoint of the MOGHE pilot [@258] are the only durations in the ledger; a developmental endpoint likely needs longer (assumption A5).

## 5. Endpoints

Each endpoint is pre-specified, analysed separately and reported separately.
No composite of seizure, EEG and biomarker endpoints is used as a primary outcome, because the MOGHE composite of 9 of 12 was not a seizure response and does not validate a genotype biomarker (C06).

### 5.1 Seizures

- Measure: daily seizure diary by caregivers, with seizure types defined at baseline.
- Primary seizure metric: log-transformed seizure frequency per period, compared within participant.
- Secondary: proportion of periods or participants with a reduction of at least 50% against placebo; this threshold is the one reported in the MOGHE pilot [@258].
- The denominator is participants with ongoing seizures at baseline, as in the pilots, where the relevant denominators were 4 [@52] and 6 [@258] (C04, C05).
- Co-treatment with antiseizure medicines must be held stable during randomised periods where safe, because co-treatment changes confounded the constitutional pilot (C04).

### 5.2 EEG

- Measure: standardised EEG at the end of each period, read blinded to allocation, with pre-defined features.
- The MOGHE pilot reported EEG improvement in 2 of 5 without a control [@258].
- Increased neuronal firing is not a universal disease marker, because isogenic human neurons were hypoactive and asynchronous [@270] (C11), so EEG features must be pre-specified per patient phenotype rather than assumed to move in one direction.

### 5.3 Development and global clinical status

- Measure: NPCRS, the scale used in the constitutional pilot and the seven-year report [@52] [@280], plus an age-appropriate developmental instrument (choice not in the ledger).
- Analysis: only in a parallel-group comparison, or as a descriptive outcome in other designs.
- Rationale: an uncontrolled change in NPCRS cannot be separated from maturation [@52].

### 5.4 Quality of life

- Measure: a validated caregiver-reported quality-of-life instrument for children with severe neurological disease (instrument choice not in the ledger).
- Quality of life was not an extracted outcome in any ledger treatment study (not in the ledger), so this endpoint is exploratory.

### 5.5 Glycosylation biomarker

- Candidates: transferrin isoform profile and an N-glycan profile, both in blood, plus serum hydroxylated GM3 as an exploratory candidate [@271].
- Mosaicism caveat: in brain-confined disease, the five somatic cases in one study were positive in brain and negative in blood [@287], so a blood biomarker may not reflect the brain and must not be read as brain target engagement (C01).
- Normalisation caveat: transferrin can be normal at baseline [@273] and spontaneous normalisation complicates its use as a treatment marker (C02).
- No single biomarker is assumed to capture the defect, because GSL, N-glycan and O-glycan defects vary by tissue and model (C13).
- The biomarker is a secondary endpoint and a check of peripheral exposure, not a surrogate for clinical benefit.
- The constitutional pilot had glycomics data for 8 of 10 participants [@52], which suggests that complete biomarker sampling is not guaranteed and should be planned for (inference, not in the ledger).

## 6. Dose finding and safety monitoring

### 6.1 Dose

The ledger records the following galactose dosing:

- the constitutional pilot escalated through 0.5, 1.0 and 1.5 g/kg/day, each step lasting six weeks, with a maximum of 50 g/day [@52];
- the MOGHE pilot used up to 1.5 g/kg/day [@258];
- the seven-year report used up to 1.5 g/kg/day with a maximum of 50 g/day [@280].

Proposal: an open-label, within-participant dose-escalation run-in using the steps of the constitutional pilot [@52], with the maximum tolerated dose up to 1.5 g/kg/day and 50 g/day carried into the randomised phase.
Whether a lower dose is equally effective is unknown, and no dose-response data are in the ledger.
Placebo must match taste and texture (formulation not in the ledger).
Galactose in culture was used at an additional 2 mM [@271], a cell concentration that cannot be translated into an oral dose from the ledger.

### 6.2 Safety monitoring

The MOGHE pilot recorded two tolerability events [@258]; their nature, and adverse-event data from the other studies, are not in the ledger.
Proposal (not in the ledger; for clinical experts to define): baseline and periodic clinical review, gastrointestinal tolerability, growth, and laboratory monitoring chosen by the metabolic team; pre-specified stopping rules for each participant; an independent data and safety monitoring committee; and seizure-worsening rescue criteria in every period.
Add-on epalrestat or manganese is not part of the proposal, because cellular combinations did not consistently outperform galactose (C09).

## 7. Sample-size reasoning

The ledger contains no controlled effect size, no within-patient variability and no response rate (C18, ledger receipt).
All values below are therefore assumptions, and the numbers are illustrations of how the required sample size depends on them, not a justified sample size.

### 7.1 Within-patient comparison of a continuous endpoint (crossover or n-of-1 average)

Using the normal approximation n = ((z(0.975) + z(0.80)) x SD_diff / D)^2, with a two-sided alpha of 0.05 and power of 0.80 (assumption A6), the number of participants with complete data is:

| True difference D (points) | SD of within-patient difference 4 | SD 6 | SD 8 |
|---|---|---|---|
| 2 | 32 | 71 | 126 |
| 4.1 | 8 | 17 | 30 |
| 6 | 4 | 8 | 14 |

The value 4.1 is the arithmetic difference between the mean NPCRS of 28.7 and 24.6 in the uncontrolled constitutional pilot [@52].
It is shown only as a scenario and is not an estimate of the treatment effect, because that change includes maturation and co-treatment effects (C03).
The differences 2 and 6, and all standard deviations, are assumptions (A7, A8).
The normal approximation understates the required number at these small sizes, so a statistician must recompute with the t distribution and with the chosen design (assumption A6).
An allowance for dropout or incomplete periods (assumption A9, for example 20%) must be added.

### 7.2 Standardised effect sizes

For a paired comparison with the same alpha and power, a standardised within-patient effect of 0.5, 0.8, 1.0 or 1.5 needs about 32, 13, 8 or 4 participants with complete data under the normal approximation.
These effect sizes are assumptions (A10).

### 7.3 Feasibility check

The largest constitutional treatment study in the ledger had 10 participants [@52], the MOGHE pilot had 12 [@258], and the registered placebo-controlled study lists an estimated enrolment of 10 (registry context).
The ledger cannot give the number of eligible patients, because unique patients across studies are not estimable (ledger receipt).
Under the assumptions in 7.1, only a large true effect with low within-patient variability is detectable with about 10 to 12 participants per cohort, the sizes of the two pilots [@52] [@258].
For this reason the primary analysis is planned as a hierarchical n-of-1 analysis that reports individual effects with uncertainty, rather than relying only on a single population test.

## 8. Statistical analysis plan (outline)

- Analysis populations: all randomised participants who received at least one dose (primary); per-protocol (sensitivity).
- Cohorts A and B are analysed separately, never pooled (C01).
- Primary seizure analysis (n-of-1 series): a Bayesian hierarchical model of log seizure frequency with participant-level random treatment effects, period effects and a pre-specified weakly informative prior (assumption A11); outputs are the population mean effect, the between-participant variance of the effect and each participant's posterior probability of benefit.
- Responder definition: pre-specified before unblinding, for example a posterior probability of at least a pre-specified seizure reduction above a threshold (assumptions A12 and A13); the 50% seizure reduction threshold of the MOGHE pilot [@258] is one candidate reduction.
- Crossover analysis: a mixed model with treatment, period and sequence, with a pre-specified test of carry-over that does not drive the analysis choice.
- Parallel-group developmental analysis: analysis of covariance of change from baseline adjusted for baseline score and age band.
- Effect modification: treatment-by-stratum interactions for variant class, constitutional versus mosaic, and seizure status are reported as exploratory, with no claim of a validated genotype-response rule (C10).
- Biomarker analysis: change in each pre-specified biomarker within participant; repeated biomarker measures are modelled with participant random effects, because repeated measures in one person are not independent [@280].
- Multiplicity: one primary endpoint per cohort; secondary endpoints with a pre-specified hierarchical testing order or reported as estimates without testing.
- Missing data: multiple imputation under a missing-at-random assumption, with a tipping-point sensitivity analysis.
- Reporting: individual participant results are shown for every endpoint, so that heterogeneity (C07) is visible, and no pooled response rate is reported across cohorts.

## 9. Assumptions register

| ID | Assumption | Why it is needed | Ledger status |
|---|---|---|---|
| A1 | Age band boundaries | Stratify for maturation | Not in the ledger |
| A2 | Period length for n-of-1 and crossover | Enough time for seizure counts | Not in the ledger; pilots used 18 weeks [@52] and six months [@258] overall |
| A3 | Washout length and reversibility of effect | Validity of crossover and n-of-1 designs | Not in the ledger |
| A4 | Number of active and placebo pairs per participant | Precision of the individual effect | Not in the ledger |
| A5 | Duration of the parallel developmental comparison | Development is slow | Not in the ledger |
| A6 | Two-sided alpha 0.05, power 0.80, normal approximation | Conventional illustration | Not in the ledger |
| A7 | Target differences of 2 and 6 NPCRS points | Range of plausible effects | Not in the ledger; 4.1 is the uncontrolled pilot change [@52] |
| A8 | SD of within-patient difference of 4, 6 or 8 points | Drives sample size | Not in the ledger |
| A9 | Dropout allowance, for example 20% | Inflate sample size | Not in the ledger |
| A10 | Standardised effects 0.5 to 1.5 | Illustration | Not in the ledger |
| A11 | Prior for the hierarchical model | Bayesian analysis | Not in the ledger |
| A12 | Minimum clinically important seizure reduction | Responder rule | Not in the ledger; 50% used descriptively in [@258] |
| A13 | Posterior probability threshold for responder status | Responder rule | Not in the ledger |

## 10. Decisions for the study team

- Which cohort to run first, and whether Cohort B is feasible given that participants are postoperative and some are seizure-free.
- Whether to include variant-negative MOGHE.
- Which developmental and quality-of-life instruments to use.
- Which glycosylation biomarker and laboratory, and in which tissue.
- How to coordinate with the registered placebo-controlled study NCT05402384 (registry context).
- The safety laboratory panel and stopping rules, defined by metabolic and epilepsy specialists.
