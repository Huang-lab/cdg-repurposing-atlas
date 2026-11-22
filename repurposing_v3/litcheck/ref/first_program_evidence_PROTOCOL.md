# Prior-art evidence check: protocol (frozen before any evidence search)

## 0. Status of this file

This file was written and hashed before any evidence query (ClinicalTrials.gov, Europe PMC, PubTator) was run.
The sha256 of this file and of the synonym tables is stored in `results/protocol_frozen.sha256`.
The only queries run before the freeze are listed in `results/query_log.csv` with phase `synonyms` (UniProt and EBI OLS lookups of gene aliases and disease names) and phase `syntax_probe` (query-syntax tests on the neutral truth-set negative PMM2-CDG plus acetazolamide, which is not one of the 33 pairs).
Any later change to the rubric or to the rules below must be written as a dated entry in `AMENDMENTS.md` and must not edit this file.

## 1. Question

For each of the 33 gene-intervention pairs in `shared/candidates_pass1.csv`, has the intervention been used, tested or argued in the gene-specific disorder, with what level of evidence, and is there evidence against it?
Four pairs are known positive controls (P03 CAD-uridine, P09 GFUS-fucose, P12 MPI-mannose, P13 PGM1-galactose).
The truth-set claims are not re-verified beyond the control check in section 8.

## 2. Evidence levels (strongest relevant evidence found for the pair, in the gene-specific disorder)

The gene-specific disorder is the disorder named by the gene and disease terms in `results/synonyms.json`.
For enzymes and transporters, work on the same gene or protein in a disease model counts as the same disorder.

- E5 established: standard of care, a guideline or consensus recommendation, an interventional clinical trial with reported results, or a patient cohort (at least 5 patients treated and followed with outcome reporting) in the disorder, reporting benefit.
- E4 patient reports: case reports or small series (fewer than 5 treated patients, or descriptive reports without systematic outcomes) using the intervention in the disorder, with any outcome (benefit, no benefit or harm). A registered interventional trial in the disorder without reported results also counts as E4 and is flagged as such.
- E3 preclinical: patient-derived cells or a disease model (cell line knock-out or knock-down, yeast, fly, worm, zebrafish or mouse) of that gene or disorder tested with the intervention.
- E2 mechanistic only: the intervention is shown to act on the same protein, pathway step or gene expression in general, without a disease model of that gene.
- E1 mention only: a review or hypothesis statement that proposes or discusses the intervention for that gene or disorder, without new data.
- E0 nothing found: no relevant record among the screened records and the trial searches.

Rules that keep the levels comparable:

- Class-level prior art (the same intervention used in other CDG genes) does not raise the level of a pair.
  It is recorded separately in `results/class_level_prior_art.csv` and cited in the caveats of the pair.
- Phenotype-level evidence in a genetically heterogeneous phenotype in which carriers of the gene are not identified (for example polycystic liver disease in general for PRKCSH) is not scored.
  It is described in the caveats.
- Benefit means that the authors report a clinical or biochemical improvement, even partial.
- A claim counts only if the record was fetched in this run and its title and abstract were read.
  Evidence that exists only in full text, and that the abstract does not reveal, is not detected.

## 3. Contra-evidence (recorded separately from the level)

- Strong contra: documented harm or failure of the intervention in patients with the disorder, a trial of the intervention in the disorder terminated for futility or safety, or a documented biochemical or mechanistic reason, stated in a fetched record, that the intervention cannot work or is expected to be toxic in the disorder (for example accumulation of a toxic metabolite).
- Weak contra: general safety concerns of the intervention that are not specific to the disorder, and theoretical concerns stated without disorder data.
  Weak contra is recorded with the prefix `weak:` and does not change the verdict.

## 4. Novelty verdict (derived from the level and the contra-evidence)

Applied in this order:

1. contradicted: at least one strong contra record and the best positive evidence is below E5.
2. established: E5, or E4 supported by at least two independent reports of benefit (different patients and different author groups), with no strong contra override.
3. partially_explored: best level E4 and not established.
4. preclinical_only: best level E3.
5. novel_untested: best level E0, E1 or E2 and no strong contra record.

The brief lists partially_explored as E3 to E4 and preclinical_only separately.
This protocol resolves the overlap by assigning E3-only pairs to preclinical_only and E4 pairs to partially_explored.
Where strong contra exists next to E5 evidence, the verdict stays established and the contra-evidence column carries the warning.

## 5. Synonyms

Gene aliases and disease names come from the rescue map (`mechanism_label`, `biochemical_defect`), UniProt (by accession) and EBI OLS4 (MONDO and Orphanet), plus curated common usage tagged `cur`.
The tables are `results/synonyms.json`, `results/synonyms_genes.csv` and `results/synonyms_interventions.csv`.
Every term tagged `rm`, `up` or `ols` was checked against the fetched source data by `code/01_build_synonyms.py` (it caught and corrected seven mis-tagged terms before the freeze).
Ambiguous bare symbols (CAD, MPI, CAML, ANG2, FFR) are never used alone.
Intervention terms come from the `search_terms` column of the input, expanded with common names and class members, and are keyed by `class_key` in `code/synonyms_spec.py`.
Disease-family terms for class-level queries are: congenital disorder of glycosylation, congenital disorders of glycosylation, CDG, glycosylation disorder, glycosylation disorders.

## 6. Searches (exact templates; every query is logged in `results/query_log.csv`)

Notation: `G` is the OR-join of all quoted gene terms and disease terms of the gene; `I` is the OR-join of all quoted intervention terms of the pair; `F` is the OR-join of the quoted disease-family terms; `Dz` is the OR-join of disease terms and the gene symbol (never an ambiguous symbol).

ClinicalTrials.gov API v2 (`https://clinicaltrials.gov/api/v2/studies`, pageSize 100, `countTotal=true`, follow `nextPageToken` up to 300 studies):

- T1 per pair: `query.cond=Dz`, `query.intr=I`.
- T2 per pair: `query.term=(G) AND (I)`.
- T3 per gene: `query.cond=Dz` (all registered studies of the disorder), then local matching of every study's intervention names, descriptions and titles against the intervention terms of each pair of that gene.
- T4 per intervention class: `query.cond=F`, `query.intr=I`.
- A study counts as matching a pair only after its record was read and judged to test the intervention (or a listed member of its class) in the gene-specific disorder.
  A study in other CDG genes or in the whole CDG family is class-level prior art, not a match.

Europe PMC REST (`https://www.ebi.ac.uk/europepmc/webservices/rest/search`, `format=json`, `resultType=core`, relevance sort):

- Q1 per pair: `TITLE_ABS:(G) AND TITLE_ABS:(I)`, pageSize 15.
- Q2 per pair (fill-up): `(G) AND (I)` unfielded (includes full text of open-access articles), run only when Q1 returned fewer than 15 records, to add records not yet screened until the pair has 15.
- Q3 per intervention class: `TITLE_ABS:(I) AND TITLE_ABS:(F)`, pageSize 15, for class-level prior art.
- At most 15 records per pair are screened.
  Hit counts are logged but never used as evidence.

PubTator 3 (`https://www.ncbi.nlm.nih.gov/research/pubtator3-api`): used only to confirm gene and chemical co-occurrence for the four controls and for any pair that has at least one relevant paper.
Entity identifiers come from the autocomplete endpoint (exact name match required); the query is `@GENE_<symbol> AND @CHEMICAL_<name>`.
PubTator counts are supportive context only and never enter the level or the verdict.

## 7. Reading and classification

The agent reads the title and abstract of every screened record (full abstract wherever the record could carry evidence) and writes one classification row per record and pair in `results/paper_classification.csv`.
A record is relevant when it links the intervention (or a listed member of its term set) to the gene-specific disorder or gene with data or an explicit argument, or reports contra-evidence for that link.
Records that mention only the gene or only the intervention are not relevant.
Each relevant record gets one level (E1 to E5) and optionally a contra grade.
The pair level is the maximum level among its relevant records.
Records without an abstract are classified by title only and flagged.
Class-level records (Q3, T4) are classified the same way for the question "was this intervention used in any CDG".

## 8. Control check

The verdict of P03, P09, P12 and P13 must be `established`.
The result is reported as obtained.
If a control fails, the rubric is not edited to rescue it; the failure is reported together with its cause, and any post-hoc re-analysis is labelled as such in `AMENDMENTS.md`.

## 9. Citation integrity

Every PMID and NCT identifier cited in `results/evidence_table.csv` must exist as raw JSON under `data/` and in the HTTP cache with status 200, and its stored title must be consistent with the classification file.
`code/verify_citations.py` checks this and its output is stored in `results/citation_check.txt`.

## 10. Politeness and privacy

Requests are cached by a hash of the request in `cache/`, limited to under 3 requests per second per host, sent with the User-Agent `generic-client`, and contain only gene symbols, disease names, compound names, accessions and identifiers.

## 11. Known limitations (declared in advance)

- Europe PMC abstracts and registered ClinicalTrials.gov studies only; no EU Clinical Trials Register, no ICTRP, no patents, no conference books unless indexed.
- Only the top 15 records per pair by relevance are read, so a relevant record ranked lower can be missed.
- Classification is done by an AI agent reading abstracts, not by a human curator, and the abstract can omit the key fact.
- Synonym lists can miss alternative names.
- A negative result (E0) means nothing was found in these sources, not that nothing exists.
