# truth_v2: universe, libraries, external truth and adjacency baseline

Built on 19 Nov 2026 by the truth-builder agent.
This README gives aggregate counts only; gene-level labels live in `private_out/` and are handed to the coordinator.

## Products

| Stage | File | Content |
| --- | --- | --- |
| A | `shared/library_v2/gene_universe.csv` | 3395 genes (198 CDG, 2870 Human-GEM, 1153 inherited metabolic disorder genes) |
| A | `shared/library_v2/L_nutr.csv` | 1613 nutrient, cofactor and endogenous metabolite items |
| A | `shared/library_v2/L_drug.csv` | 11155 approved or clinical-stage small molecules (563 without a PubChem CID) |
| A | `shared/library_v2/LIBRARY_FROZEN.json` | counts, sources, dates, SHA-256 |
| B | `private_out/truth_v2_all.csv` | external truth, 1276 rows (for the coordinator to seal) |
| B | `private_out/rejected_candidates.csv` | 595 candidates that are not single compounds or failed a rule |
| B | `private_out/cdg_overlap.csv` | 26 candidate rows on 8 CDG genes, kept out of the truth |
| C | `shared/library_v2/baseline_adjacency.csv.gz` | 20844 gene-item pairs with score 1 (2932 genes, 1152 items) |

Rules: `LIBRARY_RULES.md` (Stage A, written before building, with four amendments made before any treatment source was read), `BASELINE_RULES.md` (Stage C).
Deviations: `DEVIATIONS.md`.
Hosts contacted: `network_hosts.md`.
Download manifests: `data_manifest.csv` (Stage A), `source_manifest.csv` (Stage B sources), `data_manifest_stage_c.csv` (UniProt table).

## Sources (Stage B)

1. Hoytema van Konijnenburg et al. 2021, Orphanet J Rare Dis 16:170 (PMID 33845862, PMC8042729, CC BY), JATS XML from NCBI E-utilities.
   Table 3 (193 therapy rows) was curated row by row by the truth builder (`work/tid2021_curation.csv`), and genes come from Table 2.
2. GeneReviews, 112 chapters on treatable inherited metabolic disorders, read from the NCBI Literature Archive bulk file (`gene_NBK1116.tar.gz`, retrieved 19 Nov 2026).
   The Bookshelf web pages answer with a reCAPTCHA and were not used.
   Five helper agents extracted rows offline under one brief (`work/GR_EXTRACTION_BRIEF.md`); the truth builder reviewed their flagged calls and applied 22 overrides (19 at review, 3 after the self-QA) and added one row after the self-QA (`work/review_overrides.csv`).
3. ChEMBL `drug_indication` (REST, max_phase_for_ind at least 3), linked to genes through the MONDO inborn-error-of-metabolism subtree; only approved, mechanism-matched indications became rows.
4. Open PMC reviews (priority 4) were not needed for the targets and were not used.

The 2012 and 2014 Treatable-ID papers were not used for cross-checks (time); this is logged in `DEVIATIONS.md`.

## Labelling rules (summary)

- `positive_strict`: Treatable-ID evidence level 1a to 3b, a GeneReviews quote that names a randomized, controlled or cohort study, or an approved ChEMBL indication.
- `positive_weak`: levels 4 and 5, case reports, expert management statements.
- `contraindicated`: explicit restriction or avoidance of one named substance because it worsens the disorder; generic cautions (QT drugs, anaesthesia) were removed.
- `symptomatic`: named compound not acting on the defect; `no_benefit`: the source says it was tried and did not help.
- A disorder with several causal genes gives the pair to each gene, unless the source restricts it.
- Interventions are mapped to the frozen libraries by exact name, ChEBI synonym, PubChem InChIKey (first 25 characters, then connectivity), and a short manual salt-to-parent table (`work/map_overrides.csv`); unmapped compounds keep `library = out_of_library`.
  Equivalence groups from `shared/library_v2/equivalence.csv` are recorded in `notes`.
- Pairs found in several sources are kept once (strongest label first, Treatable-ID before GeneReviews), with the other sources listed in `notes`.

## Aggregate counts of `truth_v2_all.csv`

| Label | Rows |
| --- | --- |
| positive_strict | 85 |
| positive_weak | 554 |
| contraindicated | 288 |
| symptomatic | 275 |
| no_benefit | 74 |

- Genes: 237 in total, 222 with at least one positive, 45 with a positive_strict pair.
- Positives by source: GeneReviews 408, Treatable-ID 2021 223, ChEMBL 8.
- Positives by mechanism class: product_replacement_or_bypass 179, other 148, cofactor_or_vitamin_responsive 104, substrate_reduction_or_blocking 95, detox_or_scavenger 80, transport_or_uptake_support 19, chaperone_or_stabilizer 14.
- Positives by library: L_nutr 403, L_drug 206, out_of_library 30.
- Contraindicated by library: L_drug 169, L_nutr 108, out_of_library 11.
- Covered (gene in universe and intervention in a library): 597 of 639 positives, 77 of 85 positive_strict, 275 of 288 contraindicated.
- Positive evidence levels: 5 (326), 4 (184), "4 to 5" (44), 2b (48), 2c (12), 1b (5), 3a (1), "1-3" from GeneReviews (11), approved ChEMBL indication (8).
- 161 distinct interventions among the positives.
- Caveat on weighting: 96 positive rows sit on mitochondrial-genome genes, because MELAS treatments are copied to every listed MT gene, and the Zellweger and hyperinsulinism chapters likewise spread pairs over 12 to 13 genes each.
  A gene-level split keeps these together, but per-pair metrics give such disorders more weight.

Five illustrative rows (from the public sources, no sealed information):

| gene | intervention | label | source |
| --- | --- | --- | --- |
| BTD | biotin | positive_strict | Treatable-ID 2021, level 2c |
| PAH | phenylalanine | contraindicated | GeneReviews NBK1504 |
| ATP7B | tetrathiomolybdate | positive_strict | Treatable-ID 2021, level 1b (out of library) |
| CYP27A1 | chenodeoxycholic acid | positive_strict | Treatable-ID 2021, level 3a |
| ARG1 | sodium phenylbutyrate | positive_strict | Treatable-ID 2021, level 2b (out of library) |

## Commands

```
bash truth_v2/run_all.sh          # rebuild Stage A into build/, Stage B into private_out/, Stage C into build/
python3 -I truth_v2/tests/test_library.py shared/library_v2
python3 -I truth_v2/tests/verify_quotes.py <repurposing root>      # every quote found in its cached source
python3 -I truth_v2/tests/test_truth_parts.py <repurposing root>
```

`run_all.sh` was tested from a clean copy (with `shared/`, `metabolic/data` and `cofactors/data` alongside): Stage A reproduced the three frozen files byte for byte, Stage B reproduced `truth_v2_all.csv` and `rejected_candidates.csv` byte for byte, and Stage C reproduced the published baseline.

## Environment

- Python 3.9.6 (macOS system interpreter), standard library only; no third-party package is used, so there is nothing to lock.
- No random step except the seeded QA sample (seed 20261119).
- Network only in the fetch scripts; every response is cached under `downloads/` or `cache/`.

## Limits

- GeneReviews rarely states evidence levels, so most GeneReviews positives are `positive_weak`; strict rows need an explicit trial or cohort statement in the quote.
- Mechanism class and the restriction of a treatment to subsets of genes are judgement calls; the self-QA (`SELF_QA.md`) measures how often a second reader disagrees.
- ChEMBL rows rely on MONDO for the gene link; the ChEMBL record itself names only the disease.
- Library gaps are kept: for example sodium phenylbutyrate, copper histidinate and several generic vitamin names are out of library.
