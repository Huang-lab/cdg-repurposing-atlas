# Retrieval for the blinded literature check

This folder holds the retrieval step only.
For each of the 321 gene and intervention pairs in `inputs/pairs_blinded.csv` it collects, in the same way for every pair, the Europe PMC records and the ClinicalTrials.gov studies a grader needs.
Nothing here grades, ranks or comments on a pair.

## Layout

| Path | Content |
| --- | --- |
| `inputs/` | the inputs as given (pairs, ChEBI ids of the library names, equivalence groups) |
| `code/` | all code; `code/run_all.sh` rebuilds everything, `run_all.sh` in this folder calls it |
| `synonyms/genes.json`, `synonyms/interventions.json` | the term lists, with the names that were dropped and why |
| `retrieval/<pair_id>.json` | one file per pair: queries, total counts, records, studies |
| `retrieval_summary.csv` | one row per pair with the counts and the statuses |
| `cache/` | every HTTP response, by a hash of the request (raw, as received) |
| `logs/` | `query_log.csv` (every request attempt: time, pair, source, outcome, status, seconds) and the logs of the runs |
| `quality/` | the quality report, the zero-record list and its diagnostics, and the logs of the two re-runs; the web pages that the network re-run cached are not shipped, because the check deletes that cache and fetches the pages again each time |
| `tests/` | unit tests on saved responses and checks on the finished outputs |
| `DEVIATIONS.md` | every deviation from the brief and every choice the brief left open |

## Sources and queries

Public sources only.
Requests carry only gene symbols, protein names, disease names, compound names and ChEBI ids, with the User-Agent `generic-client`.

Synonyms
- Gene: UniProt REST, `gene_exact:<symbol>`, organism 9606, reviewed entries; the entry whose primary gene name is the symbol is used.
- Intervention: EBI OLS4, `ontologies/chebi/terms?obo_id=CHEBI:<number>`; the ChEBI id comes from `inputs/L_nutr_names.csv`.

Europe PMC (`https://www.ebi.ac.uk/europepmc/webservices/rest/search`, JSON, `resultType=core`, 15 records, relevance order)
- Q1: `TITLE_ABS:(<gene terms>) AND TITLE_ABS:(<intervention terms>)`.
- Q2: `(<gene terms>) AND (<intervention terms>)`, unfielded (it also searches the full text of open-access articles), run only when Q1 returned fewer than 15 records; it adds records not already in Q1 until the pair has 15.
- Each term is a quoted phrase and the terms of a group are joined with OR.

ClinicalTrials.gov (`https://clinicaltrials.gov/api/v2/studies`, 20 studies, first page)
- T1: `query.cond` = the gene symbol terms and up to four disease names from UniProt; `query.intr` = the intervention terms.

The exact query text of every pair is in its JSON file.
`code/qbuild.py` is the only place where query text is built, and every output file carries the hashes of the code and tables that produced it.

## Terms

Gene terms (details and the ambiguity rule in `DEVIATIONS.md`, items 5 and 6)
1. The HGNC symbol; when it is ambiguous (fewer than four characters, or on a fixed list) the two phrases `"<symbol> gene"` and `"<symbol> deficiency"` take its place.
2. The UniProt recommended name, gene synonyms, short names and alternative names, at most 12 terms in all.

Intervention terms (items 7 to 9)
1. The library name with HTML tags removed.
2. The equivalence group name, for the interventions that are in `inputs/equivalence.csv` (iron, manganese, D-galactose, D-glucose, L-fucose).
3. The ChEBI label and synonyms, at most eight names, without names shorter than four characters.
4. A bare symbol is never used alone; library names that are bare symbols (H+, Pi, H2O, CoA, CMP, GMP, UDP, PEP) are replaced by their ChEBI names.

## Output file

`retrieval/<pair_id>.json` has these parts.

| Key | Content |
| --- | --- |
| `pair_id`, `gene`, `intervention_id`, `intervention_name`, `library` | the input row |
| `builder` | hashes of `qbuild.py`, `parse.py`, `retrieve.py` and the two synonym tables |
| `gene_context`, `intervention_context` | UniProt accession, protein names, gene synonyms, disease names; ChEBI id, label, equivalence group |
| `terms` | the gene terms, intervention terms and condition terms that were used |
| `europepmc.status` | `ok`, `partial` (Q1 answered, Q2 did not), `source_unavailable` or `error` |
| `europepmc.q1`, `europepmc.q2` | the exact query text, `total_count` (number of matches reported by the service), `n_returned`, HTTP status, cache key; Q2 has status `not_run` when Q1 filled the page |
| `europepmc.records` | up to 15 records: `rank`, `returned_by` (Q1 or Q2), `source`, `id`, `pmid`, `pmcid`, `doi`, `year`, `first_publication_date`, `journal`, `title`, `abstract` (plain text), `has_abstract`, `pub_types` |
| `clinicaltrials.status`, `clinicaltrials.t1` | the request parameters that were finally sent, `total_count`, `terms_dropped` (see `DEVIATIONS.md`, item 11) |
| `clinicaltrials.studies` | up to 20 studies: `nct_id`, `title`, `official_title`, `overall_status`, `why_stopped`, `start_date`, `conditions`, `interventions` (type and name), `has_results`, `phases`, `study_type`, `brief_summary` |

A status other than `ok` means the source did not give a usable answer.
It does not mean that nothing exists.
Such a pair is not a zero-record pair.

## Run, resume, rebuild

```
./run_all.sh                 # whole chain; needs uv and network access only for requests not yet cached
.venv/bin/python -I code/retrieve.py --pairs Q0001,Q0002    # chosen pairs
.venv/bin/python -I code/retrieve.py --retry-unavailable    # redo pairs whose source did not answer
```

The environment is `uv venv .venv` inside this folder (packages: requests, pytest, ruff; `ruff.toml` holds the lint settings).
At most three worker threads; at most 2.5 requests per second per host; 20 seconds read timeout; one retry; HTTP 429 and 5xx are backed off and never cached.
A pair whose output file was written by the same code and tables is skipped.
All retrieved content is parsed as data and never executed or followed.

## Tests and checks

`.venv/bin/python -I -m pytest -q tests` runs
- synonym tests (`tests/test_synonyms.py`) on saved UniProt and OLS4 responses and on the built tables,
- query-string tests (`tests/test_qbuild.py`),
- parsing tests on saved Europe PMC and ClinicalTrials.gov responses (`tests/test_parse.py`),
- tests of the HTTP client (`tests/test_httpcache.py`),
- checks on the finished outputs (`tests/test_outputs.py`): every pair has an output file, one builder identity, stored queries reproduced from the term lists, structure, summary table, no forbidden word or dash in authored files.

`code/quality_checks.py` re-runs 10 random pairs from the cache and from the network, checks the builder identity, and lists the zero-record pairs (`quality/`).

## Results of this run

Retrieved
- All 321 pairs have an output file; both sources answered for every pair (Europe PMC 321 of 321, ClinicalTrials.gov 321 of 321).
- Synonyms: all 95 genes matched exactly one reviewed human UniProt entry by primary gene name; all 122 interventions have a ChEBI entry in OLS4.
- Europe PMC: 3,628 records in total (mean 11.3 per pair); 215 pairs have the full 15; 41 pairs have none.
  Q1 (title and abstract) returned records for 90 pairs and 438 records in all.
  Q2 was run for 308 pairs and supplied the other 3,190 records; for 13 pairs Q1 had already filled the page.
- ClinicalTrials.gov: 13 studies for 8 pairs; 313 pairs have no study.

Failures and how they were handled
- Europe PMC was slow (median 5 seconds, 90th percentile 12 seconds, longest answer 18 seconds).
  Six attempts timed out at 20 seconds; four of those requests succeeded on the one retry.
  One request (Q2 of Q0063) failed twice, so that pair was `partial`; the later pass `--retry-unavailable` completed it.
  No pair is unavailable at the end.
- ClinicalTrials.gov answered HTTP 400 "too complicated query" 32 times for 31 pairs (long phrases); the longest term was dropped and the query repeated, and all 31 pairs ended with status `ok` (`DEVIATIONS.md`, item 11).
- Nothing was left unreached.
- The main pass took about 20 minutes with three threads.

Quality checks (`quality/quality_report.md`)
- One builder identity across all 321 files, equal to the code on disk; the stored query texts are reproduced exactly from the stored term lists.
- Ten random pairs (seed 20261120) re-run from the cache and from the network: identical records, query texts, statuses and total counts.
- 41 pairs have zero Europe PMC records and zero studies (`quality/zero_record_pairs.csv`).
  `code/zero_record_diagnostics.py` searched the gene terms alone and the intervention terms alone for these pairs (`quality/zero_record_diagnostics.csv`).
  The gene terms alone match something for all 41.
  The intervention terms alone match nothing for 7 (Q0076, Q0145, Q0174, Q0189, Q0203, Q0260, Q0298); for the other 34 both groups match on their own but never together.

## Notes for graders

These points apply to every pair alike.

Reading a pair file
- The records are the top 15 by relevance (Q1 first, then Q2).
  `total_count` says how many more matches exist; it is never evidence.
- A claim counts only when it is visible in a stored title, abstract or trial record (the rubric).
  Records with `has_abstract: false` can only be read by title.
- `returned_by: Q2` means the record came from the unfielded query, which also searches full text.
  The abstract of such a record may not show the match.
- Zero records means nothing was found in these two sources with these terms.
  It does not mean that nothing exists.
- Status `partial`, `source_unavailable` or `error` means a source did not give a usable answer; such a pair is not a zero-record pair.

Gene symbols that need care
- DSE (Q0022), GALT (Q0240), MPI (Q0193) and OGT (Q0199) are ambiguous symbols.
  They were searched as `"<symbol> gene"` and `"<symbol> deficiency"` plus their protein names, never as the bare symbol.
  A record that names only the bare symbol is not retrieved.
- Some genes also have an ambiguous synonym that was combined in the same way: ALG1 (HMT1, MT-1), COG2 (LDLC), PGAP3 (CAB2), PIGQ (GPI1), UGGT1 (UGT1).
- Europe PMC queries use gene names only, not disease names, as the brief specifies.
  A paper that discusses the disorder without naming the gene or its protein is not retrieved.
  The UniProt disease names of each gene are in `gene_context.uniprot_disorders` to help judge what the gene-specific disorder is.
- ClinicalTrials.gov condition words include those disease names, so a study of a broad or class-level disorder can appear.
  The rubric does not score class-level or phenotype-level evidence.

Intervention names that need care
- 51 pairs have a library name that is a bare symbol: H+ (24 pairs), UDP (12), H2O (4), CoA (4), Pi (2), GMP (2), PEP (2), CMP (1).
  Their ChEBI names are used instead (proton, uridine diphosphate, water, coenzyme A, phosphate, and so on).
  Very common words such as water, glucose, glycine or phosphate match many records in unrelated contexts; the rubric says such records are not relevant.
- Equivalence group names (iron, manganese, D-galactose, D-glucose, L-fucose) are added for members of a group, so records about the element or the sugar in general are included.
- Exotic lipid and peptide names usually match nothing; their ChEBI synonyms are included.
