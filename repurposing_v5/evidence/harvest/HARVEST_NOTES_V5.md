# Notes of the harvest (version 5, protocol section 8.1 and Amendment 2)

This step retrieves and caches records of ClinicalTrials.gov and PubMed for every gene and disease form, and nothing else.
It does not grade, extract interventions, rank or comment on any treatment.
A record is a pointer for the graders of a later step and never evidence in itself.
This work is for non-commercial research use only.

## Inputs and blindness

The gene universe is `repurposing_v3/shared/cdg_gene_universe_v2.csv`, columns gene, gene_name, aliases, previous_symbols, phenotypes, nosology_2024, categories and inheritance (198 genes).
The forms are the 209 rows of `repurposing_v3/shared/cdg_gene_rescue_map.csv`, columns gene, mechanism_label and inheritance only; the other columns are skipped when the file is read.
The names of the version 4 libraries `L_drug_approved_v4` and `L_nutr_clean_v4` (columns therapeutic_id and name only) are matched in the records after they are retrieved (Amendment 2); they take no part in what is retrieved.
No file of the lead folders of versions 3 and 4 and of the sealed label blocks was opened.
A query holds the gene symbol, the protein and gene name, the disease names and the generic treatment words, and nothing else; a test checks every query against all names of the two libraries.
Europe PMC is not used.

## Sources and query forms

PubMed is asked through esearch (JSON) and efetch (XML) at `eutils.ncbi.nlm.nih.gov`, ClinicalTrials.gov through `https://clinicaltrials.gov/api/v2/studies`.
The main PubMed query of a gene and form is the fixed template below, with every term a quoted phrase tagged `[tiab]`.

```
("<term 1>"[tiab] OR "<term 2>"[tiab] OR ...) AND (treatment[tiab] OR therapy[tiab] OR therapeutic[tiab] OR supplementation[tiab] OR rescue*[tiab] OR repurpos*[tiab] OR diet*[tiab] OR "drug therapy"[sh] OR "diet therapy"[sh])
```

The terms are the gene terms and the disease terms of the table of the gene and form (see `term_tables_v5.csv`).
The query is sorted by relevance and the first 150 hits are fetched, in chunks of 50.
Kept per gene and form are the first 40 hits by relevance, plus every hit among the 150 with the publication type Clinical Trial, Randomized Controlled Trial, Case Reports or Review or one of the narrower types of Clinical Trial that PubMed lists, at most 100 records in all.
PubMed leaves out a quoted phrase that no record contains, so the `note` column of `queries_v5.csv` says how many phrases of a query PubMed did not know (198 of the 209 PubMed queries have at least one).
ClinicalTrials.gov gets one request per gene and form with `query.cond` set to the disease terms and the gene symbol when it is unambiguous, all study types, the first page of 50 studies and `countTotal=true`.
An answer of HTTP 400 "too complicated" would be retried without the longest term; it happened for 7 queries in the first pass (see Failures) and for none in the final one.
Requests: at most 2.5 per second per host, at most 3 threads, the User-Agent `generic-client`, no key, no e-mail, no redirect followed, only the two hosts above.
Every response is cached by a hash of the request in the work folder outside the repository, so a rerun needs no network.
A request is attempted up to three times in all, with a pause between the attempts; HTTP 429, 5xx, a transient 400 of the E-utilities, a timeout and an unusable body are never cached.
HTTP 401 and 403 and a challenge page would be recorded as refused and never worked around; none occurred.
All answers were fetched on 30 Nov 2026.

## Term tables

Gene terms are the symbol, the official name (a trailing note in brackets removed), the previous symbols and the aliases (single tokens of at least 3 characters).
Disease terms are the form label ("PMM2-CDG", a suffix such as "(ar)" removed), the letter-coded legacy name of a CDG type ("CDG-Ia" from "Congenital disorder of glycosylation, type Ia"), the cleaned phenotype names of the gene, and the head of a coded name ("Spastic paraplegia 26" from "Spastic paraplegia 26, autosomal recessive").
Identifiers (OMIM, MONDO), class notes in brackets such as "(Disorders of ...)" and brackets around abbreviations are removed from the phenotype names.
The generic family names ("Congenital disorder of glycosylation", "Disorder of N-glycosylation") are never searched, and a disease name found in more than 2,000 PubMed records is too general to search alone (13 names, for example "colorectal cancer", "mental retardation", "Ehlers-Danlos syndrome").
For a form with an "(ad)" or "(ar)" suffix, a phenotype name that says recessive or "AR" is left out of the dominant form and the reverse; this gives different queries to the two forms of 2 of the 11 genes with two forms (STT3A and POGLUT1), and the other 9 genes have one query for both forms.
At most 12 gene terms and 12 disease terms are used.
The 209 units use 2.76 gene terms (2 to 6) and 2.88 disease terms (1 to 9) on average.

## The rule for ambiguous symbols

A bare token (symbol, previous symbol or alias) is ambiguous by measurement.
The first 50 PubMed records of `"<token>"[tiab]` in relevance order are read, and the token is ambiguous when fewer than 30 percent of them contain a word of the context lexicon of the gene (15 of 50 is exactly 30 percent and is not ambiguous).
The context lexicon holds the official name, its core without the generic tail and its distinctive words (at least 7 letters, not "subunit", "complex", "family" and the like), the disease names of the gene (label, letter-coded name, cleaned phenotype names, their heads, and the names without number, type or mode), the phrases "<symbol>-related", "<symbol> deficiency" and "<symbol>-CDG", and the generic words "congenital disorder of glycosylation", "disorder of glycosylation" and "CDG".
An ambiguous symbol is searched as "<symbol> gene" and "<symbol> deficiency" together with its protein name and disease names and never alone; an ambiguous alias or previous symbol is dropped, a token with no PubMed record is dropped, and a token that could not be measured counts as ambiguous.
No list of ambiguous symbols exists in the code, and a test checks that.
A narrower lexicon (official name and disease names only) called 130 of 198 symbols ambiguous, and the lexicon of the owner's candidates without the name words called 99, among them symbols that no other gene or word uses.
The name words were added after a test on the cached probes of the 198 symbols, and before the measure phase was run on the aliases and before the retrieval was started; nothing else of the rule was tuned afterwards.

Result: 32 of 198 symbols are called ambiguous (33 of 209 units, because SLC37A4 has two forms), and 166 are not.
Of 435 aliases, 281 have PubMed records and 167 of those are ambiguous, and 154 have none.
Of 95 previous symbols, 81 have records and 43 of those are ambiguous, and 14 have none.
Check against the nine symbols that the owner expected to be ambiguous (a check only): PIGS, PIGF, NPL, CAD, MPI and DSE are called ambiguous, and GLS (28 of 50 records contain a word of the context lexicon, mainly "glutaminase"), GALT (15 of 50, exactly 30 percent) and OGT (47 of 50 contain a word of the protein name) are not.
Check against seven symbols that the owner expected to be specific: ALDOB, GNPTG, NDST1, PIGA, PIGN and DHDDS are not flagged, and MOGS is flagged with 14 of 50.
The other 36 records of MOGS are about metal-organic gels and a gaming scale, so that call is right and the expectation is not.

The 32 symbols called ambiguous, with the author's reading of five titles of records without context each (not graded, and a title can mislead):

| symbol | records with context | records read | PubMed records of the symbol | reading of five titles |
| --- | --- | --- | --- | --- |
| C18orf32 | 0 | 5 | 5 | gene, context not in the catalog |
| NPL | 1 | 50 | 1415 | other sense |
| PIGS | 1 | 50 | 146389 | other sense (animals) |
| VPS51 | 1 | 32 | 32 | other sense (yeast and plant gene) |
| CAD | 2 | 50 | 65771 | other sense |
| LARGE1 | 2 | 50 | 60 | gene, context not in the catalog |
| MPI | 2 | 50 | 7758 | other sense |
| PIGF | 3 | 50 | 553 | other sense (placental growth factor) |
| SEC23A | 3 | 50 | 125 | gene, context not in the catalog |
| VPS53 | 3 | 50 | 51 | mixed |
| OSTC | 3 | 34 | 34 | other sense |
| TGDS | 6 | 50 | 77 | mixed |
| ATP6V1E1 | 6 | 47 | 47 | gene, context not in the catalog |
| SLC37A4 | 7 | 50 | 128 | gene, context not in the catalog |
| SLC9A7 | 3 | 20 | 20 | mixed |
| GFUS | 3 | 18 | 18 | other sense |
| DSE | 9 | 50 | 2291 | other sense |
| SLC35B2 | 6 | 33 | 33 | gene, context not in the catalog |
| B4GAT1 | 3 | 16 | 16 | gene, context not in the catalog |
| LFNG | 11 | 50 | 241 | gene, context not in the catalog |
| PIGG | 11 | 50 | 108 | mixed |
| PIGM | 11 | 50 | 101 | other sense (rice gene, receptor) |
| TRIP11 | 11 | 46 | 46 | gene, context not in the catalog |
| ALG5 | 12 | 50 | 66 | gene, context not in the catalog |
| ATP6V1A | 12 | 50 | 135 | gene, context not in the catalog |
| GOSR2 | 12 | 50 | 59 | gene, context not in the catalog |
| PRKCSH | 12 | 50 | 107 | gene, context not in the catalog |
| GALNT14 | 13 | 50 | 93 | gene, context not in the catalog |
| NANS | 13 | 50 | 213 | other sense (bacterial gene) |
| GANAB | 14 | 50 | 126 | gene, context not in the catalog |
| MOGS | 14 | 50 | 191 | other sense (metal-organic gels) |
| PIGU | 14 | 50 | 66 | mixed |

The 166 symbols not called ambiguous, as records with context out of records read:

```
A4GALT 28/50; ALDOB 42/50; ALG1 22/50; ALG10 11/30; ALG11 28/50; ALG12 32/50; ALG13 34/50; ALG14 13/37;
ALG2 15/50; ALG3 29/50; ALG6 33/50; ALG8 17/50; ALG9 23/50; ARV1 20/50; ATP6AP1 24/50; ATP6AP2 20/50;
ATP6V0A2 37/50; B3GALNT2 16/43; B3GALT6 30/50; B3GAT3 16/49; B3GLCT 22/32; B4GALNT1 22/50; B4GALT1 23/50; B4GALT5 21/50;
B4GALT7 31/50; BPNT2 3/5; C1GALT1C1 25/43; CAMLG 15/23; CANT1 33/50; CHST11 31/50; CHST14 40/50; CHST3 30/50;
CHST6 39/50; CHST8 10/22; CHSY1 29/50; COG1 29/50; COG2 21/43; COG3 19/40; COG4 28/50; COG5 36/50;
COG6 36/50; COG7 40/47; COG8 34/43; COLGALT1 15/32; CRPPA 8/17; CSGALNACT1 33/50; DDOST 21/50; DHDDS 41/50;
DHRSX 7/22; DOLK 23/45; DPAGT1 31/50; DPM1 40/50; DPM2 28/50; DPM3 29/49; EDEM3 32/50; EOGT 46/50;
EXT1 25/50; EXT2 27/50; EXTL3 21/50; FAM20B 16/43; FCSK 6/15; FKRP 40/50; FKTN 27/50; FUT8 38/50;
G6PC3 41/50; GALE 18/50; GALK1 29/50; GALM 30/50; GALNT12 13/38; GALNT2 18/50; GALNT3 27/50; GALT 15/50;
GET3 49/50; GET4 41/50; GFPT1 30/50; GLS 28/50; GMPPA 15/25; GMPPB 26/50; GNE 16/50; GNPNAT1 20/47;
GNPTAB 25/50; GNPTG 23/50; GOLGA2 15/50; GORAB 15/47; GPAA1 34/50; HS2ST1 24/38; HS6ST1 32/50; HS6ST2 29/50;
JAGN1 16/40; LYSET 20/23; MAGT1 43/50; MAN1B1 37/50; MAN2A2 12/24; MAN2B2 12/22; MAN2C1 16/25; MGAT2 17/50;
MPDU1 21/28; NDST1 28/50; NGLY1 44/50; NUS1 21/50; OGT 47/50; PAPSS2 30/50; PGAP1 30/50; PGAP2 34/50;
PGAP3 25/50; PGM1 39/50; PGM3 28/50; PIGA 26/50; PIGB 27/50; PIGC 17/50; PIGH 23/38; PIGK 16/37;
PIGL 34/50; PIGN 17/50; PIGO 29/50; PIGP 18/50; PIGQ 9/19; PIGT 25/50; PIGV 30/50; PIGW 27/41;
PIGY 13/25; PMM2 42/50; POFUT1 36/50; POGLUT1 36/50; POMGNT1 29/50; POMGNT2 8/24; POMK 11/28; POMT1 22/50;
POMT2 21/50; RFT1 15/50; RPN1 15/50; RXYLT1 4/6; SEC23B 25/50; SEC63 19/50; SLC10A7 15/27; SLC26A2 26/50;
SLC35A1 28/50; SLC35A2 24/50; SLC35A3 15/50; SLC35C1 18/50; SLC35D1 10/18; SLC39A8 18/50; SRD5A3 41/50; SSR3 26/46;
SSR4 34/50; ST3GAL3 34/50; ST3GAL5 27/50; STT3A 38/50; STT3B 33/50; STX5 18/42; TMEM165 36/50; TMEM260 6/16;
TMTC3 10/21; TRAPPC11 36/49; TRAPPC9 27/50; TREX1 33/50; TUSC3 38/50; UGDH 41/50; UGGT1 35/50; UGP2 31/50;
VMA12 9/11; VMA21 29/50; VMA22 5/8; VPS13B 16/50; XYLT1 36/50; XYLT2 33/50;
```

The cases that the rule gets wrong:

- By the reading above, 15 of the 32 calls are wrong because the symbol is used for the gene itself in a context that the catalog does not name (polycystic kidney or liver disease for ALG5, GANAB and PRKCSH, epilepsy for ATP6V1A and GOSR2, dystroglycan for LARGE1 and B4GAT1, glycogen storage disease for SLC37A4, cancer for GALNT14 and SEC23A, and so on); 12 are right and 5 are mixed.
- The cost is visible: all 8 units without any record have an ambiguous symbol, and 4 of those 8 are wrong calls (ALG5, ATP6V1E1, B4GAT1 and C18orf32).
- GLS, GALT and OGT are not flagged although the owner expected it: 28, 15 and 47 of their first 50 records contain a word of the protein name, although these symbols have other senses (global longitudinal strain, gut-associated lymphoid tissue and oral glucose tolerance are known ones; they were not measured here), so a bare search of them returns noise further down.
- A symbol with few records (C18orf32 has 5, B4GAT1 16, GFUS 18) is called on a handful of records.
- The lexicon cannot know a context that the catalog does not name, so a gene with phenotypes in another field is flagged by construction.
- Not done, because the protocol fixes the rule: a second pass for the wrong calls, for example with "<symbol> mutation" and "<symbol> variants" phrases.

## Names of drugs and nutrients in the retrieved records (Amendment 2)

The names of both libraries are matched in the title and abstract of every retrieved record, and for a trial also in its official title, brief summary and intervention names, by a whole-word match (`mentions_v5.py`).
A name is also matched without its salt form, without a leading L-, D- or DL-, and without a charge in brackets; names of fewer than 4 letters are not matched.
`harvest_mentions_v5.csv.gz` has one row per record and name found (4,312 rows, 2,284 of the 4,774 distinct records), with the library or libraries, the therapeutic identifiers, the number of mentions, whether the name is in the title and, for a trial, whether it is among the listed interventions.
A found name is a mention and not evidence: the match knows no context, no direction and no negation.

## What was retrieved

| source | status | queries |
| --- | --- | --- |
| PubMed | ok | 201 |
| PubMed | zero_hits | 8 |
| ClinicalTrials.gov | ok | 77 |
| ClinicalTrials.gov | zero_hits | 132 |

No query failed, was refused or ended in an error.
The index holds 6,244 rows: 5,655 PubMed rows (4,424 distinct PMIDs; 5,604 rows have an abstract) and 589 trial rows (350 distinct NCT identifiers; all have a brief summary).
Of the PubMed rows, 3,553 were kept for their rank only, 1,252 for rank and type, and 850 for their type only.
The year of a PubMed record runs from 1975 to 2027 (a record that is ahead of print can carry the next year).
17 units had more than 150 PubMed hits, so records beyond the first 150 were not fetched, and 2 units reached the cap of 100 records.
8 of the 209 units have no record at all, ALG5-CDG, ATP6V1E1-CDG, B4GAT1-CDG, C18ORF32-CDG, OSTC-CDG, TGDS-CDG, VPS51-CDG and VPS53-CDG, and every one of them has an ambiguous symbol.
Every unit with a symbol that was not called ambiguous has at least one PubMed record.
The median number of PubMed records kept is 23.5 for units with a specific symbol and 5 for units with an ambiguous symbol.
The cache holds 2,340 responses (2,125 of the E-utilities, 215 of ClinicalTrials.gov) and the work folder 569 MB in all.

## The committed files

- `queries_v5.csv`: one row per gene, form and source with the exact query text (`query.cond` for ClinicalTrials.gov), the total hit count, the status, the query identifier, the numbers returned and kept, and a note.
- `harvest_index_v5.csv.gz`: one row per gene, form and kept record with the identifier, year, journal, title, publication types, query identifier, the sha256 of the stored abstract text (empty when the record has none), the rank in the relevance list and why it was kept; there is no abstract text in it.
- `harvest_mentions_v5.csv.gz`: the library names found in each distinct record (see above).
- `harvest_summary_v5.csv`: one row per gene and form with the counts by source and status, the number of records, the ambiguity call of the symbol and the number of records that name a drug or a nutrient.
- `ambiguous_symbols_v5.csv` and `symbol_measurements_v5.csv`: the tokens that were called ambiguous, and the measurement of every token with what became of it in the queries.
- `term_tables_v5.csv`: every term of every gene and form with its origin and the reason for each term that was not used.
- Two forms of a gene that share a query have the same records and ranks in the index, and the records themselves are listed once per form.
- The abstract texts, the raw responses and one JSON file per gene and form stay in the work folder.

## Failures and defects found during the run

No source was unavailable, refused or returned an unusable answer in the final run.
14 requests were answered with HTTP 429 and succeeded after the pause; no request was refused.
One efetch of the measure phase was answered with a transient HTTP 400 of the E-utilities (a back-end timeout) and had been cached as if it were a final answer; the client now retries such an answer and never caches it, and the entry was removed.
In the first pass, the class note of the phenotype names of 6 COG genes ("(Disorders of ..., conserved oligomeric Golgi (COG) complex deficiency)") was not removed because it holds a bracket, so 7 queries of ClinicalTrials.gov were answered "too complicated" and retried without that term; the cleaning was fixed, the 6 names were counted again, no ambiguity call changed, and all units were rebuilt from the cache with 20 new requests.
A test found before the retrieval that the selection took the rank from the position in the list of records fetched, which would shift when a record is missing from the answer; it now takes the rank of the relevance list.
In the first pass the two forms of POFUT1 ended with their records in a different order, probably because both forms downloaded the same query at once and PubMed answered the two requests with slightly different orders; the client now makes one download per request, and the rebuilt tables give the same records and ranks to every pair of forms with one query.
A request that is missing from the cache in offline mode is now a failure (exit code 1) and is never taken as an empty answer.

## Deviations from the brief

1. The ambiguity measurement covers previous symbols and aliases as well as symbols (728 tokens), because a bare alias would break the rule for the symbol.
2. The context lexicon is wider than the official name and the disease names (see above), because the narrow lexicon flagged half of the symbols.
3. Phenotype names are cleaned, coded heads and letter-coded names are added, generic family names are excluded, and names found in more than 2,000 records are dropped; the brief gave no rule for the disease names.
4. Terms are quoted phrases tagged `[tiab]`; the brief tagged only the treatment words.
5. The narrower types of Clinical Trial are kept with the four named publication types.
6. A transient HTTP 400 of the E-utilities is retried and never cached, and the one deterministic error that is cached is the "too complicated" answer of ClinicalTrials.gov; the earlier code cached every 4xx answer.
7. A failed request is attempted three times and not twice, with a longer pause.
8. Extra committed files: `term_tables_v5.csv`, `symbol_measurements_v5.csv` and `harvest_mentions_v5.csv.gz`; the index has the extra columns rank and selected_by.
9. For a trial the "abstract" of the index is its brief summary, and its "journal" is the registry name.

## Catalog quirks for the owner

These are in the input files and were not changed; line numbers count the header as line 1.

- GLS: line 87 of `cdg_gene_universe_v2.csv` has the gene name "glutaminase" and the phenotype "Glucosidase 1 deficiency (Disorders of protein N-glycosylation)", and line 92 of `cdg_gene_rescue_map.csv` has the label "GLS (panel-only phenotype)".
  Glucosidase I is the enzyme of MOGS (universe line 111, rescue map line 117), so this phenotype looks like a mismatch; the harvest searches both names as they stand.
- PGM1: line 125 of the universe has the phenotype "Congenital disorder of deglycosylation 615273", which is the name and the MIM number of the NGLY1 disorder (universe line 116), next to its own "type It 614921".
  The PGM1 queries therefore also search the deglycosylation disorder.
- 54 genes have an empty phenotypes column in the universe, so their disease terms are the form label only: ALDOB (line 3), ALG5 (12), ARV1 (16), ATP6V1A (20), ATP6V1E1 (21), B4GALT5 (28), B4GAT1 (30), BPNT2 (31), C18orf32 (32), CANT1 (36), CHST11 (37), COLGALT1 (51), FAM20B (68), GALE (74), GALK1 (75), GALM (76), GALNT14 (78), GALT (81), GANAB (82), GET3 (83), GFUS (86), GNPNAT1 (91), GNPTAB (92), GNPTG (93), GOLGA2 (94), GOSR2 (96), HS2ST1 (98), HS6ST1 (99), HS6ST2 (100), JAGN1 (101), LYSET (104), MAN2C1 (109), NANS (114), NDST1 (115), NPL (117), PGAP1 (122), PIGC (129), PIGG (131), PIGQ (139), PIGY (145), PRKCSH (154), RPN1 (156), SEC63 (160), SLC35B2 (166), TGDS (180), TMEM260 (182), TMTC3 (183), TREX1 (186), TRIP11 (187), UGDH (189), UGP2 (191), VPS13B (195), VPS51 (196) and VPS53 (197).
- DHDDS: line 55 of the universe gives two MIM numbers (621567 and 613861) for "type 1bb", and 613861 is also the number of "Retinitis pigmentosa 59" in the same cell.
- Misspellings in phenotype names: "sydrome" (ALG14, line 9), "reated" (MAN2A2, line 107), and the five-digit number 21920 in "Cutis laxa, autosomal recessive, type IIA 21920" (ATP6V0A2, line 19).
- Labels without a disease name: lines 43, 60, 82, 92, 101, 167 and 201 of `cdg_gene_rescue_map.csv` (CHST8, DHRSX, GALNT12, GLS, GORAB, SEC23A, UGGT1, all "(panel-only phenotype)") and line 30 (B4GALT5, "(provisional)"); `nosology_2024` is False for these genes and for RPN1.
- The label of C18orf32 is written in capitals, "C18ORF32-CDG" (rescue map line 34), unlike the symbol.

## Rerun and tests

From the repository root, with the environment of `repurposing_v5/.venv` and the work folder in the environment variable `CDG_V5_WORK` (default `~/.cache/cdg_v5_work`):

```
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/harvest/harvest_v5.py --offline
repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/harvest/harvest_v5.py --phase retrieve --offline --force
repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_harvest.py
```

The first command answers every phase from the cache (no network), skips finished units and writes the committed tables, which come out byte for byte the same.
The second derives every unit again from the cache and fails when a request is missing from it.
Without `--offline` the first command asks the two services for what the cache lacks, and `--retry-unavailable` redoes the units whose source did not answer.
The raw responses and all abstract texts stay in the work folder (`harvest/cache`, `harvest/units`, `harvest/records_v5.jsonl.gz`) and are never committed.
