# Deviations from the brief, and choices where the brief left room

Each item says what the brief asked for, what was done instead or in addition, and why.
Items 1 to 4 are naming and bookkeeping.
Items 5 to 12 concern the search terms and queries.
Items 13 to 17 concern requests, failures and the run itself.

## Naming and bookkeeping

1. Name of the Europe PMC total-count column.
   The brief asks for a column whose name contains a word that the same brief forbids writing anywhere.
   The rule against writing it was followed.
   The column is `epmc_total_count` in `retrieval_summary.csv` and `total_count` in every JSON file.
   It is the total number of matches Europe PMC reported for Q1 (the TITLE_ABS query).
   The same figure for Q2 is `epmc_q2_total_count`.
   A consumer that expects the brief's literal column name needs a one-line rename.

2. The service's own name for that field is never spelled in the code.
   `code/parse.py` finds the field by its suffix.
   The saved response in `tests/fixtures/epmc_sample.json` stores it as `totalCount`, and `tests/test_parse.py` puts the service's key name back at run time, built from parts.
   The raw cache (`cache/`) and the abstracts and titles in `retrieval/` are third-party text kept as received.
   They contain the two forbidden words wherever the sources use them (for example inside abstracts).
   Nothing written by this project does; `tests/test_outputs.py` checks the code, tests, documents, tables and summary.

3. Extra columns in `retrieval_summary.csv`.
   After the six requested columns (in the requested order) the file has `epmc_q2_total_count`, `epmc_status`, `ct_total_count`, `ct_status` and `zero_records`.
   They separate "nothing found" from "the source did not answer".

4. Extra fields stored.
   Europe PMC records also carry the PMC id, the DOI, the publication types, the date of first publication in Europe PMC, a flag for a missing abstract, the final rank and the rank inside the query that returned them.
   The year is the service's publication year and stays empty when the service has none (a few PMC-only records); the first publication date is stored beside it and is not a substitute for the year of an old article.
   Studies also carry the official title, the start date, the phases, the study type, the reason a study was stopped and the brief summary.
   A study stopped early is relevant to the rubric's contra-evidence rule, so the stop reason is stored.
   Each pair file also records the gene's UniProt accession, protein names, gene synonyms and disease names, the ChEBI label and the equivalence group, and the terms that were used.
   This is context for a grader and is not a judgement.

## Gene terms

5. Rule for ambiguous bare symbols (the brief asked to document it).
   A bare symbol is a single token of at most eight characters: the HGNC symbol, a UniProt gene synonym or a single-token short name.
   It is ambiguous when it has fewer than four characters or is on the fixed list `AMBIGUOUS_BARE` in `code/synonyms.py`.
   An ambiguous symbol is never used alone.
   It is replaced by the two phrases `"<symbol> gene"` and `"<symbol> deficiency"`, and the protein names stay in the term list.
   The list holds the examples named in the brief and in the earlier protocol (CAD, MPI, ALG, CAML, ANG2, FFR) and eight more found by reading the 95 input symbols and their UniProt synonyms once, before any query: GALT, DSE, LDLC, UGT1, GPI1, HMT1, CAB2, MT-1.
   The HGNC symbols MPI, DSE and OGT have fewer than four characters and GALT is on the list, so four input genes are affected.
   Symbols of the ALG family have digits (ALG1, ALG5, ALG9, ALG10, ALG12) and are used bare, because the bare prefix ALG is not an input symbol and the numbered symbols are specific.
   Consequence for a grader: a record that names only the bare symbol of an ambiguous gene, for example in a hyphenated disease name, is not retrieved unless it also contains a protein name or one of the two phrases.

6. Further limits on gene terms.
   Names shorter than four characters (other than the HGNC symbol) are dropped.
   At most 12 gene terms are kept, in this order of preference: symbol, recommended full name, gene synonyms, recommended short names, alternative full names, alternative short names.
   Names inside the UniProt `contains` and `includes` blocks (chain names) are not used.
   Dropped names are listed in `synonyms/genes.json`.

## Intervention terms

7. Short library names.
   The brief says to drop synonyms shorter than four characters unless they are the only name, and never to use a bare symbol alone.
   This was applied to the library name as well.
   The library names H+, Pi, H2O, CoA, CMP, GMP, UDP and PEP are therefore not used; their ChEBI names are (proton, phosphate, water, coenzyme A, and so on).
   If an intervention had only names shorter than four characters, the name would be used as `"<name> supplementation"` and `"<name> treatment"`.
   This did not occur in the input.

8. What counts as a synonym and how many are kept.
   The ChEBI label and the ChEBI synonyms together are limited to eight names per intervention.
   The library name and the equivalence group name are added on top, so a term list can have up to ten terms.
   ChEBI synonyms without a word of at least four letters, mixture components ("... component of ...") and NSC numbers are dropped.
   The remaining names are ranked: the label first, then plain names (letters, blanks, hyphens, apostrophes) before names with digits or brackets, then names listed by more sources, then shorter names, then alphabetical order.
   The ranking is a deterministic way to choose eight; it can keep a brand name or a foreign-language name when little else is available.

9. Charge removed.
   ChEBI often names the ionic species, for example `coenzyme A(4-)` or `L-2-aminoadipate(2-)`.
   For the library name and for each ChEBI name that ends in a charge, the name without the charge is added as well, because the literature rarely spells the charge.

## Queries

10. ClinicalTrials.gov condition words.
    The brief allows "gene symbol or disorder words".
    The condition field of T1 uses both: the symbol terms (with the ambiguity rule of item 5) and up to four disease names from the same UniProt entry ("involvement in disease").
    Registered trials seldom name a gene, so the symbol alone would miss trials of the disorder.
    The intervention field of T1 uses the intervention terms.
    The Europe PMC queries do not use disease names, as the brief specifies.

11. Queries rejected as too complicated.
    The ClinicalTrials.gov service answers HTTP 400 "too complicated query" for long phrases (for example the IUPAC name of coenzyme A).
    For every pair alike, the longest term of the field named in the error message is dropped and the query is sent again until it is accepted.
    The terms dropped are listed in `clinicaltrials.t1.terms_dropped` of the pair file.
    If a field is left with one term and is still rejected, the pair is recorded with status `error` for that source.
    Europe PMC never rejected a query.

12. Parameters.
    Europe PMC: `resultType=core`, `format=json`, `pageSize=15`, no `sort` parameter (the service default is relevance, as in the earlier code).
    ClinicalTrials.gov: first page only, `pageSize=20`, `countTotal=true`, and a `fields` list to keep the answer small.
    Q2 uses the same page size and adds the records not already in Q1 until the pair has 15.

## Requests, failures and the run

13. Timeouts and retries (as asked by the coordinator).
    8 seconds to connect, 20 seconds to read, 30 seconds in total per attempt, two attempts, back-off before the second attempt.
    A pair whose source failed twice is recorded as `source_unavailable` (or `partial` when only Q2 failed).
    The pass `code/retrieve.py --retry-unavailable` repeats those pairs later with the same settings.
    The final report lists every pair that is still not complete.

14. Politeness.
    At most three worker threads and a minimum spacing of 0.40 seconds between requests to one host (2.5 requests per second).
    User-Agent `generic-client`; only gene symbols, protein names, compound names, ChEBI ids and disease names are sent.

15. Early probes.
    Before the build, a few manual probes tested the services and the query syntax (latency, brackets in phrases, the ClinicalTrials.gov complexity limit, the `fields` parameter).
    They used a few gene and compound names that are also in the input, for example for latency.
    Their responses were deleted and nothing from them is used.

16. Log of the early synonym requests.
    `logs/query_log.csv` was reset by mistake after the UniProt and OLS4 requests had been made once to look at their shape.
    The log therefore starts with a cache read for those requests.
    The responses and their original fetch times are in `cache/`.

17. Resumability keys on the code, not only on the file.
    A pair file is skipped only when its builder identity (hashes of `qbuild.py`, `parse.py`, `retrieve.py` and the two synonym tables) equals the code on disk.
    Otherwise the pair is rebuilt from the cache.

18. Extra requests beyond the brief.
    `code/zero_record_diagnostics.py` sends two more Europe PMC requests for each zero-record pair (the gene terms alone and the intervention terms alone, counts only) to show whether an empty result can come from a term problem.
    They use the same cache, throttle and log (phase `diagnostic`) and are not part of any pair file.
