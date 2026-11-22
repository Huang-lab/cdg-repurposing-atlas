# Sources registry (inputs/sources)

This folder lists the papers, repositories, databases, datasets and guidance behind the atlas, the deck and the package.
`references.csv` is the registry, one row per source.
`checks.csv` is the record of the last link check.
`atlas/code/verify_references.py` repeats the check.
A source is listed because the program read or ran it, or because it explains something that the program read or ran.
One row (`txgnn_port_repo`) is a source that was checked and not used; its note says so.

## Files

| File | Content |
| --- | --- |
| `references.csv` | 99 rows: 28 methods and models with their code, 37 data resources, 4 sources of the 198-gene universe (two more genes, B4GALT5 and RPN1, come from 2026 primary literature that no panel or nosology lists), 28 public omics datasets with their publications, 2 papers behind known positives. |
| `checks.csv` | 266 checks of those rows, one per line: `ref_id`, `check`, `target`, `status`, `detail`, `checked_utc`. |

The other files of this folder belong to the literature layer (the papers and trials that are cited for leads, slides and methods) and to the gene identifiers.

| File | Content | Made by |
| --- | --- | --- |
| `literature_ids.csv` | Every identifier (PMID, DOI, preprint id, trial number) that the atlas or the deck shows, with the place that names it (column `source`) and the pair, truth entry, slide or lead that it belongs to | `atlas/code/collect_literature_ids.py` |
| `literature.csv` | One row per paper or trial (title, authors, year, journal, link, status of the check, notes), resolved through PubMed, Crossref, Europe PMC and ClinicalTrials.gov | `atlas/code/fetch_literature.py` |
| `LITERATURE_CHECK.md` | What was collected, how each identifier was checked, the audit of every link against its pair or claim, and the links that must not be shown as evidence | written with the two scripts |
| `literature_cautions.csv` | Hand-written notes on single papers (a paper that does not support the claim next to it, an erratum, a preprint with a published version, the kind of evidence a paper gives); the atlas and `REFERENCES.md` show them under the paper; a PubMed id named in a note is itself a checked paper of `literature.csv` | by hand |
| `pair_notes.csv` | Hand-written notes on a pair of the earlier shortlist (a paper that does not show what the pair's text says, a line that omits contrary reports, an evidence level that applies to a concept and not to the item; the column `evidence_cap` marks the last kind for the weighing of the Confidence tab); the atlas shows them on the lead cards and the Sources tab and `REFERENCES.md` under the pair | by hand |
| `reference_ledger_subset.csv` | The 65 entries of the first programme's numbered reference ledger that the truth-set tables cite, so that the identifier list can be rebuilt without the archive | the collector |
| `gene_id_check.csv` | For each of the 198 genes, the check of its HGNC, NCBI Gene, Ensembl and UniProt identifiers against the HGNC record and of its Mondo identifiers against the OLS4 service | `atlas/code/verify_gene_ids.py` |

`atlas/code/build_references.py` reads `references.csv`, `checks.csv`, `literature.csv`, `literature_ids.csv`, `literature_cautions.csv` and `pair_notes.csv` and writes the Sources tab data, the Sources slides, `cdg_sources.csv` and `REFERENCES.md`; it stops when they are inconsistent.
To refresh the literature layer after the atlas data changed (all three need a network and send only public identifiers with the client name `generic-client`; an identifier of the gene check that does not have the form `HGNC:digits` or `MONDO:` and seven digits is not sent; `fetch_literature.py` keeps its responses in `~/.cache/cdg_literature_cache` unless `--cache DIR` is given, with the same protection of the folder, and writes its table into a folder that must already exist):

```
python -I atlas/code/collect_literature_ids.py <package root> atlas/data/atlas.json atlas/inputs/sources/literature_ids.csv
python -I atlas/code/fetch_literature.py atlas/inputs/sources/literature_ids.csv atlas/inputs/sources/literature.csv
python -I atlas/code/verify_gene_ids.py atlas/data/atlas.json atlas/inputs/sources/gene_id_check.csv
```

## Columns of references.csv

| Column | Content |
| --- | --- |
| `ref_id` | Stable key in lower case with underscores; the atlas, the deck and the documents cite a source by it. |
| `group` | `method` (methods, models and their code), `data` (databases, standards and guidance), `genes` (sources of the gene universe), `omics` (public datasets and the papers that describe them), `known` (papers behind known positives). |
| `kind` | `article`, `preprint`, `proceedings`, `database`, `repository`, `software`, `dataset`, `guideline` or `web`. |
| `short` | The inline citation, for example `Huang et al. 2024, Nat Med`. |
| `authors` | Up to six names, then `et al.`; for a dataset the submitters or contributors. |
| `year` | The year of the volume for a paper, the year of submission or publication for a dataset; empty when the source has no natural year. |
| `title` | The title as the source gives it (an em dash is written as a plain dash). |
| `venue` | Journal with volume and pages, or the host of the record. |
| `doi`, `pmid` | Identifiers of the paper that the title names; they stay empty for datasets, which have no DOI of their own here. |
| `url` | The primary link, always https: the DOI link of a paper, the official page of a database, the repository of a program. |
| `version` | Exactly what the program used: a release, a tag (`tag v1.3.0`), a commit (`commit` and 40 hex digits), a file date, or empty when the package records none. |
| `license` | The license or the terms, only where they could be read from the source. |
| `used_for` | What the program did with the source, in one or two sentences; each statement is tied to a file of the package or of the archive. |
| `used_in` | Tags (below) that say which part of the work reads the source. |
| `note` | Caveats: a preprint, a blocked link, an earlier paper, a license text. |

Tags of `used_in`:

| Tag | Part of the work |
| --- | --- |
| `ranker` | The nutrient and cofactor ranker (UniProt, Rhea, ClinVar, AlphaFold, CTD, ChEBI, EFSA). |
| `maps` | Pathway maps and routes (Human-GEM, libSBML). |
| `truth` | The external truth and the two frozen libraries. |
| `d1`, `d2` | The two drug stacks without and with MATRIX. |
| `targets`, `matrix`, `accumulation`, `flux`, `l1000`, `orevid`, `reversal` | The other methods of the Other methods tab; `reversal` is the expression reversal of the NGLY1 transcriptome and the PMM2 proteome. |
| `txgnn` | TxGNN, which was discarded, and the graph resources around it. |
| `litcheck`, `validation` | The blinded literature check and the validation package. |
| `omics` | Public transcriptome and proteome datasets. |
| `genes` | The 198-gene universe and its identifiers. |
| `atlas` | Statements shown on atlas pages. |
| `slc35a2` | The SLC35A2 review (no row yet; its studies are listed in the literature layer). |
| `pmm2` | The PMM2 chaperone screen (`methods/pmm2_chaperone`: structures, docking, decoys). |
| `glm101` | The GLM101 proteome check (`methods/glm101_pass3`). |

## How the rows were made

Titles, authors, years and venues were copied from Crossref (DataCite for Zenodo), PubMed, GEO and PRIDE by a scratch script, so that nothing was typed from memory.
The hand-written parts are the keys, the statements in `used_for`, the versions, the licenses and the notes.
Each version is the one that the package documents name (the method READMEs, the protocol files, the data manifests and the network host lists).
Each license was read from the source: the truth builder README (Treatable-ID 2021), the GitHub repository record, the UniProt, ChEMBL, ChEBI, Orphadata, HGNC and Open Targets pages, the EFSA file, the PRIDE record, the Hugging Face page, and the header of the CTD bulk reports.
A database row names one paper.
For a resource that publishes update papers, the row names the newest one that Crossref listed on 21 Nov 2026.
For a resource without such papers (Orphanet, ClinicalTrials.gov, UniChem, the Drug Repurposing Hub) it names the canonical paper.
The exception is DGIdb, where the paper of major version 5 is used because the program used version 5.0.13.
An earlier or later paper of the same resource is named in the note with its DOI.
Where the data came from a repository without a paper (DRKG, the MATRIX score table), the row cites the repository or the dataset.

## What the check does

`checks.csv` has one row per check.
A row only gets the checks that its columns call for.

| Check | What it does |
| --- | --- |
| `doi` | Looks the DOI up at Crossref, then at DataCite. The title must be at least 85% similar to the registry title and the year within one year of the registry year. The family name of the first author must appear in the registry authors. |
| `pmid` | Looks the PMID up in PubMed (esummary). The title must be at least 85% similar, the year within one, and the DOI equal when PubMed lists one. |
| `url` | A DOI link is checked through the DOI Handle API, so that a publisher page which blocks scripts does not hide a good DOI. Every other link is fetched with GET and redirects are followed. |
| `repo` | A GitHub repository exists and its license equals the one in the registry; a Hugging Face dataset exists. |
| `version` | A tag (`tag v...`) or a commit (`commit` and 40 hex digits) named in the version column exists in the GitHub repository or the Hugging Face dataset. |
| `accession` | A GEO series or a PRIDE project exists and its title matches the registry title. |

Status values:

| Status | Meaning |
| --- | --- |
| `ok` | The check passed. |
| `warn` | A human has to look: a year that differs by more than one, a first author that is not in the registry authors, a license that differs from the one GitHub reports, or an answer that could not be read. |
| `fail` | The link or the identifier is wrong: a DOI or PMID without a record or with another title, HTTP 404 or 410, a name that does not resolve, a missing repository, tag or commit, a GEO or PRIDE accession with another title. |
| `blocked` | The site answers scripts with a gate: a 3xx answer without a Location header, or a 401, 403, 429 or 503 answer from a known gate or with a bot-challenge page. The observed code is written in the detail. |

A fail is never kept in the registry: the row is corrected or dropped.
A DOI that passed at Crossref is noted in the detail of a blocked link.

## Result of the run of 22 Nov 2026 (last check at 2026-11-22T15:49:44Z)

The registry has 99 rows and the run made 266 checks (66 DOI, 60 PMID, 99 link, 15 repository, 12 tag or commit and 14 accession checks).
263 are ok, 0 are warn, 0 are fail and 3 are blocked.
The run repeated the check after the Confidence work of 22 Nov 2026, which added a tag and a sentence to the rows of seven sources and two papers (PMIDs 34475469 and 31774912) to the literature table; the literature layer was fetched again on the same day (239 papers, all ok).
The three blocked rows are links that scripts cannot open from the machine of the run:

- `ctd`: ctdbase.org answers every scripted request with HTTP 302 and no Location header.
  The DOI check of the CTD paper passed.
  The terms of use are quoted from the header of the CTD bulk reports that the package keeps in `methods/cofactors_v2/data/ctd_terms`.
- `europe_pmc`: europepmc.org answers scripts with HTTP 403.
  The DOI check of the Europe PMC paper passed.
- `omim`: omim.org answers scripts with HTTP 403.
  The DOI check of the OMIM paper passed, and the OMIM numbers are as recorded in the gene universe.

These links are expected to open in a browser (CTD shows a human check on the first visit); only scripts are refused.
Two other hosts need a note: preprints.org answers scripts with HTTP 403 (the `orevid_preprint` row is checked through its DOI), and the ScienceOpen page behind the `matrix_platform` DOI shows a Cloudflare challenge (the Crossref record matches).

## Limits

An ok for a DOI link means that the DOI is registered and that the title and year match; it does not mean that the publisher page opens on every network or without a subscription.
A link that was alive on the check date can die later, so the check should be repeated before the registry is cited.
The check cannot judge the text of `used_for`; those statements were tied to files of the package or of the archive by hand.
Preprints are not peer reviewed (`mondo`, `orevid_preprint`, `biomni_repo` and the bioRxiv papers named in notes).
A license read from a source is the license of the data or code at the time of reading, and it is not legal advice.
CTD terms require citation of CTD, links to its data pages and notification of CTD before CTD-derived rows are published; no notification has been sent.

## Privacy

The verifier sends only public identifiers (DOIs, PMIDs, accession numbers, repository and dataset names) with the client string `generic-client`.
It uses no credentials and sends no personal or project detail.
It keeps to at most about two requests per second per host.

## How to repeat the check

```
python -I atlas/code/verify_references.py atlas/inputs/sources/references.csv atlas/inputs/sources/checks.csv
python -I atlas/code/verify_references.py atlas/inputs/sources/references.csv atlas/inputs/sources/checks.csv --only ctd,omim
python -I atlas/code/verify_references.py atlas/inputs/sources/references.csv atlas/inputs/sources/checks.csv --cache "$HOME/.cache/cdg-reference-checks"
```

The first line checks every row and rewrites `checks.csv`.
The second line checks only the named rows and keeps the other rows of the file.
The third line stores every response in a folder, so that a second run needs no network; delete the folder to check live again.
The script makes the folder for your user only (mode 700) and refuses one that another user owns or that others can write to; a stored response carries the SHA-256 of its body, and an entry that does not match is fetched again.
The script needs network access and the Python standard library only.
A full run takes about one minute.
The unauthenticated GitHub API allows 60 requests per hour and a full run needs about 20.
The script calls curl only when Python cannot verify the certificate chain of a server (the Drug Repurposing Hub host `repo-hub.broadinstitute.org`, which curl and the browsers accept), and it starts curl with `-q`, so that no configuration file adds options to a request.
The exit code is 0 even when a check fails; the builder and the tests decide what to do with the result.

## Adding a source

Add a row with a new `ref_id`, the bibliographic columns, the `url`, and a `used_for` statement that a file of the package supports.
Run the verifier with `--only <ref_id>`.
Correct every fail, and explain every warn or blocked row in `note`.
Every key that a page, a slide or a document cites must exist in this file.
