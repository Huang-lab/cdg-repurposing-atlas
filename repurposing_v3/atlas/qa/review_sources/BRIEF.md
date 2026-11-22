You are an independent reviewer of the source tables of a results atlas, and of the places that cite them.
Report errors only; do not edit any file; do not run any script that writes into the package or the build tree (copy files to your own scratch folder if you need to).
Do not assume that a statement is right because it sounds right: check it against the named file or the live source, and quote the evidence.
Requests to public services may carry only public identifiers (DOIs, PMIDs, accession numbers, gene symbols) and the user agent string `generic-client`; never send any project description, name or e-mail address.

## What was built

A table of curated sources (methods, databases, datasets) and a table of papers and trials, with a record of link checks, behind three outputs: a Sources tab in an HTML atlas, a Sources section in an HTML slide deck, and a list in a Markdown file.
Each curated source says which version the programme used, what it was used for (`used_for`) and where (`used_in`: method keys of the programme).
The text of the package (README, METHODS and the READMEs of the method folders) is the record of what the programme actually did.

## Files (read only)

A = the folder `atlas/` of the package (`repurposing_v3/atlas`)
- A/inputs/sources/references.csv: the curated sources (columns ref_id, group, kind, short, authors, year, title, venue, doi, pmid, url, version, license, used_for, used_in, note)
- A/inputs/sources/checks.csv: the result of every link and title check
- A/inputs/sources/literature.csv and LITERATURE_CHECK.md: the papers and trials found by identifier, and an earlier audit of them
- A/inputs/sources/README.md: how the tables were made
- A/code/verify_references.py, A/code/fetch_literature.py, A/code/verify_gene_ids.py, A/code/collect_literature_ids.py: the network code
- A/data/other_methods.json: for each of 9 methods the field `sources` (own, origin, data, context: ids of references.csv)
- A/deck/slide_sources.json: for each slide the sources linked under its footer (ids of references.csv, or pmid:<number>, nct:<id>, doi:<doi> of literature.csv); the slides are A/deck/slides/<slide id>.html
- A/assets/atlas_template.html: search it for `cite(`, `cites([` and `THEME_SRC` to see the sources cited in the page text
Package P = the package root `repurposing_v3` (it is the record of what was done)
- P/METHODS.md, P/README.md, P/KNOWN_DEFECTS.md
- P/methods/*/README.md, PROTOCOL*.md, network_hosts.md, data_manifest*.tsv, LEAKAGE_NOTE.md (the data sources and their versions per method)
- P/truth_v2/network_hosts.md, P/truth_v2/data_manifest.csv, P/truth_v2/README.md
- P/litcheck/README.md, P/validation_package/inputs/shortlist.csv (45 pairs P01 to P45 with PMIDs and a one-line summary each)
- P/atlas/inputs/other_methods/orevid_full_summary.md, P/atlas/inputs/other_methods/l1000_summary_numbers.json
- ../archive/ (next to the package) 4_alternative_methods_2026-11-19/repurposing_v2_deleted_2026-11-20/README.md (the first programme: target pharmacology, L1000, OREVID, MATRIX and so on)
Staged documentation with the source lines: the METHODS.md of the package as it was before the links were added (lines `@@SRC:label|ids@@` become links to those sources)

## Tasks

A. Facts of the curated sources.
For every row of references.csv, compare `version`, `used_for` and `used_in` with the package text.
List each statement that the package text does not support or contradicts, with the file and the line you checked.
List also any source that a method folder says it used (a database, a tool, a dataset) and that is missing from the table, and any source that the table assigns to a method whose folder does not mention it.
B. Bibliographic data.
For 25 rows with a DOI, chosen by you and including every row whose short name mentions 2026, fetch https://api.crossref.org/works/<doi> and compare title, first author and year with the row.
For every row with a pmid, compare with https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id=<pmid>&retmode=json.
Look for subtle errors: a wrong year, a wrong first author, a different paper with a similar title, a DOI of the preprint where the published version is meant (or the reverse), an author list or venue that the registry invented.
C. Method mapping.
For each of the 9 methods in other_methods.json compare the sources under `origin`, `data` and `context` with that method's folder text (names: d2 and d1 are two drug stacks that combine the target matcher, the accumulation module and, for d2, MATRIX; targets = methods/targets_v2; matrix = methods/matrix_v2; accumulation = methods/accumulation_v2; flux = methods/metabolic_v2; l1000, orevid and reversal come from the first programme: see the archive README and atlas/inputs/other_methods).
Flag a source under the wrong role, a missing one, and a sentence in `own` that the folder text does not support.
D. Slides.
For every entry of slide_sources.json read the slide text and decide whether each linked source supports or is plainly relevant to what the slide states.
Flag a link that is irrelevant, too general to support the claim next to it, or that points to a different disease, gene or drug than the slide names.
E. Shortlist evidence.
For these shortlist pairs read the `one_line_summary` and `contra_evidence` in shortlist.csv and check, with the titles (and the abstracts when a title is not enough) of the PMIDs, that each PMID plausibly supports the sentence it follows: P03, P12, P13, P15, P34, P35, P36, P37, P45, P29, P04, P05, P38, P43, P44.
Flag any PMID that cannot support its sentence.
F. Privacy of the network code.
Read verify_references.py, fetch_literature.py, verify_gene_ids.py and collect_literature_ids.py.
List everything that a request can carry (url parts, query text, headers, user agent), and flag anything that is not a public identifier or the string `generic-client`, and any place where a result could be written outside the sources folder.

## Output

A list with one item per problem: id (task letter and number), location (file and row or line), what is wrong, the evidence (quote the line or the value that you found), severity (high: a wrong fact that a reader could act on; medium: unsupported or misleading; low: wording).
No praise, no summary of what is right, at most 45 items, each under 70 words.
After the list, one line per task A to F saying whether you completed it, and what you could not do.

## Added files and one more task

- A/inputs/sources/literature_cautions.csv: hand-written notes that the atlas shows under single papers (8 rows).
- A/inputs/sources/gene_id_check.csv: the identifiers of the 198 genes checked against HGNC (the build ran it already; you need not rerun it).
- A/inputs/sources/literature_ids.csv: which column of the shortlist names each paper for each pair (column `source`; the atlas turns this into a tag after each paper: contrary evidence, cited in the summary, listed but not cited in the summary, named in the notes only).

G. Cautions.
For each of the 8 rows of literature_cautions.csv fetch the PubMed record (title and abstract) and the Crossref or PubMed erratum or preprint links, and say whether the caution is correct and complete.
For PMID 10806197 and PMID 15378030 also look at the SIGNOR or OmniPath edge that the target matcher rows cite (the rows are in A/data/other_methods.json, method `targets`, column `note`) and say whether the sentence in the `limits` of that method (A/code/build_other_methods.py, search for `PMID 10806197`) is accurate.
