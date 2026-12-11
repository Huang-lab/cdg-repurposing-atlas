# CDG repurposing, version 8 (`repurposing_v8`)

For non-commercial research use only.
Every row this package produces is a hypothesis for laboratory evaluation and never a clinical recommendation, dose, or treatment guideline.

**Status.**
The package is complete: every method was frozen, the new answer list was built after the freeze, and everything was scored once.
Nothing can be scored again, and the stages that froze, built and scored refuse a second time.
What was found is in `RESULTS.md`, in counts, and on the pages in `public/`: a start page, a report, a gene browser and slides.
What is limited or wrong with it is in `KNOWN_DEFECTS.md`, and how it was tested, written before it was tested, is in `PROTOCOL.md`.
Thirteen methods are in it: the five carried over from the previous release, which write what that release wrote, and eight that were added (target matching, the interaction-based suppressor, network proximity, look-alikes of what an enzyme makes or acts on, genetic rescue in yeast, flies, worms and cells, the scores of the MATRIX model of Every Cure, drugs that block an enzyme upstream of what a broken enzyme takes up, which version 7 had left out by mistake, and treatments borrowed from genes whose diseases look alike in the clinic).
One earlier method was not brought back (a graph model, below).
`python3 -I repurposing_v8/run.py status` says what each stage does and whether it has been built.

`release.json` still records the status as in preparation.
That file is named by the freeze record, so it is never edited: it says what was true when the benchmark was frozen, which was before the pages existed.
What the release actually contains is this document and the pages themselves.

## What version 8 is for

Four things.

1. **Count every lead.**
   The figure the previous release published for how often a kind of lead turned out to be a known treatment counted at most five leads from any one disease and kept the right ones first, which flattered the kinds that show the most leads.
   Here every lead is counted, each figure has a range worked out by resampling whole diseases, and each is shown beside what a random pick would have found.
2. **Ask two questions of every method, and keep a method that answers neither well.**
   Is it better than guessing, and does it add something that simply knowing the common treatments does not.
   The list of common treatments is context and never a gate: the answer keys record what has been tried before, so a method that proposes something new is bound to find less in them.
3. **Open a new answer list only after the methods are frozen.**
   It is built by rules fixed beforehand, from sources no earlier version used, and it excludes every CDG gene and every gene already in an earlier list.
   Nothing that was frozen could have been chosen knowing what it holds.
4. **Stand on its own.**
   This package reads nothing outside its own folder.
   Everything it needs was copied into `inputs/` once, and `inputs/INPUTS_MANIFEST.json` records for each file what it is for, where it came from and the hash of both the copy and the original.
   What the previous release did not hold was fetched once by a script that is kept, and the manifest records for each such file the address asked, the release, the day, and how many of the entries asked for were answered.

## Where the answers come from

The lists of answers hold genes behind genetic diseases other than CDG, each with a treatment that a published source records for that disease.
No CDG gene is on any list, so a method is never scored on the genes it proposes for, and every answer was written down by somebody else.
What is known about the CDG genes themselves is checked on its own, and `PROTOCOL.md` section 9 says that check is not blind.
The pages say the same in plain words beside the lists, and a test holds the sources they name to the files of the answers, in both directions.

There are three families of lists.

1. **The list the methods were built on, and one of the lists seen before.**
   Both were put together on 19 November 2026 by one AI assistant, the truth builder of version 3, with five helper assistants that read GeneReviews chapters under one written brief.
   The sources are a published table of treatable inherited metabolic disorders, 112 GeneReviews chapters on treatable inherited metabolic disorders, and the approved indications that ChEMBL records for inborn errors of metabolism.
   Every row keeps a quote, a script found each quote in the cached source, and a second assistant re-read a random 15% of the rows against their sources and agreed with 189 of 192.
   Most rows rest on expert opinion and case reports, not on trials.
   `JOURNEY.md` at the root of the repository tells how that builder worked.
   Its own documents, `repurposing_v3/truth_v2/README.md` and `repurposing_v3/truth_v2/SELF_QA.md`, are no longer in the working tree and are kept in the history of the repository, at commit `05c2acf`.
2. **The other two lists seen before.**
   One was written in version 4 from FDA and EMA documents, GeneReviews chapters, a dosing guideline and papers, for rare diseases that are not metabolic.
   The other was built in version 5 by a script from DDIEM, a curated database of treatments for inherited metabolic diseases.
3. **The first look.**
   It was built after the freeze by a script, from rules fixed before, from two public tables of which medicine treats which disease, DrugCentral and MeDIC.
   Each disease is matched to the gene that causes it through Orphadata, only medicines approved by the FDA, the EMA or the PMDA count, and a disease with more than five causal genes is left out.
   Most of its diseases are not inborn errors of metabolism, so even a blind figure on it is about diseases unlike CDG in kind.

## What was not brought back

Every method of the earlier versions could come back, as long as it could be given a base rate that a reader can see.
One could not.

**A graph model of drugs, diseases and genes (TxGNN).**
Its authors trained it on a large knowledge graph and link to the trained model.
This project could not have it: both links the authors give (in the README of the repository and in the README of its `reproduce` folder) answer with a Google sign-in page, and the repository has no release to download.
`scripts/check_txgnn_access.py` asked on 8 December 2026 and kept what each place answered in `scripts/v8_txgnn_access.json`.
The stage that tried the model first asked on 18 November 2026 and was given the same answer (`archive/3_stage4_txgnn_and_model_extension_2026-11-17/cdg_txgnn_fresh_access_v2.json`).
A report by others that ran the authors' trained models on the authors' own protocol finds a mean average precision of 0.032 where the paper reports 0.437 (an open issue of the repository, number 29, opened on 2 April 2026).
This project's own complete fit of the same model on the same graph (`archive/3_stage4_txgnn_and_model_extension_2026-11-17/txgnn_cdg_complete_fit_v1/`) ranked the known indications of held-out diseases no better than a random order.
Its average precision was 0.0015, against 0.0018 for a random order and 0.085 for ranking drugs by how many diseases they already treat in the training data.
The chance that it ranked a known indication above a random drug was 0.384, where 0.5 is a coin toss, and it put none of the known indications in the first twenty places.
It was scored for 69 diseases of the CDG catalogue and for no disease of an answer list, so no rate of known treatments can be counted for it.
The rest of that folder stays on the author's disk; the repository keeps the three files that this paragraph quotes, so that every figure in it can be checked (`ARCHIVES.md` says which and why).
A method without a base rate has no place in a release whose point is that every method has one, and the decision is recorded here so that it can be reversed by anyone who can supply a trained model with a stated origin.

The chaperone docking of PMM2 and the proteomics of GLM101 in the first program are not methods of this kind either: each is evidence about particular CDG genes, and neither can be given a base rate across genes.

## Running it

From the repository root, with the pinned environment of this package:

```sh
python3 -I repurposing_v8/run.py status
repurposing_v8/.venv/bin/python -I repurposing_v8/run.py all
repurposing_v8/.venv/bin/python -m pytest -q repurposing_v8/tests
python3 scripts/update_manifest.py --check --package repurposing_v8
```

`run.py all` never freezes, never builds the new answer list and never scores.
Those three stages are run by name, by a person, in that order, and refuse a second time, because a benchmark that can be scored again until it looks good measures the person running it and not the method.

Build the environment with `uv venv repurposing_v8/.venv --python 3.12` and `uv pip install --python repurposing_v8/.venv/bin/python --require-hashes -r repurposing_v8/requirements.lock.txt`.
Use `python -I`: it ignores `PYTHONHASHSEED`, which is what keeps a set in a method from iterating in a different order from one run to the next.

## What is in this folder

```
run.py          the one entry point; run.py status lists every stage
release.json    the one place a release number or a date is typed
rp8/            the code: paths, writers, stages, methods, ranking, tables, pages and documents
inputs/         everything this package reads, copied in or fetched once, with INPUTS_MANIFEST.json
trail/          the short links of the Every Cure knowledge graph behind the leads of MATRIX, made once by scripts/fetch_v8_trail.py and kept with TRAIL_MANIFEST.json (read-only; not an input of any method)
outputs/        what each stage writes, including the report card and the file of facts every page is made from
public/         what is published: the four pages, and the tables as csv files in public/tables/
tests/          the checks
```

The documents at this level are written by hand or generated.
`README.md`, `PROTOCOL.md` and `KNOWN_DEFECTS.md` are written, and `PROTOCOL.md` was written before anything was scored and is frozen with the methods.
`RESULTS.md`, `TABLES.md`, `INPUTS.md` and `RULES.md` are generated by `run.py docs` from the facts, the published tables, the manifest of the inputs and the register of rules, so that none of them can disagree with what it describes.
Every figure on a page comes from the same file of facts, and none is typed by hand.

`scripts/vendor_v8_inputs.py`, at the root of the repository, is the one piece of code that touches both the previous release and this one; it is what put `inputs/` there, and `--check` proves each copy is still the file it came from.
`scripts/fetch_v8_inputs.py` is the script that fetched what version 7 did not hold: the structure keys of PubChem, which the look-alike method compares compounds by, the table of which gene rescues which in yeast, flies, worms and cells, which the genetic-rescue method reads (made from two files of the Alliance of Genome Resources, whose addresses and hashes it records, since the two are too large to keep), and the three tables of what the MATRIX model of Every Cure says about which drug goes with which disease, which the MATRIX method reads (made from the ten shards of its public scores, its two lists, a table of Monarch and a table of ChEBI, each pinned by a commit or a release, a size and a hash, since together they are 3.75 GB), and the nine tables that the answer list that no earlier version opened is built from (what DrugCentral and MeDIC say a drug is approved for, which gene Orphanet and MONDO say causes which disease, and what HGNC calls the genes), in which nothing is chosen.
It also fetched the two tables of the Human Phenotype Ontology that the phenotype-neighbours method reads (which clinical features are recorded for the diseases of each gene, and the features, with what each is a kind of, how many genes show it and its weight), made from two files of release v2026-09-01, each pinned by a size and a hash and too large to keep.
`--check` says whether the files are the ones recorded in `scripts/v8_fetched_inputs.json`.
`tests/test_v8_faithful_port.py` runs the carried methods again and shows that they write what the previous release wrote, byte for byte.

## What this package uses of the work of others

This package uses the Human Phenotype Ontology (release v2026-09-01).
Find out more at http://www.human-phenotype-ontology.org.
The HPO is free to use if the Human Phenotype Ontology Consortium is acknowledged and cited, the release is shown wherever its files are displayed, and neither the content of the files nor the relations in them is altered (https://hpo.jax.org/app/license).
The tables made of it keep the identifiers, names and parents of the features as released, hold a part of the release (the branch of phenotypic abnormalities, the genes of this package), and add counts and weights in columns of their own.
To cite it: Gargano MA et al. The Human Phenotype Ontology in 2024: phenotypes around the world. Nucleic Acids Res. 2024;52(D1):D1333-D1346. doi:10.1093/nar/gkad1005.

## Earlier versions

`ARCHIVES.md` at the root of the repository describes the one earlier version that is kept in the working tree, version 7, and the rules that keep it reproducible.
`JOURNEY.md` beside it tells how every version was built, what each one tried and what came of it, including versions 3 to 6, which were removed from the working tree and stay in the history of the repository.
Nothing in this package depends on one, and no document here asks a reader to open one.
