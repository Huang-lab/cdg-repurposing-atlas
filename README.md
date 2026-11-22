# cdg-repurposing-atlas

The CDG Treatment Hypothesis Atlas: which software finds true treatments for congenital disorders of glycosylation (CDG), tested on data it never saw, and what its top hits for 198 CDG genes are worth.

- **Status:** frozen for review (results of 20 to 22 Nov 2026).
- **Use:** non-commercial research use only; hypotheses for the bench, not medical advice (see [Terms of use](#terms-of-use)).
- **Review page:** [`standalone_reports/index.html`](standalone_reports/index.html), a static page that `vercel.json` serves (see [Review page](#review-page)).
- **Contact:** Huang Lab ([github.com/Huang-lab](https://github.com/Huang-lab)); please open an issue for anything wrong or unclear.
- **Data:** frozen scorer outputs and tables built from public sources; no participant-level data.

Every lead in this repository is a hypothesis for the bench, never a recommendation or clinical advice.

## Result in one paragraph

One ranker passes the sealed external test in part.
It ranks 1,572 nutrients, cofactors and metals for a gene from public annotation plus two base-rate priors, and on sealed block B it puts the true treatment of other metabolic disorders in its top 10 for 36% of covered pairs (a popularity table: 19%, chance: 0.6%).
It fails the safety criterion: contraindicated pairs do not rank lower than treatments.
No flux, target, graph, docking or proteomic method was validated and no drug-side ranker passes; their top CDG results are listed with their test numbers and are best read as menus.
Nothing has been tested prospectively, at the bench or in patients.
The atlas tab Confidence shows how much to trust a top hit of each method, ours and the one in its own paper, and which compound of a gene to weigh first.

## Start here

| If you want to | Open |
| --- | --- |
| Look up a gene | the landing page [`standalone_reports/index.html`](standalone_reports/index.html) or the atlas tab Start here: type a gene symbol or a disorder name |
| Review the results | the atlas [`standalone_reports/CDG_treatment_hypothesis_atlas.html`](standalone_reports/CDG_treatment_hypothesis_atlas.html) and the deck [`standalone_reports/CDG_results_review.html`](standalone_reports/CDG_results_review.html) in a browser (both work offline) |
| Know how much to trust a top hit | the atlas tab Confidence, and the card "Which compound to weigh first" on every gene page |
| Know how each method works | [`repurposing_v3/METHODS.md`](repurposing_v3/METHODS.md) |
| Find the source and version of a method, a database or a paper | [`repurposing_v3/REFERENCES.md`](repurposing_v3/REFERENCES.md) or the atlas tab Sources |
| See what is wrong or limited | [`repurposing_v3/KNOWN_DEFECTS.md`](repurposing_v3/KNOWN_DEFECTS.md) |
| Check a number or a verdict | the scorer output of every method in [`repurposing_v3/benchmark/results/`](repurposing_v3/benchmark/results/) |
| Use the tables | the CSV files in [`standalone_reports/`](standalone_reports/) |

## Layout

```
standalone_reports/   the atlas, the results deck and their tables, and the landing page that Vercel serves
repurposing_v3/       the package: methods, frozen protocols, sealed-test results, the builder of the atlas and the deck
scripts/, tests/      the lab's hygiene checks and the manifest tool
```

`repurposing_v3/README.md` is the index of the package.
The earlier stages of the work are kept on the authors' disk and are not part of this repository; nothing here needs them, and the few provenance notes that name a file of that archive point to a file that is not here.

## Rebuild

From `repurposing_v3/`, with the pinned environment of the builder:

```sh
uv venv atlas/.venv --python 3.12 && uv pip install --python atlas/.venv/bin/python --require-hashes -r atlas/requirements.lock.txt
PYTHONHASHSEED=0 SOURCE_DATE_EPOCH=1795132800 PY=atlas/.venv/bin/python bash atlas/run_atlas.sh
atlas/.venv/bin/python -I -m pytest -q atlas/tests
```

The rebuild writes `atlas/dist/`; copy its two HTML pages and five CSV tables to `standalone_reports/`.
On the machine that built them the outputs are byte-identical on repeat and from a copy of the package.
`bash benchmark/reproduce_N1.sh <python>` rebuilds the primary ranker and compares it with its frozen hash, and `python -I benchmark/harness/verify_freeze.py methods/<method>` checks every frozen protocol.
The scoring of a ranker on a sealed block and the other reproduction steps are listed in `repurposing_v3/README.md` (Reproduce).

## Review page

`vercel.json` serves `standalone_reports/` as a static site with no build step: `/` is `index.html`, which has a gene finder, and `/atlas` and `/deck` are short links to the two pages.
To deploy, import this repository in Vercel with the framework preset "Other"; the settings come from `vercel.json`.
Search engines are told not to index the page (a header in `vercel.json`, `standalone_reports/robots.txt` and a meta tag in `index.html`) until the lab decides to publish it widely; remove those three to allow indexing.

## Terms of use

This work is for non-commercial research use only.
The code and documents of this repository are MIT licensed ([`LICENSE`](LICENSE)); the results (the atlas, the deck and the tables) are shared for non-commercial research use only, because some of their sources require it, and they are not medical advice.
Tables built from third-party resources keep the terms of those resources; every source with its version, license and link check is in [`repurposing_v3/REFERENCES.md`](repurposing_v3/REFERENCES.md).
Two sources carry the same restriction: the MATRIX scores of Every Cure are for research use, and the OREVID data and results are CC BY-NC-SA 4.0, so tables derived from them are shared under the same terms.
The Comparative Toxicogenomics Database (CTD) asks for citation, links to its data pages and notification before CTD-derived rows are published; no notification has been sent.

## Known gaps

- No glycosylation biochemist has read the pathway maps, tiers and explanations; a language model read samples of them (`repurposing_v3/KNOWN_DEFECTS.md` item 31).
- The weighing order of the compounds of a gene is a reading rule that was not tested (item 49).
- The published numbers that the Confidence tab quotes were read from the full text (TxGNN) or from abstracts, a README and documentation (the others); the platform paper of MATRIX could not be read.
- Five frozen configs (`repurposing_v3/benchmark/stack_v2/config_*.json`) and one frozen script still hold the build machine's scratch path, because their hashes are frozen.

## Conventions

[`AGENTS.md`](AGENTS.md) has the rules for anyone, human or agent, who edits this repository.
`scripts/check_hygiene.sh` runs in CI; run `scripts/scan_history.sh --full` before the repository is made public.
The scan reports hits that are expected here: its second section lists the run records that remain in `logs/` folders, and the patterns `MRN` and eight-digit numbers match PMIDs, InChIKeys and base64 data; the repository holds no participant-level data.
A hit of any other pattern is real: the scan of 22 Nov 2026 found none in the files that remain.
Its first section lists the files removed on 22 Nov 2026 (`git log --diff-filter=D --name-only`): they include copies of paper texts and author email addresses, which stay in the history, so rewrite the history to drop them (`git filter-repo --invert-paths`) before the repository is made public.
