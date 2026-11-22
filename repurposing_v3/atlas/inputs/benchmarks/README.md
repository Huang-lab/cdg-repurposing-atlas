# Published benchmarks (inputs/benchmarks)

`published_benchmarks.csv` holds what the papers of the methods report as a benchmark, one row per result.
It is read by `atlas/code/build_confidence.py`, which puts the rows on the Confidence tab of the atlas and in the deck, and by `atlas/code/collect_literature_ids.py`, which sends the PubMed ids of the rows that cite a paper of the literature table to the check of the literature layer.
The rows are hand-written from the sources as they were read on 22 Nov 2026; nothing here was tested by this programme.

| Column | Content |
| --- | --- |
| `claim_id` | Stable key of the result; the prefix names the method (`tx_` TxGNN, `or_` OREVID, `mx_` MATRIX, `l1000_`, `flux_`). |
| `method` | Key of the method of the Other methods tab (`txgnn` for the discarded TxGNN). |
| `source` | An id of `inputs/sources/references.csv` or a PubMed id written `pmid:<number>` that is a paper of `inputs/sources/literature.csv`; the builder stops when it is neither. |
| `source_title` | For a `pmid:` source, the title that the identifier must resolve to (checked by `fetch_literature.py`). |
| `source_kind` | `peer reviewed`, `preprint`, `documentation` or `proceedings`. |
| `read_from` | How much of the source was read: `full text`, `abstract`, `abstract and README`, `documentation` or `record only`. |
| `where` | The part of the source that holds the result. |
| `who_tested` | `authors` of the method or `third party`. |
| `design` | What was held out or compared, in words; `short` is the label that the chips show. |
| `metric` | The metric as the source names it. |
| `result` | The numbers as the source reports them. |
| `limits` | What limits the result or why it cannot be put next to the sealed test of this programme. |

What was not found is a row too: `mx_design` records that the documentation of MATRIX defines its evaluation and gives no number, and `mx_paper` that the platform paper could not be read.
A number is added only when it was read in the source; the tests check that the numbers that the page quotes are in the rows.
`atlas/code/verify_published_benchmarks.py <published_benchmarks.csv> <references.csv>` fetches the text of each source again (the full text of Huang et al. on PubMed Central, the abstracts, the OREVID README at its tag and the MATRIX documentation at its pinned commit) and prints every number of the column `result` that is not in it; on 22 Nov 2026 none was missing.
It needs a network, sends only public identifiers with the client name `generic-client` and stores nothing.
A number found in the text shows that it was copied correctly, not that the sentence around it is right.
