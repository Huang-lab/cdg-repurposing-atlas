# Validation package: assay-ready experiments for the test-first CDG hypotheses

Every hypothesis here is a hypothesis, not a recommendation, and nothing in this package is clinical advice.

## Files

- `validation_package.md` - the package: pairs, models, media, doses, readouts, go and no-go rules, limits.
- `manganese_plan.md` - step 2 of the run plan: is manganese limiting before any manganese supplementation.
- `assay_matrix.csv` - one row per pair and control: model, supplement, concentrations, time points, readout, go rule, citations.
- `sources.csv` - every source with PMID, DOI, title, year and what it was used for.
- `claim_traceability.csv` - one row per number or protocol detail, with the verbatim quote that supports it.
- `OPEN_QUESTIONS.md` - what a laboratory lead must decide.
- `SELF_CHECK.md`, `DEVIATIONS.md`, `network_hosts.md` - verification, failures and hosts contacted.
- `inputs/` - the shortlist, evidence table, existing experiment table and run plan (read only).
- `downloads/` - cached API responses (untrusted data, never executed).
- `text/` - plain text extracted from the cached records; the quote check reads these.
- `scripts/`, `tests/` - fetchers and the two checks.

## Reproduce

Nothing is needed beyond the system Python 3 standard library and curl; no packages were installed.

    bash run_all.sh

`run_all.sh` runs both checks against the cached records and needs no network.
To refetch a record: `scripts/ncbi.sh abs <PMIDs>` or `scripts/ncbi.sh pmc <PMCID>`, then `python3 -I scripts/x2t.py <xml> text/<pmid>.txt`.
Cached responses are keyed by a hash of the request, so a rerun makes no network call.
