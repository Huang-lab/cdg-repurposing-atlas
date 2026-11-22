# validation_package

Only the two input tables that the atlas builder reads are kept here.

- `inputs/shortlist.csv`: the earlier 45-pair shortlist with its prior-art grades, PMIDs and trial ids (read by `atlas/run_atlas.sh`, `atlas/code/build_references.py` and `benchmark/coordinator_tools/shortlist_ranks.py`).
- `sources.csv`: the 57 sources of the bench-validation plan (read by `atlas/code/collect_literature_ids.py`).

The bench-validation plans, the paper texts and the scripts that were here were removed on 22 Nov 2026 because nothing in the reproduction reads them.
They are in the git history.
