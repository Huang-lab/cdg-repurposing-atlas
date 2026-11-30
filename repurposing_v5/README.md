# CDG treatment lists, version 5 (`repurposing_v5`)

This folder is the version 5 package, built on the branch `v5-round` and not yet finished.
It sits next to `repurposing_v3/` and `repurposing_v4/`, which stay frozen and reproducible.
This work is for non-commercial research use only.
Every lead is a hypothesis for bench evaluation and never a recommendation or medical advice.

## Status

The protocol is written and fixes every decision before any result exists: [`benchmark/PROTOCOL_V5.md`](benchmark/PROTOCOL_V5.md).
The engines, the ranker, the evidence layer, the safety layer and the tables follow in the order that the protocol gives (section 11).
This index and the other documents (`METHODS.md`, `CHANGES_FROM_V4.md`, `KNOWN_DEFECTS.md`, `TABLES.md`) are written when the results exist.

## What is here

- [`benchmark/PROTOCOL_V5.md`](benchmark/PROTOCOL_V5.md): the pre-registered protocol (label blocks, ranker, block D, gates, lists, order of the freeze).
- [`shared/`](shared/): the one module that names every outside path and refuses writes outside the package (`paths_v5.py`) and the deterministic writers (`io_v5.py`).
- [`tests/`](tests/): the tests of version 5.
- `requirements.in` and `requirements.lock.txt`: the hash-locked environment (the version 4 packages at the same versions, plus `rdflib` and `openpyxl`).

## Reproduce and test

From the repository root:

```sh
uv venv repurposing_v5/.venv --python 3.12
uv pip install --python repurposing_v5/.venv/bin/python --require-hashes -r repurposing_v5/requirements.lock.txt
repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
python3 scripts/update_manifest.py --check --package repurposing_v5
```

Downloads and large intermediate files go to a work folder outside the repository (`CDG_V5_WORK`, default `~/.cache/cdg_v5_work`).
