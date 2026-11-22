"""Run every acquisition stage of the universe run (online, resumable), then stop. Results are built by u_run.py (offline)."""
from __future__ import annotations

import sys

import u_boot  # noqa: F401
import u_pipeline as PL
from common import log

if __name__ == "__main__":
    universe, rows_b, mapping_b, c = PL.make_context(chembl=True)
    claims, recs, verdicts, edges_all = PL.claims_and_recs(c)
    log("ACQUISITION DONE; missing pieces: " + (", ".join(f"{k}={len(v)}" for k, v in c.missing.items()) or "none"))
