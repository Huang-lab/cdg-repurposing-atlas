"""Write retrieval_summary.csv from retrieval/<pair_id>.json (one row per input pair, input order).

Columns (the first six are the ones the brief asks for; the Europe PMC total count column carries a
neutral name):
  pair_id, gene, intervention_name, n_epmc_records, epmc_total_count, n_trials,
  epmc_q2_total_count, epmc_status, ct_total_count, ct_status, zero_records

epmc_total_count      total number of matches Europe PMC reported for Q1 (TITLE_ABS query)
epmc_q2_total_count   same for Q2 (unfielded), blank when Q2 was not run
n_epmc_records        records stored (at most 15)
n_trials              studies stored (at most 20)
zero_records          yes: both sources answered and returned nothing; no: at least one record or
                      study; unknown: nothing returned and a source did not answer
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import OUT_DIR, SUMMARY_CSV, load_pairs  # noqa: E402

COLUMNS = ["pair_id", "gene", "intervention_name", "n_epmc_records", "epmc_total_count", "n_trials",
           "epmc_q2_total_count", "epmc_status", "ct_total_count", "ct_status", "zero_records"]


def summary_row(pair: dict, d: dict | None) -> dict:
    row = {"pair_id": pair["pair_id"], "gene": pair["gene"],
           "intervention_name": pair["intervention_name"]}
    if d is None:
        row.update(n_epmc_records="", epmc_total_count="", n_trials="", epmc_q2_total_count="",
                   epmc_status="not_retrieved", ct_total_count="", ct_status="not_retrieved",
                   zero_records="unknown")
        return row
    e, c = d["europepmc"], d["clinicaltrials"]
    q2_total = e["q2"].get("total_count")
    n_e, n_c = e["n_records"], c["n_studies"]
    if n_e or n_c:
        zero = "no"
    elif e["status"] == "ok" and c["status"] == "ok":
        zero = "yes"
    else:
        zero = "unknown"
    row.update(n_epmc_records=n_e,
               epmc_total_count="" if e["q1"].get("total_count") is None else e["q1"]["total_count"],
               n_trials=n_c,
               epmc_q2_total_count="" if q2_total is None else q2_total,
               epmc_status=e["status"],
               ct_total_count="" if c["t1"].get("total_count") is None else c["t1"]["total_count"],
               ct_status=c["status"], zero_records=zero)
    return row


def main() -> int:
    rows = []
    for p in load_pairs():
        path = OUT_DIR / f"{p['pair_id']}.json"
        d = json.loads(path.read_text(encoding="utf-8")) if path.exists() else None
        rows.append(summary_row(p, d))
    with SUMMARY_CSV.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        w.writerows(rows)
    n = len(rows)
    count = lambda key, val: sum(1 for r in rows if r[key] == val)  # noqa: E731
    print(f"wrote {SUMMARY_CSV} ({n} rows)")
    print(f"  Europe PMC status: ok {count('epmc_status', 'ok')}, partial {count('epmc_status', 'partial')}, "
          f"source_unavailable {count('epmc_status', 'source_unavailable')}, error {count('epmc_status', 'error')}, "
          f"not_retrieved {count('epmc_status', 'not_retrieved')}")
    print(f"  ClinicalTrials.gov status: ok {count('ct_status', 'ok')}, "
          f"source_unavailable {count('ct_status', 'source_unavailable')}, error {count('ct_status', 'error')}, "
          f"not_retrieved {count('ct_status', 'not_retrieved')}")
    print(f"  zero records: yes {count('zero_records', 'yes')}, no {count('zero_records', 'no')}, "
          f"unknown {count('zero_records', 'unknown')}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
