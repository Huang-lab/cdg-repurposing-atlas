"""Sensitivity check for the pairs with zero records (they will be graded E0 without a grader).

For each such pair the gene terms alone and the intervention terms alone are searched in Europe PMC
(unfielded, same terms as Q2, only the number of matches is read).  A group that matches nothing on
its own would point to a term or syntax problem; two groups that match separately but never together
mean that the two names do not co-occur in the indexed text.

Writes quality/zero_record_diagnostics.csv.  The requests go through the same cache, throttle and
log as the retrieval.
"""
from __future__ import annotations

import csv
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import httpcache  # noqa: E402
import parse  # noqa: E402
import qbuild  # noqa: E402
from common import OUT_DIR, QUALITY_DIR, load_pairs  # noqa: E402


def count_matches(pair_id: str, label: str, query: str) -> str:
    params = {"query": query, "format": "json", "pageSize": 1, "resultType": "lite"}
    try:
        r = httpcache.get(qbuild.EPMC_URL, params, phase="diagnostic", pair_id=pair_id, label=label,
                          validate=parse.is_valid_epmc)
        total, _ = parse.parse_epmc_response(r.text)
        return str(total)
    except httpcache.SourceUnavailable:
        return "source_unavailable"
    except parse.ParseError:
        return "error"


def one(pair: dict) -> dict:
    d = json.loads((OUT_DIR / f"{pair['pair_id']}.json").read_text(encoding="utf-8"))
    g, i = d["terms"]["gene_terms"], d["terms"]["intervention_terms"]
    return {"pair_id": pair["pair_id"], "gene": pair["gene"], "intervention_name": pair["intervention_name"],
            "gene_terms_matches": count_matches(pair["pair_id"], "gene_terms_only", f"({qbuild.or_join(g)})"),
            "intervention_terms_matches": count_matches(pair["pair_id"], "intervention_terms_only",
                                                        f"({qbuild.or_join(i)})")}


def main() -> int:
    report = json.loads((QUALITY_DIR / "quality_report.json").read_text(encoding="utf-8"))
    ids = set(report["zero_records"]["zero_both"])
    pairs = [p for p in load_pairs() if p["pair_id"] in ids]
    with ThreadPoolExecutor(max_workers=3) as ex:
        rows = list(ex.map(one, pairs))
    out = QUALITY_DIR / "zero_record_diagnostics.csv"
    with out.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    num = lambda v: int(v) if v.isdigit() else None  # noqa: E731
    g0 = [r["pair_id"] for r in rows if num(r["gene_terms_matches"]) == 0]
    i0 = [r["pair_id"] for r in rows if num(r["intervention_terms_matches"]) == 0]
    bad = [r["pair_id"] for r in rows if num(r["gene_terms_matches"]) is None
           or num(r["intervention_terms_matches"]) is None]
    print(f"{len(rows)} zero-record pairs checked")
    print(f"gene terms alone match nothing: {len(g0)} {g0}")
    print(f"intervention terms alone match nothing: {len(i0)} {i0}")
    print(f"both match on their own, never together: "
          f"{len(rows) - len(set(g0) | set(i0) | set(bad))}")
    print(f"not answered: {bad}")
    print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
