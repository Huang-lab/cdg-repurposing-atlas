"""Analysis driver (steps 2-4): claims -> reconcile -> verify -> direction logic -> hits and coverage."""
from __future__ import annotations

import csv
import json

import coverage as cov
import match as M
import protocol as P
from common import RESULTS, log


def write_reconciliation(claims, recs):
    """One row per typed agent record: which sources recorded it, with which action and stage, and whether they agree."""
    rows = []
    for r in recs:
        if not r["typed"]:
            continue
        cls = r["claims"]
        per = {}
        for cl in cls:
            per.setdefault(cl["source"], []).append(cl)
        def act(src):
            return ";".join(sorted({f"{x['action_class']}({x['action_raw']})" for x in per.get(src, [])})) or "not recorded"
        def stg(src):
            return ";".join(sorted({x["stage"] for x in per.get(src, [])})) or ""
        signs = {x["effect"] for x in cls if x["effect"] != 0}
        rows.append({
            "gene": r["gene"], "tier": r["tier"], "target_gene": r["target_gene"], "agent": r["agent_name"], "agent_id": r["agent_id"] or r.get("concept_id", ""),
            "ChEMBL_REST": act("ChEMBL_REST"), "OpenTargets": act("OpenTargets"), "DGIdb": act("DGIdb"),
            "stage_ChEMBL_REST": stg("ChEMBL_REST"), "stage_OpenTargets": stg("OpenTargets"), "stage_DGIdb": stg("DGIdb"),
            "n_sources": len(per), "sign_concordant": "yes" if len(signs) <= 1 else "NO",
            "dgidb_verification": (r.get("verification") or {}).get("verdict", "") if "verification" in r else "",
            "dgidb_lineages": "|".join(r["lineages"]),
        })
    with open(RESULTS / "source_reconciliation.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(sorted(rows, key=lambda x: (x["tier"], x["gene"], x["agent"])))


def run(with_t3=True):
    c = M.load_context()
    extra_claims = []
    if with_t3:
        import exploratory as X
        extra_claims, _edges = X.build_t3(c)
    if c.missing:
        log("WARNING: ChEMBL pieces missing from cache: " + ", ".join(f"{k}={len(v)}" for k, v in c.missing.items()))
    claims = M.build_claims(c)
    if extra_claims:
        claims += extra_claims
    recs = M.reconcile(claims)
    verdicts = cov.verify_dgidb_only(recs)
    for r in recs:
        r["verification"] = verdicts.get((r["gene"], r["target_gene"], r["agent_key"]))
    write_reconciliation(claims, recs)
    hits, untyped = M.build_hits(c, recs)
    M.write_hits(hits, untyped)
    gene_rows, row_rows = cov.build_coverage(c, hits, untyped, verdicts)
    cov.write_coverage(gene_rows, row_rows)
    tc = cov.tier_counts(hits)
    with open(RESULTS / "tier_direction_counts.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(tc[0].keys()))
        w.writeheader()
        w.writerows(tc)
    log(f"claims={len(claims)} agent-records={len(recs)} hits={len(hits)} untyped/quarantined={len(untyped)}")
    return c, claims, recs, hits, untyped, gene_rows, row_rows, tc, verdicts


if __name__ == "__main__":
    c, claims, recs, hits, untyped, gene_rows, row_rows, tc, verdicts = run()
    print(json.dumps(tc, indent=0)[:1500])
