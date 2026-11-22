"""Claims -> reconcile -> verify -> direction logic, on the universe (frozen functions, universe inputs)."""
from __future__ import annotations

import u_boot  # noqa: F401
import u_fetch_batched as FB
import u_universe as U
from u_acquire import Ctx, build_context
import common
import coverage as cov
import exploratory as X
import fetch
import match as M
from common import log


def make_context(chembl: bool = True):
    universe = U.load_universe()
    rows_b, mapping_b = U.default_rows(universe)
    genes = U.gene_table(universe, {r["gene"]: [r["row_id"]] for r in rows_b})
    c = build_context(genes, rows_b, mapping_b, chembl=chembl)
    return universe, rows_b, mapping_b, c


def _todo_chembl_ids(recs):
    """Mirror of the first lines of the frozen coverage.verify_dgidb_only: which Open Targets drug records will be needed."""
    todo = [r for r in recs if r["typed"] and not r["has_moa"] and r["sources"] == ["DGIdb"]]
    ids, names = set(), []
    for r in todo:
        if r["agent_id"]:
            ids.add(r["agent_id"])
        else:
            names.append(r["agent_name"])
    mapped = fetch.ot_map_drug_names(names) if names else {}
    for r in todo:
        if not r["agent_id"]:
            hits = mapped.get(r["agent_name"], [])
            if hits:
                ids.add(hits[0]["id"])
    return ids, len(todo)


def claims_and_recs(c: Ctx):
    claims = M.build_claims(c)
    t3_claims, edges_all = X.build_t3(c)
    claims += t3_claims
    recs = M.reconcile(claims)
    ids, n_todo = _todo_chembl_ids(recs)
    log(f"DGIdb-only typed records to verify: {n_todo}; Open Targets drug records needed: {len(ids)}")
    FB.prefetch_ot_drugs(ids)
    verdicts = cov.verify_dgidb_only(recs)
    for r in recs:
        r["verification"] = verdicts.get((r["gene"], r["target_gene"], r["agent_key"]))
    log(f"claims={len(claims)} (T3 {len(t3_claims)}) agent-records={len(recs)}")
    return claims, recs, verdicts, edges_all
