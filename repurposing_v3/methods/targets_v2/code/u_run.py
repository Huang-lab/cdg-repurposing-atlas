"""Universe run of the frozen direction-aware target matcher: build every deliverable from the (cached) acquisition.

Usage (inside the pinned environment, isolated mode):
    python -I code/_launch.py u_run              # fills the cache where something is missing, then builds results/
    CDG_OFFLINE=1 python -I code/_launch.py u_run   # offline: reads only cache/, regenerates identical results

Outputs in results/:
  scores_long.csv.gz, scope.json, universe_genes.txt      the benchmark-v2 deliverables (library L_drug)
  scores_long_incompatible_below_unlisted.csv.gz + scope_incompatible_below_unlisted.json
                                                          the same scores plus the direction-incompatible agents, ranked below
                                                          "no evidence" through the scorer option unlisted_score (an option, not the default)
  hits.csv, hits_detailed.csv, hits_untyped_claims.csv    the 198 CDG genes in the first-program schema (frozen rescue-map rows)
  agent_to_library_map.csv                                every agent with a compatible or unresolved direction and its library ids
  run_summary.json, gene_summary.csv                      counts and one row per gene
"""
from __future__ import annotations

import collections
import csv
import gzip
import io
import json

import u_boot  # noqa: F401
import u_pipeline as PL
import u_universe as U
from u_library_map import LibraryIndex
import match as M
import protocol as P
from common import RESULTS, STATE, log
from u_boot import SHARED_REAL

STAGE_EPS = 0.001          # encodes the frozen within-gene ordering key (score, then maximum clinical stage) in one number
UNLISTED_SCORE_VARIANT_B = 0.1   # strictly between the frozen score of a 'no' pair (0.0) and the smallest positive frozen score (0.25)
LIB_DIR = SHARED_REAL / "library_v2"


def stage_index(stage: str) -> int:
    return P.STAGE_ORDER.index(stage)


def build_scores(hits_b, lib: LibraryIndex, include_incompatible: bool, parent_of: dict):
    """{(gene, library id): record} with the best score over the gene's agents; also the per-agent mapping table."""
    best: dict[tuple, dict] = {}
    agent_map: dict[tuple, dict] = {}
    for h in hits_b:
        d = h["direction_compatible"]
        if d == "no" and not include_incompatible:
            continue
        if d not in ("yes", "unresolved", "no"):
            continue
        agent_id = h["intervention_id"] if str(h["intervention_id"]).startswith("CHEMBL") else ""
        ids, route = lib.map_agent(agent_id, h["intervention"], parent_of)
        akey = (h["gene"], h["intervention_id"], h["intervention"], h["tier"], d)
        agent_map[akey] = {"gene": h["gene"], "agent": h["intervention"], "agent_id": h["intervention_id"], "tier": h["tier"],
                           "direction": d, "stage": h["max_clinical_stage"], "route": route or "outside_L_drug",
                           "library_ids": ";".join(ids)}
        score = float(h["score_value"]) + STAGE_EPS * stage_index(h["max_clinical_stage"])
        for i in ids:
            k = (h["gene"], i)
            cur = best.get(k)
            if cur is None or score > cur["score"]:
                best[k] = {"gene": h["gene"], "intervention_id": i, "score": round(score, 6), "direction_ok": d, "tier": h["tier"],
                           "agent": h["intervention"], "agent_id": h["intervention_id"], "max_clinical_stage": h["max_clinical_stage"],
                           "source": h["source"], "target_gene": h["target_gene"]}
    return best, list(agent_map.values())


def write_scores(path, best):
    cols = ["gene", "intervention_id", "score", "direction_ok", "tier", "agent", "agent_id", "max_clinical_stage", "target_gene", "source"]
    rows = sorted(best.values(), key=lambda r: (r["gene"], -r["score"], r["intervention_id"]))
    # gzip header with mtime 0 and no file name, so that the compressed bytes are reproducible
    with open(path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=6, mtime=0) as gz, \
            io.TextIOWrapper(gz, encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return len(rows)


def main():
    log(f"offline mode: {STATE['offline']}")
    universe, rows_b, mapping_b, c = PL.make_context(chembl=True)
    claims, recs, verdicts, edges_all = PL.claims_and_recs(c)

    # ---- universe pass: direction from the universe default_direction -----------------------------------------------
    c.rows, c.mapping = rows_b, mapping_b
    hits_b, untyped_b = M.build_hits(c, recs)
    log(f"universe pass: typed hits (agent x gene) = {len(hits_b)}; untyped or quarantined = {len(untyped_b)}")

    # ---- CDG pass: frozen rescue-map rows, first-program schema ---------------------------------------------------
    rows_a, mapping_a = U.cdg_rescue_rows()
    c.rows, c.mapping = rows_a, mapping_a
    hits_a, untyped_a = M.build_hits(c, recs)
    M.write_hits(hits_a, untyped_a)
    log(f"CDG pass: hits.csv rows = {len(hits_a)}; untyped or quarantined = {len(untyped_a)}")

    # ---- library mapping and scores ---------------------------------------------------------------------------------
    lib = LibraryIndex(LIB_DIR / "L_drug.csv")
    # ChEMBL molecule hierarchy (salt or hydrate form -> parent) for agents whose own id is not a library item
    import fetch
    need = sorted({h["intervention_id"] for h in hits_b if str(h["intervention_id"]).startswith("CHEMBL") and h["intervention_id"] not in lib.by_chembl})
    mols = dict(c.chembl_mols)
    missing_mols = [i for i in need if i not in mols]
    if missing_mols:
        mols.update(fetch.chembl_molecules(missing_mols))
    parent_of = {i: (mols[i].get("molecule_hierarchy") or {}).get("parent_chembl_id") for i in need if i in mols}
    log(f"ChEMBL hierarchy for {len(need)} agents outside the library by id: {sum(1 for v in parent_of.values() if v)} resolved, {sum(1 for i, v in parent_of.items() if v and v != i)} point at a different parent")
    best_a, agent_map = build_scores(hits_b, lib, include_incompatible=False, parent_of=parent_of)
    best_b, _ = build_scores(hits_b, lib, include_incompatible=True, parent_of=parent_of)
    n_a = write_scores(RESULTS / "scores_long.csv.gz", best_a)
    n_b = write_scores(RESULTS / "scores_long_incompatible_below_unlisted.csv.gz", best_b)
    with open(RESULTS / "agent_to_library_map.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["gene", "agent", "agent_id", "tier", "direction", "stage", "route", "library_ids"])
        w.writeheader()
        w.writerows(sorted(agent_map, key=lambda r: (r["gene"], r["tier"], r["agent"])))

    # ---- scope: genes attempted = every gene whose Open Targets record was retrieved ---------------------------------------
    attempted = sorted(g for g, gg in c.genes.items() if c.ot.get(gg["ensembl"]))
    not_attempted = sorted(set(c.genes) - set(attempted))
    (RESULTS / "universe_genes.txt").write_text("\n".join(attempted) + "\n", encoding="utf-8")
    scope = {"genes_file": "universe_genes.txt", "libraries": ["L_drug"],
             "mechanism_classes": ["product_replacement_or_bypass", "cofactor_or_vitamin_responsive", "substrate_reduction_or_blocking",
                                   "detox_or_scavenger", "chaperone_or_stabilizer", "transport_or_uptake_support", "other"],
             "notes": ("direction-aware target pharmacology (ChEMBL, Open Targets, DGIdb, SIGNOR via OmniPath), frozen first-program logic on the "
                       "3,395-gene universe; lists only agents with a recorded action on the gene's protein, a same-reaction paralog or a signed "
                       "SIGNOR regulator, direction compatible (score 1x) or unresolved (score 0.25x); direction-incompatible agents are not listed; "
                       "the declared mechanism classes are informational (the scorer reads libraries and genes only)")}
    (RESULTS / "scope.json").write_text(json.dumps(scope, indent=1) + "\n", encoding="utf-8")
    scope_b = dict(scope, unlisted_score=UNLISTED_SCORE_VARIANT_B,
                   notes=scope["notes"] + "; VARIANT: direction-incompatible agents are listed with their frozen score 0.0 and unlisted pairs tie "
                         f"at {UNLISTED_SCORE_VARIANT_B}, so that incompatible agents rank below no evidence")
    (RESULTS / "scope_incompatible_below_unlisted.json").write_text(json.dumps(scope_b, indent=1) + "\n", encoding="utf-8")

    # ---- per-gene summary --------------------------------------------------------------------------------------------
    by_gene = collections.defaultdict(lambda: collections.Counter())
    for h in hits_b:
        by_gene[h["gene"]][h["direction_compatible"]] += 1
    listed_genes = collections.Counter(r["gene"] for r in best_a.values())
    with open(RESULTS / "gene_summary.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["gene", "in_cdg198", "default_direction", "chembl_targets", "typed_agents_yes", "typed_agents_unresolved",
                    "typed_agents_no", "library_items_listed"])
        for g, gg in sorted(c.genes.items()):
            cn = by_gene.get(g, collections.Counter())
            w.writerow([g, int(gg["in_cdg198"]), gg["default_direction"], ";".join(c.t1_targets.get(g, [])), cn["yes"], cn["unresolved"],
                        cn["no"], listed_genes.get(g, 0)])

    tier_dir = collections.Counter((h["tier"], h["direction_compatible"]) for h in hits_b)
    outside = [a for a in agent_map if a["route"] == "outside_L_drug" and a["direction"] in ("yes", "unresolved")]
    summary = {
        "n_universe_genes": len(c.genes), "n_genes_attempted": len(attempted), "genes_not_attempted": not_attempted,
        "n_typed_hits_universe_pass": len(hits_b), "n_untyped_or_quarantined": len(untyped_b),
        "tier_direction_counts_universe_pass": {f"{t}|{d}": n for (t, d), n in sorted(tier_dir.items())},
        "n_genes_with_listed_library_item": len(listed_genes), "n_scored_pairs_scores_long": n_a, "n_scored_pairs_incl_incompatible": n_b,
        "n_genes_with_yes_agent": len({h['gene'] for h in hits_b if h['direction_compatible'] == 'yes'}),
        "n_genes_with_unresolved_agent": len({h['gene'] for h in hits_b if h['direction_compatible'] == 'unresolved'}),
        "agent_gene_pairs_compatible_or_unresolved": sum(1 for a in agent_map if a["direction"] in ("yes", "unresolved")),
        "of_which_outside_L_drug": len(outside),
        "agents_outside_L_drug_distinct": len({a['agent_id'] or a['agent'] for a in outside}),
        "route_counts": dict(collections.Counter(a["route"] for a in agent_map if a["direction"] in ("yes", "unresolved"))),
        "n_hits_csv_rows_cdg": len(hits_a), "missing_chembl_pieces": {k: len(v) for k, v in c.missing.items()},
        "n_paralog_pairs_selected": len(c.par_sel), "n_signed_edges_all": len(edges_all),
    }
    (RESULTS / "run_summary.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    log("run summary: " + json.dumps({k: v for k, v in summary.items() if k != "genes_not_attempted"})[:900])
    import versions
    dg_used = {l for r in recs for l in r["lineages"]}
    versions.collect(dg_used)
    log("results written")


if __name__ == "__main__":
    main()
