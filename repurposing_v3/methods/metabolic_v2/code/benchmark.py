"""Score the frozen screen against truth_set.csv.  This is the only script that reads the truth set,
and it runs after the protocol freeze, the scope declaration and every screen result are written.

Outputs
  results/benchmark.csv              one row per truth-set row (+ extra columns)
  results/benchmark_summary.json     recall numbers used in summary.md
"""
from __future__ import annotations

import csv
import json
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hgem_core as C   # noqa: E402

RESULTS, SHARED = C.RESULTS, C.SHARED


def norm(s: str) -> str:
    s = (s or "").lower().strip()
    s = re.sub(r"\(.*?\)", "", s)
    s = re.sub(r"\b(alpha|beta)-", "", s)
    s = re.sub(r"\b[dl]-", "", s)
    s = re.sub(r"^(sodium|glycerol|potassium)\s+", "", s)
    return re.sub(r"[^a-z0-9]+", "", s)


def read(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main():
    truth = read(SHARED / "truth_set.csv")
    scope = {r["truth_id"]: r for r in read(RESULTS / "scope_declaration.csv")}
    hits = read(RESULTS / "hits.csv")
    cov = {r["gene"]: r for r in read(RESULTS / "gene_coverage.csv")}
    by_gene = defaultdict(list)
    for h in hits:
        by_gene[h["gene"]].append(h)
    for g in by_gene:
        by_gene[g].sort(key=lambda h: int(h["rank_within_gene"]))
    by_intervention = defaultdict(set)
    for h in hits:
        by_intervention[norm(h["intervention"])].add(h["gene"])

    def tier1(h):
        return "route=true_bypass" in h["evidence_note"] and "needs a prodrug" not in h["caveats"] \
            and h["mechanism_class"] in ("bypass_supplementation", "cofactor_replacement")

    out_rows = []
    summ = dict(n_truth=len(truth))
    for t in truth:
        tid, gene = t["truth_id"], t["gene"]
        names = {norm(t["intervention"])} | {norm(a) for a in (t["aliases"] or "").split(";") if a.strip()}
        names.discard("")
        sc = scope[tid]
        c = cov.get(gene, {})
        gstatus = c.get("status", "gene_not_in_universe")
        matches = [h for h in by_gene.get(gene, []) if norm(h["intervention"]) in names]
        recovered = bool(matches)
        rank = min(int(h["rank_within_gene"]) for h in matches) if matches else ""
        t1 = [h for h in by_gene.get(gene, []) if tier1(h)]
        t1_rank = ""
        for i, h in enumerate(t1, start=1):
            if norm(h["intervention"]) in names:
                t1_rank = i
                break
        top = lambda k: bool(matches) and int(rank) <= k      # noqa: E731
        notes = []
        notes.append(f"gene status: {gstatus}")
        if gstatus == "modelled_defect":
            notes.append(f"KO loses {c.get('n_lost_KO')} precursor objectives ({c.get('lost_objectives_KO')}); growth-lethal KO: {c.get('growth_lethal_KO')}; "
                         f"isozyme-buffered: {c.get('gpr_buffered')}")
        gh = by_gene.get(gene, [])
        if gh:
            notes.append("top predictions for the gene: " + ", ".join(f"{h['intervention']} (#{h['rank_within_gene']}, {h['mechanism_class']})" for h in gh[:5]))
        else:
            notes.append("no hit for the gene")
        gapfilled_match = bool(matches) and "uptake route=gap_filled_passive" in matches[0]["evidence_note"]
        if gapfilled_match:
            notes.append("RECOVERED ONLY THROUGH THE GAP-FILLED UPTAKE (amendment A2): Human-GEM has no extracellular-to-cell transport reaction for this metabolite")
        if matches:
            m = matches[0]
            notes.append(f"matched hit: {m['intervention']} rank {m['rank_within_gene']} score {m['score_value']} ({m['mechanism_class']}); {m['evidence_note'][:200]}")
        elif t["label"] in ("negative", "negative_knowledge"):
            notes.append("not flagged by the method (correct)")
        other = sorted(g for g in by_intervention.get(norm(t["intervention"]), set()) if g != gene)
        if other and t["label"] in ("negative", "negative_knowledge"):
            notes.append("the same agent is flagged for other genes: " + ",".join(other[:12]))
        out_rows.append(dict(truth_id=tid, in_scope=sc["in_scope"], reason_if_out_of_scope="" if sc["in_scope"] == "true" else sc["reason"],
                             recovered=str(recovered).lower(), rank_within_gene=rank, top1=str(top(1)).lower(), top3=str(top(3)).lower(),
                             top5=str(top(5)).lower(), top10=str(top(10)).lower(), notes=" | ".join(notes),
                             gene=gene, intervention=t["intervention"], label=t["label"], evidence_tier=t["evidence_tier"],
                             scope_rule=sc["rule"], scope_reason=sc["reason"], gene_status=gstatus, n_hits_for_gene=len(gh),
                             rank_among_true_bypass_nutrients=t1_rank, recovered_without_gapfill=str(bool(matches) and not gapfilled_match).lower()))
    header = ["truth_id", "in_scope", "reason_if_out_of_scope", "recovered", "rank_within_gene", "top1", "top3", "top5", "top10",
              "notes", "gene", "intervention", "label", "evidence_tier", "scope_rule", "scope_reason", "gene_status",
              "n_hits_for_gene", "rank_among_true_bypass_nutrients", "recovered_without_gapfill"]
    with open(RESULTS / "benchmark.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=header)
        w.writeheader()
        w.writerows(out_rows)

    # --------------------------------------------------------------- summary numbers
    pos = [r for r in out_rows if r["label"] in ("positive_strict", "positive_weak")]
    pos_in = [r for r in pos if r["in_scope"] == "true"]
    neg = [r for r in out_rows if r["label"] in ("negative", "negative_knowledge")]
    neg_in = [r for r in neg if r["in_scope"] == "true"]
    def rate(rs, key):
        return f"{sum(1 for r in rs if r[key]=='true')}/{len(rs)}"
    summ.update(
        positives_total=len(pos), positives_in_scope=len(pos_in),
        recall_all_positives=rate(pos, "recovered"), recall_in_scope_positives=rate(pos_in, "recovered"),
        recall_in_scope_positives_without_gapfill=rate(pos_in, "recovered_without_gapfill"),
        top1_in_scope=rate(pos_in, "top1"), top3_in_scope=rate(pos_in, "top3"), top5_in_scope=rate(pos_in, "top5"),
        top10_in_scope=rate(pos_in, "top10"),
        recovered_rows=[(r["truth_id"], r["gene"], r["intervention"], r["rank_within_gene"]) for r in pos if r["recovered"] == "true"],
        missed_in_scope=[(r["truth_id"], r["gene"], r["intervention"], r["gene_status"]) for r in pos_in if r["recovered"] != "true"],
        negatives_flagged=[(r["truth_id"], r["gene"], r["intervention"], r["rank_within_gene"]) for r in neg if r["recovered"] == "true"],
        negatives_total=len(neg), negatives_in_scope=len(neg_in),
        symptomatic_flagged=[(r["truth_id"]) for r in out_rows if r["label"] == "symptomatic" and r["recovered"] == "true"],
    )
    (RESULTS / "benchmark_summary.json").write_text(json.dumps(summ, indent=2))
    print(json.dumps(summ, indent=2))


if __name__ == "__main__":
    main()
