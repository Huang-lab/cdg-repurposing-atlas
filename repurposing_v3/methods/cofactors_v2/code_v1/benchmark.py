"""Stage 4: score the benchmark against the truth set (PROTOCOL.md section 8).

Run only after results/scope_declaration.sha256 exists (the scope was declared first).
Writes results/benchmark.csv, results/benchmark_negative_hits.csv and the labelled post-hoc
check results/post_hoc_enzyme_substrate_check.csv (not part of the frozen method).

Usage:  .venv/bin/python -I code/benchmark.py
"""

from __future__ import annotations

import csv
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import rules  # noqa: E402
import vocab as V  # noqa: E402
from chebi import Chebi  # noqa: E402
from common import DATA, RESULTS, TRUTH_SET, sha256_file, write_csv  # noqa: E402
from resolver import ChemResolver  # noqa: E402
from scope import components  # noqa: E402

BENCH_COLUMNS = [
    "truth_id",
    "in_scope",
    "reason_if_out_of_scope",
    "recovered",
    "rank_within_gene",
    "top1",
    "top3",
    "top5",
    "top10",
    "notes",
]


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def check_scope_frozen() -> None:
    line = (RESULTS / "scope_declaration.sha256").read_text(encoding="utf-8").split()[0]
    if sha256_file(RESULTS / "scope_declaration.csv") != line:
        raise SystemExit("scope_declaration.csv changed after its hash was stored; refusing to score")


def main() -> None:
    check_scope_frozen()
    truth = read_csv(TRUTH_SET)
    scope = {r["truth_id"]: r for r in read_csv(RESULTS / "scope_declaration.csv")}
    posthoc_rows = {r["truth_id"]: r for r in posthoc(truth, scope)}
    hits = read_csv(RESULTS / "hits.csv")
    table = read_csv(RESULTS / "gene_cofactor_table.csv")
    label_to_family = {f["label"]: f["key"] for f in V.FAMILIES}
    by_gene: dict[str, list[dict]] = {}
    for h in hits:
        h = dict(h)
        h["family"] = label_to_family.get(h["intervention"])
        by_gene.setdefault(h["gene"], []).append(h)
    table_by_gene: dict[str, list[dict]] = {}
    for t in table:
        table_by_gene.setdefault(t["gene"], []).append(t)

    bench = []
    neg_rows = []
    for row in truth:
        tid = row["truth_id"]
        sc = scope[tid]
        gene = row["gene"]
        comps = components(row["intervention"], row["aliases"])
        fams = [c["family"] for c in comps if c["family"]]
        gh = by_gene.get(gene, [])
        matched = [h for h in gh if h["family"] in fams]
        yes = sorted(
            (h for h in matched if h["direction_compatible"] == "yes"), key=lambda h: int(h["rank_within_gene"])
        )
        recovered = bool(yes)
        best = yes[0] if yes else None
        rank = int(best["rank_within_gene"]) if best else ""
        notes = []
        notes.append(f"label {row['label']}; truth mechanism {row['mechanism_class']}")
        notes.append(
            "components: " + ", ".join(f"{c['text']}->{c['family'] or 'not a nutrient family'}" for c in comps)
        )
        if len(comps) > 1:
            notes.append(
                "component outcome: "
                + ", ".join(
                    f"{c['text']}: "
                    + (
                        "not a nutrient family"
                        if not c["family"]
                        else ("matched" if any(h["family"] == c["family"] for h in matched) else "no hit")
                    )
                    for c in comps
                )
            )
        if tid in posthoc_rows:
            ph = posthoc_rows[tid]
            notes.append(
                "post-hoc (not in any recall figure): a participant or nucleotide-sugar-precursor rule extended to this enzyme row would "
                + (
                    "see this nutrient"
                    if "yes"
                    in (
                        ph["free_nutrient_is_a_reaction_participant"],
                        ph["nutrient_is_salvage_precursor_of_a_reaction_nucleotide_sugar"],
                    )
                    else "not see this nutrient"
                )
            )
        if matched:
            notes.append(
                "matching hits: "
                + "; ".join(
                    f"{h['intervention']} [{h['mechanism_label']}] direction {h['direction_compatible']}, rank {h['rank_within_gene']}, {h['evidence_note'][:70]}"
                    for h in sorted(matched, key=lambda h: int(h["rank_within_gene"]))
                )
            )
            if not recovered:
                notes.append("matched but not direction yes: counted as not recovered")
        gene_rows = sorted({h["mechanism_label"] for h in gh})
        if gh:
            top = sorted(gh, key=lambda h: (h["mechanism_label"], int(h["rank_within_gene"])))
            first = [h for h in top if int(h["rank_within_gene"]) == 1]
            notes.append(
                f"gene has {len(gh)} hits over {len(gene_rows)} row(s); rank-1 hit(s): "
                + "; ".join(f"{h['intervention']} ({h['direction_compatible']})" for h in first[:3])
            )
        else:
            notes.append("gene has no hit")
        if not recovered and fams:
            cand = sorted({t["candidate"] for t in table_by_gene.get(gene, []) if t["excluded_from_hits"] == "no"})
            excl = sorted({t["candidate"] for t in table_by_gene.get(gene, []) if t["excluded_from_hits"] == "yes"})
            if not matched:
                notes.append(
                    "miss: no UniProt, transport or CTD evidence links this nutrient family to the gene; "
                    f"eligible candidates in the table: {', '.join(cand) or 'none'}; excluded ubiquitous or non-nutrient entries: {', '.join(excl) or 'none'}"
                )
        if not fams:
            notes.append("intervention is not a nutrient or cofactor family, so the sweep cannot produce it")
        bench.append(
            {
                "truth_id": tid,
                "in_scope": sc["in_scope"],
                "reason_if_out_of_scope": "" if sc["in_scope"] == "true" else sc["reason"],
                "recovered": "true" if recovered else "false",
                "rank_within_gene": rank,
                "top1": "true" if recovered and rank <= 1 else "false",
                "top3": "true" if recovered and rank <= 3 else "false",
                "top5": "true" if recovered and rank <= 5 else "false",
                "top10": "true" if recovered and rank <= 10 else "false",
                "notes": " | ".join(notes),
            }
        )
        if row["label"] in ("negative", "negative_knowledge"):
            neg_rows.append(
                {
                    "truth_id": tid,
                    "gene": gene,
                    "intervention": row["intervention"],
                    "label": row["label"],
                    "n_matching_hits": len(matched),
                    "matching_hits": "; ".join(
                        f"{h['intervention']} ({h['direction_compatible']}, rank {h['rank_within_gene']})"
                        for h in matched
                    ),
                    "all_hits_on_gene": "; ".join(
                        f"{h['intervention']} ({h['direction_compatible']}, rank {h['rank_within_gene']})"
                        for h in sorted(gh, key=lambda h: int(h["rank_within_gene"]))[:6]
                    )
                    or "none",
                }
            )
    write_csv(RESULTS / "benchmark.csv", bench, BENCH_COLUMNS)
    write_csv(
        RESULTS / "benchmark_negative_hits.csv",
        neg_rows,
        ["truth_id", "gene", "intervention", "label", "n_matching_hits", "matching_hits", "all_hits_on_gene"],
    )

    # ---- recall summary
    lab = {r["truth_id"]: r["label"] for r in truth}
    pos = [b for b in bench if lab[b["truth_id"]] in ("positive_strict", "positive_weak")]
    strict_scope = [b for b in pos if b["in_scope"] == "true"]
    broad = [b for b in pos if scope[b["truth_id"]]["nutrient_family_row"] == "yes"]
    summary = {
        "positives_total": len(pos),
        "in_scope_positives": len(strict_scope),
        "in_scope_recovered": sum(1 for b in strict_scope if b["recovered"] == "true"),
        "in_scope_top1": sum(1 for b in strict_scope if b["top1"] == "true"),
        "in_scope_top3": sum(1 for b in strict_scope if b["top3"] == "true"),
        "in_scope_top5": sum(1 for b in strict_scope if b["top5"] == "true"),
        "in_scope_top10": sum(1 for b in strict_scope if b["top10"] == "true"),
        "in_scope_ids": [b["truth_id"] for b in strict_scope],
        "in_scope_recovered_ids": [b["truth_id"] for b in strict_scope if b["recovered"] == "true"],
        "broad_nutrient_positives": len(broad),
        "broad_recovered": sum(1 for b in broad if b["recovered"] == "true"),
        "broad_recovered_ids": [b["truth_id"] for b in broad if b["recovered"] == "true"],
        "broad_missed_ids": [b["truth_id"] for b in broad if b["recovered"] != "true"],
        "negative_hits": sum(int(n["n_matching_hits"]) for n in neg_rows),
        "all_positive_recovered_ids": [b["truth_id"] for b in pos if b["recovered"] == "true"],
    }
    (RESULTS / "benchmark_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary, indent=1))
    for b in bench:
        if scope[b["truth_id"]]["nutrient_family_row"] == "yes":
            print(b["truth_id"], b["in_scope"], b["recovered"], b["rank_within_gene"], "|", b["notes"][:330])


def posthoc(truth, scope) -> list[dict]:
    """Post-hoc, labelled: would a participant or nucleotide-sugar precursor rule on enzyme rows have seen the nutrient?"""
    entries = json.loads((DATA / "uniprot" / "uniprot_entries.json").read_text(encoding="utf-8"))["entries"]
    chebi = Chebi(DATA / "chebi" / "chebi_lite.obo.gz")
    resolver = ChemResolver(chebi)
    with open(RESULTS / "gene_summary.csv", newline="", encoding="utf-8") as fh:
        acc_of = {r["gene"]: r["uniprot_accession"] for r in csv.DictReader(fh)}
    rows = []
    for t in truth:
        sc = scope[t["truth_id"]]
        if sc["nutrient_family_row"] != "yes" or sc["in_scope"] == "true":
            continue
        acc = acc_of[t["gene"]]
        fams = [f for f in sc["families"].split(";") if f != "none"]
        direct, precursor = set(), set()
        participants = []
        for c in entries[acc].get("comments", []):
            if c["commentType"] != "CATALYTIC ACTIVITY":
                continue
            for x in c["reaction"].get("reactionCrossReferences", []):
                if x["database"] != "ChEBI":
                    continue
                participants.append(x["id"])
                res = resolver.resolve(x["id"])
                if res["family"] in fams:
                    direct.add(res["family"])
                pf = rules.precursor_family(x["id"], chebi.closure(x["id"]))
                if pf in fams:
                    precursor.add(pf)
        rows.append(
            {
                "truth_id": t["truth_id"],
                "gene": t["gene"],
                "intervention": t["intervention"],
                "families": ";".join(fams),
                "free_nutrient_is_a_reaction_participant": "yes" if direct else "no",
                "nutrient_is_salvage_precursor_of_a_reaction_nucleotide_sugar": "yes" if precursor else "no",
                "n_reaction_participants": len(set(participants)),
                "note": "post-hoc, run after the truth set was opened; not part of the frozen method and not in any recall figure",
            }
        )
    write_csv(RESULTS / "post_hoc_enzyme_substrate_check.csv", rows, list(rows[0].keys()))
    return rows


if __name__ == "__main__":
    main()
