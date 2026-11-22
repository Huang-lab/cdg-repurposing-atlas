"""Stage 5: measure how thin the annotation is, and run the labelled sensitivity checks.

Writes results/annotation_coverage.json and results/post_hoc_enzyme_precursor_extension.csv.
Everything here is descriptive; none of it changes hits.csv or any recall figure.

Usage:  .venv/bin/python -I code/measure.py
"""

from __future__ import annotations

import csv
import json
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import rules  # noqa: E402
from chebi import Chebi  # noqa: E402
from common import DATA, RESULTS, read_gene_map, write_csv  # noqa: E402


def read_csv(name):
    with open(RESULTS / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def ec_numbers(entry: dict) -> list[str]:
    pd = entry.get("proteinDescription", {})
    out = []
    for key in ("recommendedName", "submissionNames"):
        node = pd.get(key)
        nodes = [node] if isinstance(node, dict) else (node or [])
        for n in nodes:
            out += [e["value"] for e in n.get("ecNumbers", [])]
    for c in pd.get("contains", []) + pd.get("includes", []):
        out += [e["value"] for e in c.get("recommendedName", {}).get("ecNumbers", [])]
    return sorted(set(out))


def main() -> None:
    entries = json.loads((DATA / "uniprot" / "uniprot_entries.json").read_text(encoding="utf-8"))["entries"]
    chebi = Chebi(DATA / "chebi" / "chebi_lite.obo.gz")
    gene_rows = read_gene_map()
    acc_of = {}
    for r in gene_rows:
        acc_of.setdefault(r["gene"], r["uniprot_accession"])
    gsum = {r["gene"]: r for r in read_csv("gene_summary.csv")}
    table = read_csv("gene_cofactor_table.csv")
    t_by_gene: dict[str, list[dict]] = defaultdict(list)
    for t in table:
        t_by_gene[t["gene"]].append(t)

    out: dict = {}
    genes = sorted(acc_of)
    out["n_genes"] = len(genes)

    # ---- glycosyltransferases (EC 2.4) and their metal annotation
    gt = [g for g in genes if any(e.startswith("2.4.") for e in ec_numbers(entries[acc_of[g]]))]
    out["n_glycosyltransferase_ec24"] = len(gt)

    def kinds(g):
        return {(t["family"], k) for t in t_by_gene[g] for k in t["evidence_kinds"].split(";")}

    def strength_of(g, fam, kind):
        for t in t_by_gene[g]:
            if t["family"] == fam and kind in t["evidence_kinds"].split(";"):
                return t["evidence_strength"]
        return None

    mn_comment_exp = [g for g in genes if strength_of(g, "manganese", "cofactor_comment") == "experimental"]
    # strength per kind needs the long table
    long = read_csv("evidence_long.csv")
    cof_mn = defaultdict(set)
    for r in long:
        if r["kind"] == "cofactor_comment" and r["family"] == "manganese":
            cof_mn[r["gene"]].add(r["strength"])
    mn_exp = sorted(g for g, s in cof_mn.items() if "experimental" in s)
    mn_sim_only = sorted(g for g, s in cof_mn.items() if "experimental" not in s)
    bind_mn_only = sorted(
        g
        for g in genes
        if any(
            t["family"] == "manganese"
            and "binding_ligand" in t["evidence_kinds"]
            and "cofactor_comment" not in t["evidence_kinds"]
            for t in t_by_gene[g]
        )
    )
    out["manganese_cofactor_comment_genes"] = len(cof_mn)
    out["manganese_cofactor_comment_experimental"] = len(mn_exp)
    out["manganese_cofactor_comment_similarity_or_curator_only"] = len(mn_sim_only)
    out["manganese_binding_site_without_cofactor_comment"] = len(bind_mn_only)
    del mn_comment_exp, kinds
    gt_with_any_cofactor_comment = [g for g in gt if gsum[g]["has_cofactor_comment"] == "yes"]
    gt_mn_comment = [g for g in gt if g in cof_mn]
    uniprot_kinds = {"cofactor_comment", "binding_ligand"}

    def has_uniprot_metal_or_ion(g: str) -> bool:
        return any(
            (t["family"] in ("manganese", "zinc", "cobalt", "copper", "iron", "nickel") or t["class"] == "ubiquitous")
            and uniprot_kinds & set(t["evidence_kinds"].split(";"))
            for t in t_by_gene[g]
        )

    gt_no_metal = [g for g in gt if not has_uniprot_metal_or_ion(g)]
    gt_no_cofactor_comment = [g for g in gt if gsum[g]["has_cofactor_comment"] != "yes"]
    out["glycosyltransferase_with_any_cofactor_comment"] = len(gt_with_any_cofactor_comment)
    out["glycosyltransferase_with_manganese_cofactor_comment"] = len(gt_mn_comment)
    out["glycosyltransferase_with_manganese_comment_experimental"] = len([g for g in gt_mn_comment if g in mn_exp])
    out["glycosyltransferase_without_any_cofactor_comment"] = len(gt_no_cofactor_comment)
    out["glycosyltransferase_without_any_uniprot_metal_or_ion_cofactor_or_binding_record"] = len(gt_no_metal)

    # ---- overall coverage by evidence kind (genes)
    kind_genes = defaultdict(set)
    for r in long:
        kind_genes[r["kind"]].add(r["gene"])
    out["genes_by_evidence_kind"] = {k: len(v) for k, v in sorted(kind_genes.items())}
    elig = [r for r in table if r["excluded_from_hits"] == "no"]
    uniprot_elig_genes = {r["gene"] for r in elig if int(r["best_tier"]) <= 5}
    out["genes_with_uniprot_derived_eligible_candidate_tier1to5"] = len(uniprot_elig_genes)
    out["genes_with_cofactor_comment_any_chemical"] = len(kind_genes["cofactor_comment"])
    out["genes_with_nonubiquitous_cofactor_comment"] = len(
        {
            r["gene"]
            for r in table
            if "cofactor_comment" in r["evidence_kinds"].split(";") and r["excluded_from_hits"] == "no"
        }
    )
    out["genes_with_experimental_cofactor_comment_nonubiquitous"] = len(
        {
            r["gene"]
            for r in long
            if r["kind"] == "cofactor_comment"
            and r["strength"] == "experimental"
            and r["class"] in ("trace_metal", "vitamin_derived_cofactor")
        }
    )

    # ---- actionable genes (protocol 6.3)
    hits = read_csv("hits.csv")
    supp_labels = {t["candidate"]: t for t in table}
    act_rows = set()
    act_genes = set()
    fam_flags = {}
    for t in table:
        if t["family"]:
            fam_flags[t["candidate"]] = (
                t["dietary_supplement"],
                "yes" if t["approved_drug_form"].startswith("yes") else "no",
            )
    for h in hits:
        if h["direction_compatible"] != "yes":
            continue
        tier = int(h["evidence_note"].split(":")[0].replace("tier", "").strip())
        flags = fam_flags.get(h["intervention"])
        if tier <= 4 and flags and (flags[0] == "yes" or flags[1] == "yes"):
            act_rows.add((h["gene"], h["mechanism_label"]))
            act_genes.add(h["gene"])
    out["actionable_rows_yes_tier1to4_supplement_or_approved"] = len(act_rows)
    out["actionable_genes_yes_tier1to4_supplement_or_approved"] = len(act_genes)
    act5 = set()
    for h in hits:
        if h["direction_compatible"] == "yes":
            tier = int(h["evidence_note"].split(":")[0].replace("tier", "").strip())
            flags = fam_flags.get(h["intervention"])
            if tier <= 5 and flags and (flags[0] == "yes" or flags[1] == "yes"):
                act5.add(h["gene"])
    out["actionable_genes_yes_tier1to5_supplement_or_approved"] = len(act5)
    del supp_labels

    # ---- hit counts by tier and direction
    cnt = Counter()
    for h in hits:
        tier = int(h["evidence_note"].split(":")[0].replace("tier", "").strip())
        cnt[(tier, h["direction_compatible"])] += 1
    out["hits_by_tier_and_direction"] = {f"tier{t}_{d}": n for (t, d), n in sorted(cnt.items())}
    out["genes_with_hit_by_tier_yes"] = {
        f"tier{t}": len(
            {
                h["gene"]
                for h in hits
                if h["direction_compatible"] == "yes"
                and int(h["evidence_note"].split(":")[0].replace("tier", "").strip()) == t
            }
        )
        for t in range(1, 7)
    }

    # ---- sensitivity: DHDDS and NUS1 rows treated as restore rows instead of unresolved
    dhdds_nus1_unres = [h for h in hits if h["gene"] in ("DHDDS", "NUS1") and h["direction_compatible"] == "unresolved"]
    out["sensitivity_dhdds_nus1_restore_would_turn_unresolved_into_yes"] = len(dhdds_nus1_unres)

    # ---- post-hoc: nucleotide-sugar precursor rule extended from transporters to all enzyme rows
    ext = []
    for g in genes:
        acc = acc_of[g]
        if gsum[g]["transporter"] == "yes":
            continue
        fams = defaultdict(set)
        for c in entries[acc].get("comments", []):
            if c["commentType"] != "CATALYTIC ACTIVITY":
                continue
            for x in c["reaction"].get("reactionCrossReferences", []):
                if x["database"] == "ChEBI":
                    pf = rules.precursor_family(x["id"], chebi.closure(x["id"]))
                    if pf:
                        fams[pf].add(chebi.name.get(chebi.canonical(x["id"]), x["id"]))
        for fam, names in sorted(fams.items()):
            ext.append(
                {
                    "gene": g,
                    "uniprot_accession": acc,
                    "precursor_family": fam,
                    "nucleotide_sugar_participants": "; ".join(sorted(names)),
                    "note": "post-hoc extension of the transporter rule to an enzyme row; not part of the frozen method",
                }
            )
    if ext:
        write_csv(RESULTS / "post_hoc_enzyme_precursor_extension.csv", ext, list(ext[0].keys()))
    out["post_hoc_enzyme_rows_with_nucleotide_sugar_precursor"] = len({e["gene"] for e in ext})
    out["post_hoc_enzyme_precursor_pairs"] = len(ext)
    out["post_hoc_enzyme_precursor_by_family"] = dict(Counter(e["precursor_family"] for e in ext))

    (RESULTS / "annotation_coverage.json").write_text(json.dumps(out, indent=1, sort_keys=True), encoding="utf-8")
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
