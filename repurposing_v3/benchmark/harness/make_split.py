#!/usr/bin/env python
"""Cluster-level split of the external truth into dev, sealed A and sealed B (coordinator only).

Usage: python -I make_split.py <truth_v2_all.csv> <shared_dir> <private_dir> --cdg-genes <cdg_gene_universe_v2.csv>
                               [--seed 20261119] [--fractions 0.4 0.3 0.3] [--tries 30000]

Design
- Genes that share a disorder (same disorder id, or the same disorder name when there is no id) form one cluster, because they share treatments;
  a cluster is never split across blocks, so that dev cannot teach the sealed blocks.
- Genes of the mitochondrial genome (MT-*) are removed from dev and sealed and written to truth_v2_excluded_mtdna.csv (private):
  no method models them, and their treatments are copied from one or two disorders to 19 genes.
- CDG genes must not be present (checked).
- The assignment of clusters to blocks is a seeded random search for the most balanced split in positive pairs, mechanism classes,
  strict positives and contraindicated pairs; the search never sees which intervention is which, only counts.
- Writes truth_v2_dev.csv (with a cluster_id column) and SEALED_HASHES.txt into <shared_dir>, and truth_v2_sealed_A.csv,
  truth_v2_sealed_B.csv, truth_v2_excluded_mtdna.csv, cluster_map.csv and split_report.json into <private_dir>.
"""
import argparse
import csv
import hashlib
import json
import random
import re
from collections import defaultdict
from pathlib import Path

POS = ("positive_strict", "positive_weak")


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def clusters_of(rows):
    parent = {}

    def find(x):
        while parent.setdefault(x, x) != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    by_key = defaultdict(set)
    for r in rows:
        find(r["gene"])
        keys = [k.strip() for k in re.split(r"[;|,]\s*", r.get("disorder_ids", "")) if k.strip()]
        keys = keys or [r.get("disorder", "").strip().lower() or r["gene"]]
        for k in keys:
            by_key[k].add(r["gene"])
    for genes in by_key.values():
        genes = sorted(genes)
        for g in genes[1:]:
            union(genes[0], g)
    comp = defaultdict(set)
    for g in {r["gene"] for r in rows}:
        comp[find(g)].add(g)
    out = {}
    for i, genes in enumerate(sorted(comp.values(), key=lambda s: sorted(s)[0])):
        for g in genes:
            out[g] = f"CL{i + 1:03d}"
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("truth", type=Path)
    ap.add_argument("shared", type=Path)
    ap.add_argument("private", type=Path)
    ap.add_argument("--seed", type=int, default=20261119)
    ap.add_argument("--fractions", type=float, nargs=3, default=[0.4, 0.3, 0.3])
    ap.add_argument("--tries", type=int, default=30000)
    ap.add_argument("--cdg-genes", type=Path, required=True)
    a = ap.parse_args()
    with a.truth.open(newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh)
        fields = list(rd.fieldnames)
        rows = list(rd)
    with a.cdg_genes.open(newline="", encoding="utf-8") as fh:
        cdg = {r.get("gene") or r.get("hgnc_symbol") or r.get("symbol") for r in csv.DictReader(fh)}
    bad = sorted({r["gene"] for r in rows} & cdg)
    if bad:
        raise SystemExit(f"CDG genes present in the external truth: {bad[:10]}")
    mt = [r for r in rows if r["gene"].startswith("MT-")]
    rows = [r for r in rows if not r["gene"].startswith("MT-")]
    cmap = clusters_of(rows)
    for r in rows:
        r["cluster_id"] = cmap[r["gene"]]
    fields_out = fields + (["cluster_id"] if "cluster_id" not in fields else [])

    cl_rows = defaultdict(list)
    for r in rows:
        cl_rows[r["cluster_id"]].append(r)
    cl_ids = sorted(cl_rows)
    classes = sorted({r["mechanism_class"] or "other" for r in rows if r["label"] in POS})

    def stat(rs):
        pos = [r for r in rs if r["label"] in POS]
        return {"pos": len(pos), "strict": sum(1 for r in pos if r["label"] == "positive_strict"),
                "contra": sum(1 for r in rs if r["label"] == "contraindicated"),
                "cls": {c: sum(1 for r in pos if (r["mechanism_class"] or "other") == c) for c in classes}}

    S = {c: stat(cl_rows[c]) for c in cl_ids}
    tot = {"pos": sum(S[c]["pos"] for c in cl_ids), "strict": sum(S[c]["strict"] for c in cl_ids),
           "contra": sum(S[c]["contra"] for c in cl_ids),
           "cls": {k: sum(S[c]["cls"][k] for c in cl_ids) for k in classes}}
    f = a.fractions

    def loss(assign):
        acc = [{"pos": 0, "strict": 0, "contra": 0, "cls": {k: 0 for k in classes}} for _ in range(3)]
        for c, b in assign.items():
            acc[b]["pos"] += S[c]["pos"]
            acc[b]["strict"] += S[c]["strict"]
            acc[b]["contra"] += S[c]["contra"]
            for k in classes:
                acc[b]["cls"][k] += S[c]["cls"][k]
        v = 0.0
        for b in range(3):
            v += abs(acc[b]["pos"] / tot["pos"] - f[b])
            v += 0.5 * abs(acc[b]["strict"] / max(1, tot["strict"]) - f[b])
            v += 0.3 * abs(acc[b]["contra"] / max(1, tot["contra"]) - f[b])
            for k in classes:
                if tot["cls"][k]:
                    v += (tot["cls"][k] / tot["pos"]) * abs(acc[b]["cls"][k] / tot["cls"][k] - f[b])
        return v

    rng = random.Random(a.seed)
    best, best_loss = None, 1e9
    for _ in range(a.tries):
        assign = {c: rng.choices((0, 1, 2), weights=f)[0] for c in cl_ids}
        lv = loss(assign)
        if lv < best_loss:
            best, best_loss = assign, lv
    names = ["dev", "A", "B"]
    a.shared.mkdir(parents=True, exist_ok=True)
    a.private.mkdir(parents=True, exist_ok=True)
    outs = {"dev": a.shared / "truth_v2_dev.csv", "A": a.private / "truth_v2_sealed_A.csv", "B": a.private / "truth_v2_sealed_B.csv"}
    report = {"seed": a.seed, "fractions": f, "tries": a.tries, "best_loss": best_loss, "n_clusters": len(cl_ids),
              "n_genes": len(cmap), "excluded_mtdna_rows": len(mt), "blocks": {}}
    for k, name in enumerate(names):
        sel = [r for r in rows if best[r["cluster_id"]] == k]
        with outs[name].open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=fields_out, lineterminator="\n", extrasaction="ignore")
            w.writeheader()
            w.writerows(sel)
        st = stat(sel)
        report["blocks"][name] = {"clusters": sum(1 for c in cl_ids if best[c] == k), "genes": len({r["gene"] for r in sel}),
                                  "rows": len(sel), "positives": st["pos"], "strict": st["strict"], "contraindicated": st["contra"],
                                  "positive_by_class": st["cls"]}
    with (a.private / "truth_v2_excluded_mtdna.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(mt)
    with (a.private / "cluster_map.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["gene", "cluster_id", "block"])
        for g, c in sorted(cmap.items()):
            w.writerow([g, c, names[best[c]]])
    (a.private / "split_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    hashes = [f"{sha256(outs['A'])}  truth_v2_sealed_A.csv", f"{sha256(outs['B'])}  truth_v2_sealed_B.csv",
              f"{sha256(outs['dev'])}  truth_v2_dev.csv"]
    (a.shared / "SEALED_HASHES.txt").write_text("\n".join(hashes) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
