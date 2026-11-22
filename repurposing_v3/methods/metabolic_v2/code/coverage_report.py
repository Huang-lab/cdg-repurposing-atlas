"""Coverage report of Stage 1: CDG genes and the whole gene set, before (raw Human-GEM) and after (cdgx primary).

Usage: .venv/bin/python -I code/coverage_report.py primary [raw]
Outputs: results/stage1/cdg_gene_coverage_<tag>.csv, results/stage1/coverage_summary.json
"""
from __future__ import annotations

import csv
import json
import pickle
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "stage1"


def cdg_map():
    gid = {r["symbol"]: r["ensembl_gene_id"] for r in csv.DictReader(open(ROOT / "extension" / "gene_ids.tsv"), delimiter="\t")}
    hg = {r["geneSymbols"]: r["genes"] for r in csv.DictReader(open(ROOT / "data" / "humangem_v2.1.1" / "genes.tsv"), delimiter="\t")}
    out = {}
    for r in csv.DictReader(open(ROOT.parent / "shared" / "cdg_gene_universe_v2.csv")):
        out[r["gene"]] = [r["ensembl_gene_id"]] + [x for x in (hg.get(r["gene"]), gid.get(r["gene"])) if x]
    return out


def summarize(tag):
    cov = pickle.load(open(ROOT / "build" / f"coverage_{tag}.pkl", "rb"))
    model_genes = {g for g, n in cov["gene_rxn_strict"].items() if n > 0}
    lost = {"strict": {}, "gprko": {}}
    cls = {o: c for o, _, c in cov["objectives"]}
    producible = [o for o, r in cov["res"].items() if r["producible"]]
    for oid, r in cov["res"].items():
        for mode in ("strict", "gprko"):
            for g in r[mode]:
                lost[mode].setdefault(g, []).append(oid)
    unm = {r["gene"]: r["category"] for r in csv.DictReader(open(ROOT / "extension" / "unmodelable_genes.csv"))}
    rows = []
    for sym, ids in sorted(cdg_map().items()):
        e = next((i for i in ids if i in model_genes), "")
        ls, lg = lost["strict"].get(e, []), lost["gprko"].get(e, [])
        rows.append(dict(gene=sym, ensembl_model=e, modelled=bool(e), n_lost_strict=len(ls), n_lost_gprko=len(lg),
                         lost_classes_strict=";".join(sorted(Counter(cls[o] for o in ls))),
                         lost_objectives_strict=";".join(ls), lost_objectives_gprko=";".join(lg),
                         unmodelable_category=unm.get(sym, "")))
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / f"cdg_gene_coverage_{tag}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    allg = sorted(model_genes)
    summ = dict(
        tag=tag, n_objectives=len(cov["objectives"]), n_producible=len(producible),
        not_producible=[o for o in cls if o not in producible],
        cdg=dict(n=len(rows), modelled=sum(r["modelled"] for r in rows),
                 with_lost_strict=sum(r["n_lost_strict"] > 0 for r in rows),
                 with_lost_gprko=sum(r["n_lost_gprko"] > 0 for r in rows),
                 unmodelable=sum(1 for r in rows if not r["modelled"])),
        all_model_genes=dict(n=len(allg), with_lost_strict=sum(1 for g in allg if lost["strict"].get(g)),
                             with_lost_gprko=sum(1 for g in allg if lost["gprko"].get(g))),
    )
    uni = ROOT.parent / "shared" / "library_v2" / "gene_universe.csv"
    if uni.exists():
        summ["universe_file_present"] = True
    return summ, rows


def main():
    res = {}
    for tag in sys.argv[1:]:
        if (ROOT / "build" / f"coverage_{tag}.pkl").exists():
            res[tag], _ = summarize(tag)
    with open(OUT / "coverage_summary.json", "w") as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
