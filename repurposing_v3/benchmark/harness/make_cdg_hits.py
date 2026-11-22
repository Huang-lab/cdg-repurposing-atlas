#!/usr/bin/env python
"""CDG nutrient and cofactor hit table from the release ranker (coordinator tool).

Usage: python -I make_cdg_hits.py --release <release scores_long.csv.gz> --specific <residual scores_long.csv.gz of the specific-only part>
           --library-dir <library_v2> --truth-all <truth files used to count popularity> --truth-cdg <truth_cdg33_mapped.csv>
           --cofactor-components <score_components.csv.gz> --metabolic-hits <metabolic hits.csv> --rescue-map <cdg_gene_rescue_map.csv>
           --shortlist <shortlist.csv> --out <cdg_nutrient_hits_v3.csv> [--top 10] [--specific-top 5]

For each CDG gene the table lists the top `top` items of the release ranker and the top `specific-top` items by gene-specific evidence
(the ranker's score with the popularity and contraindication prior terms removed, only items above the gene's baseline level).
Columns document where each hit comes from, so that a reader can tell a generic prior item from a mechanistic one.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import score as S  # noqa: E402

COMPONENTS = ["keyword", "km", "product", "pathway_product", "transported", "pathway", "tier"]
BULK = {"H+", "H2O", "O2", "CO2", "HCO3-", "phosphate", "diphosphate"}   # reaction participants that are not supplements
COMP_LABEL = {"keyword": "UniProt cofactor", "km": "Km-shifting variant near the site", "product": "reaction product", "pathway_product": "pathway end product",
              "transported": "transported substrate", "pathway": "pathway member", "tier": "CTD or annotation tier"}


def clean(s) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", str(s))).strip()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", required=True, type=Path)
    ap.add_argument("--specific", required=True, type=Path)
    ap.add_argument("--library-dir", required=True, type=Path)
    ap.add_argument("--truth-all", nargs="+", required=True, type=Path)
    ap.add_argument("--truth-cdg", required=True, type=Path)
    ap.add_argument("--cofactor-components", required=True, type=Path)
    ap.add_argument("--metabolic-hits", required=True, type=Path)
    ap.add_argument("--rescue-map", required=True, type=Path)
    ap.add_argument("--shortlist", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--top", type=int, default=10)
    ap.add_argument("--specific-top", type=int, default=5)
    a = ap.parse_args()

    lib_ids = S.load_library_ids(a.library_dir, ["L_nutr"])
    canon = S.Canon(lib_ids, S.read_table(a.library_dir / "equivalence.csv"))
    names = pd.read_csv(a.library_dir / "L_nutr.csv", usecols=["intervention_id", "name"]).set_index("intervention_id")["name"].to_dict()
    members: dict[str, list[str]] = {}
    for i in lib_ids:
        members.setdefault(canon(i), []).append(i)

    def label(c: str) -> str:
        m = sorted(members[c], key=lambda x: int(x.split(":")[1]))
        return clean(names.get(m[0], m[0]))

    def load_scores(path: Path) -> pd.DataFrame:
        d = S.read_table(path, usecols=["gene", "intervention_id", "score"])
        d = d[d["intervention_id"].isin(lib_ids)].copy()
        d["score"] = pd.to_numeric(d["score"], errors="coerce")
        d = d.dropna(subset=["score"])
        d["c"] = d["intervention_id"].map(canon)
        return d.groupby(["gene", "c"], as_index=False)["score"].max()

    gu = pd.read_csv(a.library_dir / "gene_universe.csv")
    cdg = sorted(set(gu.loc[gu["in_cdg198"] == "yes", "hgnc_symbol"]))
    rel = load_scores(a.release)
    rel = rel[rel["gene"].isin(cdg)].copy()
    rel["release_rank"] = rel.groupby("gene")["score"].rank(method="min", ascending=False).astype(int)
    spec = load_scores(a.specific)
    spec = spec[spec["gene"].isin(cdg)].copy()
    spec["specific_rank"] = spec.groupby("gene")["score"].rank(method="min", ascending=False).astype(int)
    spec = spec.rename(columns={"score": "specific_score"})

    # popularity counts on all labelled clusters
    train = S.load_truth(list(a.truth_all))
    tp = train[train["label"].isin(S.POS_LABELS) & train["intervention_id"].isin(lib_ids)].copy()
    tp["c"] = tp["intervention_id"].map(canon)
    pop_count = tp.drop_duplicates(["cluster_id", "c"]).groupby("c").size().to_dict()

    known = S.load_truth([a.truth_cdg])
    known["c"] = known["intervention_id"].map(lambda i: canon(i) if i in lib_ids else None)
    known_label = {(g, c): lab for g, c, lab in zip(known["gene"], known["c"], known["label"]) if c is not None}

    comp = pd.read_csv(a.cofactor_components)
    comp = comp[comp["intervention_id"].isin(lib_ids)].copy()
    comp["c"] = comp["intervention_id"].map(canon)
    comp_by = {}
    for (g, c), sub in comp.groupby(["gene", "c"]):
        r = sub.sort_values("score", ascending=False).iloc[0]
        kinds = [COMP_LABEL[k] for k in COMPONENTS if pd.notna(r.get(k)) and float(r.get(k)) != 0.0 and not (k == "tier" and float(r[k]) <= 0)]
        comp_by[(g, c)] = (float(r["score"]), "; ".join(kinds), clean(r.get("notes", ""))[:220])

    met = pd.read_csv(a.metabolic_hits)
    # a flux-model hit whose library item is an equivalence group carries all member ids joined by ";" (galactose, fucose): keep it through its first library member
    met["intervention_id"] = [next((p for p in str(x).split(";") if p in lib_ids), None) for x in met["intervention_id"]]
    met = met.dropna(subset=["intervention_id"]).copy()
    met["c"] = met["intervention_id"].map(canon)
    met_by = {(g, c): (float(v), clean(n)[:200]) for g, c, v, n in zip(met["gene"], met["c"], met["score_value"], met["evidence_note"])}

    adj = S.adjacency_frame(a.library_dir / "baseline_adjacency.csv.gz")
    adj["c"] = adj["intervention_id"].map(lambda i: canon(i) if i in lib_ids else None)
    adj_pairs = {(g, c) for g, c in zip(adj["gene"], adj["c"]) if c is not None}

    rescue = pd.read_csv(a.rescue_map, usecols=["gene", "mechanism_label", "biochemical_defect", "pathway_category"]).drop_duplicates("gene").set_index("gene")

    sl = pd.read_csv(a.shortlist)
    sl_map = {}
    manual = {"uridine": "N:1552", "uracil": "N:1549", "cytidine": "N:884", "zinc": "N:1581", "lactose": "N:1171", "ADP-mannose": "N:724",
              "glucose-1,6-bisphosphate": "N:1024", "D-mannose": "N:1227", "D-galactose": "N:1012", "L-fucose": "N:1590",
              "N-acetyl-D-glucosamine": "N:1264", "manganese": "N:1217"}
    for _, r in sl.iterrows():
        iid = manual.get(r["intervention"])
        if iid:
            sl_map[(r["gene"], canon(iid))] = (r["tier"], r["novelty_verdict"], r["evidence_level"], r["pair_id"])

    sel = []
    for g in cdg:
        sub = rel[rel["gene"] == g].sort_values(["release_rank", "c"])
        top = sub.head(a.top)
        for _, r in top.iterrows():
            sel.append((g, r["c"], "release_top"))
        ss = spec[(spec["gene"] == g) & ~spec["c"].map(lambda c: label(c) in BULK)].sort_values(["specific_rank", "c"]).head(a.specific_top)
        for _, r in ss.iterrows():
            sel.append((g, r["c"], "specific_top"))
    for (g, c) in met_by:   # every flux-model bypass lead of a CDG gene is listed, flagged as not validated on the sealed test
        if g in set(cdg) and (g, c) in set(zip(rel["gene"], rel["c"])):
            sel.append((g, c, "bypass_model"))
    seen = {}
    for g, c, why in sel:
        seen.setdefault((g, c), set()).add(why)
    rel_idx = rel.set_index(["gene", "c"])
    spec_idx = spec.set_index(["gene", "c"])
    rows = []
    for (g, c), why in seen.items():
        rr = rel_idx.loc[(g, c)]
        sp = spec_idx.loc[(g, c)] if (g, c) in spec_idx.index else None
        cf = comp_by.get((g, c))
        mt = met_by.get((g, c))
        kl = known_label.get((g, c), "")
        bulk = label(c) in BULK
        slr = sl_map.get((g, c))
        pc = int(pop_count.get(c, 0))
        evid = []
        if cf and cf[1]:
            evid.append("cofactor sweep: " + cf[1])
        if mt:
            evid.append(f"bypass model: restores {mt[0]:.2f}")
        if (g, c) in adj_pairs:
            evid.append("reaction adjacency")
        if bulk:
            klass = "reaction participant, not a supplement"
        elif kl:
            klass = f"known in 33-row CDG truth ({kl})"
        elif not evid and pc >= 5:
            klass = "generic prior only"
        elif cf and cf[1] and cf[1] != "CTD or annotation tier":
            klass = "specific, mechanistic"
        elif cf and cf[1]:
            klass = "specific, annotation tier only"
        elif mt:
            klass = "specific, bypass model"
        elif (g, c) in adj_pairs:
            klass = "specific, reaction adjacency"
        else:
            klass = "weak prior"
        rows.append(dict(
            gene=g, mechanism_label=rescue.loc[g, "mechanism_label"] if g in rescue.index else "",
            biochemical_defect=rescue.loc[g, "biochemical_defect"] if g in rescue.index else "",
            intervention_id=sorted(members[c], key=lambda x: int(x.split(":")[1]))[0], intervention=label(c),
            n_equivalent_library_forms=len(members[c]),
            listed_by="+".join(sorted(why)),
            release_rank=int(rr["release_rank"]), release_score=round(float(rr["score"]), 4),
            specific_rank=int(sp["specific_rank"]) if sp is not None else "", specific_score=round(float(sp["specific_score"]), 4) if sp is not None else "",
            popularity_clusters=pc, evidence_class=klass, evidence="; ".join(evid), cofactor_sweep_score=round(cf[0], 3) if cf else "",
            cofactor_sweep_note=cf[2] if cf else "", bypass_model_note=mt[1] if mt else "",
            shortlist_tier=slr[0] if slr else "", shortlist_novelty=slr[1] if slr else "", shortlist_evidence_level=slr[2] if slr else "",
            shortlist_pair_id=slr[3] if slr else ""))
    out = pd.DataFrame(rows).sort_values(["gene", "release_rank"]).reset_index(drop=True)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(a.out, index=False)
    print(len(out), "rows;", out["gene"].nunique(), "genes")
    print(out["evidence_class"].value_counts().to_string())


if __name__ == "__main__":
    main()
