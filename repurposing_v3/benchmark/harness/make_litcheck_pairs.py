#!/usr/bin/env python
"""Hits and matched random controls for the blinded literature check (SPEC section 9; coordinator tool).

Usage: python -I make_litcheck_pairs.py --scores <scores_long.csv.gz> --library-dir <library_v2> --library L_nutr
           --train-truth <truth files for the popularity strata> --known-truth <truth files whose pairs are not novel>
           --out-dir <dir> [--n-genes 40] [--per-gene 3] [--seed 20261120] [--control-pool-exclude-top 50]

Steps
1. CDG genes = gene_universe.csv rows with in_cdg198 == yes that appear in the scores.
2. Items are collapsed to equivalence groups (score.Canon); the gene's items are ranked by score (ties broken by canonical id).
3. A pair is novel when (gene, canonical item) is not in any known-truth file (any label).
4. Genes are sampled with a fixed seed (all genes when --n-genes 0); the top `per-gene` novel items of each gene are the hits.
5. Popularity stratum of an item = number of training clusters in which it is a positive (0, 1, 2, 3-4, 5-9, 10+).
   Each hit gets one control of the same gene: a random item of the same stratum that is not in a known-truth file for the gene
   and not among the gene's `control-pool-exclude-top` best-ranked items; no item is used twice for a gene.
6. Outputs: pairs_blinded.csv (shuffled, opaque ids, no method information), pairs_key.csv (coordinator only: kind, matched hit, rank,
   score, stratum), and a summary json.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import score as S  # noqa: E402

BINS = [(0, 0, "0"), (1, 1, "1"), (2, 2, "2"), (3, 4, "3-4"), (5, 9, "5-9"), (10, 10 ** 6, "10+")]


def stratum(n: int) -> str:
    for lo, hi, name in BINS:
        if lo <= n <= hi:
            return name
    return "10+"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", required=True, type=Path)
    ap.add_argument("--library-dir", required=True, type=Path)
    ap.add_argument("--library", default="L_nutr")
    ap.add_argument("--train-truth", nargs="+", required=True, type=Path)
    ap.add_argument("--known-truth", nargs="+", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--n-genes", type=int, default=40)
    ap.add_argument("--per-gene", type=int, default=3)
    ap.add_argument("--seed", type=int, default=20261120)
    ap.add_argument("--control-pool-exclude-top", type=int, default=50)
    ap.add_argument("--control-type", choices=["same_gene", "swap_gene"], default="same_gene",
                    help="same_gene: same gene, intervention matched on popularity (SPEC section 9); swap_gene: same intervention, another CDG gene "
                         "matched on literature prominence, so that intervention prominence cannot differ between hit and control")
    ap.add_argument("--gene-prominence", type=Path, default=None, help="csv gene,hit_count (needed for swap_gene)")
    ap.add_argument("--prominence", type=Path, default=None, help="csv intervention_id,query_name,hit_count (general literature prominence); "
                    "when given, controls are matched on the prominence decile first and the popularity stratum second")
    a = ap.parse_args()
    a.out_dir.mkdir(parents=True, exist_ok=True)

    lib_ids = S.load_library_ids(a.library_dir, [a.library])
    eq_path = a.library_dir / "equivalence.csv"
    canon = S.Canon(lib_ids, S.read_table(eq_path) if eq_path.exists() else None)
    names = pd.read_csv(a.library_dir / f"{a.library}.csv", usecols=["intervention_id", "name"]).set_index("intervention_id")["name"].to_dict()
    members: dict[str, list[str]] = {}
    for iid in lib_ids:
        members.setdefault(canon(iid), []).append(iid)

    def label_of(c: str) -> str:
        m = sorted(members[c])
        return names.get(m[0], m[0]) if len(m) == 1 else names.get(m[0], m[0]) + f" (and {len(m) - 1} equivalent forms)"

    gu = pd.read_csv(a.library_dir / "gene_universe.csv")
    cdg = sorted(set(gu.loc[gu["in_cdg198"] == "yes", "hgnc_symbol"]))

    known = S.load_truth(list(a.known_truth))
    known["c"] = known["intervention_id"].map(lambda i: canon(i) if i in lib_ids else None)
    known_pairs = {(g, c) for g, c in zip(known["gene"], known["c"]) if c is not None}

    train = S.load_truth(list(a.train_truth))
    tp = train[train["label"].isin(S.POS_LABELS) & train["intervention_id"].isin(lib_ids)].copy()
    tp["c"] = tp["intervention_id"].map(canon)
    tp = tp.drop_duplicates(["cluster_id", "c"])
    pop_count = tp.groupby("c").size().to_dict()
    items = sorted(set(canon(i) for i in lib_ids))
    item_stratum = {c: stratum(pop_count.get(c, 0)) for c in items}

    prom_dec = None
    if a.prominence is not None:
        pr = pd.read_csv(a.prominence)
        pr = pr[pr["hit_count"] >= 0]
        cnt = {}
        for iid, n in zip(pr["intervention_id"], pr["hit_count"]):
            if iid in lib_ids:
                c = canon(iid)
                cnt[c] = max(cnt.get(c, 0), int(n))
        logc = pd.Series({c: np.log10(1 + cnt.get(c, 0)) for c in items})
        dec = pd.qcut(logc.rank(method="first"), 10, labels=False)
        prom_dec = {c: int(dec[c]) for c in items}

    sc = S.read_table(a.scores, usecols=["gene", "intervention_id", "score"])
    sc = sc[sc["intervention_id"].isin(lib_ids)].copy()
    sc["score"] = pd.to_numeric(sc["score"], errors="coerce")     # read_table returns strings; sorting strings was a bug
    sc = sc.dropna(subset=["score"])
    sc["c"] = sc["intervention_id"].map(canon)
    sc = sc.groupby(["gene", "c"], as_index=False)["score"].max()

    rng = np.random.default_rng(a.seed)
    genes = [g for g in cdg if g in set(sc["gene"])]
    ranked: dict[str, pd.DataFrame] = {}
    for g, sub in sc[sc["gene"].isin(genes)].groupby("gene"):
        sub = sub.sort_values(["score", "c"], ascending=[False, True]).reset_index(drop=True)
        sub["rank"] = np.arange(1, len(sub) + 1)
        ranked[g] = sub
    eligible = [g for g in genes if (~ranked[g]["c"].map(lambda c: (g, c) in known_pairs)).sum() >= a.per_gene]
    if a.n_genes and a.n_genes < len(eligible):
        eligible = sorted(rng.choice(eligible, size=a.n_genes, replace=False).tolist())

    rows = []
    used_swap: set = set()
    gene_dec = {}
    hit_all = set()
    if a.control_type == "swap_gene":
        gp = pd.read_csv(a.gene_prominence)
        gp = gp[gp["hit_count"] >= 0]
        dec_g = pd.qcut(np.log10(1 + gp["hit_count"]).rank(method="first"), 10, labels=False)
        gene_dec = dict(zip(gp["gene"], dec_g.astype(int)))
        for g0 in eligible:
            for _, r0 in ranked[g0][~ranked[g0]["c"].map(lambda c, g0=g0: (g0, c) in known_pairs)].head(a.per_gene).iterrows():
                hit_all.add((g0, r0["c"]))
    for g in eligible:
        sub = ranked[g]
        novel = sub[~sub["c"].map(lambda c: (g, c) in known_pairs)].head(a.per_gene)
        top_excl = set(sub.head(a.control_pool_exclude_top)["c"])
        used = set(novel["c"])
        for _, r in novel.iterrows():
            rows.append(dict(gene=g, c=r["c"], kind="hit", matched_to="", rank=int(r["rank"]), score=float(r["score"]),
                             stratum=item_stratum[r["c"]], stratum_of_matched_hit=item_stratum[r["c"]], match="",
                             prominence_decile=prom_dec[r["c"]] if prom_dec else -1,
                             prominence_decile_of_matched_hit=prom_dec[r["c"]] if prom_dec else -1))
        if a.control_type == "swap_gene":
            for _, r in novel.iterrows():
                c = r["c"]
                gd = gene_dec[g]
                cands = []
                for dd in (0, 1, 2, 3, 9):
                    cands = [g2 for g2 in genes if g2 != g and abs(gene_dec.get(g2, 99) - gd) <= dd and (g2, c) not in known_pairs
                             and (g2, c) not in hit_all and (g2, c) not in used_swap
                             and not ((ranked[g2]["c"] == c) & (ranked[g2]["rank"] <= a.control_pool_exclude_top)).any()]
                    if cands:
                        break
                pick_g = cands[int(rng.integers(len(cands)))]
                used_swap.add((pick_g, c))
                hit_rows = ranked[pick_g][ranked[pick_g]["c"] == c]
                rows.append(dict(gene=pick_g, c=c, kind="control", matched_to=f"{g}", rank=int(hit_rows["rank"].iloc[0]) if len(hit_rows) else -1,
                                 score=float(hit_rows["score"].iloc[0]) if len(hit_rows) else float("nan"), stratum=item_stratum[c],
                                 stratum_of_matched_hit=item_stratum[c], match=f"same intervention, gene prominence decile within {dd}",
                                 prominence_decile=-1, prominence_decile_of_matched_hit=-1, control_type="swap_gene"))
            continue
        for _, r in novel.iterrows():
            names_order = [b[2] for b in BINS]
            k0 = names_order.index(item_stratum[r["c"]])
            pool, used_stratum, how = [], item_stratum[r["c"]], ""
            if prom_dec is not None:
                d0 = prom_dec[r["c"]]
                plan = [(0, True), (0, False), (1, True), (1, False), (2, False), (3, False), (9, False)]
                for dd, use_st in plan:
                    decs = {d0 - dd, d0 + dd} if dd else {d0}
                    for relax_top in (True, False):
                        pool = [c for c in items if prom_dec[c] in decs and (not use_st or item_stratum[c] == item_stratum[r["c"]])
                                and (g, c) not in known_pairs and (not relax_top or c not in top_excl) and c not in used and c != r["c"]]
                        if pool:
                            break
                    if pool:
                        how = f"prominence_decile+-{dd}" + ("+popularity_stratum" if use_st else "")
                        break
            else:
                for off in (0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5):
                    k1 = k0 + off
                    if not 0 <= k1 < len(names_order):
                        continue
                    for relax_top in (True, False):
                        pool = [c for c in items if item_stratum[c] == names_order[k1] and (g, c) not in known_pairs
                                and (not relax_top or c not in top_excl) and c not in used]
                        if pool:
                            break
                    if pool:
                        used_stratum = names_order[k1]
                        how = f"popularity_stratum{off:+d}"
                        break
            pick = pool[int(rng.integers(len(pool)))]
            used.add(pick)
            hit = sub[sub["c"] == pick]
            rows.append(dict(gene=g, c=pick, kind="control", matched_to=r["c"], rank=int(hit["rank"].iloc[0]) if len(hit) else -1,
                             score=float(hit["score"].iloc[0]) if len(hit) else float("nan"), stratum=item_stratum[pick],
                             stratum_of_matched_hit=item_stratum[r["c"]], match=how,
                             prominence_decile=prom_dec[pick] if prom_dec else -1, prominence_decile_of_matched_hit=prom_dec[r["c"]] if prom_dec else -1, control_type="same_gene"))
    key = pd.DataFrame(rows)
    order = rng.permutation(len(key))
    key = key.iloc[order].reset_index(drop=True)
    key.insert(0, "pair_id", [f"P{n:04d}" for n in rng.permutation(len(key)) + 1])
    key["intervention_id"] = key["c"].map(lambda c: sorted(members[c])[0])
    key["intervention_name"] = key["c"].map(label_of)
    key = key.sort_values("pair_id").reset_index(drop=True)
    blinded = key[["pair_id", "gene", "intervention_id", "intervention_name"]].copy()
    blinded["library"] = a.library
    blinded.to_csv(a.out_dir / "pairs_blinded.csv", index=False)
    key.drop(columns=["c"]).to_csv(a.out_dir / "pairs_key.csv", index=False)
    summary = dict(n_genes=len(eligible), per_gene=a.per_gene, n_hits=int((key.kind == "hit").sum()), n_controls=int((key.kind == "control").sum()),
                   seed=a.seed, scores_sha256=hashlib.sha256(a.scores.read_bytes()).hexdigest(),
                   hit_strata=key[key.kind == "hit"]["stratum"].value_counts().to_dict(),
                   control_strata=key[key.kind == "control"]["stratum"].value_counts().to_dict(),
                   genes=eligible)
    (a.out_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "genes"}, indent=2))


if __name__ == "__main__":
    main()
