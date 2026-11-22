#!/usr/bin/env python
"""Merge the hit and control sets of the literature check into one blinded list (coordinator tool).

Usage: python -I make_litcheck_final.py --sets G=<dir> S=<dir> --library-dir <library_v2> --truth-cdg <truth_cdg33_mapped.csv>
           --prominence <prominence.csv> --out-public <litcheck/inputs> --out-private <private dir> [--seed 20261122]

Each set directory holds pairs_key.csv written by make_litcheck_pairs.py.
- A (gene, item) pair that is a hit in any set is a hit; a control that coincides with a hit of the other set is dropped.
- 8 textbook positives (strict positives of the 33-row CDG truth that lie in L_nutr) and 8 nonsense pairs (random CDG gene with a random
  item of the lowest prominence decile) are added as calibration pairs.
- All pairs are shuffled and given opaque ids; the public file carries no method information.
Outputs: pairs_blinded.csv, L_nutr_names.csv, equivalence.csv (public) and litcheck_key.csv (private).
"""
from __future__ import annotations

import argparse
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import score as S  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sets", nargs="+", required=True)
    ap.add_argument("--library-dir", required=True, type=Path)
    ap.add_argument("--truth-cdg", required=True, type=Path)
    ap.add_argument("--prominence", type=Path, default=None, help="optional; without it, nonsense pairs use items with IUPAC-style names")
    ap.add_argument("--out-public", required=True, type=Path)
    ap.add_argument("--out-private", required=True, type=Path)
    ap.add_argument("--seed", type=int, default=20261122)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    lib_ids = S.load_library_ids(a.library_dir, ["L_nutr"])
    canon = S.Canon(lib_ids, S.read_table(a.library_dir / "equivalence.csv"))
    names = pd.read_csv(a.library_dir / "L_nutr.csv", usecols=["intervention_id", "name", "chebi_id"])
    nm = dict(zip(names["intervention_id"], names["name"]))

    frames = []
    for spec in a.sets:
        tag, path = spec.split("=", 1)
        k = pd.read_csv(Path(path) / "pairs_key.csv")
        k["set"] = tag
        frames.append(k)
    key = pd.concat(frames, ignore_index=True)
    key["item"] = key["intervention_id"].map(canon)
    hits = key[key["kind"] == "hit"]
    hit_pairs = {(g, c) for g, c in zip(hits["gene"], hits["item"])}
    # merge duplicates
    rows = []
    for (g, c), sub in key.groupby(["gene", "item"]):
        kind = "hit" if (g, c) in hit_pairs else "control"
        if kind == "control" and (sub["kind"] == "hit").any():
            continue
        r = sub.iloc[0].to_dict()
        r["kind"] = kind
        r["sets"] = ",".join(sorted(set(sub["set"])))
        r["matched_to"] = ";".join(sorted({str(x) for x in sub["matched_to"].dropna() if str(x)}))
        rows.append(r)
    key = pd.DataFrame(rows)
    dropped = sum(1 for _ in range(0))
    # calibration
    truth = S.load_truth([a.truth_cdg])
    pos = truth[(truth["label"] == "positive_strict") & (truth["intervention_id"].isin(lib_ids))].drop_duplicates(["gene", "intervention_id"])
    cal = []
    for _, r in pos.head(8).iterrows():
        cal.append(dict(gene=r["gene"], intervention_id=r["intervention_id"], kind="calibration_positive", sets="cal", matched_to="",
                        rank=-1, score=np.nan, stratum="", stratum_of_matched_hit="", match="", prominence_decile=-1,
                        prominence_decile_of_matched_hit=-1, item=canon(r["intervention_id"])))
    gu = pd.read_csv(a.library_dir / "gene_universe.csv")
    cdg = sorted(set(gu.loc[gu["in_cdg198"] == "yes", "hgnc_symbol"]))
    if a.prominence is not None:
        pr = pd.read_csv(a.prominence)
        low = [i for i in pr[(pr["hit_count"] == 0)]["intervention_id"].tolist() if i in lib_ids]
    else:
        low = [i for i in lib_ids if re.search(r"[()\[\]]", re.sub(r"<[^>]+>", "", str(nm.get(i, "")))) and len(str(nm.get(i, ""))) > 25]
    used = set(zip(key["gene"], key["item"]))
    for _ in range(8):
        while True:
            g = cdg[int(rng.integers(len(cdg)))]
            i = low[int(rng.integers(len(low)))]
            if (g, canon(i)) not in used:
                used.add((g, canon(i)))
                break
        cal.append(dict(gene=g, intervention_id=i, kind="calibration_negative", sets="cal", matched_to="", rank=-1, score=np.nan, stratum="",
                        stratum_of_matched_hit="", match="", prominence_decile=-1, prominence_decile_of_matched_hit=-1, item=canon(i)))
    key = pd.concat([key, pd.DataFrame(cal)], ignore_index=True)
    key = key.iloc[rng.permutation(len(key))].reset_index(drop=True)
    key["pair_id"] = [f"Q{n:04d}" for n in rng.permutation(len(key)) + 1]
    key["intervention_name"] = key["intervention_id"].map(lambda i: re.sub(r"<[^>]+>", "", str(nm.get(i, i))))
    key = key.sort_values("pair_id").reset_index(drop=True)
    a.out_public.mkdir(parents=True, exist_ok=True)
    a.out_private.mkdir(parents=True, exist_ok=True)
    pub = key[["pair_id", "gene", "intervention_id", "intervention_name"]].copy()
    pub["library"] = "L_nutr"
    pub.to_csv(a.out_public / "pairs_blinded.csv", index=False)
    names.to_csv(a.out_public / "L_nutr_names.csv", index=False)
    shutil.copy(a.library_dir / "equivalence.csv", a.out_public / "equivalence.csv")
    key.drop(columns=["item"]).to_csv(a.out_private / "litcheck_key.csv", index=False)
    print(key["kind"].value_counts().to_dict(), "pairs:", len(key), "genes:", key["gene"].nunique())
    print(key.groupby(["kind", "sets"]).size().to_dict())


if __name__ == "__main__":
    main()
