#!/usr/bin/env python3
"""Thin v4 wrapper around the frozen repurposing_v3 benchmark scorer (score.py).

Uses the exact frozen statistical primitives, gates (G1-G5 + Amendments 1, 1b, 1c),
cluster bootstrap, gene-shuffle null, jackknife, drop-top-2 clusters, popularity baseline,
and contraindicated Mann-Whitney test from repurposing_v3/benchmark/harness/score.py,
while adapting v4's `therapeutic_id` library column and `equivalence_v4.csv`.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "repurposing_v3" / "benchmark" / "harness"))
import score as S  # noqa: E402


def load_v4_library_ids(libdir: Path, libs: list[str]) -> set[str]:
    ids: set[str] = set()
    for lib in libs:
        p = libdir / f"{lib}.csv"
        df = S.read_table(p)
        col = "therapeutic_id" if "therapeutic_id" in df.columns else "intervention_id"
        ids |= set(df[col])
    return ids


def load_v4_equivalence(libdir: Path) -> pd.DataFrame | None:
    p = libdir / "equivalence_v4.csv"
    if not p.exists():
        p = libdir / "equivalence.csv"
    if not p.exists():
        return None
    df = S.read_table(p)
    if "therapeutic_id" in df.columns and "intervention_id" not in df.columns:
        df = df.rename(columns={"therapeutic_id": "intervention_id"})
    return df


def load_v4_adjacency(libdir: Path) -> pd.DataFrame | None:
    p = libdir / "signed_adjacency_v4.csv.gz"
    if not p.exists():
        return None
    df = S.read_table(p)
    pos = df[(df["adj_product"] == "1") | (df["adj_cofactor_transport"] == "1") | (df["adj_unsigned_only"] == "1")].copy()
    pos = pos[pos["therapeutic_id"] != ""]
    return pd.DataFrame({"gene": pos["gene"], "intervention_id": pos["therapeutic_id"], "score": "1"})


def rel_str(p: Path) -> str:
    try:
        return str(p.resolve().relative_to(REPO))
    except ValueError:
        return p.name


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--scores", required=True)
    ap.add_argument("--scope", required=True)
    ap.add_argument("--truth", nargs="+", required=True)
    ap.add_argument("--pop-truth", nargs="+", required=True)
    ap.add_argument("--library-dir", default="repurposing_v4/shared/library_v4")
    ap.add_argument("--out", required=True)
    ap.add_argument("--label", default="v4")
    ap.add_argument("--nboot", type=int, default=10000)
    ap.add_argument("--nperm", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=20261128)
    args = ap.parse_args()

    def rp(s: str) -> Path:
        p = Path(s)
        return p if p.is_absolute() else (REPO / p).resolve()

    scope_p = rp(args.scope)
    scope = json.loads(scope_p.read_text(encoding="utf-8"))
    libdir = rp(args.library_dir)
    lib_ids = load_v4_library_ids(libdir, scope["libraries"])
    eq_df = load_v4_equivalence(libdir)
    adj_df = load_v4_adjacency(libdir)

    scores_p = rp(args.scores)
    scores_df = S.read_table(scores_p, usecols=["gene", "intervention_id", "score"])
    if scope.get("genes_file"):
        gf = (scope_p.parent / scope["genes_file"]).resolve()
        universe = {ln.strip() for ln in gf.read_text(encoding="utf-8").splitlines() if ln.strip()}
    elif scope.get("genes") == "all" and (libdir / "gene_universe_v4.csv").exists():
        universe = set(S.read_table(libdir / "gene_universe_v4.csv")["hgnc_symbol"])
    else:
        universe = set(scores_df["gene"])
    truth_ps = [rp(t) for t in args.truth]
    truth_df = S.load_truth(truth_ps)
    pop_df = S.load_truth([rp(t) for t in args.pop_truth])

    pairs, summary = S.score(
        scores=scores_df,
        scope=scope,
        truth=truth_df,
        lib_ids=lib_ids,
        universe=universe,
        pop_truth=pop_df,
        adjacency=adj_df,
        nboot=args.nboot,
        nperm=args.nperm,
        seed=args.seed,
        min_covered=20,
        equivalence=eq_df,
    )
    summary["label"] = args.label
    summary["inputs"] = {"scores": rel_str(scores_p), "scope": scope, "truth": [rel_str(p) for p in truth_ps]}
    out_prefix = rp(args.out)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    pairs.to_csv(f"{out_prefix}_pairs.csv", index=False)
    Path(f"{out_prefix}_summary.json").write_text(json.dumps(summary, indent=2, default=str) + "\n", encoding="utf-8")
    md = S.render_md(summary, args.label)
    Path(f"{out_prefix}_summary.md").write_text(md, encoding="utf-8")
    print(md)


if __name__ == "__main__":
    main()
