#!/usr/bin/env python3
"""Map frozen repurposing_v3 nutrient/cofactor score tables (cofactors_v2, metabolic_v2) onto
v4 clean supplementable nutrient IDs (L_nutr_clean_v4, T4:*), and build the unbiased public
Mendelian + druggable + v3 scoring universe file (ZERO truth_v4 coupling).
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[3]
V3_M = REPO / "repurposing_v3" / "methods"
V4_LIB = REPO / "repurposing_v4" / "shared" / "library_v4"
OUT_DIR = REPO / "repurposing_v4" / "methods" / "nutrients_v4"


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run() -> dict:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df_nutr = pd.read_csv(V4_LIB / "L_nutr_clean_v4.csv", dtype=str).fillna("")
    v3_to_t4s: dict[str, list[str]] = {}
    for r in df_nutr.itertuples(index=False):
        for vid in (r.v3_ids or "").split(";"):
            vid = vid.strip()
            if vid:
                v3_to_t4s.setdefault(vid, []).append(r.therapeutic_id)

    # Build unbiased public Mendelian + druggable + v3 universe (ZERO truth_v4 coupling!)
    df_gu = pd.read_csv(V4_LIB / "gene_universe_v4.csv", dtype=str).fillna("")
    df_up = pd.read_csv(V4_LIB / "uniprot_human_reviewed.csv.gz", dtype=str).fillna("")
    disease_genes = set(df_up[df_up["has_uniprot_disease"] == "yes"]["gene_primary"])
    pub_universe = sorted(
        set(df_gu[(df_gu["in_v3_universe"] == "yes") | (df_gu["in_chembl_mech"] == "yes")]["hgnc_symbol"])
        | (disease_genes & set(df_gu["hgnc_symbol"]))
    )
    pub_u_path = V4_LIB / "mendelian_druggable_universe_v4.txt"
    pub_u_path.write_text("\n".join(pub_universe) + "\n", encoding="utf-8")

    summary = {"mendelian_druggable_universe_v4": len(pub_universe), "methods": {}}

    for mname, src_rel in (
        ("cofactors_v2_on_v4", "cofactors_v2/results"),
        ("metabolic_v2_on_v4", "metabolic_v2/results"),
    ):
        src_dir = V3_M / src_rel
        df_s = pd.read_csv(src_dir / "scores_long.csv.gz", dtype=str).fillna("")
        df_s["score_f"] = pd.to_numeric(df_s["score"], errors="coerce")
        df_s = df_s.dropna(subset=["score_f"])
        df_s = df_s[df_s["intervention_id"].isin(v3_to_t4s)].copy()
        df_s["t4_list"] = df_s["intervention_id"].map(v3_to_t4s)
        df_m = df_s.explode("t4_list")[["gene", "t4_list", "score_f"]].rename(
            columns={"t4_list": "intervention_id", "score_f": "score"}
        )
        df_m = df_m.groupby(["gene", "intervention_id"], as_index=False)["score"].max()
        df_m["score"] = df_m["score"].round(6)

        mdir = OUT_DIR / mname
        mdir.mkdir(parents=True, exist_ok=True)
        df_m.to_csv(mdir / "scores_long.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
        u_genes = sorted({ln.strip() for ln in (src_dir / "universe_genes.txt").read_text(encoding="utf-8").splitlines() if ln.strip()})
        (mdir / "universe_genes.txt").write_text("\n".join(u_genes) + "\n", encoding="utf-8")
        src_scope = json.loads((src_dir / "scope.json").read_text(encoding="utf-8"))
        out_scope = {
            "genes_file": "universe_genes.txt",
            "libraries": ["L_nutr_clean_v4"],
            "unlisted_score": src_scope.get("unlisted_score"),
            "mechanism_classes": src_scope.get("mechanism_classes", ["cofactor_or_vitamin_responsive", "product_replacement_or_bypass"]),
            "notes": f"Direct deterministic v3->v4 T4 ID projection of frozen {mname} onto L_nutr_clean_v4.",
        }
        (mdir / "scope.json").write_text(json.dumps(out_scope, indent=2) + "\n", encoding="utf-8")
        summary["methods"][mname] = {
            "rows": int(len(df_m)),
            "genes": int(df_m["gene"].nunique()),
            "sha256_scores": sha256(mdir / "scores_long.csv.gz"),
        }

    (OUT_DIR / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
