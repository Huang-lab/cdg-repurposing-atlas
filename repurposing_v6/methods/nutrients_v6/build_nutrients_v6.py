#!/usr/bin/env python3
"""Bug-fixed nutrient, cofactor, flux-bypass, and donor-loading method builder for version 6 (`nutrients_v6`).

Fixes all known defects of version 4 and version 5 nutrient inputs:
1. Leaves out waste/leaving-group by-products (`BY_PRODUCT_CHEBI`: `acetate`, `acetic acid`, `hydrogen peroxide`, `urea`, `pyrophosphate`)
   and non-supplementable endogenous intermediates (`TRACK_B_NON_NUTRIENT_RX`).
2. Fixes known defect 51 (71 rows in mapped cofactor inputs): on `DEGRADATIVE_GENES` (`G6PC3`, `MAN2B2`, `PRKCSH`, `NGLY1`, `MAN1B1`, `MOGS`,
   `GANAB`, `EDEM3`, etc.), reaction `product`, `pathway_product`, and `pathway` supply points are zeroed because degradative enzyme defects
   accumulate substrate rather than lacking cleavage products.
3. Fixes known defect 40 (glycosyltransferase acceptor-substrate confusion, such as `B4GALT1 + N-acetylglucosamine`): on glycosyltransferases,
   an organic `substrate` that is NOT a sugar-donor precursor of the enzyme is the glycan/lipid acceptor and receives zero rescue credit.
4. Splits `cofactors_v6` cleanly into two benchmark-ready method score files so `stack_v6` learns separate weights on training clusters
   without generic `manganese`/`zinc`/`selenium` keyword annotations burying specific organic bypasses (`mannose` on `MPI`, `galactose` on `PGM1`,
   `uridine` on `CAD`):
   - `cofactors_organic_v6/` (organic cofactors, products, transported molecules, Km-site ligands)
   - `cofactors_metal_v6/`   (transported metals, catalytic metal cofactors, metal keywords/CTD)
   plus `flux_bypass_v6/` (mapped Human-GEM flux rescue, cleaned of by-products & degradative-gene products)
   and `donor_loading_v6/` (CDG-specific transporter AND transferase nucleotide-sugar precursor loading, respecting all route/regulator/GoF disqualifications).
"""
from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "repurposing_v6" / "shared"))

import curation_v6 as cur  # noqa: E402
import drug_groups_v6 as dg6  # noqa: E402
import io_v6  # noqa: E402
import paths_v6  # noqa: E402

V4_LIB = paths_v6.LIBRARY_V4
COF_V5_DIR = paths_v6.V5 / "methods" / "cofactors_v5"
FLUX_BYP_V5_DIR = paths_v6.FLUX_V5_DIR / "flux_bypass"


def _fval(x: str) -> float:
    return float(x) if x != "" else 0.0


def build(out_dir: Path | None = None) -> dict:
    out = paths_v6.check_writable(out_dir or HERE)
    out.mkdir(parents=True, exist_ok=True)

    df_nutr = pd.read_csv(V4_LIB / "L_nutr_clean_v4.csv", dtype=str, keep_default_na=False)
    df_gu = pd.read_csv(paths_v6.GENE_UNIVERSE_V5, dtype=str, keep_default_na=False)
    universe_genes = sorted(df_gu["hgnc_symbol"].unique())
    cdg198 = set(df_gu[df_gu["in_cdg198"] == "yes"]["hgnc_symbol"])

    nutr_meta = {r.therapeutic_id: r._asdict() for r in df_nutr.itertuples(index=False)}
    by_prod_tids = {tid for tid, r in nutr_meta.items() if cur.is_by_product(r["chebi_id"])}

    # Load donor_pairs_v5.csv to identify glycosyltransferases, valid donor precursors, and disqualified route/regulator/GoF pairs
    df_donor = pd.read_csv(paths_v6.DONOR_V5_CSV, dtype=str, keep_default_na=False)
    transferase_genes: set[str] = set()
    valid_donor_tids_by_gene: dict[str, set[str]] = defaultdict(set)
    disqualified_donor_tids_by_gene: dict[str, set[str]] = defaultdict(set)
    donor_cdg_rows: list[dict] = []

    for r in df_donor.to_dict("records"):
        if r["library"] != "nutrient":
            continue
        dclass = r["class"]
        if r["status"] == "candidate":
            valid_donor_tids_by_gene[r["gene"]].add(r["therapeutic_id"])
            donor_cdg_rows.append({
                "gene": r["gene"],
                "form": r["form"],
                "donor_class": dclass,
                "donor": r["donor"],
                "donor_family": r["donor_family"],
                "therapeutic_id": r["therapeutic_id"],
                "precursor": r["precursor"],
                "score": 4.2 if dclass == "transporter" else 2.4,
                "layer": "DONOR_TRANSPORTER" if dclass == "transporter" else "DONOR_TRANSFERASE",
                "note": r["note"],
            })
        elif r["status"] == "disqualified" and r["reasons"] in ("own_activation_route", "regulator_of_donor_pathway"):
            disqualified_donor_tids_by_gene[r["gene"]].add(r["therapeutic_id"])
        if dclass == "transferase":
            transferase_genes.add(r["gene"])

    # 1. Clean cofactors_v5 -> cofactors_organic_v6 & cofactors_metal_v6
    df_comp = pd.read_csv(COF_V5_DIR / "components_long.csv.gz", dtype=str, keep_default_na=False)
    org_rows = []
    met_rows = []
    n_byprod_removed = 0
    n_degrad_fixed = 0
    n_acceptor_fixed = 0

    for r in df_comp.itertuples(index=False):
        tid = r.intervention_id
        if tid not in nutr_meta:
            continue
        if tid in by_prod_tids:
            n_byprod_removed += 1
            continue
        g = r.gene
        is_metal = r.is_metal == "True"
        tier_pts = _fval(r.tier)
        km_pts = _fval(r.km)
        pw_pts = _fval(r.pathway)
        kw_pts = _fval(r.keyword)
        prod_pts = _fval(r.product)
        sub_pts = _fval(r.substrate)
        pprod_pts = _fval(r.pathway_product)
        tr_pts = _fval(r.transported)
        psub_pts = _fval(r.pathway_substrate)

        # Defect 51 fix: degradative enzymes do not lack their cleavage products
        if g in cur.DEGRADATIVE_GENES and (prod_pts > 0 or pprod_pts > 0 or pw_pts > 0):
            prod_pts = 0.0
            pprod_pts = 0.0
            pw_pts = 0.0
            n_degrad_fixed += 1

        # Defect 40 fix: on glycosyltransferases, an organic substrate that is not the donor precursor is the acceptor (not a supplementable rescue)
        if (not is_metal) and g in transferase_genes and sub_pts > 0 and tid not in valid_donor_tids_by_gene.get(g, set()):
            sub_pts = 0.0
            n_acceptor_fixed += 1

        # Disqualified own-activation-route / regulator donor sugars are blocked substrates, not rescues
        if tid in disqualified_donor_tids_by_gene.get(g, set()):
            sc = -2.0
            layer = "CF_disqualified_route_substrate"
        elif is_metal:
            # Transported metal > catalytic/tier cofactor > pathway/Km > generic keyword
            pos = 2.6 * tr_pts + 1.0 * max(0.0, tier_pts) + 0.8 * km_pts + 0.6 * pw_pts + 0.35 * kw_pts
            neg = -1.0 * min(0.0, tier_pts)
            sc = round(pos - neg, 5)
            if tr_pts > 0:
                layer = "CF_metal_transported"
            elif tier_pts > 0 or km_pts > 0:
                layer = "CF_metal_cofactor"
            elif pw_pts > 0 or kw_pts > 0:
                layer = "CF_metal_keyword_or_pathway"
            else:
                layer = "CF_metal_negative"
        else:
            # Organic product / transported / cofactor / Km rescue > pathway product; pure blocked substrate penalizes unless vitamin/cofactor tier > 0
            pos = (
                2.8 * prod_pts
                + 2.6 * tr_pts
                + 2.2 * pprod_pts
                + 1.3 * max(0.0, tier_pts)
                + 1.1 * km_pts
                + 0.7 * pw_pts
                + 0.4 * kw_pts
            )
            neg = (-1.0 * min(0.0, tier_pts)) + (1.2 * sub_pts + 1.5 * psub_pts if pos == 0.0 else 0.0)
            sc = round(pos - neg, 5)
            if prod_pts > 0 or pprod_pts > 0:
                layer = "CF_organic_product"
            elif tr_pts > 0:
                layer = "CF_organic_transported"
            elif tier_pts > 0 or km_pts > 0:
                layer = "CF_organic_cofactor"
            elif pw_pts > 0 or kw_pts > 0:
                layer = "CF_organic_pathway"
            else:
                layer = "CF_organic_negative"

        if abs(sc) < 1e-6:
            continue
        row_out = {"gene": g, "intervention_id": tid, "score": sc, "layer": layer, "notes": dg6.clean_text(r.notes)}
        if is_metal:
            met_rows.append(row_out)
        else:
            org_rows.append(row_out)

    # 2. Clean flux_bypass_v5 -> flux_bypass_v6 (removing by-products, degradative-gene false rescues, and disqualified route sugars)
    df_fb = pd.read_csv(FLUX_BYP_V5_DIR / "scores_long.csv.gz", dtype=str, keep_default_na=False)
    fb_rows = []
    for r in df_fb.itertuples(index=False):
        tid = r.intervention_id
        g = r.gene
        sc = float(r.score)
        if tid not in nutr_meta or tid in by_prod_tids:
            continue
        if sc > 0 and (g in cur.DEGRADATIVE_GENES or tid in disqualified_donor_tids_by_gene.get(g, set())):
            continue
        if abs(sc) >= 1e-6:
            fb_rows.append({"gene": g, "intervention_id": tid, "score": round(sc, 5), "layer": "FB_full" if sc >= 0.99 else "FB_partial"})

    # Write each nutrient sub-method cleanly with scope.json and universe_genes.txt
    cof_univ = (COF_V5_DIR / "universe_genes.txt").read_text(encoding="utf-8").splitlines()
    cof_genes = sorted({ln.strip() for ln in cof_univ if ln.strip()} | set(universe_genes))
    fb_univ = (FLUX_BYP_V5_DIR / "universe_genes.txt").read_text(encoding="utf-8").splitlines()
    fb_genes = sorted({ln.strip() for ln in fb_univ if ln.strip()})

    for sub_name, rows_list, u_genes, desc in (
        ("cofactors_organic_v6", org_rows, cof_genes, "Bug-fixed organic cofactor, reaction product, and transported-nutrient evidence on L_nutr_clean_v4."),
        ("cofactors_metal_v6", met_rows, cof_genes, "Bug-fixed metal cofactor and metal-transporter evidence on L_nutr_clean_v4 (separated from organic bypasses)."),
        ("flux_bypass_v6", fb_rows, fb_genes, "Bug-fixed Human-GEM flux-bypass nutrient scores on L_nutr_clean_v4 (by-products and degradative-gene artifacts removed)."),
    ):
        sdir = out / sub_name
        sdir.mkdir(parents=True, exist_ok=True)
        rows_list.sort(key=lambda x: (x["gene"], -x["score"], x["intervention_id"]))
        df_s = pd.DataFrame(rows_list)
        io_v6.write_csv(sdir / "scores_long.csv.gz", df_s[["gene", "intervention_id", "score", "layer"]])
        if "notes" in df_s.columns:
            df_cdg_s = df_s[df_s["gene"].isin(cdg198) & (df_s["score"] > 0)].copy()
            io_v6.write_csv(sdir / "cdg198_hits.csv", df_cdg_s)
        io_v6.write_text(sdir / "universe_genes.txt", "\n".join(u_genes) + "\n")
        io_v6.write_json(sdir / "scope.json", {
            "genes_file": "universe_genes.txt",
            "libraries": ["L_nutr_clean_v4"],
            "unlisted_score": 0.0,
            "mechanism_classes": ["cofactor_or_vitamin_responsive", "product_replacement_or_bypass", "transport_or_uptake_support"],
            "notes": desc,
        })

    # Write CDG donor-loading table (both transporter AND transferase candidates!)
    df_donor_out = pd.DataFrame(donor_cdg_rows).sort_values(["gene", "score", "precursor"], ascending=[True, False, True], kind="mergesort")
    io_v6.write_csv(out / "donor_loading_cdg_v6.csv", df_donor_out)

    summary = {
        "method": "nutrients_v6",
        "cofactors_organic_rows": len(org_rows),
        "cofactors_metal_rows": len(met_rows),
        "flux_bypass_rows": len(fb_rows),
        "donor_loading_cdg_candidates": len(df_donor_out),
        "donor_loading_cdg_genes": int(df_donor_out["gene"].nunique()),
        "defects_fixed": {
            "byproduct_rows_removed": n_byprod_removed,
            "degradative_gene_supply_rows_zeroed": n_degrad_fixed,
            "transferase_acceptor_substrate_rows_zeroed": n_acceptor_fixed,
        },
    }
    io_v6.write_json(out / "run_summary.json", summary)
    return summary


if __name__ == "__main__":
    print(json.dumps(build(), indent=2))
