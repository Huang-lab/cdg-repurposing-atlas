"""MATRIX arm, step 1: map every universe gene to its causal disease nodes that MATRIX scores (no treatment label is read).

Sources (public, no login):
  Orphadata product 6 (Orphanet gene-disease associations): germline disease-causing associations, ORPHA code -> MONDO through the MONDO SSSOM
    file (skos:exactMatch only);
  Monarch KG bulk file gene_disease.9606.tsv.gz: predicate biolink:causes (OMIM, Orphanet and ClinGen assertions), disease already a MONDO id.
A gene is joined by its HGNC identifier (symbol only where an Orphadata row has no HGNC reference).
A disease node is scored by MATRIX when the public score table has at least one drug row for it (derived row counts of the first program).
Association types that are not causal (susceptibility factor, modifier, role in the phenotype, candidate, biomarker, fusion gene, somatic) are not used.
These choices were fixed before any score or truth label was read.

Outputs (work/): gene_disease_map.csv (one row per gene and MONDO node), gene_mapping_summary.json
Run: python -I code/map_genes.py
"""
from __future__ import annotations

import collections
import csv
import json
import os
import pathlib

import polars as pl

ROOT = pathlib.Path(__file__).resolve().parent.parent
REPO = pathlib.Path(os.environ.get("REPURPOSING_ROOT", str(ROOT.parent.parent)))   # .../repurposing
SHARED = REPO / "shared"
KG = REPO / "kg_controls" / "data"              # first program, read only
WORK = ROOT / "work"

ORPHA_CAUSAL_TYPES = [
    "Disease-causing germline mutation(s) in",
    "Disease-causing germline mutation(s) (loss of function) in",
    "Disease-causing germline mutation(s) (gain of function) in",
]
MONARCH_CAUSAL_PREDICATES = ["biolink:causes"]


def main() -> None:
    uni = pl.read_csv(SHARED / "library_v2" / "gene_universe.csv", infer_schema_length=0)
    # ---- disease nodes that MATRIX scores -------------------------------------------------------------------------------
    dis = pl.read_parquet(KG / "matrix_lists" / "disease_list.parquet",
                          columns=["id", "name", "deleted", "official_matrix_filter", "crossreferences"]).filter(~pl.col("deleted"))
    rc = pl.read_parquet(KG / "derived" / "disease_rowcounts.parquet").rename({"target": "id"})
    dis = dis.join(rc, on="id", how="left").with_columns(pl.col("n_ec_rows").fill_null(0))
    scored_ids = set(dis.filter(pl.col("n_ec_rows") > 0)["id"].to_list())

    # ---- Orphadata -> MONDO ---------------------------------------------------------------------------------------------
    orph = pl.read_csv(WORK / "orphadata_gene_disease.tsv", separator="\t", infer_schema_length=0)
    n_orph_all = orph.height
    orph = orph.filter(pl.col("assoc_type").is_in(ORPHA_CAUSAL_TYPES))
    orph = orph.with_columns(pl.when(pl.col("hgnc_id") != "").then(pl.lit("HGNC:") + pl.col("hgnc_id")).otherwise(None).alias("hgnc_curie"))
    sssom = pl.read_csv(ROOT / "data" / "mondo" / "mondo.sssom.tsv", separator="\t", comment_prefix="#", infer_schema_length=0, quote_char=None)
    o2m = (sssom.filter((pl.col("predicate_id") == "skos:exactMatch") & pl.col("object_id").str.starts_with("Orphanet:"))
           .select([pl.col("object_id").str.replace("Orphanet:", "").alias("orpha_code"), pl.col("subject_id").alias("mondo_id")]))
    by_id = orph.filter(pl.col("hgnc_curie").is_not_null()).join(uni.select(["hgnc_symbol", "hgnc_id"]), left_on="hgnc_curie", right_on="hgnc_id")
    by_sym = (orph.filter(pl.col("hgnc_curie").is_null())
              .join(uni.select(["hgnc_symbol", "hgnc_id"]), left_on="gene_symbol", right_on="hgnc_symbol", how="inner")
              .with_columns(pl.col("gene_symbol").alias("hgnc_symbol")))
    orph_u = pl.concat([by_id.select(["hgnc_symbol", "orpha_code", "assoc_type"]),
                        by_sym.select(["hgnc_symbol", "orpha_code", "assoc_type"])])
    orph_m = orph_u.join(o2m, on="orpha_code", how="left")
    n_orph_unmapped = orph_m.filter(pl.col("mondo_id").is_null()).height
    orph_m = orph_m.filter(pl.col("mondo_id").is_not_null()).with_columns(
        pl.lit("orphadata").alias("source"), pl.col("orpha_code").alias("evidence"), pl.col("assoc_type").alias("detail"))
    orph_m = orph_m.select(["hgnc_symbol", "mondo_id", "source", "evidence", "detail"])

    # ---- Monarch ----------------------------------------------------------------------------------------------------
    mon = pl.read_csv(ROOT / "data" / "monarch" / "gene_disease.9606.tsv.gz", separator="\t", infer_schema_length=0, quote_char=None)
    n_mon_all = mon.height
    mon = mon.filter(pl.col("predicate").is_in(MONARCH_CAUSAL_PREDICATES) & pl.col("negated").is_null())
    mon_u = (mon.join(uni.select(["hgnc_symbol", "hgnc_id"]), left_on="subject", right_on="hgnc_id")
             .with_columns(pl.col("object").alias("mondo_id"),
                           pl.lit("monarch").alias("source"),
                           pl.col("primary_knowledge_source").str.replace("infores:", "").alias("evidence"),
                           pl.col("predicate").alias("detail"))
             .select(["hgnc_symbol", "mondo_id", "source", "evidence", "detail"]))

    allm = pl.concat([orph_m, mon_u])
    grouped = (allm.group_by(["hgnc_symbol", "mondo_id"])
               .agg([pl.col("source").unique().sort().str.join("+").alias("sources"),
                     pl.col("evidence").unique().sort().str.join(";").alias("evidence")])
               .join(uni.select(["hgnc_symbol", "hgnc_id"]), on="hgnc_symbol", how="left")
               .join(dis.select([pl.col("id").alias("mondo_id"), pl.col("name").alias("mondo_name"), "n_ec_rows", "official_matrix_filter"]),
                     on="mondo_id", how="left")
               .with_columns(pl.col("n_ec_rows").fill_null(0).alias("n_ec_rows"),
                             pl.col("mondo_name").is_not_null().alias("in_matrix_disease_list"))
               .with_columns((pl.col("n_ec_rows") > 0).alias("matrix_scored"))
               .sort(["hgnc_symbol", "mondo_id"]))
    grouped.write_csv(WORK / "gene_disease_map.csv")

    uni_flags = uni.select(["hgnc_symbol", "in_cdg198", "imd_gene", "in_humangem"])
    per_gene = (grouped.group_by("hgnc_symbol")
                .agg([pl.len().alias("n_nodes"), pl.col("in_matrix_disease_list").sum().alias("n_in_list"),
                      pl.col("matrix_scored").sum().alias("n_scored")]))
    per_gene = uni_flags.join(per_gene, on="hgnc_symbol", how="left").with_columns(pl.col(["n_nodes", "n_in_list", "n_scored"]).fill_null(0))
    summary = {
        "universe_genes": uni.height,
        "orphadata_association_rows": n_orph_all, "orphadata_causal_rows_in_universe": orph_u.height,
        "orphadata_causal_rows_without_mondo_exact_match": n_orph_unmapped,
        "monarch_rows_all": n_mon_all, "monarch_rows_causal_predicate": mon.height, "monarch_causal_rows_in_universe": mon_u.height,
        "gene_mondo_pairs_union": grouped.height, "gene_mondo_pairs_in_matrix_list": int(grouped["in_matrix_disease_list"].sum()),
        "gene_mondo_pairs_scored_by_matrix": int(grouped["matrix_scored"].sum()),
        "genes_with_any_mondo_node": int((per_gene["n_nodes"] > 0).sum()),
        "genes_with_node_in_matrix_list": int((per_gene["n_in_list"] > 0).sum()),
        "genes_with_scored_node": int((per_gene["n_scored"] > 0).sum()),
        "genes_with_scored_node_by_class": {
            "cdg198": int(((per_gene["n_scored"] > 0) & (per_gene["in_cdg198"] == "yes")).sum()),
            "imd_gene": int(((per_gene["n_scored"] > 0) & (per_gene["imd_gene"] == "yes")).sum()),
            "humangem": int(((per_gene["n_scored"] > 0) & (per_gene["in_humangem"] == "yes")).sum()),
        },
        "universe_class_sizes": {"cdg198": int((uni["in_cdg198"] == "yes").sum()), "imd_gene": int((uni["imd_gene"] == "yes").sum()),
                                 "humangem": int((uni["in_humangem"] == "yes").sum())},
        "genes_scored_by_source": {s: int(grouped.filter(pl.col("matrix_scored") & pl.col("sources").str.contains(s))["hgnc_symbol"].n_unique())
                                   for s in ("orphadata", "monarch")},
        "genes_scored_only_by_one_source": {
            "orphadata_only": int(len(set(grouped.filter(pl.col("matrix_scored") & (pl.col("sources") == "orphadata"))["hgnc_symbol"]) -
                                      set(grouped.filter(pl.col("matrix_scored") & pl.col("sources").str.contains("monarch"))["hgnc_symbol"]))),
            "monarch_only": int(len(set(grouped.filter(pl.col("matrix_scored") & (pl.col("sources") == "monarch"))["hgnc_symbol"]) -
                                    set(grouped.filter(pl.col("matrix_scored") & pl.col("sources").str.contains("orphadata"))["hgnc_symbol"]))),
        },
        "scored_nodes_per_gene_quantiles": dict(zip(["min", "q25", "median", "q75", "max"],
                                                    [int(per_gene.filter(pl.col("n_scored") > 0)["n_scored"].quantile(q)) for q in (0, .25, .5, .75, 1)])),
        "distinct_scored_nodes_used": int(grouped.filter(pl.col("matrix_scored"))["mondo_id"].n_unique()),
        "nodes_with_fewer_than_1748_rows_among_used": int(grouped.filter(pl.col("matrix_scored") & (pl.col("n_ec_rows") < 1748))["mondo_id"].n_unique()),
    }
    # diagnostic only: overlap with the first program's frozen CDG mapping (never used for scoring)
    fp = list(csv.DictReader(open(REPO / "kg_controls" / "results" / "disease_mapping.csv", encoding="utf-8")))
    mine = collections.defaultdict(set)
    for r in grouped.filter(pl.col("matrix_scored")).iter_rows(named=True):
        mine[r["hgnc_symbol"]].add(r["mondo_id"])
    fp_rows = [r for r in fp if r["confidence_class"] in ("exact", "synonym") and r["in_matrix_scores"] == "True"]
    summary["first_program_cdg_rows_gene_specific_scored"] = len(fp_rows)
    summary["first_program_cdg_rows_whose_primary_node_is_in_the_generic_mapping"] = sum(1 for r in fp_rows if r["matched_mondo_id"] in mine.get(r["gene"], set()))
    summary["first_program_cdg_genes_with_gene_specific_scored_node"] = len({r["gene"] for r in fp_rows})
    summary["first_program_cdg_genes_also_mapped_generically"] = len({r["gene"] for r in fp_rows if r["gene"] in mine})
    (WORK / "gene_mapping_summary.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
