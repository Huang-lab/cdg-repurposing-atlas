"""MATRIX arm, step 3: gene -> disease -> drug scores, as scores_long.csv.gz for the benchmark-v2 scorer.

Score of a (gene, library item) pair = the maximum MATRIX `transformed_treat_score` (the published final score, the first program's primary score)
over the gene's mapped, scored disease nodes and over the MATRIX drugs mapped to the library item.
A pair whose drug row is absent from the public table for every mapped disease is not listed.
The public table lacks the pairs that MATRIX removed (the first program inferred that they are training pairs): they cannot be scored here, see LEAKAGE_NOTE.md.

Stages (cached): extract (DuckDB over the 10 parquet shards of the first program's copy, read only) -> build (polars).
Run: python -I code/score_matrix.py [extract|build|all]
Outputs: work/matrix_slice.parquet (extract); results/scores_long.csv.gz, scope.json, universe_genes.txt, hits.csv, scope_with_L_nutr.json, run_summary.json (build)
"""
from __future__ import annotations

import csv
import glob
import gzip
import json
import os
import pathlib
import re
import sys

import duckdb
import polars as pl

ROOT = pathlib.Path(__file__).resolve().parent.parent
REPO = pathlib.Path(os.environ.get("REPURPOSING_ROOT", str(ROOT.parent.parent)))   # .../repurposing
KG = REPO / "kg_controls" / "data"
SHARED = REPO / "shared"
WORK = ROOT / "work"
RESULTS = ROOT / "results"
SLICE = WORK / "matrix_slice.parquet"
SCORES_COMMIT = "4a53314d0d354844464abd98409a406c42930691"
SOURCE = f"hf:everycure/matrix-scores@{SCORES_COMMIT[:10]}"
N_DRUGS = 1748
TOP_N_HITS = 20

NUTR_CLASS = re.compile(r"vitamin|monosaccharide|nucleotide|nucleoside|amino acid|mineral|trace element|electrolyte|"
                        r"cofactor|coenzyme|carbohydrate|sugar|ketone|fatty acid", re.I)
NUTR_NAMES = {"mannose", "galactose", "fucose", "glucose", "fructose", "uridine", "uridine monophosphate", "manganese",
              "magnesium", "zinc", "calcium", "iron", "copper", "selenium", "pyridoxine", "riboflavin", "thiamine",
              "folic acid", "biotin", "niacin", "ascorbic acid", "cholecalciferol", "glycine", "glutamine", "serine",
              "carnitine", "choline", "inositol"}
# identity audit of the drugs flagged by the frozen regex (first program, protocol_deviations D4; looks only at what the drug is)
NUTR_FALSE_POSITIVES = {"Eplerenone", "Finerenone", "Spironolactone", "Fludrocortisone", "Hydroxyurea", "Lamivudine", "Valproic acid"}
CAVEAT = ("MATRIX is an unsigned knowledge-graph model: it has no direction of effect and cannot see nutrients or cofactors as a class; "
          "the score is a research-use-only treatment probability, not a rescue prediction; a hit is a hypothesis")


def mapped_inputs():
    gd = pl.read_csv(WORK / "gene_disease_map.csv", infer_schema_length=0).filter(pl.col("matrix_scored") == "true")
    dl = pl.read_csv(WORK / "drug_to_library.csv", infer_schema_length=0).with_columns(pl.col("matrix_rows_scored").cast(pl.Int64))
    return gd, dl.filter(pl.col("matrix_rows_scored") > 0)


def extract() -> None:
    gd, _dl = mapped_inputs()
    diseases = sorted(gd["mondo_id"].unique().to_list())
    files = sorted(glob.glob(str(KG / "matrix_scores" / "*.parquet")))
    assert len(files) == 10, files
    con = duckdb.connect()
    con.execute("PRAGMA threads=3")
    con.execute("PRAGMA memory_limit='6GB'")
    con.register("dis_df", pl.DataFrame({"target": diseases}).to_arrow())
    flist = ", ".join("'" + f + "'" for f in files)
    sql = f"""select s.target, s.source_ec_id, s.transformed_treat_score as t, s.untransformed_treat_score as u, s.rank_drug,
                     s.is_known_positive, s.is_known_negative, s.ec_indications_list, s.ec_indications_list_on_label,
                     s.ec_indications_list_off_label, s.off_label, s.trial_sig_better, s.trial_non_sig_better, s.trial_non_sig_worse
              from read_parquet([{flist}]) s join dis_df d on s.target = d.target where s.source_ec_id is not null"""
    con.execute(f"copy ({sql}) to '{SLICE}' (format parquet, compression zstd)")
    n = con.execute(f"select count(*), count(distinct target), count(distinct source_ec_id) from read_parquet('{SLICE}')").fetchone()
    print(f"extracted slice: {n[0]} rows, {n[1]} diseases, {n[2]} drugs")


def stage_flags(r) -> str:
    out = []
    for k, lab in (("is_known_positive", "TRAIN_KNOWN_POSITIVE"), ("is_known_negative", "TRAIN_KNOWN_NEGATIVE"),
                   ("ec_indications_list_on_label", "EC_INDICATIONS_ON_LABEL"), ("ec_indications_list_off_label", "EC_INDICATIONS_OFF_LABEL"),
                   ("off_label", "OFF_LABEL_LIST"), ("trial_sig_better", "TRIAL_SIG_BETTER"), ("trial_non_sig_better", "TRIAL_NON_SIG_BETTER"),
                   ("trial_non_sig_worse", "TRIAL_NON_SIG_WORSE")):
        if r[k]:
            out.append(lab)
    return "|".join(out) if out else "none"


def build() -> None:
    RESULTS.mkdir(exist_ok=True)
    gd, dl = mapped_inputs()
    sl = pl.read_parquet(SLICE)
    # rank inside each disease among the EC drugs: transformed score, then raw score, then identifier (the first program's primary rank)
    sl = sl.sort(["target", "t", "u", "source_ec_id"], descending=[False, True, True, False])
    sl = sl.with_columns(pl.int_range(1, pl.len() + 1).over("target").alias("rank_t"), pl.len().over("target").alias("n_in"))

    # ---- scores_long: gene x library item ----------------------------------------------------------------------------
    gdm = gd.select([pl.col("hgnc_symbol").alias("gene"), pl.col("mondo_id").alias("target")])
    dlm = dl.select([pl.col("matrix_ec_id").alias("source_ec_id"), "library", "intervention_id"])
    j = (gdm.join(sl.select(["target", "source_ec_id", "t", "u", "rank_t", "n_in"]), on="target")
         .join(dlm, on="source_ec_id"))
    j = j.sort(["t", "u"], descending=True)
    best = (j.unique(subset=["gene", "intervention_id"], keep="first", maintain_order=True)
            .with_columns(pl.col("t").alias("score")))
    del j
    best = best.join(gd.select([pl.col("hgnc_symbol").alias("gene"), pl.col("mondo_id").alias("target"), "sources"]), on=["gene", "target"], how="left")
    drugs = pl.read_parquet(KG / "matrix_lists" / "drug_list.parquet", columns=["id", "name", "drug_target", "drug_function", "drug_class"]).rename({"id": "source_ec_id"})
    best = best.join(drugs, on="source_ec_id", how="left")
    # informational direction flag: the frozen first-program rule (gene symbol is a token of the listed drug target, and the drug is an inhibitor/antagonist/blocker);
    # the substring test is a necessary condition for the token test, so only those rows are checked in Python
    cand = best.filter(pl.col("drug_target").is_not_null() &
                       pl.col("drug_target").str.to_lowercase().str.contains(pl.col("gene").str.to_lowercase(), literal=True))
    flagged = []
    for g, iid, tgt, fn, cl in zip(cand["gene"], cand["intervention_id"], cand["drug_target"], cand["drug_function"], cand["drug_class"]):
        tok = re.compile(r"(?<![A-Za-z0-9])" + re.escape(g) + r"(?![A-Za-z0-9])", re.I)
        if tok.search(tgt or "") and re.search(r"inhibit|antagonist|block", " ".join([tgt or "", fn or "", cl or ""]), re.I):
            flagged.append((g, iid))
    flag_df = pl.DataFrame({"gene": [g for g, _ in flagged], "intervention_id": [i for _, i in flagged], "inhibitor_rule": [True] * len(flagged)},
                           schema={"gene": pl.String, "intervention_id": pl.String, "inhibitor_rule": pl.Boolean})
    best = best.join(flag_df, on=["gene", "intervention_id"], how="left").with_columns(pl.col("inhibitor_rule").fill_null(False))
    best = best.with_columns(pl.when(pl.col("inhibitor_rule")).then(pl.lit("no")).otherwise(pl.lit("unresolved")).alias("direction_ok"))
    out = best.select(["gene", "intervention_id", "score", "direction_ok", "library", "target", "source_ec_id", "name", "rank_t", "n_in", "u", "sources"]).rename(
        {"target": "best_disease", "source_ec_id": "best_matrix_drug", "name": "matrix_drug_name", "rank_t": "rank_in_best_disease", "n_in": "drugs_in_best_disease",
         "u": "untransformed_score", "sources": "gene_disease_sources"})
    out = out.sort(["gene", "score"], descending=[False, True])
    # gzip header with mtime 0 and no file name, so that the compressed bytes are reproducible
    with open(RESULTS / "scores_long.csv.gz", "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, compresslevel=6, mtime=0) as gz:
        out.write_csv(gz)

    # ---- scope -------------------------------------------------------------------------------------------------------
    genes = sorted(gd["hgnc_symbol"].unique().to_list())
    (RESULTS / "universe_genes.txt").write_text("\n".join(genes) + "\n", encoding="utf-8")
    scope = {"genes_file": "universe_genes.txt", "libraries": ["L_drug"],
             "mechanism_classes": ["product_replacement_or_bypass", "cofactor_or_vitamin_responsive", "substrate_reduction_or_blocking",
                                   "detox_or_scavenger", "chaperone_or_stabilizer", "transport_or_uptake_support", "other"],
             "notes": ("Every Cure MATRIX scores (matrix-scores commit 4a53314d0d, KG v0.15.0 + ARPA 5.5), unsigned knowledge-graph model, frozen first-program logic; "
                       "gene -> causal disease nodes (Orphadata + Monarch bulk file, MONDO) that MATRIX scores -> max transformed_treat_score; "
                       "genes listed are the universe genes with at least one mapped, scored disease; "
                       "possible train-test leakage (see LEAKAGE_NOTE.md); scores for L_nutr members that MATRIX scores are in scores_long.csv.gz "
                       "but L_nutr is not declared (see scope_with_L_nutr.json); the declared mechanism classes are informational")}
    (RESULTS / "scope.json").write_text(json.dumps(scope, indent=1) + "\n", encoding="utf-8")
    scope_n = dict(scope, libraries=["L_drug", "L_nutr"],
                   notes=scope["notes"] + "; VARIANT: L_nutr declared, so nutrient truth pairs that MATRIX cannot score count as covered and tie at the minimum")
    (RESULTS / "scope_with_L_nutr.json").write_text(json.dumps(scope_n, indent=1) + "\n", encoding="utf-8")

    # ---- hits.csv for the CDG genes (first-program schema), top 20 EC drugs per rescue-map row -------------------------------
    rows = list(csv.DictReader(open(SHARED / "cdg_gene_rescue_map.csv", encoding="utf-8")))
    dfull = pl.read_parquet(KG / "matrix_lists" / "drug_list.parquet")
    DRUG = {r["id"]: r for r in dfull.iter_rows(named=True)}
    hits = []
    gdi = {}
    for r in gd.iter_rows(named=True):
        gdi.setdefault(r["hgnc_symbol"], []).append(r)
    n_rows_with_hits = 0
    for row in rows:
        g = row["gene"]
        nodes = gdi.get(g)
        if not nodes:
            continue
        ids = [n["mondo_id"] for n in nodes]
        sub = sl.filter(pl.col("target").is_in(ids))
        top = (sub.sort(["t", "u", "source_ec_id"], descending=[True, True, False]).group_by("source_ec_id", maintain_order=True).first()
               .sort(["t", "u", "source_ec_id"], descending=[True, True, False]).head(TOP_N_HITS))
        n_rows_with_hits += 1
        names = {n["mondo_id"]: n for n in nodes}
        mname = dict(zip(gd["mondo_id"], gd["mondo_name"]))
        for rank, x in enumerate(top.iter_rows(named=True), 1):
            d = DRUG[x["source_ec_id"]]
            nm = (d["name"] or "")
            nutr = bool(NUTR_CLASS.search(d["drug_class"] or "")) or d["atc_level_2"] in ("A11", "A12") or nm.lower() in NUTR_NAMES
            nutr = nutr and nm not in NUTR_FALSE_POSITIVES
            klass = "nutrient" if nutr else ("approved_drug" if d["approved_usa"] == "APPROVED" else "other")
            stage = "nutrient_supplement" if nutr else ("approved" if d["approved_usa"] == "APPROVED" else "unknown")
            tok = re.compile(r"(?<![A-Za-z0-9])" + re.escape(g) + r"(?![A-Za-z0-9])", re.I)
            inhib = bool(tok.search(d["drug_target"] or "")) and bool(re.search(r"inhibit|antagonist|block", " ".join([d["drug_target"] or "", d["drug_function"] or "", d["drug_class"] or ""]), re.I))
            note = (f"leakage_flag=no_training_flag_available_for_EC_drugs(not_flaggable); known_to_evaluation_lists={stage_flags(x)}; "
                    f"score_percentile={x['rank_t'] / x['n_in'] * 100:.2f}% (rank {x['rank_t']} of {x['n_in']} in the best disease); "
                    f"raw_score_rank={x['rank_drug']}; matrix_rows_for_disease={x['n_in']}/{N_DRUGS}; "
                    f"best_disease={x['target']} {mname.get(x['target'], '')} (gene-disease sources: {names[x['target']]['sources']}); "
                    f"n_mapped_scored_diseases_for_gene={len(ids)}")
            hits.append({"method": "matrix_scores", "gene": g, "mechanism_label": row["mechanism_label"], "intervention": nm,
                         "intervention_id": f"{x['source_ec_id']}|{d['translator_id']}", "intervention_class": klass, "max_clinical_stage": stage,
                         "mechanism_class": "other", "direction_compatible": "no" if inhib else "unresolved", "score_name": "transformed_treat_score",
                         "score_value": f"{x['t']:.6f}", "rank_within_gene": rank,
                         "evidence_note": note + ("; plainly an inhibitor of the deficient protein" if inhib else ""), "caveats": CAVEAT, "source": SOURCE})
    cols = ["method", "gene", "mechanism_label", "intervention", "intervention_id", "intervention_class", "max_clinical_stage", "mechanism_class",
            "direction_compatible", "score_name", "score_value", "rank_within_gene", "evidence_note", "caveats", "source"]
    with open(RESULTS / "hits.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(hits)

    summ = {
        "genes_attempted": len(genes), "gene_library_pairs_scored_total": out.height,
        "gene_library_pairs_scored_L_drug": out.filter(pl.col("library") == "L_drug").height,
        "gene_library_pairs_scored_L_nutr": out.filter(pl.col("library") == "L_nutr").height,
        "genes_with_a_listed_L_drug_item": out.filter(pl.col("library") == "L_drug")["gene"].n_unique(),
        "distinct_L_drug_items_scored": out.filter(pl.col("library") == "L_drug")["intervention_id"].n_unique(),
        "distinct_L_nutr_items_scored": out.filter(pl.col("library") == "L_nutr")["intervention_id"].n_unique(),
        "pairs_with_inhibitor_rule_direction_no": int((out["direction_ok"] == "no").sum()),
        "cdg_rescue_rows_with_hits": n_rows_with_hits, "hits_rows": len(hits),
        "score_range": [float(out["score"].min()), float(out["score"].max())],
    }
    (RESULTS / "run_summary.json").write_text(json.dumps(summ, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(summ, indent=1))


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else "all"
    if stage in ("extract", "all"):
        extract()
    if stage in ("build", "all"):
        build()
