#!/usr/bin/env python3
"""WS5a: Non-cytotoxic approved-drug gene and compensating-paralog transcriptional upregulation
engine (paralog_tx_v4).

100% CPU-friendly, 100% uniform across all 20,012 human genes (ZERO truth_v4 coupling, ZERO
v3_universe bias, ZERO hardcoded genes):
- Uses stereo-safe drug groups (`drug_safety_v4.py`) so cytotoxic ATC L01A-D flags and withdrawn
  flags propagate across parent+salt rows while chiral stereoisomers (e.g. cytarabine vs cytidine,
  L-dopa vs D-dopa, hexose epimers) stay strictly isolated.
- Ingests Ma'ayan Lab SigCom LINCS L1000 Consensus Chemical Perturbation Signatures AND
  primary-tissue/in-vivo GEO Drug Perturbations, checking directional conflicts across BOTH
  LINCS and GEO, weighting GEO hit fraction (`nh/ns`), and enforcing the <= 450 DEG specificity
  cap both per study and after multi-study aggregation.
- Uses the genome-wide HGNC + ComplexPortal-filtered compensating paralog table
  (`hgnc_paralog_pairs_v4.csv.gz`) uniformly across all 20,012 genes (zero regex false paralogs).

Scope: L_drug_approved_v4, unlisted_score = 0.0.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[3]
V4_SHARED = REPO / "repurposing_v4" / "shared"
V4_LIB = V4_SHARED / "library_v4"
OUT_DIR = REPO / "repurposing_v4" / "methods" / "paralog_tx_v4"

sys.path.insert(0, str(V4_SHARED))
import drug_safety_v4 as ds  # noqa: E402

HEADERS = {"User-Agent": "cdg-repurposing-v4-research/1.0"}

# Generic salt/counter-ion words that must never match as standalone stripped drug names
GENERIC_SALT_STOPWORDS = {
    "acid", "aluminum", "ammonium", "bicarbonate", "bromide", "calcium", "carbonate",
    "chloride", "citrate", "dibasic", "edetate", "fluoride", "gluconate", "hydroxide",
    "iodide", "iron", "lactate", "lithium", "magnesium", "maleate", "monobasic",
    "nitrate", "oxide", "phosphate", "potassium", "sodium", "sulfate", "water", "zinc",
}


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def build_drug_name_lookup(df_drug: pd.DataFrame, drug_meta: dict[str, dict]) -> tuple[dict[str, str], dict[str, str]]:
    """Build collision-safe normalized-name and salt-stripped-name -> eligible stereo-safe group_key maps.

    Prefers exact free-base entries (n1 == n2 and chembl_id != '') over salt/ester prodrugs,
    strips HTML tags, blocks generic counter-ion words, and drops ambiguous stripped collisions.
    """
    exact_cands: dict[str, set[str]] = defaultdict(set)
    exact_freebase: dict[str, set[str]] = defaultdict(set)
    base_cands: dict[str, set[str]] = defaultdict(set)
    base_freebase: dict[str, set[str]] = defaultdict(set)

    for r in df_drug.itertuples(index=False):
        dm = drug_meta[r.therapeutic_id]
        if not dm["eligible"]:
            continue
        gkey = dm["group_key"]
        n1 = ds.norm_drug_name(r.name)
        n2 = ds.strip_salts(r.name)
        is_freebase = (n1 == n2) and bool(r.chembl_id)
        if len(n1) >= 4 and n1 not in GENERIC_SALT_STOPWORDS:
            exact_cands[n1].add(gkey)
            if is_freebase:
                exact_freebase[n1].add(gkey)
        if len(n2) >= 4 and n2 not in GENERIC_SALT_STOPWORDS:
            base_cands[n2].add(gkey)
            if is_freebase:
                base_freebase[n2].add(gkey)

    name_to_gkey: dict[str, str] = {}
    for k, gset in exact_cands.items():
        if len(gset) == 1:
            name_to_gkey[k] = next(iter(gset))
        elif len(exact_freebase.get(k, ())) == 1:
            name_to_gkey[k] = next(iter(exact_freebase[k]))

    base_to_gkey: dict[str, str] = {}
    for k, gset in base_cands.items():
        if len(gset) == 1:
            base_to_gkey[k] = next(iter(gset))
        elif len(base_freebase.get(k, ())) == 1:
            base_to_gkey[k] = next(iter(base_freebase[k]))

    return name_to_gkey, base_to_gkey


def fetch_and_cache_perturbation_sigs(
    df_drug: pd.DataFrame,
    drug_meta: dict[str, dict],
    universe_set: set[str],
    refresh: bool = False,
) -> pd.DataFrame:
    """Download LINCS L1000 Consensus and GEO Drug Perturbations from Enrichr, map strictly to
    eligible stereo-safe approved drug groups, check raw DEG <= 450 BEFORE species filtering,
    and cache compactly (< 3.5 MB).
    """
    cache_p = OUT_DIR / "perturbation_approved_sigs_v4.csv.gz"
    if cache_p.exists() and not refresh:
        df_c = pd.read_csv(cache_p, dtype=str).fillna("")
        if "group_key" in df_c.columns and "human_hits" in df_c.columns:
            return df_c

    name_to_gkey, base_to_gkey = build_drug_name_lookup(df_drug, drug_meta)

    def match_gkey(raw_name: str) -> str:
        n1 = ds.norm_drug_name(raw_name)
        if n1 in name_to_gkey:
            return name_to_gkey[n1]
        n2 = ds.strip_salts(raw_name)
        if n2 in base_to_gkey:
            return base_to_gkey[n2]
        return ""

    # (source, group_key, direction) -> gene -> [total_hits, human_hits]
    sig_gene_counts: dict[tuple[str, str, str], dict[str, list[int]]] = defaultdict(lambda: defaultdict(lambda: [0, 0]))
    sig_study_counts: dict[tuple[str, str, str], int] = defaultdict(int)

    # 1. LINCS_L1000_Chem_Pert_Consensus_Sigs (all human cell lines)
    r1 = requests.get(
        "https://maayanlab.cloud/Enrichr/geneSetLibrary",
        params={"mode": "text", "libraryName": "LINCS_L1000_Chem_Pert_Consensus_Sigs"},
        headers=HEADERS,
        timeout=90,
    )
    r1.raise_for_status()
    for ln in r1.text.splitlines():
        parts = ln.split("\t")
        if len(parts) < 3:
            continue
        term = parts[0].strip()
        if term.endswith(" Up"):
            dname, direc = term[:-3].strip(), "up"
        elif term.endswith(" Down"):
            dname, direc = term[:-5].strip(), "down"
        else:
            continue
        gkey = match_gkey(dname)
        if not gkey:
            continue
        raw_genes = {g.split(",")[0].strip().upper() for g in parts[2:] if g.strip()}
        if not raw_genes or len(raw_genes) > 450:
            continue
        genes = raw_genes & universe_set
        if not genes:
            continue
        key = ("LINCS_consensus", gkey, direc)
        sig_study_counts[key] += 1
        for g in genes:
            sig_gene_counts[key][g][0] += 1
            sig_gene_counts[key][g][1] += 1

    # 2. Drug_Perturbations_from_GEO_up and Drug_Perturbations_from_GEO_down
    for lib_name, direc in (("Drug_Perturbations_from_GEO_up", "up"), ("Drug_Perturbations_from_GEO_down", "down")):
        r2 = requests.get(
            "https://maayanlab.cloud/Enrichr/geneSetLibrary",
            params={"mode": "text", "libraryName": lib_name},
            headers=HEADERS,
            timeout=90,
        )
        r2.raise_for_status()
        for ln in r2.text.splitlines():
            parts = ln.split("\t")
            if len(parts) < 3:
                continue
            term = parts[0].strip()
            if not term:
                continue
            m = re.match(r"^(.+?)\s+(?:DB\d+|human|mouse|rat|GSE\d+)", term, re.I)
            if not m:
                continue  # Skip unparseable GEO terms rather than truncating to word 0
            dname = m.group(1).strip()
            is_human = bool(re.search(r"\bhuman\b", term, re.I))
            gkey = match_gkey(dname)
            if not gkey:
                continue
            raw_genes = {g.split(",")[0].strip().upper() for g in parts[2:] if g.strip()}
            # Check raw DEG <= 450 BEFORE species/universe intersection!
            if not raw_genes or len(raw_genes) > 450:
                continue
            genes = raw_genes & universe_set
            if not genes:
                continue
            key = ("GEO_drug", gkey, direc)
            sig_study_counts[key] += 1
            for g in genes:
                sig_gene_counts[key][g][0] += 1
                if is_human:
                    sig_gene_counts[key][g][1] += 1

    rows = []
    for (src, gkey, direc), gcounts in sorted(sig_gene_counts.items()):
        n_studies = sig_study_counts[(src, gkey, direc)]
        # Enforce recurring-gene filter & post-aggregation <= 450 DEG cap for multi-study GEO drugs!
        filtered_items = []
        for g, (nh, nh_hum) in gcounts.items():
            if src == "GEO_drug" and n_studies >= 4 and nh < 2:
                continue
            filtered_items.append((g, nh, nh_hum))
        if len(filtered_items) > 450:
            # Keep only the top 450 most reproducible genes if a heavily-studied GEO drug exceeds 450
            filtered_items.sort(key=lambda x: (-x[1], -x[2], x[0]))
            filtered_items = filtered_items[:450]
        for g, nh, nh_hum in sorted(filtered_items):
            rows.append({
                "source": src,
                "group_key": gkey,
                "direction": direc,
                "gene": g,
                "n_hits": nh,
                "human_hits": nh_hum,
                "n_studies": n_studies,
            })

    df_sig = pd.DataFrame(rows)
    df_sig.to_csv(cache_p, index=False, compression={"method": "gzip", "mtime": 0})
    return df_sig


def run(refresh: bool = False) -> dict:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str).fillna("")
    df_gu = pd.read_csv(V4_LIB / "gene_universe_v4.csv", dtype=str).fillna("")

    gene_dir = dict(zip(df_gu["hgnc_symbol"], df_gu["default_direction"]))
    universe_genes = sorted(gene_dir.keys())
    universe_set = set(universe_genes)
    cdg198 = set(df_gu[df_gu["in_cdg198"] == "yes"]["hgnc_symbol"])

    drug_meta, gkey_to_tids = ds.build_stereo_safe_drug_groups(df_drug)
    df_sig = fetch_and_cache_perturbation_sigs(df_drug, drug_meta, universe_set, refresh=refresh)

    # Index gene <-> drug perturbation evidence per (source, direction)
    drug_up_genes: dict[tuple[str, str], dict[str, int]] = defaultdict(dict)
    drug_dn_genes: dict[tuple[str, str], dict[str, int]] = defaultdict(dict)
    gene_up_gkeys: dict[str, dict[str, list[tuple[str, int, int, int]]]] = defaultdict(lambda: defaultdict(list))
    gene_dn_gkeys: dict[str, dict[str, list[tuple[str, int, int, int]]]] = defaultdict(lambda: defaultdict(list))

    for r in df_sig.itertuples(index=False):
        if r.group_key not in gkey_to_tids:
            continue
        nh = int(r.n_hits)
        nh_hum = int(r.human_hits)
        ns = max(1, int(r.n_studies))
        if r.direction == "up":
            drug_up_genes[(r.source, r.group_key)][r.gene] = nh
            gene_up_gkeys[r.gene][r.group_key].append((r.source, nh, nh_hum, ns))
        elif r.direction == "down":
            drug_dn_genes[(r.source, r.group_key)][r.gene] = nh
            gene_dn_gkeys[r.gene][r.group_key].append((r.source, nh, nh_hum, ns))

    # Load uniform genome-wide HGNC compensating paralogs (20,012 genes, ComplexPortal heteromers excluded!)
    paralogs_of: dict[str, list[tuple[str, float, str]]] = defaultdict(list)
    par_p = V4_LIB / "hgnc_paralog_pairs_v4.csv.gz"
    if par_p.exists():
        df_par = pd.read_csv(par_p, dtype=str).fillna("")
        for r in df_par.itertuples(index=False):
            a, b = r.gene_a, r.gene_b
            if a not in universe_set or b not in universe_set:
                continue
            sz = max(2, int(r.group_size))
            same_r = r.same_root == "1"
            w = 0.85 if (sz <= 3 or same_r) else max(0.45, 0.80 / math.log2(sz))
            paralogs_of[a].append((b, w, r.group_name))
            paralogs_of[b].append((a, w, r.group_name))

    def has_directional_conflict(gkey: str, target_g: str, direc: str) -> bool:
        """Check opposite-direction conflict across BOTH LINCS_consensus and GEO_drug."""
        same_lincs = (drug_up_genes if direc == "up" else drug_dn_genes).get(("LINCS_consensus", gkey), {}).get(target_g, 0)
        opp_lincs = (drug_dn_genes if direc == "up" else drug_up_genes).get(("LINCS_consensus", gkey), {}).get(target_g, 0)
        if opp_lincs > 0:
            return True
        same_geo = (drug_up_genes if direc == "up" else drug_dn_genes).get(("GEO_drug", gkey), {}).get(target_g, 0)
        opp_geo = (drug_dn_genes if direc == "up" else drug_up_genes).get(("GEO_drug", gkey), {}).get(target_g, 0)
        if opp_geo > 0:
            # Reject GEO hit if opposite direction is seen in GEO unless same-direction dominates >= 2x (or LINCS agrees)
            if same_lincs == 0 and (same_geo < 2 or same_geo < 2 * opp_geo):
                return True
        return False

    def tfidf_pert_score(gkey: str, target_g: str, direc: str) -> tuple[float, str]:
        """Compute gene-specific TF-IDF score for drug `gkey` perturbing `target_g` in `direc`."""
        src_map = gene_up_gkeys[target_g] if direc == "up" else gene_dn_gkeys[target_g]
        ev_list = src_map.get(gkey)
        if not ev_list or has_directional_conflict(gkey, target_g, direc):
            return 0.0, ""

        n_drugs_for_g = len(src_map)
        gene_idf = 1.0 / math.log2(3.0 + n_drugs_for_g)
        total = 0.0
        src_tags = []
        has_lincs = False
        has_strong_geo = False
        for src, nh, nh_hum, ns in ev_list:
            d_deg = len((drug_up_genes if direc == "up" else drug_dn_genes)[(src, gkey)])
            drug_idf = 1.0 / math.log2(4.0 + d_deg)
            if src == "LINCS_consensus":
                has_lincs = True
                base = 1.0
                rep_w = 1.0
            else:
                frac = nh / float(ns)
                # Weight human GEO studies higher than rodent studies, scaled by replication fraction
                sp_w = 1.0 if nh_hum > 0 else 0.72
                rep_w = sp_w * min(1.30, (0.45 + 0.85 * frac) * (1.0 + 0.12 * math.log2(1.0 + nh)))
                base = 0.85
                if frac >= 0.25 or nh >= 2:
                    has_strong_geo = True
            total += base * drug_idf * gene_idf * rep_w
            src_tags.append(f"{src}({nh}/{ns},hum={nh_hum},deg={d_deg})")
        if has_lincs and has_strong_geo:
            total *= 1.35
        return total, "; ".join(src_tags)

    score_rows = []
    cdg_rows = []
    n_genes_scored = 0

    for g in universe_genes:
        gdir = gene_dir[g]
        if gdir not in ("LoF", "GoF", "mixed"):
            continue  # Skip unresolved-direction genes cleanly
        cand_by_gkey: dict[str, tuple[float, str, str]] = {}

        if gdir == "GoF":
            for gkey in gene_dn_gkeys.get(g, ()):
                raw, tags = tfidf_pert_score(gkey, g, "down")
                sc = round(24.0 * raw, 5)
                if sc >= 0.06:
                    cand_by_gkey[gkey] = (sc, "TX1_own_gene_down_GoF", f"downregulates GoF {g} [{tags}]")
        else:
            mult = 1.0 if gdir == "LoF" else 0.65
            for gkey in gene_up_gkeys.get(g, ()):
                raw, tags = tfidf_pert_score(gkey, g, "up")
                sc = round(24.0 * mult * raw, 5)
                if sc >= 0.06:
                    cand_by_gkey[gkey] = (sc, "TX1_own_gene_up_LoF" if gdir == "LoF" else "TX1_mixed_allele_up", f"upregulates {g} [{tags}]")
            for par_g, par_w, grp_name in paralogs_of.get(g, ()):
                for gkey in gene_up_gkeys.get(par_g, ()):
                    # Never score a paralog-upregulating drug that downregulates own gene g in LINCS or GEO!
                    if (
                        g in drug_dn_genes.get(("LINCS_consensus", gkey), {})
                        or g in drug_dn_genes.get(("GEO_drug", gkey), {})
                    ):
                        continue
                    raw, tags = tfidf_pert_score(gkey, par_g, "up")
                    sc = round(18.0 * mult * par_w * raw, 5)
                    if sc >= 0.06:
                        prev = cand_by_gkey.get(gkey)
                        if prev is None or sc > prev[0]:
                            cand_by_gkey[gkey] = (sc, "TX2_paralog_up_LoF", f"upregulates HGNC paralog {par_g} ({grp_name}) of {g} [{tags}]")

        if not cand_by_gkey:
            continue
        n_genes_scored += 1
        top_gkeys = sorted(cand_by_gkey.items(), key=lambda kv: (-kv[1][0], kv[0]))[:25]
        for gkey, (sc, layer, detail) in top_gkeys:
            tids_sorted = sorted(gkey_to_tids[gkey], key=lambda t: (0 if drug_meta[t]["has_v3"] else 1, len(drug_meta[t]["name"]), t))
            for idx_t, tid in enumerate(tids_sorted):
                sc_t = sc if idx_t == 0 else round(sc * 0.999, 5)
                score_rows.append({"gene": g, "intervention_id": tid, "score": sc_t, "layer": layer})
            if g in cdg198:
                tid0 = tids_sorted[0]
                dm = drug_meta[tid0]
                cdg_rows.append({
                    "gene": g,
                    "therapeutic_id": tid0,
                    "chembl_id": dm["chembl_id"],
                    "drug_name": dm["name"],
                    "score": sc,
                    "layer": layer,
                    "oral": dm["oral"],
                    "cns_mpo_5": "" if dm["cns_mpo"] is None else dm["cns_mpo"],
                    "black_box_warning": dm["black_box"],
                    "detail": detail,
                })

    df_scores = pd.DataFrame(score_rows)
    df_scores.to_csv(OUT_DIR / "scores_long.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    (OUT_DIR / "universe_genes.txt").write_text("\n".join(universe_genes) + "\n", encoding="utf-8")
    (OUT_DIR / "scope.json").write_text(
        json.dumps({
            "genes_file": "universe_genes.txt",
            "libraries": ["L_drug_approved_v4"],
            "unlisted_score": 0.0,
            "mechanism_classes": ["other", "chaperone_or_stabilizer"],
            "notes": "WS5a non-cytotoxic stereo-safe approved-drug gene and HGNC-paralog transcriptional perturbation ranker (LINCS Consensus + GEO Drug Perturbations).",
        }, indent=2) + "\n",
        encoding="utf-8",
    )

    df_cdg = pd.DataFrame(cdg_rows).sort_values(["gene", "score"], ascending=[True, False]) if cdg_rows else pd.DataFrame()
    df_cdg.to_csv(OUT_DIR / "cdg198_hits.csv", index=False)

    summary = {
        "method": "paralog_tx_v4",
        "built_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_universe_genes": len(universe_genes),
        "n_perturbation_sig_rows": int(len(df_sig)),
        "n_approved_drug_groups_in_sigs": int(df_sig["group_key"].nunique()) if len(df_sig) else 0,
        "n_scored_pairs": int(len(df_scores)),
        "n_genes_with_positive_drug": n_genes_scored,
        "cdg198_genes_with_positive_approved_drug": int(df_cdg["gene"].nunique()) if len(df_cdg) else 0,
        "cdg198_positive_rows": int(len(df_cdg)),
        "cdg198_by_layer": df_cdg["layer"].value_counts().to_dict() if len(df_cdg) else {},
        "sha256_scores": sha256(OUT_DIR / "scores_long.csv.gz"),
    }
    (OUT_DIR / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(refresh="--refresh" in sys.argv), indent=2))
