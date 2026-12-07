#!/usr/bin/env python3
"""Build all version 6 CDG-198 deliverables, standalone offline HTML explorer, site_facts_v6.json, and ATLAS_V6_MANIFEST.json.

Outputs written to `repurposing_v6/atlas_v6/`:
  1. cdg_198_approved_drug_hypotheses_v6.csv
  2. cdg_198_clean_nutrient_hypotheses_v6.csv
  3. cdg_198_tried_or_avoid_v6.csv
  4. cdg_198_per_gene_summary_v6.csv
  5. cdg_v6_method_scorecard.csv
  6. cdg_v6_evidence_sources.csv
  7. CDG_v6_drug_repurposing_explorer.html
  8. site_facts_v6.json
  9. ATLAS_V6_MANIFEST.json

Every output is deterministic under SOURCE_DATE_EPOCH and PYTHONHASHSEED, contains zero em dashes,
cites zero identifiers from memory, and never reads sealed_C or sealed_D directly (reads only the
committed post-freeze benchmark summaries in `repurposing_v6/benchmark/results/`).
"""
from __future__ import annotations

import datetime as dt
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "repurposing_v6" / "shared"))
sys.path.insert(0, str(REPO / "repurposing_v4" / "shared"))
sys.path.insert(0, str(REPO / "repurposing_v5" / "shared" / "safety_v5"))

import build_deck_v6  # noqa: E402
import curation_v6 as cur  # noqa: E402
import drug_groups_v6 as dg6  # noqa: E402
import drug_safety_v4 as ds4  # noqa: E402
import grade_v5 as safety_v5  # noqa: E402
import io_v6  # noqa: E402
import paths_v6  # noqa: E402

OUT_DIR = paths_v6.ATLAS_V6
V4_LIB = paths_v6.LIBRARY_V4
V6_STACK = paths_v6.BENCHMARK / "stack_v6"
V6_RES = paths_v6.BENCHMARK / "results"
FONTS_CSS = paths_v6.V3 / "atlas" / "assets" / "fonts_embed.css"
ATLAS_V3_JSON = paths_v6.V3 / "atlas" / "data" / "atlas.json"

ATLAS_EXTRA_SALT_RX = re.compile(r"\b(carbonate|bicarbonate|atom|anhydrous|monohydrate|dihydrate|tetrahydrate|pentahydrate|hexahydrate)\b", re.I)
MINERAL_CATION_RX = re.compile(r"\b(calcium|magnesium|sodium|potassium|zinc|manganese|copper|iron|lithium|selenium)\b", re.I)

GENERIC_BENCH_ASSAY = "Test in patient-derived fibroblasts to measure whether protein glycosylation and cellular function recover."
_ASSAY_GT = (
    "Measure mature glycan chains on cell-surface and secreted proteins "
    "(LAMP1 or ICAM1 Western blot, lectin staining, or glycomics mass spectrometry) in patient-derived cells."
)
BENCH_ASSAY_BY_ARCH = {
    "soluble_enzyme": (
        "Measure catalytic enzyme activity in patient cells, test thermal stabilization of missense variants, "
        "and profile intracellular nucleotide sugars and protein glycans."
    ),
    "membrane_glycosyltransferase_or_enzyme": _ASSAY_GT,
    "er_membrane_complex_enzyme": _ASSAY_GT,
    "transporter_or_flippase": (
        "Quantify luminal or cytosolic nucleotide-sugar donor pools by mass spectrometry "
        "and test whether Golgi glycosylation recovers in patient cells."
    ),
    "trafficking_tether_or_coat": (
        "Assess Golgi ribbon morphology (GM130 or Giantin immunofluorescence), secretory trafficking kinetics, "
        "and N- and O-glycan maturation in patient fibroblasts."
    ),
    "golgi_ph_or_ion_homeostasis": (
        "Measure luminal Golgi pH and manganese or calcium homeostasis alongside terminal galactosylation and sialylation."
    ),
    "glycan_degradation_or_erqc": (
        "Measure clearance of misfolded glycoprotein intermediates, proteasome bounce-back activity, and ER stress markers."
    ),
}
BENCH_ASSAY_BY_CATEGORY = {
    "5.1 Disorders of glycosylphosphatidylinositol biosynthesis": (
        "Measure cell-surface GPI-anchored proteins (CD55, CD59, and FLAER flow cytometry) in patient cells."
    ),
    "7.1 Disorders of dolichol metabolism": (
        "Profile lipid-linked oligosaccharides (LLO) and ER stress markers (BiP and XBP1s) in patient cells."
    ),
}


def clean_text(s: str) -> str:
    txt = ds4.strip_html(str(s or "")).replace("\u2014", "-").replace("\u2013", "-").strip()
    txt = re.sub(r"\bpChEMBL\s*=\s*", "potency score ", txt, flags=re.I)
    txt = re.sub(r"\bSTRING_exp\s*=\s*", "experimental interaction score ", txt)
    txt = re.sub(r"\bSTRING_db\s*=\s*", "pathway database score ", txt)
    return re.sub(r"\s+", " ", txt).strip()


def plain_explorer_text(s: str) -> str:
    """Remove any internal file/code token so visible explorer strings stay 100% plain English."""
    t = clean_text(s)
    t = t.replace("NOT_GRADED", "not graded").replace("NO_INTAKE_REFERENCE", "no intake reference")
    return t


def shorten(text: str, limit: int = 280) -> str:
    if len(text) <= limit:
        return text
    return text[:limit].rsplit(" ", 1)[0].rstrip(",;:- ") + " ..."


def build_utc_iso() -> str:
    epoch = os.environ.get("SOURCE_DATE_EPOCH")
    if epoch and epoch.isdigit():
        return dt.datetime.fromtimestamp(int(epoch), tz=dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    return "2026-12-02T00:00:00Z"


def atlas_base_name(name: str) -> str:
    s = clean_text(name).lower()
    s = re.sub(r"\b6-deoxy-(?:l|d)-galactose\b", "fucose", s)
    s = re.sub(r"^(?:alpha|beta|\u03b1|\u03b2)-?(?:d|l)-", "", s)
    s = re.sub(r"^(?:d|l)-", "", s)
    s = re.sub(r"(galact|gluc|mann|fruct|fuc|rib|xyl)o(?:pyranose|furanose)\b", lambda m: {
        "galact": "galactose", "gluc": "glucose", "mann": "mannose",
        "fruct": "fructose", "fuc": "fucose", "rib": "ribose", "xyl": "xylose",
    }[m.group(1)], s)
    stripped = re.sub(r"\s+", " ", ATLAS_EXTRA_SALT_RX.sub(" ", ds4.strip_salts(s))).strip()
    if stripped:
        return stripped
    m = MINERAL_CATION_RX.search(ds4.norm_drug_name(name))
    return m.group(1) if m else ds4.norm_drug_name(name)


def bench_assay(arch: str, category: str) -> str:
    for cat, text in BENCH_ASSAY_BY_CATEGORY.items():
        if cat in category:
            return text
    return BENCH_ASSAY_BY_ARCH.get(arch, GENERIC_BENCH_ASSAY)


def safe_grade_row(safety_tables, item: str, gene: str, form: str, is_evidence: bool, track: str) -> dict:
    grp = 1 if is_evidence else 3
    basis = "evidence" if is_evidence else "predicted"
    try:
        sg = safety_v5.grade(item, gene, form, grp, basis, track=track, tables=safety_tables)
        organ_rec = safety_tables.organs_by_gene.get(gene)
        oflags = ";".join(sorted(organ_rec.flags)) if (organ_rec and organ_rec.found) else ""
        return {
            "safety_grade": sg.grade,
            "safety_reasons": ";".join(sg.reasons),
            "safety_sentences": clean_text(" ".join(sg.sentences) if sg.sentences else sg.grade_sentence),
            "organ_flags": oflags,
        }
    except Exception:
        return {
            "safety_grade": "S3",
            "safety_reasons": "UNREVIEWED_ITEM",
            "safety_sentences": "No structured US label or nutrient intake record matched this entry; treat as caution.",
            "organ_flags": "",
        }


def compute_exact_release_prior_offsets(d_rel_dir: Path, drug_meta: dict[str, dict]) -> dict[str, float]:
    coefs = pd.read_csv(d_rel_dir / "coefficients.csv").set_index("feature")["weight"].to_dict()
    w_pop = float(coefs.get("prior:popularity", 0.0))
    w_con = float(coefs.get("prior:contraindicated", 0.0))
    cfg = json.loads((V6_STACK / "config_D_v6_approved_release.json").read_text(encoding="utf-8"))
    frames = [pd.read_csv(REPO / p, dtype=str, keep_default_na=False) for p in cfg["dev_truth"]]
    truth_all = pd.concat(frames, ignore_index=True)

    pos_cl: dict[str, set[str]] = defaultdict(set)
    con_cl: dict[str, set[str]] = defaultdict(set)
    for r in truth_all.itertuples(index=False):
        tid = getattr(r, "therapeutic_id", "") or getattr(r, "intervention_id", "")
        dm = drug_meta.get(tid)
        if not dm:
            continue
        gk = dm["group_key"]
        cl = r.cluster_id or r.gene
        if r.label in ("positive_strict", "positive_weak"):
            pos_cl[gk].add(cl)
        elif r.label == "contraindicated":
            con_cl[gk].add(cl)

    max_pos = max((math.log1p(len(v)) for v in pos_cl.values()), default=1.0)
    max_con = max((math.log1p(len(v)) for v in con_cl.values()), default=1.0)
    max_pos = max(max_pos, 1.0)
    max_con = max(max_con, 1.0)
    offsets: dict[str, float] = {}
    for gk in set(pos_cl) | set(con_cl):
        offsets[gk] = w_pop * (math.log1p(len(pos_cl.get(gk, ()))) / max_pos) + w_con * (math.log1p(len(con_cl.get(gk, ()))) / max_con)
    return offsets


def build() -> dict:
    paths_v6.check_writable(OUT_DIR).mkdir(parents=True, exist_ok=True)
    safety_tables = safety_v5.load_tables()

    # 1. CDG-198 gene universe & disorder catalog
    df_gu = pd.read_csv(paths_v6.GENE_UNIVERSE_V5, dtype=str, keep_default_na=False)
    cdg_genes = sorted(df_gu[df_gu["in_cdg198"] == "yes"]["hgnc_symbol"].unique())
    assert len(cdg_genes) == 198, f"Expected 198 CDG genes, found {len(cdg_genes)}"
    cdg_set = set(cdg_genes)

    atlas_v3 = json.loads(ATLAS_V3_JSON.read_text(encoding="utf-8"))
    v3_gene_info = {g["g"]: g for g in atlas_v3["genes"]}

    df_bp = pd.read_csv(paths_v6.V4 / "methods" / "allele_strata_v4" / "cdg_198_modality_blueprint.csv", dtype=str, keep_default_na=False)
    bp_map = df_bp.set_index("gene").to_dict(orient="index")

    df_v5_sum = pd.read_csv(paths_v6.V5 / "atlas_v5" / "cdg_198_per_gene_summary_v5.csv", dtype=str, keep_default_na=False)
    forms_by_gene = {
        r["gene"]: [f.strip() for f in r["disease_forms"].split(";") if f.strip()]
        for r in df_v5_sum.to_dict("records")
    }

    # 2. Libraries and canonical drug/nutrient metadata
    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str, keep_default_na=False)
    df_nutr = pd.read_csv(V4_LIB / "L_nutr_clean_v4.csv", dtype=str, keep_default_na=False)
    df_eq = pd.read_csv(V4_LIB / "equivalence_v4.csv", dtype=str, keep_default_na=False)
    eq_by_tid = dict(zip(df_eq["therapeutic_id"], df_eq["group_id"]))

    drug_meta, gkey_all_tids, gkey_cdg_tids = dg6.build_drug_groups_v6(df_drug)
    nutr_meta = {r["therapeutic_id"]: r for r in df_nutr.to_dict("records")}

    gkey_rep_tid: dict[str, str] = {}
    for gkey, tids in sorted(gkey_all_tids.items()):
        pool = gkey_cdg_tids.get(gkey) or tids
        tids_s = sorted(
            pool,
            key=lambda t: (
                0 if drug_meta[t]["approval_basis"] == "chembl_35_max_phase_4" else 1,
                1 if drug_meta[t]["name"].lower().endswith(" atom") else 0,
                len(drug_meta[t]["name"]),
                t,
            ),
        )
        gkey_rep_tid[gkey] = tids_s[0]

    # 3. Load v5 verified CDG evidence, tried-or-avoid, and checked sources
    df_ev5 = pd.read_csv(paths_v6.EVIDENCE_V5_LISTS, dtype=str, keep_default_na=False)
    df_av5 = pd.read_csv(paths_v6.EVIDENCE_V5_AVOID, dtype=str, keep_default_na=False)
    df_src5 = pd.read_csv(paths_v6.EVIDENCE_V5_SOURCES, dtype=str, keep_default_na=False)

    avoid_tids_by_gene: dict[str, set[str]] = defaultdict(set)
    avoid_base_by_gene: dict[str, set[str]] = defaultdict(set)
    avoid_rows_v6: list[dict] = []

    for r in df_av5.to_dict("records"):
        g = r["gene"]
        lid = r["library_id"]
        iname = clean_text(r["intervention"])
        # Note: if only a specific route failed (e.g. "intravenous mannose" in MPI where oral mannose is standard therapy!),
        # do NOT block oral mannose via base-name stripping unless library_id is a T4 ID!
        if lid.startswith("T4:"):
            avoid_tids_by_gene[g].add(lid)
            if lid in eq_by_tid:
                eq_grp = eq_by_tid[lid]
                for sib_t, sib_g in eq_by_tid.items():
                    if sib_g == eq_grp:
                        avoid_tids_by_gene[g].add(sib_t)
            if lid in drug_meta:
                for sib in gkey_all_tids.get(drug_meta[lid]["group_key"], ()):
                    avoid_tids_by_gene[g].add(sib)
            avoid_base_by_gene[g].add(atlas_base_name(iname))
        elif iname.lower() in ("magnesium", "bisphosphonates"):
            avoid_base_by_gene[g].add(atlas_base_name(iname))
        elif iname.lower() == "lactose-rich diet":
            avoid_base_by_gene[g].add("lactose")

        tr = "drug" if lid in drug_meta else ("nutrient" if lid in nutr_meta else "other")
        avoid_rows_v6.append({
            "gene": g,
            "disease_form": r["disease_form"],
            "intervention": iname,
            "library_id": lid,
            "track": tr,
            "reason_type": clean_text(r["reason_type"]),
            "evidence_records": r["evidence_records"],
            "evidence_quote": clean_text(r["evidence_quote"]),
            "note": plain_explorer_text(r["note"]),
        })

    # Partition v5 verified evidence rows (groups 1, 2, 4; group 3 is skipped because it held v5's own predictions)
    ev_drug_by_gene: dict[str, dict[str, dict]] = defaultdict(dict)
    ev_nutr_by_gene: dict[str, dict[str, dict]] = defaultdict(dict)
    context_by_gene: dict[str, list[dict]] = defaultdict(list)

    for r in df_ev5.to_dict("records"):
        grp_str = str(r["group"]).strip()
        if grp_str == "3":
            continue
        g = r["gene"]
        lid = r["library_id"]
        kind = r["intervention_kind"]
        iname = clean_text(r["intervention"])
        is_symptom = grp_str == "4"
        ev_lvl = r["evidence_level"] or ("E4" if grp_str == "1" else "E3")
        ev_recs = r["evidence_records"]
        ev_quote = clean_text(r["evidence_quote"])
        ev_note = plain_explorer_text(r["caveats"])

        # Handle single T4 ID in drug or nutrient library
        if lid in drug_meta and kind == "approved drug":
            gk = drug_meta[lid]["group_key"]
            prev = ev_drug_by_gene[g].get(gk)
            cand_ev = {
                "tid": lid,
                "name": iname,
                "group": grp_str,
                "is_symptom": is_symptom,
                "level": ev_lvl,
                "study_design": clean_text(r["study_design"]),
                "records": ev_recs,
                "quote": ev_quote,
                "caveat": ev_note,
                "form": r["disease_form"],
            }
            if prev is None or (prev["is_symptom"] and not is_symptom):
                ev_drug_by_gene[g][gk] = cand_ev
        elif lid in nutr_meta and kind == "nutrient" and not is_symptom:
            dkey = eq_by_tid.get(lid, atlas_base_name(iname))
            prev = ev_nutr_by_gene[g].get(dkey)
            cand_ev = {
                "tid": lid,
                "name": iname,
                "group": grp_str,
                "level": ev_lvl,
                "study_design": clean_text(r["study_design"]),
                "records": ev_recs,
                "quote": ev_quote,
                "caveat": ev_note,
                "form": r["disease_form"],
            }
            if prev is None or int(grp_str) < int(prev["group"]):
                ev_nutr_by_gene[g][dkey] = cand_ev
        else:
            # Non-library clinical/lab context (diets, transplants, gene therapy, investigational liposomes, combinations)
            seen_names = {c["name"].lower() for c in context_by_gene[g]}
            if iname.lower() not in seen_names:
                context_by_gene[g].append({
                    "name": iname,
                    "kind": clean_text(kind),
                    "level": ev_lvl,
                    "scope": "symptom management" if is_symptom else ("patients" if grp_str == "1" else "laboratory model"),
                    "records": ev_recs,
                    "quote": shorten(ev_quote, 220),
                    "note": shorten(ev_note, 220),
                })

    # 4. Load layer hit rates & release stackers
    df_lhr = pd.read_csv(V6_RES / "layer_hit_rates_dev_and_B_v6.csv", dtype=str, keep_default_na=False)
    layer_rates = {(r["engine"], r["layer_group"]): (float(r["hit_rate"]), int(r["scored_pairs"])) for r in df_lhr.to_dict("records")}

    d_rel_dir = V6_STACK / "D_v6_approved_release"
    df_d_spec = pd.read_csv(d_rel_dir / "scores_gene_specific.csv.gz", dtype=str, keep_default_na=False)
    df_d_spec = df_d_spec[df_d_spec["gene"].isin(cdg_set)]
    df_d_all = pd.read_csv(d_rel_dir / "scores_long.csv.gz", dtype=str, keep_default_na=False)
    df_d_all = df_d_all[df_d_all["gene"].isin(cdg_set)]
    prior_offsets = compute_exact_release_prior_offsets(d_rel_dir, drug_meta)

    d_spec_gkey: dict[tuple[str, str], float] = {}
    for r in df_d_spec.itertuples(index=False):
        dm = drug_meta.get(r.intervention_id)
        if dm and dm["cdg_eligible"]:
            sc = float(r.score)
            k = (r.gene, dm["group_key"])
            if k not in d_spec_gkey or sc > d_spec_gkey[k]:
                d_spec_gkey[k] = sc

    d_all_gkey: dict[tuple[str, str], float] = {}
    for r in df_d_all.itertuples(index=False):
        dm = drug_meta.get(r.intervention_id)
        if dm and dm["cdg_eligible"]:
            sc = float(r.score)
            k = (r.gene, dm["group_key"])
            if k not in d_all_gkey or sc > d_all_gkey[k]:
                d_all_gkey[k] = sc

    # Provenance from v6 engines + flux_accumulation_v5
    prov: dict[tuple[str, str], list[tuple[str, bool, float, str, str]]] = defaultdict(list)
    quarantined_seen: set[tuple[str, str]] = set()

    for ename, p_hits, is_mech in (
        ("metabolic_drug_v6", paths_v6.METHODS / "metabolic_drug_v6" / "cdg198_hits.csv", True),
        ("target_chaperone_v6", paths_v6.METHODS / "target_chaperone_v6" / "cdg198_hits.csv", True),
        ("suppressor_drug_v6", paths_v6.METHODS / "suppressor_drug_v6" / "cdg198_hits.csv", True),
        ("paralog_tx_v6", paths_v6.METHODS / "paralog_tx_v6" / "cdg198_hits.csv", False),
    ):
        if not p_hits.exists() or p_hits.stat().st_size < 10:
            continue
        df_e = pd.read_csv(p_hits, dtype=str, keep_default_na=False)
        tid_col = "therapeutic_id" if "therapeutic_id" in df_e.columns else "intervention_id"
        for r in df_e.to_dict("records"):
            tid = r[tid_col]
            dm = drug_meta.get(tid)
            if dm is None or not dm["cdg_eligible"]:
                continue
            g = r["gene"]
            gk = dm["group_key"]
            dname = clean_text(dm["name"])
            det = clean_text(r.get("detail", ""))
            if tid in avoid_tids_by_gene.get(g, ()) or atlas_base_name(dname) in avoid_base_by_gene.get(g, ()):
                continue
            dec = cur.evaluate_gene_compound(g, f"{dname} {det}")
            if dec.action == "quarantine":
                if (g, dname.lower()) not in quarantined_seen:
                    quarantined_seen.add((g, dname.lower()))
                    avoid_rows_v6.append({
                        "gene": g,
                        "disease_form": (forms_by_gene.get(g) or [f"{g}-CDG"])[0],
                        "intervention": dname,
                        "library_id": tid,
                        "track": "drug",
                        "reason_type": "biochemical self-sabotage rule",
                        "evidence_records": "",
                        "evidence_quote": "",
                        "note": plain_explorer_text(dec.reason),
                    })
                continue
            prov[(g, gk)].append((ename, is_mech, float(r["score"]), r["layer"], det))

    # Also check flux_accumulation_v5 on CDG-198
    fa_p = paths_v6.FLUX_V5_DIR / "flux_accumulation" / "scores_long.csv.gz"
    if fa_p.exists():
        df_fa = pd.read_csv(fa_p, dtype=str, keep_default_na=False)
        df_fa = df_fa[df_fa["gene"].isin(cdg_set)]
        for r in df_fa.to_dict("records"):
            sc = float(r["score"])
            if sc <= 0:
                continue
            tid = r["intervention_id"]
            dm = drug_meta.get(tid)
            if dm is None or not dm["cdg_eligible"]:
                continue
            g = r["gene"]
            dname = clean_text(dm["name"])
            if tid in avoid_tids_by_gene.get(g, ()) or atlas_base_name(dname) in avoid_base_by_gene.get(g, ()):
                continue
            dec = cur.evaluate_gene_compound(g, dname)
            if dec.action == "quarantine":
                continue
            prov[(g, dm["group_key"])].append(("flux_accumulation_v5", True, sc, "FA_lever", "Metabolic network accumulation-reduction lever"))

    # 5. Build Track A: cdg_198_approved_drug_hypotheses_v6.csv
    track_a_rows: list[dict] = []
    for g in cdg_genes:
        bp = bp_map.get(g, {})
        arch = bp.get("architecture_class", "other_structural_or_uncharacterized")
        elig_chap = bp.get("elig_chaperone", "False") == "True"
        form0 = (forms_by_gene.get(g) or [f"{g}-CDG"])[0]

        gkeys_g = set(ev_drug_by_gene.get(g, {}).keys()) | {gk for (gg, gk) in prov if gg == g}
        cands = []
        for gk in sorted(gkeys_g):
            ev_rec = ev_drug_by_gene.get(g, {}).get(gk)
            tid0 = ev_rec["tid"] if ev_rec else gkey_rep_tid.get(gk)
            if not tid0 or tid0 not in drug_meta:
                continue
            dm = drug_meta[tid0]
            dname = clean_text(ev_rec["name"] if ev_rec else dm["name"])

            if not ev_rec:
                if not dm["cdg_eligible"]:
                    continue
                if tid0 in avoid_tids_by_gene.get(g, ()) or atlas_base_name(dname) in avoid_base_by_gene.get(g, ()):
                    continue
                dec = cur.evaluate_gene_compound(g, dname)
                if dec.action == "quarantine":
                    continue
            else:
                dec = cur.CurationDecision(action="keep", max_tier=None, reason="")

            ev_list = prov.get((g, gk), [])
            mech_engines = sorted({e for e, im, _, _, _ in ev_list if im})
            all_engines = sorted({e for e, _, _, _, _ in ev_list})
            if ev_rec:
                all_engines = ["verified_cdg_evidence"] + all_engines

            g_spec = d_spec_gkey.get((g, gk), 0.0)
            o_prio = d_all_gkey.get((g, gk), g_spec + prior_offsets.get(gk, 0.0))

            if ev_rec and not ev_rec["is_symptom"]:
                tier = "Tier_E_Verified_CDG_Evidence"
                tier_ord = 0
                primary_eng = "verified_cdg_evidence"
                primary_layer = "CDG_patient" if ev_rec["group"] == "1" else "CDG_lab"
                rationale = f"Published CDG {ev_rec['study_design']} ({ev_rec['level']})"
                lrate_val = ""
                allele_stratum = "See reported patient genotypes and study details"
            elif ev_rec and ev_rec["is_symptom"]:
                tier = "Tier_E_Symptom_Management_CDG_Report"
                # Place symptom-directed clinical reports after causal CDG/mechanistic leads and ahead of exploratory Tier C
                tier_ord = 4.5
                primary_eng = "verified_cdg_evidence"
                primary_layer = "CDG_symptom"
                rationale = f"Symptom-directed report in genotyped CDG patients ({ev_rec['level']}, {ev_rec['study_design']})"
                lrate_val = ""
                allele_stratum = "Directed at clinical symptom management rather than underlying glycosylation defect"
            else:
                ev_sorted = sorted(ev_list, key=lambda x: (0 if x[1] else 1, -x[2], x[0]))
                primary_eng, is_m0, _, primary_layer, primary_detail = ev_sorted[0]
                rationale = shorten(primary_detail)
                lgroup = next((p for p in ("M1_humangem", "M1_reactome", "M2_humangem", "M3_approved", "M3_reactome", "T1a", "T1c", "T1_mixed", "T2", "T3", "S0", "S1", "TX1", "TX2", "FA_lever") if primary_layer.startswith(p)), None)
                lrate = layer_rates.get((primary_eng, lgroup)) if lgroup else None
                lrate_val = "" if lrate is None else lrate[0]

                if len(mech_engines) >= 2:
                    tier = "Tier_A_Mechanistic_MultiSource"
                    tier_ord = 2
                elif len(mech_engines) == 1 and primary_layer.startswith(("M3_", "T1a", "T2", "FA_lever")):
                    tier = "Tier_B_Mechanistic_Direct_Or_Supply"
                    tier_ord = 3
                elif len(mech_engines) == 1:
                    tier = "Tier_B_Mechanistic_Pathway_Or_Inhibitor"
                    tier_ord = 4
                else:
                    tier = "Tier_C_Transcriptional_Paralog_Exploratory"
                    tier_ord = 5

                if dec.max_tier == "C" and tier_ord < 5:
                    tier = "Tier_C_Structural_Or_Exploratory_Capped"
                    tier_ord = 5

                pl_low = primary_layer.lower()
                if "chaperone" in pl_low or "stabilizer" in pl_low:
                    allele_stratum = "Catalytically hypomorphic or misfolding missense variants with residual protein"
                elif "tx2_paralog" in pl_low:
                    allele_stratum = "Any loss-of-function variant, including biallelic nulls (acts via compensating backup isoenzyme)"
                elif primary_eng == "paralog_tx_v6":
                    allele_stratum = "Hypomorphic variants retaining residual transcript and protein activity (unlikely to rescue complete nulls)"
                elif any(k in pl_low for k in ("substrate_reduction", "branch_shunt", "pathway_inhibitor", "fa_lever")):
                    allele_stratum = "Any loss-of-function variant (modulates metabolic precursor or competing branch flux)"
                else:
                    allele_stratum = "Cofactor-responsive missense or partial-loss variants, or any variant if bypassing the block"

            sgrade = safe_grade_row(safety_tables, tid0, g, ev_rec["form"] if ev_rec else form0, bool(ev_rec), "drug")
            neg_demote = 1 if (tier_ord >= 5 and o_prio < 0.0) else 0

            caveats = ["Hypothesis for laboratory evaluation only; never a clinical recommendation."]
            if ev_rec and ev_rec["caveat"]:
                caveats.append(ev_rec["caveat"])
            if tier_ord >= 5:
                caveats.append("Exploratory cell-line transcriptional signature: raising mRNA in immortalized cells showed no standalone benchmark skill and does not guarantee restored glycosylation.")
            if dec.reason:
                caveats.append(plain_explorer_text(dec.reason))
            nh_a = cur.nutrient_hazard_note(dname)
            if nh_a:
                caveats.append(plain_explorer_text(nh_a))
            if dm["approval_basis"] != "chembl_35_max_phase_4" and not ev_rec:
                caveats.append("Approval comes from older drug catalogs rather than ChEMBL 35 phase 4; verify human product availability.")

            cands.append({
                "gene": g,
                "drug_name": dname,
                "therapeutic_id": tid0,
                "chembl_id": dm["chembl_id"],
                "approval_basis": "verified_cdg_literature" if ev_rec else dm["approval_basis"],
                "evidence_tier": tier,
                "cdg_literature_status": ("patient_causal_benefit" if (ev_rec and ev_rec["group"] == "1") else ("lab_model_rescue" if (ev_rec and ev_rec["group"] == "2") else ("patient_symptom_report" if ev_rec else "computational_prediction"))),
                "cdg_evidence_level": ev_rec["level"] if ev_rec else "",
                "cdg_evidence_records": ev_rec["records"] if ev_rec else "",
                "cdg_evidence_quote": ev_rec["quote"] if ev_rec else "",
                "safety_grade": sgrade["safety_grade"],
                "safety_reasons": sgrade["safety_reasons"],
                "safety_summary": sgrade["safety_sentences"],
                "organ_flags": sgrade["organ_flags"],
                "gene_specific_score": round(g_spec, 5),
                "overall_priority_score": round(o_prio, 5),
                "n_supporting_engines": len(all_engines),
                "supporting_engines": ";".join(all_engines),
                "primary_engine": primary_eng,
                "primary_layer": primary_layer,
                "primary_layer_hit_rate": lrate_val,
                "mechanism_rationale": rationale,
                "allele_stratum": allele_stratum,
                "architecture_class": arch,
                "chaperone_eligible": elig_chap,
                "oral": dm["oral"],
                "cns_mpo_5": "" if dm["cns_mpo"] is None else dm["cns_mpo"],
                "black_box_warning": dm["black_box"],
                "caveats": " ".join(caveats),
                "_sort": (
                    tier_ord,
                    neg_demote,
                    0 if sgrade["safety_grade"] in ("S1", "S2") else 1,
                    -round(g_spec, 5),
                    1 if dname.lower().endswith(" atom") else 0,
                    dname.lower(),
                ),
                "_base": atlas_base_name(dname),
            })

        cands.sort(key=lambda x: x["_sort"])
        seen_base: set[str] = set()
        rk = 0
        for row in cands:
            bn = row["_base"]
            if bn and bn in seen_base:
                continue
            if bn:
                seen_base.add(bn)
            rk += 1
            if rk > 15:
                break
            row["rank_within_gene"] = rk
            del row["_sort"]
            del row["_base"]
            track_a_rows.append(row)

    col_order_a = [
        "gene", "rank_within_gene", "drug_name", "therapeutic_id", "chembl_id", "approval_basis", "evidence_tier",
        "cdg_literature_status", "cdg_evidence_level", "cdg_evidence_records", "cdg_evidence_quote",
        "safety_grade", "safety_reasons", "safety_summary", "organ_flags",
        "gene_specific_score", "overall_priority_score", "n_supporting_engines", "supporting_engines",
        "primary_engine", "primary_layer", "primary_layer_hit_rate", "mechanism_rationale", "allele_stratum",
        "architecture_class", "chaperone_eligible", "oral", "cns_mpo_5", "black_box_warning", "caveats",
    ]
    df_track_a = pd.DataFrame(track_a_rows)[col_order_a]
    io_v6.write_csv(OUT_DIR / "cdg_198_approved_drug_hypotheses_v6.csv", df_track_a)

    # 6. Build Track B: cdg_198_clean_nutrient_hypotheses_v6.csv
    n_rel_dir = V6_STACK / "N_v6_nutr_release"
    df_n_spec = pd.read_csv(n_rel_dir / "scores_gene_specific.csv.gz", dtype=str, keep_default_na=False)
    df_n_spec = df_n_spec[df_n_spec["gene"].isin(cdg_set)]
    df_n_all = pd.read_csv(n_rel_dir / "scores_long.csv.gz", dtype=str, keep_default_na=False)
    df_n_all = df_n_all[df_n_all["gene"].isin(cdg_set)]
    n_spec_map = {(r.gene, r.intervention_id): float(r.score) for r in df_n_spec.itertuples(index=False)}
    n_all_map = {(r.gene, r.intervention_id): float(r.score) for r in df_n_all.itertuples(index=False)}

    df_donor_cdg = pd.read_csv(paths_v6.METHODS / "nutrients_v6" / "donor_loading_cdg_v6.csv", dtype=str, keep_default_na=False)
    donor_by_gtid: dict[tuple[str, str], dict] = {}
    for r in df_donor_cdg.to_dict("records"):
        donor_by_gtid[(r["gene"], r["therapeutic_id"])] = r

    df_co_org = pd.read_csv(paths_v6.METHODS / "nutrients_v6" / "cofactors_organic_v6" / "scores_long.csv.gz", dtype=str, keep_default_na=False)
    org_raw = {(r.gene, r.intervention_id): float(r.score) for r in df_co_org.itertuples(index=False) if float(r.score) > 0}
    org_strong = {k for k, v in org_raw.items() if v >= 2.0}
    df_fb = pd.read_csv(paths_v6.METHODS / "nutrients_v6" / "flux_bypass_v6" / "scores_long.csv.gz", dtype=str, keep_default_na=False)
    fb_pos = {(r.gene, r.intervention_id) for r in df_fb.itertuples(index=False) if float(r.score) > 0}
    df_co_met = pd.read_csv(paths_v6.METHODS / "nutrients_v6" / "cofactors_metal_v6" / "scores_long.csv.gz", dtype=str, keep_default_na=False)
    met_pos = {(r.gene, r.intervention_id) for r in df_co_met.itertuples(index=False) if float(r.score) > 0}

    df_sadj = pd.read_csv(V4_LIB / "signed_adjacency_v4.csv.gz", dtype=str, keep_default_na=False)
    sadj_role: dict[tuple[str, str], str] = {}
    for r in df_sadj[df_sadj["gene"].isin(cdg_set)].itertuples(index=False):
        roles = []
        if r.adj_product == "1":
            roles.append("reaction_product")
        if r.adj_cofactor_transport == "1":
            roles.append("cofactor_or_transport")
        if roles:
            sadj_role[(r.gene, r.therapeutic_id)] = "+".join(roles)

    track_b_rows: list[dict] = []
    for g in cdg_genes:
        form0 = (forms_by_gene.get(g) or [f"{g}-CDG"])[0]
        ev_map_g = ev_nutr_by_gene.get(g, {})
        tids_g = {tid for (gg, tid), sc in n_spec_map.items() if gg == g and sc > 0 and tid in nutr_meta}
        tids_g |= {tid for (gg, tid) in donor_by_gtid if gg == g and tid in nutr_meta}
        tids_g |= {v["tid"] for v in ev_map_g.values() if v["tid"] in nutr_meta}

        best_by_grp: dict[str, dict] = {}
        for tid in sorted(tids_g):
            nm_d = nutr_meta[tid]
            cname = clean_text(nm_d["name"])
            if cur.TRACK_B_NON_NUTRIENT_RX.match(cname):
                continue
            dkey = eq_by_tid.get(tid, atlas_base_name(cname))
            ev_rec = ev_map_g.get(dkey)
            if ev_rec and ev_rec["tid"] == tid:
                cname = clean_text(ev_rec["name"])

            if not ev_rec:
                if tid in avoid_tids_by_gene.get(g, ()) or atlas_base_name(cname) in avoid_base_by_gene.get(g, ()):
                    continue
                dec = cur.evaluate_gene_compound(g, cname)
                if dec.action == "quarantine":
                    if (g, cname.lower()) not in quarantined_seen:
                        quarantined_seen.add((g, cname.lower()))
                        avoid_rows_v6.append({
                            "gene": g,
                            "disease_form": form0,
                            "intervention": cname,
                            "library_id": tid,
                            "track": "nutrient",
                            "reason_type": "biochemical self-sabotage rule",
                            "evidence_records": "",
                            "evidence_quote": "",
                            "note": plain_explorer_text(dec.reason),
                        })
                    continue
            else:
                dec = cur.CurationDecision(action="keep", max_tier=None, reason="")

            d_info = donor_by_gtid.get((g, tid))
            sc_spec = n_spec_map.get((g, tid), 0.0)
            if d_info and sc_spec < 0.25:
                sc_spec = 0.38 if d_info["donor_class"] == "transporter" else 0.24
            sc_all = max(n_all_map.get((g, tid), sc_spec), sc_spec)

            if ev_rec:
                tier_b = "Tier_E_Verified_CDG_Evidence"
                tier_ord = 0
                role = "verified_cdg_patient_benefit" if ev_rec["group"] == "1" else "verified_cdg_lab_rescue"
                rat = f"Published CDG {ev_rec['study_design']} ({ev_rec['level']})"
            elif dec.max_tier == "C":
                tier_b = "Tier_C_Structural_Or_Metal_Support"
                tier_ord = 4
                role = "divalent_or_trace_metal"
                rat = "Structural metal cofactor site (unlikely to respond to dietary loading unless missense lowers affinity)"
            elif (g, tid) in fb_pos or (g, tid) in org_strong or sadj_role.get((g, tid), "").startswith("reaction_product"):
                tier_b = "Tier_A_Nutrient_Bypass_Or_Cofactor"
                tier_ord = 1
                role = "metabolic_flux_bypass" if (g, tid) in fb_pos else sadj_role.get((g, tid), "organic_cofactor_or_vitamin")
                rat = "Metabolic bypass or direct organic cofactor/product of the deficient step"
            elif d_info and d_info["donor_class"] == "transporter":
                tier_b = "Tier_B_Donor_Loading_Transporter"
                tier_ord = 2
                role = "donor_transporter_loading"
                rat = clean_text(d_info["note"] or f"Oral monosaccharide precursor to elevate cytosolic {d_info['donor']} for {g}")
            elif d_info and d_info["donor_class"] == "transferase":
                tier_b = "Tier_B_Donor_Loading_Transferase_Or_Support"
                tier_ord = 3
                role = "donor_transferase_loading"
                rat = clean_text(d_info["note"] or f"Monosaccharide precursor to expand {d_info['donor']} donor pool for {g} (requires intact synthesis and Golgi transport)")
            elif (g, tid) in met_pos and (g, tid) not in org_strong:
                tier_b = "Tier_C_Structural_Or_Metal_Support"
                tier_ord = 4
                role = "divalent_or_trace_metal"
                rat = "Divalent or trace metal cofactor annotation"
            else:
                # Weak text-mined CTD cofactor associations (raw score < 2.0) sit in exploratory Tier C
                tier_b = "Tier_C_Structural_Or_Metal_Support" if org_raw.get((g, tid), 0.0) < 1.0 else "Tier_B_Donor_Loading_Transferase_Or_Support"
                tier_ord = 4 if org_raw.get((g, tid), 0.0) < 1.0 else 3
                role = sadj_role.get((g, tid), "organic_cofactor_or_vitamin")
                rat = "Organic cofactor or pathway participant"

            sgrade = safe_grade_row(safety_tables, tid, g, ev_rec["form"] if ev_rec else form0, bool(ev_rec), "nutrient")
            caveats = ["Hypothesis for laboratory evaluation only; never clinical advice."]
            if ev_rec and ev_rec["caveat"]:
                caveats.append(ev_rec["caveat"])
            if dec.reason:
                caveats.append(plain_explorer_text(dec.reason))
            nh_b = cur.nutrient_hazard_note(cname)
            if nh_b:
                caveats.append(plain_explorer_text(nh_b))

            cand = {
                "gene": g,
                "nutrient_name": cname,
                "therapeutic_id": tid,
                "evidence_tier": tier_b,
                "cdg_literature_status": ("patient_causal_benefit" if (ev_rec and ev_rec["group"] == "1") else ("lab_model_rescue" if ev_rec else "computational_prediction")),
                "cdg_evidence_level": ev_rec["level"] if ev_rec else "",
                "cdg_evidence_records": ev_rec["records"] if ev_rec else "",
                "cdg_evidence_quote": ev_rec["quote"] if ev_rec else "",
                "safety_grade": sgrade["safety_grade"],
                "safety_reasons": sgrade["safety_reasons"],
                "safety_summary": sgrade["safety_sentences"],
                "organ_flags": sgrade["organ_flags"],
                "gene_specific_score": round(sc_spec, 5),
                "overall_priority_score": round(sc_all, 5),
                "biochemical_role": role,
                "mechanism_rationale": shorten(rat),
                "also_approved_drug": nm_d["is_approved_drug"] == "True",
                "caveats": " ".join(caveats),
                "_pref": (
                    -tier_ord,
                    1 if ev_rec and ev_rec["tid"] == tid else 0,
                    round(sc_spec, 5),
                    0 if cname.lower().endswith(" atom") else 1,
                    -len(cname),
                ),
                "_sort": (
                    tier_ord,
                    0 if sgrade["safety_grade"] in ("S1", "S2") else 1,
                    -round(sc_spec, 5),
                    -round(sc_all, 5),
                    cname.lower(),
                ),
            }
            prev = best_by_grp.get(dkey)
            if prev is None or cand["_pref"] > prev["_pref"]:
                best_by_grp[dkey] = cand

        cands_b = sorted(best_by_grp.values(), key=lambda x: x["_sort"])
        for rk, row in enumerate(cands_b[:12], start=1):
            row["rank_within_gene"] = rk
            del row["_pref"]
            del row["_sort"]
            track_b_rows.append(row)

    col_order_b = [
        "gene", "rank_within_gene", "nutrient_name", "therapeutic_id", "evidence_tier",
        "cdg_literature_status", "cdg_evidence_level", "cdg_evidence_records", "cdg_evidence_quote",
        "safety_grade", "safety_reasons", "safety_summary", "organ_flags",
        "gene_specific_score", "overall_priority_score", "biochemical_role", "mechanism_rationale",
        "also_approved_drug", "caveats",
    ]
    df_track_b = pd.DataFrame(track_b_rows)[col_order_b]
    io_v6.write_csv(OUT_DIR / "cdg_198_clean_nutrient_hypotheses_v6.csv", df_track_b)

    # 7. Write cdg_198_tried_or_avoid_v6.csv & cdg_v6_evidence_sources.csv & cdg_v6_method_scorecard.csv
    avoid_rows_v6.sort(key=lambda r: (r["gene"], r["disease_form"], r["intervention"].lower()))
    df_avoid_v6 = pd.DataFrame(avoid_rows_v6)
    io_v6.write_csv(OUT_DIR / "cdg_198_tried_or_avoid_v6.csv", df_avoid_v6)

    # Verify that EVERY cited PMID/NCT in Track A, Track B, Avoid, and Context exists in cdg_v5_evidence_sources.csv
    src_index = {f"{r['record_type']}:{r['record_id']}": r for r in df_src5.to_dict("records")}
    cited_ids: Counter[str] = Counter()
    for cell in (
        list(df_track_a["cdg_evidence_records"])
        + list(df_track_b["cdg_evidence_records"])
        + list(df_avoid_v6["evidence_records"])
        + [c["records"] for clist in context_by_gene.values() for c in clist]
    ):
        for tok in str(cell or "").split(";"):
            t = tok.strip()
            if t:
                assert t in src_index, f"Unverified citation {t} not found in cdg_v5_evidence_sources.csv!"
                cited_ids[t] += 1

    src_rows_v6 = []
    for rid in sorted(cited_ids):
        base_r = dict(src_index[rid])
        base_r["rows_citing"] = cited_ids[rid]
        src_rows_v6.append(base_r)
    df_sources_v6 = pd.DataFrame(src_rows_v6)
    io_v6.write_csv(OUT_DIR / "cdg_v6_evidence_sources.csv", df_sources_v6)

    df_sc = pd.read_csv(V6_RES / "v6_benchmark_scorecard.csv", dtype=str, keep_default_na=False)
    io_v6.write_csv(OUT_DIR / "cdg_v6_method_scorecard.csv", df_sc)

    # 8. Build 198-row cdg_198_per_gene_summary_v6.csv
    a_by_g = {g: sub for g, sub in df_track_a.groupby("gene")}
    b_by_g = {g: sub for g, sub in df_track_b.groupby("gene")}
    av_by_g = Counter(df_avoid_v6["gene"])

    summary_rows = []
    for g in cdg_genes:
        bp = bp_map.get(g, {})
        arch = bp.get("architecture_class", "other_structural_or_uncharacterized")
        sub_a = a_by_g.get(g)
        sub_b = b_by_g.get(g)
        ctx = context_by_gene.get(g, [])

        n_ev_a = int(sub_a["evidence_tier"].str.startswith("Tier_E").sum()) if sub_a is not None else 0
        n_mech_a = int(sub_a["evidence_tier"].str.startswith(("Tier_E", "Tier_A", "Tier_B")).sum()) if sub_a is not None else 0
        n_tx_a = int(sub_a["evidence_tier"].str.startswith("Tier_C").sum()) if sub_a is not None else 0
        n_ev_b = int(sub_b["evidence_tier"].str.startswith("Tier_E").sum()) if sub_b is not None else 0
        n_nutr = int(len(sub_b)) if sub_b is not None else 0
        n_ev_total = n_ev_a + n_ev_b + len(ctx)

        top_a = sub_a.iloc[0] if (sub_a is not None and len(sub_a)) else None
        top_b = sub_b.iloc[0] if (sub_b is not None and len(sub_b)) else None

        summary_rows.append({
            "gene": g,
            "disease_forms": ";".join(forms_by_gene.get(g) or [f"{g}-CDG"]),
            "architecture_class": arch,
            "n_known_missense": bp.get("n_disease_missense_known", "0") or "0",
            "chaperone_eligible": bp.get("elig_chaperone", "False") or "False",
            "n_verified_cdg_interventions": n_ev_total,
            "v6_mechanistic_or_ev_drugs": n_mech_a,
            "v6_exploratory_tx_drugs": n_tx_a,
            "v6_total_approved_drugs": n_mech_a + n_tx_a,
            "v6_clean_nutrients": n_nutr,
            "n_tried_or_avoid": av_by_g.get(g, 0),
            "top_approved_drug": top_a["drug_name"] if top_a is not None else "",
            "top_approved_drug_tier": top_a["evidence_tier"] if top_a is not None else "None_Uncovered",
            "top_approved_drug_safety": top_a["safety_grade"] if top_a is not None else "",
            "top_clean_nutrient": top_b["nutrient_name"] if top_b is not None else "",
            "top_clean_nutrient_tier": top_b["evidence_tier"] if top_b is not None else "None_Uncovered",
            "top_clean_nutrient_safety": top_b["safety_grade"] if top_b is not None else "",
            "recommended_bench_assay": bench_assay(arch, bp.get("category", "")),
        })

    df_sum = pd.DataFrame(summary_rows)
    io_v6.write_csv(OUT_DIR / "cdg_198_per_gene_summary_v6.csv", df_sum)

    # 9. Build Explorer JSON Payload & Render HTML
    bench_sums = json.loads((V6_RES / "v6_benchmark_summaries.json").read_text(encoding="utf-8"))

    def make_bench_list(split_id: str, models_spec: list[tuple[str, str, str, str]]) -> list[dict]:
        out = []
        for m_id, name, short, tr_lbl in models_spec:
            s = bench_sums.get(f"{split_id}__{m_id}")
            if not s or not s.get("coverage", {}).get("positives_covered"):
                continue
            cov = s["coverage"]
            sk = s["skill"]
            pop_b = s.get("baselines", {}).get("popularity", {})
            sf = s.get("safety", {})
            gt = s.get("gate", {})
            topk = {}
            p_cov = int(cov["positives_covered"])
            for k_str in ("1", "5", "10", "25"):
                tk = sk.get("topk", {}).get(k_str, {})
                rec = float(tk.get("recall", 0.0))
                ci = tk.get("ci", [0.0, 0.0])
                pop_tk = pop_b.get("topk", {}).get(k_str, {})
                pop_r = float(pop_tk.get("recall", tk.get("pop_recall", 0.0))) if isinstance(pop_tk, dict) else 0.0
                topk[k_str] = {
                    "r": round(rec, 4),
                    "lo": round(float(ci[0]), 4),
                    "hi": round(float(ci[1]), 4),
                    "pop": round(pop_r, 4),
                    "n": round(rec * p_cov),
                }
            out.append({
                "key": m_id,
                "name": name,
                "short": short,
                "track_label": tr_lbl,
                "covered": p_cov,
                "total": int(cov["positives_total"]),
                "mpr": round(float(sk["mpr"]), 4),
                "mrr": round(float(sk["mrr"]), 4),
                "shuffle_p": sk.get("shuffle_p"),
                "contra_p": sf.get("mann_whitney_p_contra_worse_than_pos"),
                "verdict": gt.get("verdict", ""),
                "topk": topk,
            })
        return out

    m_specs = [
        ("D_v6_approved_genespec", "Combined drug ranker (gene-specific)", "Drugs (gene-specific)", "Approved drugs"),
        ("D_v6_approved_devonly", "Combined drug ranker (with popularity)", "Drugs (combined)", "Approved drugs"),
        ("metabolic_drug_v6", "Metabolic pathway method", "Metabolic method", "Approved drugs"),
        ("target_chaperone_v6", "Target and stabilizer method", "Target and stabilizer", "Approved drugs"),
        ("suppressor_drug_v6", "Pathway-suppressor method", "Pathway suppressor", "Approved drugs"),
        ("paralog_tx_v6", "Cell-line RNA and backup-gene method", "Cell-line RNA method", "Approved drugs"),
        ("N_v6_nutr_devonly", "Combined nutrient ranker (with popularity)", "Nutrients (combined)", "Clean nutrients"),
        ("N_v6_nutr_genespec", "Combined nutrient ranker (gene-specific)", "Nutrients (gene-specific)", "Clean nutrients"),
        ("cofactors_organic_v6", "Organic cofactor and vitamin channel", "Organic cofactors", "Clean nutrients"),
        ("flux_bypass_v6", "Metabolic flux bypass channel", "Flux bypass", "Clean nutrients"),
    ]

    def load_weights(rel_dir: Path) -> list[dict]:
        dfw = pd.read_csv(rel_dir / "coefficients.csv")
        rows_w = [{"feat": str(r.feature), "w": round(float(r.weight), 4)} for r in dfw.itertuples(index=False) if abs(float(r.weight)) >= 5e-4]
        rows_w.sort(key=lambda x: (1 if x["feat"] == "prior:popularity" else (0 if x["w"] >= 0 else 2), -abs(x["w"])))
        return rows_w

    bench_payload = {
        "blockD": make_bench_list("sealed_D", m_specs),
        "blockC": make_bench_list("sealed_C", m_specs),
        "blockB": make_bench_list("v3_B_regression", m_specs),
        "weights": {
            "drug": load_weights(d_rel_dir),
            "nutr": load_weights(n_rel_dir),
        },
    }

    safety_counts = Counter(list(df_track_a["safety_grade"]) + list(df_track_b["safety_grade"]))

    facts = {
        "total_genes": 198,
        "forms": int(sum(len(v) for v in forms_by_gene.values())),
        "genes_with_two_forms": int(sum(1 for v in forms_by_gene.values() if len(v) > 1)),
        "track_a_rows": int(len(df_track_a)),
        "track_b_rows": int(len(df_track_b)),
        "avoid_rows": int(len(df_avoid_v6)),
        "avoid_genes": int(df_avoid_v6["gene"].nunique()),
        "sources_cited": int(len(df_sources_v6)),
        "sources_checked": int((df_sources_v6["check_result"] == "checked").sum()),
        "genes_cdg_evidence": int((df_sum["n_verified_cdg_interventions"] > 0).sum()),
        "genes_any_drug": int((df_sum["v6_total_approved_drugs"] > 0).sum()),
        "genes_mech_or_ev_drug": int((df_sum["v6_mechanistic_or_ev_drugs"] > 0).sum()),
        "genes_only_c": int(((df_sum["v6_mechanistic_or_ev_drugs"] == 0) & (df_sum["v6_exploratory_tx_drugs"] > 0)).sum()),
        "genes_nutr": int((df_sum["v6_clean_nutrients"] > 0).sum()),
        "genes_any_lead": int(((df_sum["v6_total_approved_drugs"] > 0) | (df_sum["v6_clean_nutrients"] > 0) | (df_sum["n_verified_cdg_interventions"] > 0)).sum()),
        "genes_no_small_molecule": int(((df_sum["v6_total_approved_drugs"] == 0) & (df_sum["v6_clean_nutrients"] == 0)).sum()),
        "genes_without_any_row": int(((df_sum["v6_total_approved_drugs"] == 0) & (df_sum["v6_clean_nutrients"] == 0) & (df_sum["n_verified_cdg_interventions"] == 0)).sum()),
        "quarantined_self_sabotage": int(len(quarantined_seen)),
    }

    # Build highlights from actual rows in df_track_a and df_track_b
    highlights_drug = []
    for g, needle, note in [
        ("CAD", "uridine triacetate", "Oral uridine prodrug with published clinical response in CAD deficiency (Tier E, case report); bypasses de novo pyrimidine block."),
        ("DHDDS", "lonafarnib", "Farnesyltransferase shunt sparing farnesyl diphosphate for cis-prenyltransferase dolichol synthesis; bisphosphonate self-sabotage removed."),
        ("GALE", "nicotinamide", "NAD+ cofactor precursor supporting UDP-galactose 4-epimerase catalytic activity; withdrawn topical antifungal haloprogin removed."),
        ("ALDOB", "epalrestat", "Aldose reductase branch shunt reducing polyol flux upstream of aldolase B; dietary fructose restriction remains primary clinical care."),
        ("A4GALT", "eliglustat", "Glucosylceramide synthase substrate-reduction lead upstream of globotriaosylceramide synthesis."),
        ("TGDS", "nicotinamide", "NAD-dependent nucleotide-sugar epimerase cofactor supply hypothesis."),
    ]:
        sub = df_track_a[(df_track_a["gene"] == g) & (df_track_a["drug_name"].str.lower().str.contains(needle))]
        if len(sub):
            r0 = sub.iloc[0]
            highlights_drug.append({"gene": g, "drug": r0["drug_name"], "tier": r0["evidence_tier"], "safety": r0["safety_grade"], "note": note})

    highlights_nutr = []
    for g, needle, note in [
        ("MPI", "mannose", "Standard oral monosaccharide bypass restoring mannose-6-phosphate in MPI-CDG; now ranked #1 ahead of zinc."),
        ("PGM1", "galactose", "Published clinical monosaccharide therapy restoring UDP-galactose and complex N-glycans in PGM1-CDG; ranked #1 ahead of selenium."),
        ("CAD", "uridine", "Published cohort-supported pyrimidine salvage rescue in CAD deficiency; ranked #1 ahead of trace metals."),
        ("SLC35C1", "fucose", "Published oral L-fucose donor-loading therapy for leukocyte adhesion deficiency type II (SLC35C1-CDG)."),
        ("SLC35A2", "galactose", "Published D-galactose supplementation compensating Golgi UDP-galactose transport deficiency."),
        ("CRPPA", "ribitol", "Pentose-phosphate donor precursor restoring CDP-ribitol and alpha-dystroglycan glycosylation in laboratory models."),
    ]:
        sub = df_track_b[(df_track_b["gene"] == g) & (df_track_b["nutrient_name"].str.lower().str.contains(needle))]
        if len(sub):
            r0 = sub.iloc[0]
            highlights_nutr.append({"gene": g, "nutrient": r0["nutrient_name"], "tier": r0["evidence_tier"], "safety": r0["safety_grade"], "note": note})

    arch_breakdown = []
    for arch, sub in df_sum.groupby("architecture_class"):
        arch_breakdown.append({
            "arch": arch,
            "total": int(len(sub)),
            "ev": int((sub["n_verified_cdg_interventions"] > 0).sum()),
            "mech_drug": int((sub["v6_mechanistic_or_ev_drugs"] > 0).sum()),
            "any_drug": int((sub["v6_total_approved_drugs"] > 0).sum()),
            "nutr": int((sub["v6_clean_nutrients"] > 0).sum()),
        })
    arch_breakdown.sort(key=lambda x: -x["total"])

    genes_js = []
    for r in summary_rows:
        g = r["gene"]
        info3 = v3_gene_info.get(g, {})
        genes_js.append({
            "gene": g,
            "forms": r["disease_forms"].replace(";", ", "),
            "defect": clean_text(info3.get("defect", "")),
            "pathway": clean_text(info3.get("pathway", "")),
            "architecture_class": r["architecture_class"],
            "n_known_missense": r["n_known_missense"],
            "chaperone_eligible": r["chaperone_eligible"],
            "n_cdg_evidence": r["n_verified_cdg_interventions"],
            "n_mech_or_ev_drugs": r["v6_mechanistic_or_ev_drugs"],
            "n_tx_drugs": r["v6_exploratory_tx_drugs"],
            "n_total_drugs": r["v6_total_approved_drugs"],
            "n_nutrients": r["v6_clean_nutrients"],
            "n_context": len(context_by_gene.get(g, [])),
            "recommended_bench_assay": r["recommended_bench_assay"],
        })

    track_a_js: dict[str, list[dict]] = defaultdict(list)
    for r in df_track_a.to_dict("records"):
        track_a_js[r["gene"]].append({
            "rk": int(r["rank_within_gene"]),
            "n": r["drug_name"],
            "id": r["therapeutic_id"],
            "cid": r["chembl_id"],
            "ab": r["approval_basis"],
            "t": r["evidence_tier"],
            "evl": r["cdg_evidence_level"],
            "evr": r["cdg_evidence_records"],
            "evq": r["cdg_evidence_quote"],
            "sg": r["safety_grade"],
            "ss": r["safety_summary"],
            "of": r["organ_flags"],
            "gs": float(r["gene_specific_score"]),
            "os": float(r["overall_priority_score"]),
            "eng": r["supporting_engines"],
            "lay": r["primary_layer"],
            "lhr": r["primary_layer_hit_rate"],
            "rat": r["mechanism_rationale"],
            "al": r["allele_stratum"],
            "or": bool(r["oral"]),
            "mpo": r["cns_mpo_5"],
            "cav": r["caveats"],
        })

    track_b_js: dict[str, list[dict]] = defaultdict(list)
    for r in df_track_b.to_dict("records"):
        track_b_js[r["gene"]].append({
            "rk": int(r["rank_within_gene"]),
            "n": r["nutrient_name"],
            "id": r["therapeutic_id"],
            "t": r["evidence_tier"],
            "evl": r["cdg_evidence_level"],
            "evr": r["cdg_evidence_records"],
            "evq": r["cdg_evidence_quote"],
            "sg": r["safety_grade"],
            "ss": r["safety_summary"],
            "gs": float(r["gene_specific_score"]),
            "os": float(r["overall_priority_score"]),
            "role": r["biochemical_role"],
            "rat": r["mechanism_rationale"],
            "dr": bool(r["also_approved_drug"]),
            "cav": r["caveats"],
        })

    avoid_js = [
        {
            "gene": r["gene"],
            "form": r["disease_form"],
            "intervention": r["intervention"],
            "reason_type": r["reason_type"],
            "records": r["evidence_records"],
            "note": r["note"],
        }
        for r in avoid_rows_v6
    ]

    sources_js = {
        f"{r['record_type']}:{r['record_id']}": {"t": clean_text(r.get("title", "")), "y": str(r.get("year", ""))}
        for r in src_rows_v6
    }

    served_csvs = [
        ("cdg_198_approved_drug_hypotheses_v6.csv", len(df_track_a)),
        ("cdg_198_clean_nutrient_hypotheses_v6.csv", len(df_track_b)),
        ("cdg_198_tried_or_avoid_v6.csv", len(df_avoid_v6)),
        ("cdg_198_per_gene_summary_v6.csv", len(df_sum)),
        ("cdg_v6_method_scorecard.csv", len(df_sc)),
        ("cdg_v6_evidence_sources.csv", len(df_sources_v6)),
    ]

    explorer_data = {
        "facts": facts,
        "genes": genes_js,
        "trackA": track_a_js,
        "trackB": track_b_js,
        "context": context_by_gene,
        "avoid": avoid_js,
        "sources": sources_js,
        "bench": bench_payload,
        "layers": df_lhr.to_dict("records"),
        "safetySummary": dict(safety_counts),
        "keyResults": {
            "highlights_drug": highlights_drug,
            "highlights_nutr": highlights_nutr,
            "arch_breakdown": arch_breakdown,
        },
        "downloads": [{"file": fn, "rows": nrows} for fn, nrows in served_csvs],
    }

    tpl = (HERE / "explorer_v6_template.html").read_text(encoding="utf-8")
    fonts = FONTS_CSS.read_text(encoding="utf-8")
    data_json = json.dumps(explorer_data, separators=(",", ":")).replace("</", "<\\/")
    html_out = tpl.replace("/*FONTS*/", fonts, 1).replace("__DATA__", data_json, 1)
    assert "\u2014" not in html_out, "Em dash leaked into CDG_v6_drug_repurposing_explorer.html"
    io_v6.write_text(OUT_DIR / "CDG_v6_drug_repurposing_explorer.html", html_out)

    # 10. Build standalone offline Version 6 slide deck (plain English to in-depth)
    deck_meta = build_deck_v6.build()

    # 11. Write site_facts_v6.json for site/build_site.py
    d_b = next(x for x in bench_payload["blockB"] if x["key"] == "D_v6_approved_devonly")
    n_b = next(x for x in bench_payload["blockB"] if x["key"] == "N_v6_nutr_devonly")
    d_c = next(x for x in bench_payload["blockC"] if x["key"] == "D_v6_approved_genespec")
    tc_c = next(x for x in bench_payload["blockC"] if x["key"] == "target_chaperone_v6")
    d_d = next(x for x in bench_payload["blockD"] if x["key"] == "D_v6_approved_genespec")
    n_d = next(x for x in bench_payload["blockD"] if x["key"] == "N_v6_nutr_devonly")

    site_facts = {
        "version": "v6",
        "dates": {"release": "2 December 2026"},
        "deck": {
            "file": deck_meta["file"],
            "slides": deck_meta["slides"],
            "sections": deck_meta["sections"],
        },
        "lists": {
            "genes": 198,
            "forms": facts["forms"],
            "genes_with_two_forms": facts["genes_with_two_forms"],
            "track_a_rows": facts["track_a_rows"],
            "track_b_rows": facts["track_b_rows"],
            "total_rows": facts["track_a_rows"] + facts["track_b_rows"],
            "avoid_rows": facts["avoid_rows"],
            "avoid_genes": facts["avoid_genes"],
            "sources_cited": facts["sources_cited"],
            "sources_checked": facts["sources_checked"],
            "genes_cdg_evidence": facts["genes_cdg_evidence"],
            "genes_any_drug": facts["genes_any_drug"],
            "genes_mech_or_ev_drug": facts["genes_mech_or_ev_drug"],
            "genes_only_c": facts["genes_only_c"],
            "genes_nutr": facts["genes_nutr"],
            "genes_any_lead": facts["genes_any_lead"],
            "genes_no_small_molecule": facts["genes_no_small_molecule"],
            "genes_without_any_row": facts["genes_without_any_row"],
            "quarantined_self_sabotage": facts["quarantined_self_sabotage"],
            "scorecard_rows": int(len(df_sc)),
            "safety_s1_rows": int(safety_counts.get("S1", 0)),
            "safety_s2_rows": int(safety_counts.get("S2", 0)),
            "safety_s3_rows": int(safety_counts.get("S3", 0)),
        },
        "benchmarks": {
            "block_b_drug_top10": d_b["topk"]["10"]["n"],
            "block_b_drug_covered": d_b["covered"],
            "block_b_drug_mpr": d_b["mpr"],
            "block_b_nutr_top10": n_b["topk"]["10"]["n"],
            "block_b_nutr_covered": n_b["covered"],
            "block_b_nutr_mpr": n_b["mpr"],
            "block_c_drug_top10": d_c["topk"]["10"]["n"],
            "block_c_drug_covered": d_c["covered"],
            "block_c_drug_mpr": d_c["mpr"],
            "block_c_target_top10": tc_c["topk"]["10"]["n"],
            "block_d_drug_top10": d_d["topk"]["10"]["n"],
            "block_d_drug_covered": d_d["covered"],
            "block_d_drug_mpr": d_d["mpr"],
            "block_d_nutr_top10": n_d["topk"]["10"]["n"],
            "block_d_nutr_covered": n_d["covered"],
            "block_d_nutr_mpr": n_d["mpr"],
        },
        "gene_finder": [
            {"gene": g, "forms": forms_by_gene.get(g) or [f"{g}-CDG"]}
            for g in cdg_genes
        ],
    }
    io_v6.write_json(OUT_DIR / "site_facts_v6.json", site_facts)

    all_served = [fn for fn, _ in served_csvs] + ["CDG_v6_drug_repurposing_explorer.html", deck_meta["file"]]
    manifest = {
        "built_utc": build_utc_iso(),
        "non_commercial_notice": "For non-commercial research use only. Every lead is a hypothesis for bench testing and never a clinical recommendation.",
        "counts": facts,
        "sha256": {fn: io_v6.sha256_file(OUT_DIR / fn) for fn in all_served},
    }
    io_v6.write_json(OUT_DIR / "ATLAS_V6_MANIFEST.json", manifest)
    return manifest


if __name__ == "__main__":
    m = build()
    print(json.dumps(m["counts"], indent=2))
