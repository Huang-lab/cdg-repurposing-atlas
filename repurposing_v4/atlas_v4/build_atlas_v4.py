#!/usr/bin/env python3
"""Build the final repurposing_v4 per-gene CDG-198 deliverables and standalone offline HTML explorer.

Outputs under repurposing_v4/atlas_v4/:
1. cdg_198_approved_drug_hypotheses_v4.csv   (Track A: approved human drugs max_phase == 4 per CDG gene)
2. cdg_198_clean_nutrient_hypotheses_v4.csv  (Track B: cleaned supplementable nutrients per CDG gene)
3. cdg_198_per_gene_summary_v4.csv           (1 row per CDG gene = 198 rows, comparing v3 vs v4 coverage)
4. cdg_v4_method_scorecard.csv               (honest dev_v4 / v3_B_regression / one-shot sealed_C scorecard)
5. CDG_v4_drug_repurposing_explorer.html     (standalone offline interactive explorer, non-commercial use only)
6. ATLAS_V4_MANIFEST.json                    (counts & SHA-256 checksums)

Strictly research hypotheses for bench testing only; never clinical advice.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import os
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
V3_SHARED = REPO / "repurposing_v3" / "shared"
V4 = REPO / "repurposing_v4"
V4_SHARED = V4 / "shared"
V4_LIB = V4_SHARED / "library_v4"
V4_STACK = V4 / "benchmark" / "stack_v4"
V4_RES = V4 / "benchmark" / "results"
OUT_DIR = V4 / "atlas_v4"

sys.path.insert(0, str(V4_SHARED))
sys.path.insert(0, str(V4 / "methods" / "curation_v4"))
sys.path.insert(0, str(V4 / "benchmark" / "harness"))
import biochemical_rules_v4 as cur  # noqa: E402
import drug_safety_v4 as ds  # noqa: E402
import layer_hit_rates as lhr  # noqa: E402

# Atlas-level exclusion policy of the CDG drug table (documented in METHODS.md section 4). The libraries and the benchmarks are frozen and keep every drug;
# the policy applies only when the CDG table is built.
#   1. Oncology (ATC L01, every subclass) and immunosuppressant (ATC L04A) classes. Until 28 Nov 2026 only L01A to L01D and two L01XX codes were removed,
#      so kinase inhibitors, sirolimus and azathioprine reached the table although METHODS.md said that L01 and L04A were excluded.
#   2. Drugs that carry no ATC code in the library (they came from the v3 library, not from ChEMBL) and are cytotoxic or immunosuppressant by name,
#      including INN spellings that the name rule of drug_safety_v4.py misses (tioguanine, ciclosporin).
#   3. Drugs that are withdrawn from the market but not flagged as withdrawn by ChEMBL.
#   4. Veterinary-only drugs, pesticides and research reagents that came in through the v3 library (a human product does not exist).
#   5. Library rows that are "approved" only because they share the chemical skeleton (14-character InChIKey block) with an approved drug,
#      which promoted enantiomers and stereoisomers (lucerastat, dexsotalol, D-dopa, mannose) to approved status (build_library_v4.py, source tag chembl_approved_conn14).
EXTRA_CYTOTOXIC_OR_WITHDRAWN_ATC = ("L01", "L04A")
EXTRA_CYTOTOXIC_OR_WITHDRAWN_RX = re.compile(
    r"\b(carmofur|amsacrine|mitotane|azaribine|astemizole|valdecoxib|terfenadine|rimonabant|pemoline|"
    r"cyclosporin[\w-]*|ciclosporin|tacrolimus|tioguanine|aclarubicin|pirarubicin|actinomycin[\w-]*|"
    r"benfluorex|clobutinol|suprofen|ranitidine|diethylstilbestrol|tetramisole)\b",
    re.I,
)
NOT_A_HUMAN_MEDICINE_RX = re.compile(
    r"\b(selamectin|lasalocid|enrofloxacin|marbofloxacin|deracoxib|ractopamine|altrenogest|toltrazuril|clorsulon|dimetridazole|"
    r"sulfaquinoxaline|sulfanitran|tilmicosin|furaltadone|ronidazole|apramycin|atipamezole|fenbendazole|oxibendazole|morantel|abamectin|"
    r"chlorpyrifos|dichlorvos|carbendazim|neca|cerulenin|trolox)\b",
    re.I,
)

# Non-supplementable or toxic inorganic items filtered from Track B clean nutrient leads
TRACK_B_NON_NUTRIENT_RX = re.compile(
    r"^(h2o|water|pi|nickel(\s+atom|\(\d+\+\))?|cobalt(\s+atom|\(\d+\+\))?)$",
    re.I,
)

# Bench-assay suggestions. They are keyed by the architecture_class values that methods/allele_strata_v4/cdg_198_modality_blueprint.csv really holds
# (an earlier version used keys that never occurred, so 155 of 198 genes silently received the generic fallback), and two disease categories
# of the blueprint (GPI-anchor and dolichol disorders) override the class because their readout differs.
# No glycosylation biochemist has read these suggestions; they are a starting point for the bench team.
GENERIC_BENCH_ASSAY = "Patient fibroblast glycosylation and functional rescue assay."
_ASSAY_GLYCOSYLTRANSFERASE = "Cellular glycosylation flux (LAMP1/ICAM1 hypoglycosylation Western, lectin staining, HILIC/LC-MS N-glycan profiling) and paralog qPCR/immunoblot."
BENCH_ASSAY_BY_ARCH = {
    "soluble_enzyme": "Patient fibroblast / engineered cell-line enzyme activity, thermal-shift (DSF/CETSA) stability for missense alleles, and N-/O-glycan transferrin/MS profiling.",
    "membrane_glycosyltransferase_or_enzyme": _ASSAY_GLYCOSYLTRANSFERASE,
    "er_membrane_complex_enzyme": _ASSAY_GLYCOSYLTRANSFERASE,
    "transporter_or_flippase": "Targeted LC-MS nucleotide-sugar / cofactor pool rescue and Golgi glycan maturation readout in patient fibroblasts.",
    "trafficking_tether_or_coat": "Golgi morphology (GM130/Giantin immunofluorescence), retrograde trafficking kinetics (BFA washout), and secreted glycoprotein processing.",
    "golgi_ph_or_ion_homeostasis": "Intra-Golgi pH ratiometric reporter (pHluorin), manganese/calcium balance, and Golgi-dependent O-/N-glycan sialylation/galactosylation readout.",
    "glycan_degradation_or_erqc": "N-GlcNAc aggregate clearance, NRF1/proteasome activity, and ERAD substrate turnover in patient fibroblasts.",
}
BENCH_ASSAY_BY_CATEGORY = {
    "5.1 Disorders of glycosylphosphatidylinositol biosynthesis": "Flow cytometry surface GPI-anchored markers (CD55, CD59, FLAER) in patient leukocytes or engineered knockout/missense lines.",
    "7.1 Disorders of dolichol metabolism": "Dolichol-linked oligosaccharide (LLO) FACE/LC-MS profiling and ER stress (BiP/XBP1s) modulation.",
}


def bench_assay(arch: str, category: str) -> str:
    for cat, text in BENCH_ASSAY_BY_CATEGORY.items():
        if cat in category:
            return text
    return BENCH_ASSAY_BY_ARCH.get(arch, GENERIC_BENCH_ASSAY)


def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load_layer_hit_rates() -> dict[tuple[str, str], tuple[float, int]]:
    """(engine, layer group) -> (share of the scored pairs that are a true treatment, number of scored pairs) on the development and block B genes."""
    df = pd.read_csv(V4_RES / "layer_hit_rates_dev_and_B.csv")
    return {(r.engine, r.layer_group): (float(r.hit_rate), int(r.scored_pairs)) for r in df.itertuples(index=False)}


# M1 (upstream inhibitor) and M2 (branch shunt) are the rules of the metabolic engine that inhibit an enzyme next to the missing step.
UPSTREAM_INHIBITOR_GROUPS = ("M1_humangem", "M1_reactome", "M2_humangem")


def shorten(text: str, limit: int = 280) -> str:
    """Cut a long text at a word boundary and mark the cut, instead of in the middle of a word."""
    if len(text) <= limit:
        return text
    return text[:limit].rsplit(" ", 1)[0].rstrip(",;:- ") + " ..."


def clean_text(s: str) -> str:
    return ds.strip_html(s).replace("\u2014", "-").replace("\u2013", "-").strip()


def build_utc_iso() -> str:
    epoch = os.environ.get("SOURCE_DATE_EPOCH")
    if epoch and epoch.isdigit():
        return dt.datetime.fromtimestamp(int(epoch), tz=dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def is_extra_banned_atc(atc_str: str) -> bool:
    for code in (atc_str or "").split(";"):
        if code.strip().upper().startswith(EXTRA_CYTOTOXIC_OR_WITHDRAWN_ATC):
            return True
    return False


def build_atlas_drug_groups(df_drug: pd.DataFrame) -> tuple[dict[str, dict], dict[str, list[str]]]:
    """Atlas-level connectivity-aware stereo-safe drug grouping (freeze-safe fix for salt vs epimer split).

    Only splits a `chembl_id` by InChIKey stereo block when rows share the EXACT SAME 14-char
    connectivity block (`parts[0]`) with >1 distinct non-flat stereo block (preserving true epimers
    such as cytarabine vs cytidine or glucose/galactose/mannose), while keeping chiral parent+salt
    pairs unified under `chembl_id` so `withdrawn_flag`, `cytotoxic`, and `black_box_warning`
    propagate reliably across all salt forms.
    """
    # Detect (chembl_id, connectivity_14) pairs containing >1 distinct non-flat stereo block
    cid_conn_stereos: dict[tuple[str, str], set[str]] = defaultdict(set)
    for r in df_drug.itertuples(index=False):
        if r.chembl_id and r.inchikey:
            parts = r.inchikey.strip().split("-")
            if len(parts) >= 2 and len(parts[0]) == 14 and len(parts[1]) == 10 and parts[1] != "UHFFFAOYSA":
                cid_conn_stereos[(r.chembl_id, parts[0])].add(parts[1])
    epimer_split_cids = {cid for (cid, _conn), sbs in cid_conn_stereos.items() if len(sbs) > 1}

    tid_to_gkey: dict[str, str] = {}
    gkey_rows: dict[str, list] = defaultdict(list)
    for r in df_drug.itertuples(index=False):
        cid = r.chembl_id or ""
        if not cid:
            gkey = r.therapeutic_id
        elif cid in epimer_split_cids:
            sb = ds.inchikey_stereo_block(r.inchikey)
            gkey = f"{cid}::{sb}" if (sb and sb != "UHFFFAOYSA") else f"{cid}::{r.therapeutic_id}"
        else:
            gkey = cid
        tid_to_gkey[r.therapeutic_id] = gkey
        gkey_rows[gkey].append(r)

    gkey_cyto: dict[str, bool] = {}
    gkey_wd: dict[str, bool] = {}
    gkey_bb: dict[str, bool] = {}
    gkey_not_human: dict[str, bool] = {}
    gkey_confirmed: dict[str, bool] = {}
    for gkey, rows in gkey_rows.items():
        gkey_cyto[gkey] = any(
            ds.is_cytotoxic_atc(r.atc_codes)
            or is_extra_banned_atc(r.atc_codes)
            or bool(ds.CYTOTOXIC_OR_POISON_NAME_RX.search(clean_text(r.name)))
            or bool(EXTRA_CYTOTOXIC_OR_WITHDRAWN_RX.search(clean_text(r.name)))
            for r in rows
        )
        gkey_wd[gkey] = any(r.withdrawn_flag == "True" for r in rows)
        gkey_bb[gkey] = any(r.black_box_warning == "True" for r in rows)
        gkey_not_human[gkey] = any(bool(NOT_A_HUMAN_MEDICINE_RX.search(clean_text(r.name))) for r in rows)
        # approval confirmed by a ChEMBL 35 max_phase 4 record of this drug (not by the skeleton match and not only by the v3 library or the Drug Repurposing Hub)
        gkey_confirmed[gkey] = any("chembl_approved_v4" in (r.sources or "").split(";") for r in rows)

    drug_meta: dict[str, dict] = {}
    gkey_to_eligible_tids: dict[str, list[str]] = defaultdict(list)
    for r in df_drug.itertuples(index=False):
        gkey = tid_to_gkey[r.therapeutic_id]
        is_cyto = gkey_cyto[gkey]
        is_wd = gkey_wd[gkey]
        row_sources = set((r.sources or "").split(";"))
        skeleton_only = "chembl_approved_conn14" in row_sources and "chembl_approved_v4" not in row_sources
        not_human = gkey_not_human[gkey]
        is_elig = (not is_cyto) and (not is_wd) and (not skeleton_only) and (not not_human)
        drug_meta[r.therapeutic_id] = {
            "name": clean_text(r.name),
            "raw_name": r.name,
            "chembl_id": r.chembl_id or r.therapeutic_id,
            "group_key": gkey,
            "inchikey": r.inchikey,
            "has_v3": bool(r.v3_ids),
            "oral": r.oral == "True",
            "withdrawn": is_wd,
            "cytotoxic": is_cyto,
            "skeleton_only": skeleton_only,
            "not_human": not_human,
            "approval_basis": "chembl_35_max_phase_4" if gkey_confirmed[gkey] else "v3_library_or_repurposing_hub",
            "eligible": is_elig,
            "black_box": gkey_bb[gkey],
            "cns_mpo": float(r.cns_mpo_5) if r.cns_mpo_5 != "" else None,
        }
        if is_elig:
            gkey_to_eligible_tids[gkey].append(r.therapeutic_id)

    return drug_meta, dict(gkey_to_eligible_tids)


def load_v3_baseline_coverage(cdg198: set[str]) -> dict[str, dict[str, int]]:
    """Read v3 per-gene mechanistic lead counts (drugs: accumulation_v2 + targets_v2; nutrients: cofactors_v2 + metabolic_v2)."""
    out = {g: {"v3_mech_drug_leads": 0, "v3_nutr_leads": 0} for g in cdg198}
    v3_m = REPO / "repurposing_v3" / "methods"
    for m_rel, key in (
        ("accumulation_v2/results/hits.csv", "v3_mech_drug_leads"),
        ("targets_v2/results/hits.csv", "v3_mech_drug_leads"),
        ("cofactors_v2/results/hits.csv", "v3_nutr_leads"),
        ("metabolic_v2/results/hits.csv", "v3_nutr_leads"),
    ):
        p = v3_m / m_rel
        if p.exists():
            df = pd.read_csv(p, dtype=str).fillna("")
            if "gene" in df.columns:
                for g, cnt in df[df["gene"].isin(cdg198)].groupby("gene").size().items():
                    out[g][key] += int(cnt)
    return out


def compute_exact_release_prior_offsets(
    d_rel_dir: Path,
    drug_meta: dict[str, dict],
) -> dict[str, float]:
    """Compute exact per-group empirical prior offset (w_pop * pop + w_con * con) from
    D_v4_approved_release so overall_priority_score never suffers silent truncation at max_listed=120.
    """
    import math

    coefs = pd.read_csv(d_rel_dir / "coefficients.csv").set_index("feature")["weight"].to_dict()
    w_pop = float(coefs.get("prior:popularity", 0.0))
    w_con = float(coefs.get("prior:contraindicated", 0.0))
    cfg = json.loads((V4_STACK / "config_D_v4_approved_release.json").read_text(encoding="utf-8"))
    frames = [pd.read_csv(REPO / p, dtype=str).fillna("") for p in cfg["dev_truth"]]
    truth_all = pd.concat(frames, ignore_index=True)

    pos_cl: dict[str, set[str]] = defaultdict(set)
    con_cl: dict[str, set[str]] = defaultdict(set)
    for r in truth_all.itertuples(index=False):
        dm = drug_meta.get(r.intervention_id)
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
    for gk in set(pos_cl.keys()) | set(con_cl.keys()):
        p_val = math.log1p(len(pos_cl.get(gk, ()))) / max_pos
        c_val = math.log1p(len(con_cl.get(gk, ()))) / max_con
        offsets[gk] = w_pop * p_val + w_con * c_val
    return offsets


def build() -> dict:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df_cdg = pd.read_csv(V3_SHARED / "cdg_gene_universe_v2.csv", dtype=str).fillna("")
    cdg_genes = sorted(df_cdg["gene"].unique())
    cdg_set = set(cdg_genes)

    df_bp = pd.read_csv(V4 / "methods" / "allele_strata_v4" / "cdg_198_modality_blueprint.csv", dtype=str).fillna("")
    bp_map = df_bp.set_index("gene").to_dict(orient="index")

    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str).fillna("")
    df_nutr = pd.read_csv(V4_LIB / "L_nutr_clean_v4.csv", dtype=str).fillna("")
    df_eq = pd.read_csv(V4_LIB / "equivalence_v4.csv", dtype=str).fillna("")
    eq_by_tid = dict(zip(df_eq["therapeutic_id"], df_eq["group_id"]))

    drug_meta, gkey_to_tids = build_atlas_drug_groups(df_drug)
    nutr_meta = {r.therapeutic_id: r._asdict() for r in df_nutr.itertuples(index=False)}

    # Canonical drug representative per group_key (prefer free-base/v3/shortest name)
    gkey_rep_tid: dict[str, str] = {}
    for gkey, tids in gkey_to_tids.items():
        tids_s = sorted(tids, key=lambda t: (0 if drug_meta[t]["has_v3"] else 1, len(drug_meta[t]["name"]), t))
        gkey_rep_tid[gkey] = tids_s[0]

    name_to_gkey: dict[str, str] = {}
    for gkey, tid0 in gkey_rep_tid.items():
        name_to_gkey[drug_meta[tid0]["name"].lower().strip()] = gkey
    for tid, dm in drug_meta.items():
        if dm["eligible"]:
            name_to_gkey.setdefault(dm["name"].lower().strip(), dm["group_key"])

    # ---- Load Release Track A Approved-Drug Stack (gene-specific & exact overall) ----
    d_rel_dir = V4_STACK / "D_v4_approved_release"
    df_d_spec = pd.read_csv(d_rel_dir / "scores_gene_specific.csv.gz", dtype=str).fillna("")
    df_d_spec = df_d_spec[df_d_spec["gene"].isin(cdg_set)]
    df_d_all = pd.read_csv(d_rel_dir / "scores_long.csv.gz", dtype=str).fillna("")
    df_d_all = df_d_all[df_d_all["gene"].isin(cdg_set)]
    prior_offsets = compute_exact_release_prior_offsets(d_rel_dir, drug_meta)

    d_spec_gkey: dict[tuple[str, str], float] = {}
    for r in df_d_spec.itertuples(index=False):
        dm = drug_meta.get(r.intervention_id)
        if dm and dm["eligible"]:
            sc = float(r.score)
            k = (r.gene, dm["group_key"])
            if k not in d_spec_gkey or sc > d_spec_gkey[k]:
                d_spec_gkey[k] = sc

    d_all_gkey: dict[tuple[str, str], float] = {}
    for r in df_d_all.itertuples(index=False):
        dm = drug_meta.get(r.intervention_id)
        if dm and dm["eligible"]:
            sc = float(r.score)
            k = (r.gene, dm["group_key"])
            if k not in d_all_gkey or sc > d_all_gkey[k]:
                d_all_gkey[k] = sc

    # ---- Load provenance from all 4 approved-drug v4 engines for CDG-198 ----
    engine_files = [
        ("metabolic_drug_v4", V4 / "methods" / "metabolic_drug_v4" / "cdg198_hits.csv", True),
        ("target_chaperone_v4", V4 / "methods" / "target_chaperone_v4" / "cdg198_hits.csv", True),
        ("suppressor_drug_v4", V4 / "methods" / "suppressor_drug_v4" / "cdg198_hits.csv", True),
        ("paralog_tx_v4", V4 / "methods" / "paralog_tx_v4" / "cdg198_hits.csv", False),
    ]
    prov: dict[tuple[str, str], list[tuple[str, bool, float, str, str]]] = defaultdict(list)
    quarantined_count = 0
    for ename, path, is_mech in engine_files:
        if not path.exists():
            continue
        df_e = pd.read_csv(path, dtype=str).fillna("")
        for r in df_e.itertuples(index=False):
            dm = drug_meta.get(r.therapeutic_id)
            if dm is None or not dm["eligible"]:
                continue
            detail_clean = clean_text(r.detail)
            # Check biochemical quarantine on BOTH drug name AND mechanistic detail/rationale!
            dec_ev = cur.evaluate_gene_compound(r.gene, f"{dm['name']} {detail_clean}")
            if dec_ev.action == "quarantine":
                quarantined_count += 1
                continue
            prov[(r.gene, dm["group_key"])].append((ename, is_mech, float(r.score), r.layer, detail_clean))

    # Add curated mechanistic CDG additions (approved drugs) WITHOUT double-counting gapfill layers!
    cur_caveats: dict[tuple[str, str], str] = {}
    for c_add in cur.CURATED_MECHANISTIC_ADDITIONS:
        g = c_add["gene"]
        if g not in cdg_set:
            continue
        lookup_a = (c_add.get("track_a_name") or c_add["compound_name"]).lower().strip()
        gk = name_to_gkey.get(lookup_a)
        if not gk:
            raise RuntimeError(f"Curated Track A addition failed to resolve in L_drug_approved_v4: {g} / {lookup_a}")
        if c_add.get("caveat"):
            cur_caveats[(g, gk)] = clean_text(c_add["caveat"])
        existing_gapfill = any("cdg_gapfill" in lay for _, _, _, lay, _ in prov.get((g, gk), ()))
        if not existing_gapfill:
            prov[(g, gk)].append((
                "curated_biochemistry_v4",
                True,
                3.5,
                c_add["mechanism_role"],
                clean_text(c_add["evidence_summary"]),
            ))

    # Build Track A Approved-Drug Hypotheses Table
    layer_rates = load_layer_hit_rates()
    product_rate = layer_rates[("metabolic_drug_v4", "M3_approved")][0]
    track_a_rows = []
    for g in cdg_genes:
        bp = bp_map.get(g, {})
        arch = bp.get("architecture_class", "unknown")
        elig_chap = bp.get("elig_chaperone", "") == "True"
        cands = []
        gkeys_for_g = {gk for (gg, gk) in prov if gg == g}
        for gk in sorted(gkeys_for_g):
            tid0 = gkey_rep_tid[gk]
            dm = drug_meta[tid0]
            dname = dm["name"]
            dec = cur.evaluate_gene_compound(g, dname)
            if dec.action == "quarantine":
                quarantined_count += 1
                continue

            ev_list = prov[(g, gk)]
            mech_engines = sorted({e for e, im, _, _, _ in ev_list if im})
            all_engines = sorted({e for e, _, _, _, _ in ev_list})
            is_mech_any = len(mech_engines) > 0
            ev_sorted = sorted(ev_list, key=lambda x: (0 if x[1] else 1, -x[2], x[0]))
            primary_eng, _, _, primary_layer, primary_detail = ev_sorted[0]

            g_spec = d_spec_gkey.get((g, gk), 0.0)
            o_prio = d_all_gkey.get((g, gk), g_spec + prior_offsets.get(gk, 0.0))

            if len(mech_engines) >= 2:
                tier = "Tier_A_Mechanistic_MultiSource"
                tier_ord = 1
            elif is_mech_any:
                tier = "Tier_B_Mechanistic_SingleSource"
                tier_ord = 2
            else:
                tier = "Tier_C_Transcriptional_Paralog_Exploratory"
                tier_ord = 3
            if dec.max_tier == "C" and tier_ord < 3:
                tier = "Tier_C_Structural_Or_Exploratory_Capped"
                tier_ord = 3

            # Demote exploratory Tier C rows with negative overall_priority_score (contraindication prior)
            neg_prior_demote = 1 if (not is_mech_any and o_prio < 0.0) else 0

            # Allele stratum guidance
            pl_low = primary_layer.lower()
            if "chaperone" in pl_low or "stabilizer" in pl_low:
                allele_stratum = "Missense / folding-unstable hypomorphs only (sub-IC50 chaperone window)"
            elif "paralog" in pl_low:
                allele_stratum = "Null or hypomorphic alleles (compensating HGNC paralog upregulation)"
            elif primary_eng == "paralog_tx_v4":
                allele_stratum = "Hypomorphic alleles with residual function (own-gene upregulation; null alleles unlikely to respond)"
            elif any(k in pl_low for k in ("substrate_reduction", "glycan_erqc", "branch_shunt", "toxic_byproduct", "engase")):
                allele_stratum = "All pathogenic alleles (upstream flux or toxic-byproduct reduction)"
            elif any(k in pl_low for k in ("product_or_cofactor", "donor", "transported_metal", "activator_catabolism")):
                allele_stratum = "Hypomorphic Km/cofactor-responsive or bypass-amenable alleles"
            else:
                allele_stratum = "Missense or partial-LoF alleles (test in patient-derived cellular model)"

            caveats = [
                "Computational research hypothesis for bench testing only; never a clinical recommendation.",
            ]
            if not is_mech_any:
                caveats.append("Exploratory lead from cell-line experiments (LINCS and GEO): a drug that raises the RNA level of the gene does not guarantee that glycosylation recovers.")
            if o_prio < 0.0:
                caveats.append(f"This drug is known to be harmful in other rare diseases (not CDG), which pulled its overall score below zero ({o_prio:.3f}); check tolerability carefully.")
            if dm["black_box"]:
                caveats.append("Approved drug carries an FDA boxed safety warning.")
            if dm["cns_mpo"] is not None and dm["cns_mpo"] < 3.5:
                caveats.append(f"Low predicted brain entry (score {dm['cns_mpo']:.2f} out of 5; 3.5 or more is better): the drug probably acts mainly outside the brain unless brain exposure is shown.")
            if dec.reason:
                caveats.append(clean_text(dec.reason))
            if (g, gk) in cur_caveats:
                caveats.append(cur_caveats[(g, gk)])
            lgroup = lhr.layer_group(primary_layer)
            lrate = layer_rates.get((primary_eng, lgroup)) if lgroup else None
            if lgroup in ("M1_humangem", "M1_reactome") and lrate is not None:
                caveats.append(
                    f"This lead comes from an 'upstream inhibitor' rule (it blocks an enzyme just before the broken step, to lower what piles up). On other genetic diseases (the development and block B genes) that rule found a true treatment "
                    f"for {lrate[0]:.1%} of the {lrate[1]:,} drug and gene pairs it scored, against {product_rate:.0%} for the product and cofactor rule; "
                    f"in a gene that builds a product, it can also lower a precursor that the pathway needs."
                )
            elif lgroup == "M2_humangem" and lrate is not None:
                caveats.append(
                    f"This lead comes from a 'branch shunt' rule (it blocks a competing use of a shared precursor). On other genetic diseases (the development and block B genes) that rule found a true treatment "
                    f"for {lrate[0]:.1%} of the {lrate[1]:,} drug and gene pairs it scored, against {product_rate:.0%} for the product and cofactor rule."
                )
            if dm["approval_basis"] != "chembl_35_max_phase_4":
                caveats.append("Approval status comes from the v3 library or the Drug Repurposing Hub and is not confirmed by a ChEMBL 35 record; check that a human product exists before ordering.")

            cands.append({
                "gene": g,
                "drug_name": dname,
                "therapeutic_id": tid0,
                "chembl_id": dm["chembl_id"],
                "approval_basis": dm["approval_basis"],
                "evidence_tier": tier,
                "_tier_ord": tier_ord,
                "_neg_demote": neg_prior_demote,
                "_base_name": ds.strip_salts(dname),
                "gene_specific_score": round(g_spec, 5),
                "overall_priority_score": round(o_prio, 5),
                "_raw_top": round(ev_sorted[0][2], 5),
                "n_supporting_engines": len(all_engines),
                "supporting_engines": ";".join(all_engines),
                "primary_engine": primary_eng,
                "primary_layer": primary_layer,
                "primary_layer_hit_rate": "" if lrate is None else lrate[0],
                "mechanism_rationale": shorten(primary_detail),
                "allele_stratum": allele_stratum,
                "architecture_class": arch,
                "chaperone_eligible": elig_chap,
                "oral": dm["oral"],
                "cns_mpo_5": "" if dm["cns_mpo"] is None else dm["cns_mpo"],
                "black_box_warning": dm["black_box"],
                "caveats": " ".join(caveats),
            })

        cands.sort(key=lambda x: (x["_tier_ord"], x["_neg_demote"], -x["gene_specific_score"], -x["_raw_top"], x["drug_name"]))
        seen_base: set[str] = set()
        rk = 0
        for row in cands:
            bn = row["_base_name"]
            if bn and bn in seen_base:
                continue
            if bn:
                seen_base.add(bn)
            rk += 1
            if rk > 15:
                break
            row["rank_within_gene"] = rk
            for tmp_k in ("_tier_ord", "_neg_demote", "_raw_top", "_base_name"):
                del row[tmp_k]
            track_a_rows.append(row)

    df_track_a = pd.DataFrame(track_a_rows)
    col_order_a = [
        "gene", "rank_within_gene", "drug_name", "therapeutic_id", "chembl_id", "approval_basis", "evidence_tier",
        "gene_specific_score", "overall_priority_score", "n_supporting_engines", "supporting_engines",
        "primary_engine", "primary_layer", "primary_layer_hit_rate", "mechanism_rationale", "allele_stratum", "architecture_class",
        "chaperone_eligible", "oral", "cns_mpo_5", "black_box_warning", "caveats",
    ]
    df_track_a = df_track_a[col_order_a]
    df_track_a.to_csv(OUT_DIR / "cdg_198_approved_drug_hypotheses_v4.csv", index=False)

    # ---- Build Track B Clean Supplementable Nutrient Hypotheses Table (deduplicated by equivalence_v4!) ----
    n_rel_dir = V4_STACK / "N_v4_nutr_release"
    df_n_spec = pd.read_csv(n_rel_dir / "scores_gene_specific.csv.gz", dtype=str).fillna("")
    df_n_spec = df_n_spec[df_n_spec["gene"].isin(cdg_set)]
    df_n_all = pd.read_csv(n_rel_dir / "scores_long.csv.gz", dtype=str).fillna("")
    df_n_all = df_n_all[df_n_all["gene"].isin(cdg_set)]
    df_sadj = pd.read_csv(V4_LIB / "signed_adjacency_v4.csv.gz", dtype=str).fillna("0")
    df_sadj_cdg = df_sadj[df_sadj["gene"].isin(cdg_set)]

    n_spec_map = {(r.gene, r.intervention_id): float(r.score) for r in df_n_spec.itertuples(index=False)}
    n_all_map = {(r.gene, r.intervention_id): float(r.score) for r in df_n_all.itertuples(index=False)}
    sadj_role: dict[tuple[str, str], str] = {}
    for r in df_sadj_cdg.itertuples(index=False):
        roles = []
        if r.adj_product == "1":
            roles.append("reaction_product")
        if r.adj_cofactor_transport == "1":
            roles.append("cofactor_or_transport")
        if r.adj_substrate_only == "1":
            roles.append("substrate_only_caution")
        if roles:
            sadj_role[(r.gene, r.therapeutic_id)] = "+".join(roles)

    nutr_name_to_tid = {clean_text(r.name).lower(): r.therapeutic_id for r in df_nutr.itertuples(index=False)}
    cur_nutr_pairs: dict[tuple[str, str], str] = {}
    for c_add in cur.CURATED_MECHANISTIC_ADDITIONS:
        if c_add["gene"] not in cdg_set:
            continue
        lookup_b = (c_add.get("track_b_name") or c_add["compound_name"]).lower().strip()
        tid = nutr_name_to_tid.get(lookup_b)
        if c_add.get("track_b_name") and not tid:
            raise RuntimeError(f"Curated Track B addition failed to resolve in L_nutr_clean_v4: {c_add['gene']} / {lookup_b}")
        if tid:
            cur_nutr_pairs[(c_add["gene"], tid)] = clean_text(c_add["evidence_summary"] + " " + c_add.get("caveat", ""))

    def nutr_dedup_key(tid: str, cname: str) -> str:
        if tid in eq_by_tid:
            return eq_by_tid[tid]
        # Collapse alpha/beta/D/L sugar anomers & hydrate/salt variants cleanly
        low = re.sub(r"^(?:alpha|beta|\u03b1|\u03b2)-?(?:d|l)-", "", cname.lower().strip())
        low = re.sub(r"^(?:d|l)-", "", low)
        return ds.strip_salts(low) or cname.lower().strip()

    track_b_rows = []
    for g in cdg_genes:
        tids_g = {tid for (gg, tid), sc in n_spec_map.items() if gg == g and sc > 0 and tid in nutr_meta}
        tids_g |= {tid for (gg, tid) in cur_nutr_pairs if gg == g}
        # Deduplicate by equivalence_v4 / anomer group BEFORE applying top-10 cap so hydrates never crowd out uridine!
        best_by_grp: dict[str, dict] = {}
        for tid in sorted(tids_g):
            nm_d = nutr_meta[tid]
            cname = clean_text(nm_d["name"])
            if TRACK_B_NON_NUTRIENT_RX.match(cname):
                continue
            dec = cur.evaluate_gene_compound(g, cname)
            if dec.action == "quarantine":
                quarantined_count += 1
                continue
            sc_spec = n_spec_map.get((g, tid), 0.35 if (g, tid) in cur_nutr_pairs else 0.0)
            sc_all = n_all_map.get((g, tid), sc_spec)
            role = sadj_role.get((g, tid), "curated_biochemistry" if (g, tid) in cur_nutr_pairs else "cofactor_or_metabolic_v4")
            tier_b = "Tier_C_Structural_Metal_Capped" if dec.max_tier == "C" else ("Tier_A_Nutrient_Cofactor_Bypass" if sc_spec >= 0.45 else "Tier_B_Nutrient_Support")
            caveat_b = "Research hypothesis for bench testing only; never clinical advice."
            if dec.reason:
                caveat_b += " " + clean_text(dec.reason)
            if (g, tid) in cur_nutr_pairs:
                caveat_b += " " + cur_nutr_pairs[(g, tid)]
            dkey = nutr_dedup_key(tid, cname)
            # Prefer highest gene_specific_score, then shortest canonical name (anhydrous/base form over tetrahydrate!)
            cand = {
                "gene": g,
                "nutrient_name": cname,
                "therapeutic_id": tid,
                "evidence_tier": tier_b,
                "gene_specific_score": round(sc_spec, 5),
                "overall_priority_score": round(sc_all, 5),
                "biochemical_role": role,
                "also_approved_drug": nm_d["is_approved_drug"] == "True",
                "caveats": caveat_b,
                "_cap_ord": 1 if dec.max_tier == "C" else 0,
                "_pref": (round(sc_spec, 5), -len(cname), cname),
            }
            prev = best_by_grp.get(dkey)
            if prev is None or cand["_pref"] > prev["_pref"]:
                best_by_grp[dkey] = cand

        cands_b = sorted(
            best_by_grp.values(),
            key=lambda x: (x["_cap_ord"], -x["gene_specific_score"], -x["overall_priority_score"], 0 if x["also_approved_drug"] else 1, x["nutrient_name"]),
        )
        for rk, row in enumerate(cands_b[:12], start=1):
            row["rank_within_gene"] = rk
            del row["_cap_ord"]
            del row["_pref"]
            track_b_rows.append(row)

    df_track_b = pd.DataFrame(track_b_rows)
    col_order_b = [
        "gene", "rank_within_gene", "nutrient_name", "therapeutic_id", "evidence_tier",
        "gene_specific_score", "overall_priority_score", "biochemical_role", "also_approved_drug", "caveats",
    ]
    df_track_b = df_track_b[col_order_b]
    df_track_b.to_csv(OUT_DIR / "cdg_198_clean_nutrient_hypotheses_v4.csv", index=False)

    # ---- Build 198-row Per-Gene Summary Table ----
    v3_cov = load_v3_baseline_coverage(cdg_set)
    a_by_g = {g: sub for g, sub in df_track_a.groupby("gene")}
    b_by_g = {g: sub for g, sub in df_track_b.groupby("gene")}

    summary_rows = []
    for g in cdg_genes:
        bp = bp_map.get(g, {})
        arch = bp.get("architecture_class", "unknown")
        sub_a = a_by_g.get(g)
        sub_b = b_by_g.get(g)
        n_mech = int(sub_a["evidence_tier"].str.startswith(("Tier_A", "Tier_B")).sum()) if sub_a is not None else 0
        n_tx = int(sub_a["evidence_tier"].str.startswith("Tier_C").sum()) if sub_a is not None else 0
        n_nutr = int(len(sub_b)) if sub_b is not None else 0

        top_a = sub_a.iloc[0] if (sub_a is not None and len(sub_a)) else None
        top_b = sub_b.iloc[0] if (sub_b is not None and len(sub_b)) else None

        summary_rows.append({
            "gene": g,
            "architecture_class": arch,
            "n_known_missense": bp["n_disease_missense_known"],
            "chaperone_eligible": bp.get("elig_chaperone", "False"),
            "v3_mech_drug_leads": v3_cov[g]["v3_mech_drug_leads"],
            "v3_nutr_leads": v3_cov[g]["v3_nutr_leads"],
            "v4_mechanistic_approved_drugs": n_mech,
            "v4_exploratory_tx_approved_drugs": n_tx,
            "v4_total_approved_drugs": n_mech + n_tx,
            "v4_clean_nutrients": n_nutr,
            "top_approved_drug": top_a["drug_name"] if top_a is not None else "",
            "top_approved_drug_tier": top_a["evidence_tier"] if top_a is not None else "None_Uncovered",
            "top_approved_drug_engines": top_a["supporting_engines"] if top_a is not None else "",
            "top_approved_drug_score": top_a["gene_specific_score"] if top_a is not None else "",
            "top_approved_drug_oral": top_a["oral"] if top_a is not None else "",
            "top_approved_drug_cns_mpo": top_a["cns_mpo_5"] if top_a is not None else "",
            "top_clean_nutrient": top_b["nutrient_name"] if top_b is not None else "",
            "recommended_bench_assay": bench_assay(arch, bp.get("category", "")),
        })

    df_sum = pd.DataFrame(summary_rows)
    df_sum.to_csv(OUT_DIR / "cdg_198_per_gene_summary_v4.csv", index=False)

    df_sc = pd.read_csv(V4_RES / "v4_confirmatory_scorecard.csv", dtype=str).fillna("")
    df_sc.to_csv(OUT_DIR / "cdg_v4_method_scorecard.csv", index=False)

    excluded = {"stereoisomer_match_only": 0, "not_a_human_medicine": 0, "flagged_withdrawn_by_chembl": 0, "cytotoxic_immunosuppressant_or_withdrawn_by_rule": 0}
    for dm in drug_meta.values():
        if dm["eligible"]:
            continue
        if dm["skeleton_only"]:
            excluded["stereoisomer_match_only"] += 1
        elif dm["not_human"]:
            excluded["not_a_human_medicine"] += 1
        elif dm["withdrawn"]:
            excluded["flagged_withdrawn_by_chembl"] += 1
        else:
            excluded["cytotoxic_immunosuppressant_or_withdrawn_by_rule"] += 1

    build_html_explorer(
        df_sum,
        df_track_a,
        df_track_b,
        df_sc,
        quarantined_count,
        excluded,
        OUT_DIR / "CDG_v4_drug_repurposing_explorer.html",
    )

    files = [
        "cdg_198_approved_drug_hypotheses_v4.csv",
        "cdg_198_clean_nutrient_hypotheses_v4.csv",
        "cdg_198_per_gene_summary_v4.csv",
        "cdg_v4_method_scorecard.csv",
        "CDG_v4_drug_repurposing_explorer.html",
    ]
    tier_ab = df_track_a["evidence_tier"].str.startswith(("Tier_A", "Tier_B"))
    upstream = df_track_a["primary_layer"].map(lambda x: lhr.layer_group(x) in UPSTREAM_INHIBITOR_GROUPS)
    manifest = {
        "built_utc": build_utc_iso(),
        "non_commercial_notice": "For non-commercial research use only. Every lead is a hypothesis for bench testing and never a clinical recommendation.",
        "counts": {
            "cdg_total_genes": len(df_sum),
            "cdg_genes_with_v4_approved_drug": int((df_sum["v4_total_approved_drugs"] > 0).sum()),
            "cdg_genes_with_v4_mechanistic_approved_drug": int((df_sum["v4_mechanistic_approved_drugs"] > 0).sum()),
            "cdg_genes_with_v4_exploratory_only_approved_drug": int(((df_sum["v4_mechanistic_approved_drugs"] == 0) & (df_sum["v4_exploratory_tx_approved_drugs"] > 0)).sum()),
            "cdg_genes_with_v4_clean_nutrient": int((df_sum["v4_clean_nutrients"] > 0).sum()),
            "cdg_genes_with_any_v4_hypothesis": int(((df_sum["v4_total_approved_drugs"] > 0) | (df_sum["v4_clean_nutrients"] > 0)).sum()),
            "cdg_genes_with_v3_mech_drug_lead": int((df_sum["v3_mech_drug_leads"] > 0).sum()),
            "track_a_rows": int(len(df_track_a)),
            "track_b_rows": int(len(df_track_b)),
            "quarantined_biochemical_defects": quarantined_count,
            "track_a_tier_ab_rows": int(tier_ab.sum()),
            "track_a_tier_ab_rows_from_metabolic_engine": int((tier_ab & (df_track_a["primary_engine"] == "metabolic_drug_v4")).sum()),
            "track_a_tier_ab_rows_from_m1_m2_layers": int((tier_ab & upstream).sum()),
            "track_a_rows_without_chembl_approval_record": int((df_track_a["approval_basis"] != "chembl_35_max_phase_4").sum()),
            "library_rows_excluded_from_cdg_tables": excluded,
        },
        "sha256": {fn: sha256(OUT_DIR / fn) for fn in files},
    }
    (OUT_DIR / "ATLAS_V4_MANIFEST.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def load_benchmark_entry(
    key: str,
    name: str,
    short: str,
    ver: str,
    track: str,
    split_label: str,
    summary_path: Path,
    pairs_path: Path,
) -> dict:
    """Extract exact metrics, 95% CIs, popularity recalls, gene hit rates, and safety stats from frozen scorer outputs."""
    s = json.loads(summary_path.read_text(encoding="utf-8"))
    cov = s["coverage"]
    sk = s["skill"]
    gate = s["gate"]
    con = s.get("contraindicated") or {}

    dfp = pd.read_csv(pairs_path)
    pos = dfp[(dfp["covered"] == True) & (dfp["label"].isin(["positive_strict", "positive_weak"]))].copy()  # noqa: E712
    n_pos = len(pos)
    n_genes = int(pos["gene"].nunique()) if n_pos else 0

    topk = {}
    gene_topk = {}
    for k_str in ("1", "5", "10", "25", "100"):
        k_int = int(k_str)
        tk = sk["topk"][k_str]
        col = f"top{k_int}"
        m_hits = int(pos[col].astype(bool).sum()) if n_pos else 0
        pop_mask = (pos["pop_n_gt"] + pos["pop_n_eq"]) <= k_int if n_pos else pd.Series(dtype=bool)
        pop_r = float(pop_mask.mean()) if n_pos else 0.0
        topk[k_str] = {
            "r": round(float(tk["recall"]), 4),
            "lo": round(float(tk["ci"][0]), 4),
            "hi": round(float(tk["ci"][1]), 4),
            "pop": round(pop_r, 4),
            "ch": round(float(tk["expected_random"]), 6),
            "fold": round(float(tk["fold"]), 1),
            "n": m_hits,
        }
        if n_genes:
            pos["_m_hit"] = pos[col].astype(bool)
            pos["_p_hit"] = pop_mask.astype(bool)
            g_hit = int(pos.groupby("gene")["_m_hit"].any().sum())
            g_pop = float(pos.groupby("gene")["_p_hit"].any().mean())
            gene_topk[k_str] = {"s": round(g_hit / n_genes, 4), "p": round(g_pop, 4), "n": g_hit}
        else:
            gene_topk[k_str] = {"s": 0.0, "p": 0.0, "n": 0}

    by_class = {}
    for cls, vals in (s.get("by_class") or {}).items():
        by_class[cls] = {"n": int(vals["n"]), "mpr": round(float(vals["mpr"]), 4), "top10": round(float(vals["top10"]), 4)}

    return {
        "key": key,
        "name": name,
        "short": short,
        "ver": ver,
        "track": track,
        "split_label": split_label,
        "lib": int(s.get("n_library", 0)),
        "covered": int(cov.get("positives_covered", 0)),
        "total": int(cov.get("positives_total", 0)),
        "n_genes": n_genes,
        "n_clusters": int(sk.get("n_clusters", 0)),
        "mpr": round(float(sk["mpr"]), 4),
        "mpr_ci": [round(float(sk["mpr_ci"][0]), 4), round(float(sk["mpr_ci"][1]), 4)],
        "null_mpr": round(float(sk["gene_shuffle"]["null_mean"]), 4),
        # five decimals, because a value such as 0.009965 must still read as below the threshold of 0.010 on the page
        "gain": round(float(sk["gain_vs_gene_shuffle_null"]), 5),
        "jack": round(float(sk["gain_jackknife_min"]), 5),
        "top2": round(float(sk["gain_drop_top2_clusters"]), 5),
        "mrr": round(float(sk["mrr"]), 4),
        "topk": topk,
        "gene_topk": gene_topk,
        "by_class": by_class,
        "contra": {
            "n": int(con.get("n_covered", 0)),
            "mean_pct": round(float(con["mean_pct"]), 4) if con.get("mean_pct") is not None else 0.5,
            "top10pct": round(float(con["fraction_in_top10pct"]), 4) if con.get("fraction_in_top10pct") is not None else 0.0,
            "p": con.get("mannwhitney_p"),
        },
        "gates": {
            "G1": bool(gate.get("G1_power")),
            "G2": bool(gate.get("G2_skill")),
            "G3_adj": bool(gate.get("G3_adjacency")),
            "G3_pop": bool(gate.get("G3_popularity")),
            "G3b_mrr": bool(gate.get("G3b_mrr_vs_popularity")),
            "G4": bool(gate.get("G4_enrichment")),
            "G5": bool(gate.get("G5_safety")),
        },
        "verdict": gate.get("verdict", ""),
    }


def load_benchmark_visual_payload(df_sum: pd.DataFrame, df_a: pd.DataFrame, quarantined_count: int) -> dict:
    """Assemble head-to-head v4 vs v3 held-out Block B and one-shot Sealed C benchmark data for visual charts."""
    v3_res = REPO / "repurposing_v3" / "benchmark" / "results"

    block_b_specs = [
        ("v4_D_dev_B", "v4 drugs, combined score", "v4 drugs (combined)", "v4", "drug", "Block B",
         V4_RES / "D_v4_approved_devonly_on_v3_B_regression_summary.json",
         V4_RES / "D_v4_approved_devonly_on_v3_B_regression_pairs.csv"),
        ("v4_D_gs_B", "v4 drugs, combined score without the fame boost", "v4 drugs (no fame boost)", "v4", "drug", "Block B",
         V4_RES / "D_v4_approved_genespec_on_v3_B_regression_summary.json",
         V4_RES / "D_v4_approved_genespec_on_v3_B_regression_pairs.csv"),
        ("v4_MD_B", "v4 metabolic method", "v4 metabolic method", "v4", "drug", "Block B",
         V4_RES / "metabolic_drug_v4_on_v3_B_regression_summary.json",
         V4_RES / "metabolic_drug_v4_on_v3_B_regression_pairs.csv"),
        ("v4_TC_B", "v4 target and chaperone method", "v4 target and chaperone", "v4", "drug", "Block B",
         V4_RES / "target_chaperone_v4_on_v3_B_regression_summary.json",
         V4_RES / "target_chaperone_v4_on_v3_B_regression_pairs.csv"),
        ("v3_D2_B", "v3 drug stack D2 (with MATRIX scores)", "v3 drug stack D2", "v3", "drug", "Block B",
         v3_res / "stack_v2_D2_drug_with_matrix_sealedB_summary.json",
         v3_res / "stack_v2_D2_drug_with_matrix_sealedB_pairs.csv"),
        ("v3_D1_B", "v3 drug stack D1 (without MATRIX scores)", "v3 drug stack D1", "v3", "drug", "Block B",
         v3_res / "stack_v2_D1_drug_without_matrix_sealedB_summary.json",
         v3_res / "stack_v2_D1_drug_without_matrix_sealedB_pairs.csv"),
        ("v4_N_dev_B", "v4 nutrients, combined score", "v4 nutrients (combined)", "v4", "nutr", "Block B",
         V4_RES / "N_v4_nutr_devonly_on_v3_B_regression_summary.json",
         V4_RES / "N_v4_nutr_devonly_on_v3_B_regression_pairs.csv"),
        ("v4_N_gs_B", "v4 nutrients, combined score without the fame boost", "v4 nutrients (no fame boost)", "v4", "nutr", "Block B",
         V4_RES / "N_v4_nutr_genespec_on_v3_B_regression_summary.json",
         V4_RES / "N_v4_nutr_genespec_on_v3_B_regression_pairs.csv"),
        ("v3_N1_B", "v3 nutrient ranker N1", "v3 nutrient ranker N1", "v3", "nutr", "Block B",
         v3_res / "stack_v2_N1_nutr_primary_sealedB_summary.json",
         v3_res / "stack_v2_N1_nutr_primary_sealedB_pairs.csv"),
    ]
    sealed_c_specs = [
        ("v4_TC_C", "v4 target and chaperone method", "v4 target and chaperone", "v4", "drug", "Sealed C",
         V4_RES / "target_chaperone_v4_on_sealed_C_summary.json",
         V4_RES / "target_chaperone_v4_on_sealed_C_pairs.csv"),
        ("v4_D_gs_C", "v4 drugs, combined score without the fame boost", "v4 drugs (no fame boost)", "v4", "drug", "Sealed C",
         V4_RES / "D_v4_approved_genespec_on_sealed_C_summary.json",
         V4_RES / "D_v4_approved_genespec_on_sealed_C_pairs.csv"),
        ("v4_D_dev_C", "v4 drugs, combined score", "v4 drugs (combined)", "v4", "drug", "Sealed C",
         V4_RES / "D_v4_approved_devonly_on_sealed_C_summary.json",
         V4_RES / "D_v4_approved_devonly_on_sealed_C_pairs.csv"),
        ("v4_SUP_C", "v4 pathway-suppressor method", "v4 pathway suppressor", "v4", "drug", "Sealed C",
         V4_RES / "suppressor_drug_v4_on_sealed_C_summary.json",
         V4_RES / "suppressor_drug_v4_on_sealed_C_pairs.csv"),
        ("v4_PTX_C", "v4 paralog and transcript method", "v4 paralog and transcript", "v4", "drug", "Sealed C",
         V4_RES / "paralog_tx_v4_on_sealed_C_summary.json",
         V4_RES / "paralog_tx_v4_on_sealed_C_pairs.csv"),
        ("v4_MD_C", "v4 metabolic method", "v4 metabolic method", "v4", "drug", "Sealed C",
         V4_RES / "metabolic_drug_v4_on_sealed_C_summary.json",
         V4_RES / "metabolic_drug_v4_on_sealed_C_pairs.csv"),
    ]

    block_b = [load_benchmark_entry(*sp) for sp in block_b_specs]
    sealed_c = [load_benchmark_entry(*sp) for sp in sealed_c_specs]

    # The evidence ladder is computed from the verdicts of the scorer, so it cannot drift from them (an earlier hand-written list put a ranker
    # that failed the safety gate on the "validated" rung and called spent block B results "sealed").
    #   rung 4: verdict "validated" or "validated on the secondary endpoint" (both need safety not to fail);
    #   rung 3: "partly validated", or enrichment (G4) and safety (G5) pass without the skill gate;
    #   rung 2: scored, with less signal than that.
    def ladder_rung(e: dict) -> int:
        if e["verdict"].startswith("validated"):
            return 4
        if e["verdict"] == "partly validated" or (e["gates"]["G4"] and e["gates"]["G5"]):
            return 3
        return 2

    ladder: dict[str, list[dict]] = {"4": [], "3": [], "2": []}
    for e in block_b + sealed_c:
        where = "Block B (spent in v3)" if (e["split_label"] == "Block B" and e["ver"] == "v4") else e["split_label"]
        ladder[str(ladder_rung(e))].append({"label": f"{e['short']}, {where}", "ver": e["ver"]})

    tier_counts = df_a["evidence_tier"].value_counts().to_dict()
    meta = {
        "total_genes": int(len(df_sum)),
        "any_v4": int(((df_sum["v4_total_approved_drugs"] > 0) | (df_sum["v4_clean_nutrients"] > 0)).sum()),
        "any_drug": int((df_sum["v4_total_approved_drugs"] > 0).sum()),
        "mech_drug": int((df_sum["v4_mechanistic_approved_drugs"] > 0).sum()),
        "any_nutr": int((df_sum["v4_clean_nutrients"] > 0).sum()),
        "v3_mech_drug": int((df_sum["v3_mech_drug_leads"] > 0).sum()),
        "rows_tier_a": int(sum(v for k, v in tier_counts.items() if k.startswith("Tier_A"))),
        "rows_tier_b": int(sum(v for k, v in tier_counts.items() if k.startswith("Tier_B"))),
        "rows_tier_c": int(sum(v for k, v in tier_counts.items() if k.startswith("Tier_C"))),
        "quarantined": int(quarantined_count),
    }
    def load_weights(rel_dir: Path) -> list[dict]:
        dfw = pd.read_csv(rel_dir / "coefficients.csv")
        out = []
        for r in dfw.itertuples(index=False):
            w = round(float(r.weight), 4)
            if abs(w) < 5e-4:
                continue
            out.append({"feat": str(r.feature), "w": w})
        out.sort(key=lambda x: (1 if x["feat"] == "prior:popularity" else (0 if x["w"] >= 0 else 2), -abs(x["w"])))
        return out

    weights = {
        "drug": load_weights(V4_STACK / "D_v4_approved_release"),
        "nutr": load_weights(V4_STACK / "N_v4_nutr_release"),
    }
    return {"blockB": block_b, "sealedC": sealed_c, "ladder": ladder, "meta": meta, "weights": weights}


def build_html_explorer(
    df_sum: pd.DataFrame,
    df_a: pd.DataFrame,
    df_b: pd.DataFrame,
    df_sc: pd.DataFrame,
    quarantined_count: int,
    excluded: dict,
    out_path: Path,
) -> None:
    """Render the self-contained offline v4 HTML explorer matching the v3 Nutrition Atlas visual language."""
    # Enrich gene rows in HTML payload with human-readable disorder & pathway labels from v3 atlas.json (read-only)
    v3_gene_info: dict[str, tuple[str, str]] = {}
    v3_atlas_json = REPO / "repurposing_v3" / "atlas" / "data" / "atlas.json"
    if v3_atlas_json.exists():
        raw_v3 = json.loads(v3_atlas_json.read_text(encoding="utf-8"))
        for g_rec in raw_v3.get("genes", []):
            v3_gene_info[g_rec["g"]] = (clean_text(g_rec.get("defect", "")), clean_text(g_rec.get("pathway", "")))

    v4_gene_table = set(pd.read_csv(V4_LIB / "gene_universe_v4.csv", dtype=str)["hgnc_symbol"])
    gene_records = []
    for rec in df_sum.to_dict(orient="records"):
        defect, pathway = v3_gene_info.get(rec["gene"], ("", ""))
        rec["defect"] = defect
        rec["pathway"] = pathway
        rec["in_v4_universe"] = rec["gene"] in v4_gene_table
        gene_records.append(rec)

    a_by_g: dict[str, list[dict]] = defaultdict(list)
    for r in df_a.to_dict(orient="records"):
        a_by_g[r["gene"]].append({
            "rk": r["rank_within_gene"],
            "n": r["drug_name"],
            "id": r["therapeutic_id"],
            "cid": r["chembl_id"],
            "t": r["evidence_tier"],
            "gs": r["gene_specific_score"],
            "os": r["overall_priority_score"],
            "eng": r["supporting_engines"],
            "ab": r["approval_basis"],
            "ne": r["n_supporting_engines"],
            "pe": r["primary_engine"],
            "lay": r["primary_layer"],
            "lhr": r["primary_layer_hit_rate"],
            "rat": r["mechanism_rationale"],
            "al": r["allele_stratum"],
            "or": bool(r["oral"]),
            "mpo": r["cns_mpo_5"],
            "bb": bool(r["black_box_warning"]),
            "cav": r["caveats"],
        })

    b_by_g: dict[str, list[dict]] = defaultdict(list)
    for r in df_b.to_dict(orient="records"):
        b_by_g[r["gene"]].append({
            "rk": r["rank_within_gene"],
            "n": r["nutrient_name"],
            "id": r["therapeutic_id"],
            "t": r["evidence_tier"],
            "gs": r["gene_specific_score"],
            "os": r["overall_priority_score"],
            "role": r["biochemical_role"],
            "dr": bool(r["also_approved_drug"]),
            "cav": r["caveats"],
        })

    bench = load_benchmark_visual_payload(df_sum, df_a, quarantined_count)
    mech = df_a["evidence_tier"].str.startswith(("Tier_A", "Tier_B"))
    upstream = df_a["primary_layer"].map(lambda x: lhr.layer_group(x) in UPSTREAM_INHIBITOR_GROUPS)
    facts = {
        "rows": int(len(df_a)),
        "tier_a": int(df_a["evidence_tier"].str.startswith("Tier_A").sum()),
        "tier_b": int(df_a["evidence_tier"].str.startswith("Tier_B").sum()),
        "tier_c": int((~mech).sum()),
        "ab_from_metabolic": int((mech & (df_a["primary_engine"] == "metabolic_drug_v4")).sum()),
        "ab_from_m1m2": int((mech & upstream).sum()),
        "unconfirmed": int((df_a["approval_basis"] != "chembl_35_max_phase_4").sum()),
        "genes_any_drug": int((df_sum["v4_total_approved_drugs"] > 0).sum()),
        "genes_mech": int((df_sum["v4_mechanistic_approved_drugs"] > 0).sum()),
        "genes_nutr": int((df_sum["v4_clean_nutrients"] > 0).sum()),
        "genes_no_drug": int((df_sum["v4_total_approved_drugs"] == 0).sum()),
        "genes_no_lead": int(((df_sum["v4_total_approved_drugs"] == 0) & (df_sum["v4_clean_nutrients"] == 0)).sum()),
        "quarantined": int(quarantined_count),
        "excluded": excluded,
        "excluded_total": int(sum(excluded.values())),
        # CDG genes for which the target and chaperone method lists any drug at all (it fires only when the gene is itself a drug target)
        "target_method_genes": int(pd.read_csv(V4 / "methods" / "target_chaperone_v4" / "cdg198_hits.csv", dtype=str)["gene"].nunique()),
    }
    layers = pd.read_csv(V4_RES / "layer_hit_rates_dev_and_B.csv").to_dict(orient="records")
    payload = {
        "genes": gene_records,
        "trackA": a_by_g,
        "trackB": b_by_g,
        "scorecard": df_sc.to_dict(orient="records"),
        "bench": bench,
        "facts": facts,
        "layers": layers,
    }
    data_json = json.dumps(payload, separators=(",", ":")).replace("</", "<\\/")

    tpl = (OUT_DIR / "explorer_v4_template.html").read_text(encoding="utf-8")
    fonts_path = REPO / "repurposing_v3" / "atlas" / "assets" / "fonts_embed.css"
    fonts_css = fonts_path.read_text(encoding="utf-8") if fonts_path.exists() else ""
    html = tpl.replace("/*FONTS*/", fonts_css, 1).replace("__DATA__", data_json, 1)
    assert "\u2014" not in html, "Em dash leaked into v4 explorer HTML"
    out_path.write_text(html, encoding="utf-8")


if __name__ == "__main__":
    print(json.dumps(build(), indent=2))
