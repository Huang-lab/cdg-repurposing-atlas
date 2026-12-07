#!/usr/bin/env python3
"""Shared drug grouping, eligibility, action-token parsing, borrowed-mechanism filtering, and unbiased tie-breaking for version 6.

Fixes carried forward from version 5 and extended for version 6:
1. Exact semicolon-delimited ChEMBL action token matching (`ANTAGONIST` and `INVERSE AGONIST` never match `AGONIST`).
2. Borrowed ChEMBL mechanism/bioactivity stripping on `chembl_approved_conn14` skeleton-only stereoisomers (`cytidine` never inherits `cytarabine`).
3. Connectivity- and name-aware stereo grouping (`acarbose` and `saxagliptin` stay unified with ChEMBL phase-4 records while true epimers
   such as `cytarabine`/`cytidine`, `levodopa`/`D-dopa`, and `glucose`/`galactose`/`mannose` stay strictly split).
4. Complete CDG systemic human-drug eligibility filter: excludes oncology (`L01*`), immunosuppressants (`L04A*`), ChEMBL-flagged and unflagged
   withdrawn drugs, veterinary/pesticide/research reagents, topical antiseptics/insecticides and non-oral topical halogenated antifungals
   (`haloprogin`, `D01AE*`), skeleton-only stereoisomers, and systemic endocrine hormones (`G03`, `H01`, `H02`, `H03` and steroid hormones)
   for computational predictions (never deleting verified patient/lab evidence rows).
5. Unbiased identifier tie-breaking (`break_ties_by_identifier`), replacing the `has_v3` `0.999` bias of version 4.
"""
from __future__ import annotations

import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "repurposing_v4" / "shared"))
import drug_safety_v4 as ds  # noqa: E402  (frozen pure helpers: strip_html, strip_salts, norm_drug_name, inchikey_stereo_block)

ACTIVATOR_TOKENS = frozenset({
    "ACTIVATOR", "AGONIST", "PARTIAL AGONIST", "OPENER",
    "POSITIVE ALLOSTERIC MODULATOR", "POSITIVE MODULATOR",
})
INHIBITOR_TOKENS = frozenset({
    "INHIBITOR", "ANTAGONIST", "BLOCKER", "INVERSE AGONIST",
    "ALLOSTERIC ANTAGONIST", "NEGATIVE ALLOSTERIC MODULATOR", "NEGATIVE MODULATOR", "DEGRADER",
})

SIBLING_STEP = 1e-5
SKELETON_SOURCE = "chembl_approved_conn14"
CHEMBL_RECORD_SOURCE = "chembl_approved_v4"

# CDG table / prediction exclusion patterns (benchmarks keep the full library untouched)
BANNED_CDG_ATC_PREFIXES = ("L01", "L04A")
HORMONE_ATC_PREFIXES = ("G03", "H01", "H02", "H03")
TOPICAL_ANTIFUNGAL_ATC_PREFIXES = ("D01A",)

EXTRA_CYTOTOXIC_OR_WITHDRAWN_RX = re.compile(
    r"\b(carmofur|amsacrine|mitotane|azaribine|astemizole|valdecoxib|terfenadine|rimonabant|pemoline|"
    r"cyclosporin[\w-]*|ciclosporin|tacrolimus|tioguanine|aclarubicin|pirarubicin|actinomycin[\w-]*|"
    r"benfluorex|clobutinol|suprofen|ranitidine|diethylstilbestrol|tetramisole|"
    r"tolrestat|benziodarone|prenylamine|nitrefazole|rofecoxib|alpidem|bepridil|buflomedil|"
    r"indoprofen|floctafenine|forodesine|gimeracil|tipiracil|cedazuridine|haloprogin)\b",
    re.I,
)
NOT_A_HUMAN_MEDICINE_RX = re.compile(
    r"\b(selamectin|lasalocid|enrofloxacin|marbofloxacin|deracoxib|ractopamine|altrenogest|toltrazuril|clorsulon|dimetridazole|"
    r"sulfaquinoxaline|sulfanitran|tilmicosin|furaltadone|ronidazole|apramycin|atipamezole|fenbendazole|oxibendazole|morantel|abamectin|"
    r"chlorpyrifos|dichlorvos|carbendazim|neca|cerulenin|trolox)\b",
    re.I,
)
TOPICAL_ANTISEPTIC_OR_INSECTICIDE_RX = re.compile(
    r"\b(hexachlorophene|permethrin|phenothrin|benzyl benzoate|triclosan|parachlorophenol|phenol|haloprogin)\b",
    re.I,
)
HORMONE_NAME_RX = re.compile(
    r"androst|testosterone|estr(?:one|iol|ol|adiol)|progest|pregn|cortis|cortico|dehydroepiandro|"
    r"\b(levothyroxine|liothyronine|somatropin|vasopressin|desmopressin|oxytocin|gonadotropin)\b",
    re.I,
)
ATLAS_EXTRA_SALT_RX = re.compile(r"\b(carbonate|bicarbonate|atom)\b", re.I)
MINERAL_CATION_RX = re.compile(r"\b(calcium|magnesium|sodium|potassium|zinc|manganese|copper|iron|lithium|selenium)\b", re.I)


def clean_text(s: str) -> str:
    return ds.strip_html(s or "").replace("\u2014", "-").replace("\u2013", "-").strip()


def atlas_base_name(name: str) -> str:
    """Collapse salt forms (including carbonate/bicarbonate/atom) and pure mineral salts to one canonical base name."""
    stripped = re.sub(r"\s+", " ", ATLAS_EXTRA_SALT_RX.sub(" ", ds.strip_salts(name))).strip()
    if stripped:
        return stripped
    m = MINERAL_CATION_RX.search(ds.norm_drug_name(name))
    return m.group(1) if m else ds.norm_drug_name(name)


def action_tokens(action_types: str) -> list[str]:
    return [token.strip().upper() for token in (action_types or "").split(";") if token.strip()]


def is_activator_assay(action_types: str) -> bool:
    return any(tok in ACTIVATOR_TOKENS for tok in action_tokens(action_types))


def is_inhibitor_assay(action_types: str) -> bool:
    return any(tok in INHIBITOR_TOKENS for tok in action_tokens(action_types))


def skeleton_only_ids(df_drug: pd.DataFrame) -> set[str]:
    out = set()
    for tid, sources in zip(df_drug["therapeutic_id"], df_drug["sources"]):
        tokens = {t.strip() for t in (sources or "").split(";") if t.strip()}
        if SKELETON_SOURCE in tokens and CHEMBL_RECORD_SOURCE not in tokens:
            out.add(tid)
    return out


def borrowed_identifier_ids(df_drug: pd.DataFrame) -> set[str]:
    """Skeleton-only rows carrying the ChEMBL identifier of a different approved drug (different InChIKey)."""
    skeleton = skeleton_only_ids(df_drug)
    keys_of_real: dict[str, set[str]] = defaultdict(set)
    for tid, cid, key in zip(df_drug["therapeutic_id"], df_drug["chembl_id"], df_drug["inchikey"]):
        if tid not in skeleton and cid:
            keys_of_real[cid].add(key)
    return {
        tid
        for tid, cid, key in zip(df_drug["therapeutic_id"], df_drug["chembl_id"], df_drug["inchikey"])
        if tid in skeleton and cid in keys_of_real and key not in keys_of_real[cid]
    }


def without_borrowed_records(frame: pd.DataFrame, df_drug: pd.DataFrame) -> pd.DataFrame:
    return frame[~frame["therapeutic_id"].isin(borrowed_identifier_ids(df_drug))].reset_index(drop=True)


def _stereo_preserving_name(name: str) -> str:
    s = clean_text(name).lower().replace("-", " ")
    s = ds.SALT_WORDS_RX.sub(" ", s)
    return re.sub(r"\s+", " ", s).strip()


def _has_atc_prefix(atc_str: str, prefixes: tuple[str, ...]) -> bool:
    for code in (atc_str or "").split(";"):
        if code.strip().upper().startswith(prefixes):
            return True
    return False


def build_drug_groups_v6(df_drug: pd.DataFrame) -> tuple[dict[str, dict], dict[str, list[str]], dict[str, list[str]]]:
    """Build connectivity- and stereo-aware drug metadata, all group members, and CDG-eligible systemic group members.

    Returns:
      drug_meta: therapeutic_id -> metadata dict
      gkey_to_all_tids: group_key -> sorted list of benchmark-eligible therapeutic_ids (excludes classic L01A-D cytotoxics & ChEMBL withdrawn, matching v4/v5 engines)
      gkey_to_cdg_tids: group_key -> sorted list of CDG-prediction-eligible therapeutic_ids (excludes all L01/L04A, withdrawn, non-human, topical antiseptics, skeleton-only, and hormones)
    """
    cid_conn_stereos: dict[tuple[str, str], set[str]] = defaultdict(set)
    cid_names: dict[str, set[str]] = defaultdict(set)
    for r in df_drug.itertuples(index=False):
        if r.chembl_id:
            cid_names[r.chembl_id].add(_stereo_preserving_name(r.name))
            if r.inchikey:
                parts = r.inchikey.strip().split("-")
                if len(parts) >= 2 and len(parts[0]) == 14 and len(parts[1]) == 10 and parts[1] != "UHFFFAOYSA":
                    cid_conn_stereos[(r.chembl_id, parts[0])].add(parts[1])
    epimer_split_cids = {
        cid for (cid, _conn), sbs in cid_conn_stereos.items()
        if len(sbs) > 1 and len(cid_names[cid]) > 1
    }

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

    drug_meta: dict[str, dict] = {}
    gkey_to_all_tids: dict[str, list[str]] = defaultdict(list)
    gkey_to_cdg_tids: dict[str, list[str]] = defaultdict(list)

    for gkey, rows in sorted(gkey_rows.items()):
        cyto_bench = any(
            ds.is_cytotoxic_atc(r.atc_codes)
            or bool(ds.CYTOTOXIC_OR_POISON_NAME_RX.search(clean_text(r.name)))
            for r in rows
        )
        cyto_cdg = cyto_bench or any(
            _has_atc_prefix(r.atc_codes, BANNED_CDG_ATC_PREFIXES)
            or bool(EXTRA_CYTOTOXIC_OR_WITHDRAWN_RX.search(clean_text(r.name)))
            for r in rows
        )
        wd = any(r.withdrawn_flag == "True" for r in rows)
        bb = any(r.black_box_warning == "True" for r in rows)
        not_human = any(bool(NOT_A_HUMAN_MEDICINE_RX.search(clean_text(r.name))) for r in rows)
        any_oral = any(r.oral == "True" for r in rows)
        topical_non_sys = any(bool(TOPICAL_ANTISEPTIC_OR_INSECTICIDE_RX.search(clean_text(r.name))) for r in rows) or (
            not any_oral and any(_has_atc_prefix(r.atc_codes, TOPICAL_ANTIFUNGAL_ATC_PREFIXES) for r in rows)
        )
        hormone = any(
            _has_atc_prefix(r.atc_codes, HORMONE_ATC_PREFIXES)
            or bool(HORMONE_NAME_RX.search(clean_text(r.name)))
            for r in rows
        )
        confirmed = any(CHEMBL_RECORD_SOURCE in (r.sources or "").split(";") for r in rows)

        for r in rows:
            row_sources = {t.strip() for t in (r.sources or "").split(";") if t.strip()}
            skeleton_only = SKELETON_SOURCE in row_sources and CHEMBL_RECORD_SOURCE not in row_sources
            bench_elig = (not cyto_bench) and (not wd)
            cdg_elig = (not cyto_cdg) and (not wd) and (not skeleton_only) and (not not_human) and (not topical_non_sys) and (not hormone)
            drug_meta[r.therapeutic_id] = {
                "name": clean_text(r.name),
                "raw_name": r.name,
                "chembl_id": r.chembl_id or r.therapeutic_id,
                "chebi_id": r.chebi_id,
                "atc_codes": r.atc_codes,
                "group_key": gkey,
                "inchikey": r.inchikey,
                "has_v3": bool(r.v3_ids),
                "has_chembl_approved": CHEMBL_RECORD_SOURCE in row_sources,
                "oral": r.oral == "True",
                "parenteral": r.parenteral == "True",
                "withdrawn": wd,
                "cytotoxic_bench": cyto_bench,
                "cytotoxic_cdg": cyto_cdg,
                "skeleton_only": skeleton_only,
                "not_human": not_human,
                "topical_non_sys": topical_non_sys,
                "hormone": hormone,
                "approval_basis": "chembl_35_max_phase_4" if confirmed else "v3_library_or_repurposing_hub",
                "bench_eligible": bench_elig,
                "cdg_eligible": cdg_elig,
                "black_box": bb,
                "cns_mpo": float(r.cns_mpo_5) if r.cns_mpo_5 != "" else None,
            }
            if bench_elig:
                gkey_to_all_tids[gkey].append(r.therapeutic_id)
            if cdg_elig:
                gkey_to_cdg_tids[gkey].append(r.therapeutic_id)

    for d in (gkey_to_all_tids, gkey_to_cdg_tids):
        for k in list(d.keys()):
            d[k] = sorted(d[k])
    return drug_meta, dict(gkey_to_all_tids), dict(gkey_to_cdg_tids)


def canonical_rep_tid(tids: list[str], drug_meta: dict[str, dict]) -> str:
    """Pick a clean canonical display representative for a stereo-safe drug group (no `has_v3` bias!)."""
    return sorted(
        tids,
        key=lambda t: (
            0 if drug_meta[t]["has_chembl_approved"] else 1,
            1 if drug_meta[t]["name"].lower().endswith(" atom") else 0,
            len(drug_meta[t]["name"]),
            t,
        ),
    )[0]


def break_ties_by_identifier(scores: dict[tuple[str, str], float], group_of: dict[str, str]) -> dict[tuple[str, str], float]:
    """Order forms of one drug carrying the same score for a gene deterministically by `therapeutic_id`."""
    buckets: dict[tuple[str, str, float], list[str]] = defaultdict(list)
    for (gene, tid), score in scores.items():
        buckets[(gene, group_of.get(tid, tid), score)].append(tid)
    out = dict(scores)
    for (gene, _group, score), tids in buckets.items():
        if len(tids) > 1:
            for rank, tid in enumerate(sorted(tids)):
                out[(gene, tid)] = round(score - SIBLING_STEP * rank, 5)
    return out


def update_layer_score(store: dict, key: tuple, layer: str, score: float) -> None:
    layers = store.setdefault(key, {})
    prev = layers.get(layer)
    if prev is None or (score > 0 and score > prev) or (score < 0 and score < prev):
        layers[layer] = score


def layer_rows(store: dict, group_of: dict[str, str]) -> list[dict]:
    by_layer: dict[str, dict[tuple[str, str], float]] = defaultdict(dict)
    for (gene, tid), layers in store.items():
        for layer, score in layers.items():
            by_layer[layer][(gene, tid)] = score
    rows = []
    for layer in sorted(by_layer):
        tied = break_ties_by_identifier(by_layer[layer], group_of)
        for (gene, tid), score in sorted(tied.items()):
            if abs(score) >= 1e-6:
                rows.append({"gene": gene, "intervention_id": tid, "layer": layer, "score": round(score, 5)})
    return rows
