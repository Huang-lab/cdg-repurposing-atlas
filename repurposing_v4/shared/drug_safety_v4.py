#!/usr/bin/env python3
"""Shared stereo-safe drug grouping, cytotoxic oncology filtering, and withdrawn-drug hygiene
for repurposing_v4 (used uniformly across Phase 3 & Phase 4 engines and tests).

Fixes two subtle library edge cases in L_drug_approved_v4.csv:
1. Salt/parent attribute split: ATC codes live on free-base rows while withdrawn flags often
   live on salt rows; eligibility must be aggregated across the entire drug group.
2. Chiral stereoisomer merges: ~55 ChEMBL IDs map multiple distinct stereoisomers/epimers
   (e.g., CHEMBL803 cytarabine vs endogenous cytidine; CHEMBL1009 L-dopa vs D-dopa;
   CHEMBL1222250 glucose/galactose/mannose). Splitting those groups by InChIKey stereo block
   prevents propagating cytotoxic or opposite-enantiomer pharmacology across distinct entities.
"""
from __future__ import annotations

import re
from collections import defaultdict

import pandas as pd

SALT_WORDS_RX = re.compile(
    r"\b(hydrochloride|dihydrochloride|hcl|sodium|disodium|potassium|calcium|magnesium|"
    r"sulfate|sulphate|phosphate|tartrate|ditartrate|maleate|fumarate|mesylate|besylate|"
    r"tosylate|citrate|acetate|diacetate|succinate|bromide|chloride|nitrate|lactate|"
    r"benzoate|gluconate|malate|oxalate|pamoate|napsylate|esylate|edisylate|hydrate|"
    r"monohydrate|dihydrate|trihydrate|anhydrous|tromethamine|meglumine|olamine)\b",
    re.I,
)

# Comprehensive cytotoxic chemotherapy, alkylator, antimetabolite, topoisomerase, tubulin,
# proteasome, pan-HDACi, and heavy-metal poison list (catches unlinked T4: entries with empty ATC)
CYTOTOXIC_OR_POISON_NAME_RX = re.compile(
    r"\b(cyclophosphamide|ifosfamide|chlorambucil|melphalan|bendamustine|busulfan|thiotepa|"
    r"carmustine|lomustine|streptozotocin|streptozocin|dacarbazine|temozolomide|procarbazine|"
    r"estramustine|cisplatin|carboplatin|oxaliplatin|methotrexate|pemetrexed|raltitrexed|"
    r"pralatrexate|mercaptopurine|thioguanine|fludarabine|cladribine|clofarabine|nelarabine|"
    r"pentostatin|cytarabine|gemcitabine|fluorouracil|capecitabine|tegafur|ftorafur|"
    r"floxuridine|decitabine|azacitidine|hydroxyurea|hydroxycarbamide|vincristine|vinblastine|"
    r"vinorelbine|vindesine|vinflunine|paclitaxel|docetaxel|cabazitaxel|eribulin|ixabepilone|"
    r"etoposide|teniposide|topotecan|irinotecan|doxorubicin|epirubicin|daunorubicin|idarubicin|"
    r"mitoxantrone|valrubicin|pixantrone|dactinomycin|bleomycin|mitomycin|trabectedin|"
    r"lurbinectedin|vorinostat|panobinostat|romidepsin|belinostat|bortezomib|carfilzomib|"
    r"ixazomib|arsenic|homoharringtonine|omacetaxine|podofilox|colchicine|hycanthone|"
    r"mechlorethamine|chlormethine|altretamine|pipobroman|uracil mustard)\b",
    re.I,
)


def is_cytotoxic_atc(atc_str: str) -> bool:
    for code in (atc_str or "").split(";"):
        if code.strip().upper().startswith(("L01A", "L01B", "L01C", "L01D")):
            return True
    return False


def strip_html(text: str) -> str:
    return re.sub(r"<[^>]+>", "", text or "")


def norm_drug_name(name: str) -> str:
    s = strip_html(name).lower().replace("-", " ")
    s = re.sub(r"[^a-z0-9\s]", " ", s)
    return re.sub(r"\s+", " ", s).strip()


def strip_salts(name: str) -> str:
    s = SALT_WORDS_RX.sub(" ", norm_drug_name(name))
    return re.sub(r"\s+", " ", s).strip()


def inchikey_stereo_block(ik: str) -> str:
    parts = (ik or "").strip().split("-")
    if len(parts) >= 2 and len(parts[1]) == 10:
        return parts[1]
    return ""


def build_stereo_safe_drug_groups(df_drug: pd.DataFrame) -> tuple[dict[str, dict], dict[str, list[str]]]:
    """Build per-therapeutic_id metadata and stereo-safe group_key -> list[therapeutic_id].

    - Splits any chembl_id that merges multiple distinct non-flat InChIKey stereo blocks
      (e.g. cytarabine vs cytidine under CHEMBL803, L-dopa vs D-dopa under CHEMBL1009,
      glucose/galactose/mannose under CHEMBL1222250).
    - Aggregates `cytotoxic` and `withdrawn` across all rows within each stereo-safe group
      so salt rows inherit free-base ATC L01A-D flags and free-base rows inherit salt
      withdrawn flags.
    """
    # 1. Detect chembl_ids containing >1 distinct non-flat stereo block
    cid_stereos: dict[str, set[str]] = defaultdict(set)
    for r in df_drug.itertuples(index=False):
        if r.chembl_id:
            sb = inchikey_stereo_block(r.inchikey)
            if sb and sb != "UHFFFAOYSA":
                cid_stereos[r.chembl_id].add(sb)
    chiral_split_cids = {cid for cid, sbs in cid_stereos.items() if len(sbs) > 1}

    # 2. Assign every therapeutic_id a stereo-safe group_key
    tid_to_gkey: dict[str, str] = {}
    gkey_rows: dict[str, list] = defaultdict(list)
    for r in df_drug.itertuples(index=False):
        cid = r.chembl_id or ""
        if not cid:
            gkey = r.therapeutic_id
        elif cid in chiral_split_cids:
            sb = inchikey_stereo_block(r.inchikey)
            gkey = f"{cid}::{sb}" if (sb and sb != "UHFFFAOYSA") else f"{cid}::{r.therapeutic_id}"
        else:
            gkey = cid
        tid_to_gkey[r.therapeutic_id] = gkey
        gkey_rows[gkey].append(r)

    # 3. Aggregate safety flags at the stereo-safe group level
    gkey_cytotoxic: dict[str, bool] = {}
    gkey_withdrawn: dict[str, bool] = {}
    for gkey, rows in gkey_rows.items():
        gkey_cytotoxic[gkey] = any(
            is_cytotoxic_atc(r.atc_codes) or bool(CYTOTOXIC_OR_POISON_NAME_RX.search(strip_html(r.name)))
            for r in rows
        )
        gkey_withdrawn[gkey] = any(r.withdrawn_flag == "True" for r in rows)

    drug_meta: dict[str, dict] = {}
    gkey_to_eligible_tids: dict[str, list[str]] = defaultdict(list)
    for r in df_drug.itertuples(index=False):
        gkey = tid_to_gkey[r.therapeutic_id]
        is_cyto = gkey_cytotoxic[gkey]
        is_wd = gkey_withdrawn[gkey]
        is_elig = (not is_cyto) and (not is_wd)
        drug_meta[r.therapeutic_id] = {
            "name": strip_html(r.name),
            "raw_name": r.name,
            "chembl_id": r.chembl_id or r.therapeutic_id,
            "group_key": gkey,
            "inchikey": r.inchikey,
            "has_v3": bool(r.v3_ids),
            "oral": r.oral == "True",
            "withdrawn": is_wd,
            "cytotoxic": is_cyto,
            "eligible": is_elig,
            "black_box": r.black_box_warning == "True",
            "cns_mpo": float(r.cns_mpo_5) if r.cns_mpo_5 != "" else None,
        }
        if is_elig:
            gkey_to_eligible_tids[gkey].append(r.therapeutic_id)

    return drug_meta, dict(gkey_to_eligible_tids)
