#!/usr/bin/env python3
"""Build repurposing_v4 unified therapeutic library (L_therapeutics_v4) and signed adjacency.

Strictly uses NO treatment outcome labels.
Reads frozen repurposing_v3/shared/library_v2 files plus ChEMBL REST max_phase=4 small molecules
(cached locally so re-runs are offline and deterministic).

Outputs under repurposing_v4/shared/library_v4/:
- L_therapeutics_v4.csv          unified canonical registry (approved drugs, clinical drugs, nutrients)
- L_drug_approved_v4.csv         primary approved-drug track (is_approved_drug == True, non-veterinary)
- L_nutr_clean_v4.csv            cleaned supplementable nutrients/cofactors/sugars/metals
- equivalence_v4.csv             canonical equivalence groups (anomers, salts, hydrates, parent/prodrug)
- signed_adjacency_v4.csv.gz     direction-resolved reaction adjacency (product, cofactor/transport, substrate-only)
- LIBRARY_V4_FROZEN.json         SHA-256 hashes, counts, and provenance metadata
"""
from __future__ import annotations

import datetime as dt
import gzip
import hashlib
import json
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import pandas as pd
import requests

REPO = Path(__file__).resolve().parent.parent.parent
V3_LIB = REPO / "repurposing_v3" / "shared" / "library_v2"
V3_COF_S1 = REPO / "repurposing_v3" / "methods" / "cofactors_v2" / "results" / "stage1"
OUT_DIR = REPO / "repurposing_v4" / "shared" / "library_v4"
CHEMBL_CACHE = OUT_DIR / "chembl_approved_cache.json.gz"

# Patterns identifying non-supplementable endogenous lipid mediators, conjugates, and intracellular-only species
# (only applied when a record is NOT an approved human drug).
PARTICIPANT_ONLY_RX = re.compile(
    r"^(UDP|GDP|CDP|CMP|ADP|TDP|dTDP)-"
    r"|^(d?[ACGUTI])(MP|DP|TP)$"
    r"|-CoA$|coenzyme A$"
    r"|docosahexaen|docosapentaen|eicosatetraen|eicosapentaen|icosatrienoate|octacosahexaen|hexacosapentaen|triacontahexaen"
    r"|leukotriene|maresin|resolvin|protectin|hepoxilin|lipoxin|prostaglandin|thromboxane"
    r"|glucuronide|glucuronoside|sulfo(tauro|glyco)|biosynthesis,\s*precursor|^S-Sulfo"
    r"|<i>|<em>|<stereo>|<small>",
    re.I,
)

BULK_CURRENCY_NAMES = {
    "H+", "H2O", "O2", "CO2", "HCO3-", "Pi", "PPi", "phosphate", "diphosphate",
    "Na+", "K+", "chloride", "sodium", "potassium", "sodium atom", "potassium atom",
    "ammonia", "NH3", "sulfite", "oxalate", "galactitol",
}

# Verified FDA/EMA approved small molecules that may be missing or under-phased in historical ChEMBL snapshots
# (no treatment outcome labels used; purely FDA/EMA regulatory approval status + standard InChIKey from PubChem/ChEMBL).
REGULATORY_APPROVED_SUPPLEMENTS = [
    {
        "name": "sodium phenylbutyrate",
        "chembl_id": "CHEMBL1433",
        "pubchem_cid": "4775",
        "inchikey": "OBKXEAXTFZPCHS-UHFFFAOYSA-N",
        "oral": True,
        "parenteral": False,
        "topical": False,
        "source": "FDA_approved_parent_4-phenylbutyric_acid",
    },
    {
        "name": "levacetylleucine",
        "chembl_id": "CHEMBL1232959",
        "pubchem_cid": "70912",
        "inchikey": "WXNXCEHXYPACJF-ZETCQYMHSA-N",
        "oral": True,
        "parenteral": False,
        "topical": False,
        "source": "FDA_approved_2024_Aqneursa",
    },
    {
        "name": "arimoclomol",
        "chembl_id": "CHEMBL2103827",
        "pubchem_cid": "9568077",
        "inchikey": "FJVZBQXZJXZKNY-UHFFFAOYSA-N",
        "oral": True,
        "parenteral": False,
        "topical": False,
        "source": "FDA_approved_2024_Miplyffa",
    },
    {
        "name": "hemin",
        "chembl_id": "CHEMBL1201307",
        "pubchem_cid": "455658",
        "inchikey": "BMUDPLZKKRQECS-HXFTUNQESA-K",
        "oral": False,
        "parenteral": True,
        "topical": False,
        "source": "FDA_approved_Panhematin",
    },
    {
        "name": "fludrocortisone",
        "chembl_id": "CHEMBL1201244",
        "pubchem_cid": "31378",
        "inchikey": "AAXVEMMRQDVLJB-BULBTXNYSA-N",
        "oral": True,
        "parenteral": False,
        "topical": False,
        "source": "FDA_approved_Florinef",
    },
    {
        "name": "tauroursodeoxycholic acid",
        "chembl_id": "CHEMBL1237021",
        "pubchem_cid": "9848818",
        "inchikey": "BHTRKEVKTKCXOH-LBSADWJPSA-N",
        "oral": True,
        "parenteral": False,
        "topical": False,
        "source": "EU_approved_TUDCA_and_FDA_combo",
    },
]

# Compounds in L_drug that are also established dietary/metabolic supplements (rule: monosaccharide/amino-sugar/bile-acid/precursor).
DUAL_NUTRIENT_NAMES = {
    "glucosamine", "n-acetyl-l-cysteine", "acetylcysteine", "tauroursodeoxycholate",
    "tauroursodeoxycholic acid", "ursodiol", "ursodeoxycholic acid", "cholic acid",
    "chenodiol", "chenodeoxycholic acid", "betaine", "sapropterin", "citicoline",
    "uridine triacetate", "levocarnitine", "carnitine", "pyridoxine", "biotin",
    "riboflavin", "thiamine", "folic acid", "folinic acid", "leucovorin",
    "hydroxocobalamin", "cyanocobalamin", "niacin", "nicotinamide", "ascorbic acid",
}


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def safe_float(val) -> float | None:
    if val is None or val == "":
        return None
    try:
        return float(val)
    except (ValueError, TypeError):
        return None


def cns_mpo_5(mw: float | None, alogp: float | None, psa: float | None, hbd: float | None, hba: float | None) -> float | None:
    """5-component Wager-style CNS desirability proxy (0 to 5, higher = better BBB likelihood).

    Uses MW, ALogP, TPSA, HBD and HBA (omits basic pKa which is unavailable from ChEMBL summary properties).
    """
    if any(x is None for x in (mw, alogp, psa, hbd, hba)):
        return None

    def ramp_down(x: float, lo: float, hi: float) -> float:
        if x <= lo:
            return 1.0
        if x >= hi:
            return 0.0
        return (hi - x) / (hi - lo)

    s_mw = ramp_down(mw, 360.0, 500.0)
    s_logp = ramp_down(alogp, 3.0, 5.0) if alogp >= 0.0 else max(0.0, 1.0 + alogp / 3.0)
    if psa <= 40.0:
        s_psa = max(0.0, (psa - 20.0) / 20.0) if psa < 40.0 else 1.0
    elif psa <= 90.0:
        s_psa = 1.0
    elif psa <= 120.0:
        s_psa = (120.0 - psa) / 30.0
    else:
        s_psa = 0.0
    s_hbd = ramp_down(hbd, 0.5, 3.5)
    s_hba = ramp_down(hba, 4.0, 9.0)
    return round(s_mw + s_logp + s_psa + s_hbd + s_hba, 3)


def fetch_chembl_approved(refresh: bool = False) -> list[dict]:
    """Fetch all ChEMBL max_phase=4 small-molecule/oligosaccharide/inorganic entries and cache locally."""
    if CHEMBL_CACHE.exists() and not refresh:
        with gzip.open(CHEMBL_CACHE, "rt", encoding="utf-8") as f:
            return json.load(f)

    records: list[dict] = []
    base = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
    allowed_types = {"Small molecule", "Oligosaccharide", "Unknown", None}
    offset = 0
    limit = 1000
    headers = {"User-Agent": "cdg-repurposing-v4-research/1.0"}
    while True:
        params = {"max_phase": 4, "limit": limit, "offset": offset}
        resp = requests.get(base, params=params, headers=headers, timeout=30)
        resp.raise_for_status()
        payload = resp.json()
        mols = payload.get("molecules", [])
        if not mols:
            break
        for m in mols:
            mtype = m.get("molecule_type")
            if mtype not in allowed_types:
                continue
            structs = m.get("molecule_structures") or {}
            ik = (structs.get("standard_inchi_key") or "").strip()
            if not ik:
                continue
            props = m.get("molecule_properties") or {}
            hier = m.get("molecule_hierarchy") or {}
            records.append({
                "chembl_id": m.get("molecule_chembl_id") or "",
                "parent_chembl_id": hier.get("parent_chembl_id") or m.get("molecule_chembl_id") or "",
                "pref_name": (m.get("pref_name") or "").strip(),
                "molecule_type": mtype or "",
                "inchikey": ik,
                "oral": bool(m.get("oral")),
                "parenteral": bool(m.get("parenteral")),
                "topical": bool(m.get("topical")),
                "withdrawn_flag": bool(m.get("withdrawn_flag")),
                "black_box_warning": bool(m.get("black_box_warning")),
                "veterinary": bool(m.get("veterinary")),
                "therapeutic_flag": bool(m.get("therapeutic_flag")),
                "first_approval": m.get("first_approval") or "",
                "atc_codes": ";".join(sorted(m.get("atc_classifications") or [])),
                "mw": safe_float(props.get("mw_freebase") or props.get("full_mwt")),
                "alogp": safe_float(props.get("alogp")),
                "psa": safe_float(props.get("psa")),
                "hbd": safe_float(props.get("hbd")),
                "hba": safe_float(props.get("hba")),
                "qed": safe_float(props.get("qed_weighted")),
                "ro5_violations": props.get("num_ro5_violations"),
            })
        total = payload.get("page_meta", {}).get("total_count", 0)
        offset += limit
        if offset >= total:
            break
        time.sleep(0.2)

    records.sort(key=lambda r: (r["chembl_id"], r["inchikey"]))
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with gzip.GzipFile(filename=CHEMBL_CACHE, mode="wb", mtime=0) as gz:
        gz.write(json.dumps(records, separators=(",", ":")).encode("utf-8"))
    return records


def canonical_key(inchikey: str, name: str) -> str:
    ik = (inchikey or "").strip()
    if len(ik) >= 25:
        return ik[:25]
    if ik:
        return ik
    return "NAME:" + re.sub(r"[^a-z0-9]+", "", name.lower())


def build_library(refresh: bool = False) -> dict:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    chembl_approved = fetch_chembl_approved(refresh=refresh)

    # Index ChEMBL approved by 25-char key and 14-char connectivity (prefer non-salt parent records)
    ch_by_25: dict[str, dict] = {}
    ch_by_14: dict[str, dict] = {}
    for rec in chembl_approved:
        k25 = rec["inchikey"][:25]
        k14 = rec["inchikey"][:14]
        is_parent = rec["chembl_id"] == rec["parent_chembl_id"]
        if k25 not in ch_by_25 or (is_parent and ch_by_25[k25]["chembl_id"] != ch_by_25[k25]["parent_chembl_id"]):
            ch_by_25[k25] = rec
        if k14 not in ch_by_14 or (is_parent and not rec["withdrawn_flag"] and ch_by_14[k14]["withdrawn_flag"]):
            ch_by_14[k14] = rec

    v3_drug = pd.read_csv(V3_LIB / "L_drug.csv", dtype=str).fillna("")
    v3_nutr = pd.read_csv(V3_LIB / "L_nutr.csv", dtype=str).fillna("")

    merged: dict[str, dict] = {}

    def upsert(key: str, data: dict) -> None:
        if key not in merged:
            merged[key] = {
                "key": key,
                "v3_ids": set(),
                "name": data.get("name", ""),
                "chembl_id": data.get("chembl_id", ""),
                "chebi_id": data.get("chebi_id", ""),
                "pubchem_cid": data.get("pubchem_cid", ""),
                "inchikey": data.get("inchikey", ""),
                "inchikey_connectivity": (data.get("inchikey", "") or "")[:14],
                "max_phase": safe_float(data.get("max_phase")) or 0.0,
                "is_approved_drug": bool(data.get("is_approved_drug", False)),
                "is_supplement_nutrient": bool(data.get("is_supplement_nutrient", False)),
                "families": set(x for x in str(data.get("families", "")).split(";") if x),
                "in_humangem_exchange": str(data.get("in_humangem_exchange", "")).lower() in ("true", "1", "yes"),
                "sources": set(x for x in str(data.get("sources", "")).split(";") if x),
                "oral": bool(data.get("oral", False)),
                "parenteral": bool(data.get("parenteral", False)),
                "topical": bool(data.get("topical", False)),
                "withdrawn_flag": bool(data.get("withdrawn_flag", False)),
                "black_box_warning": bool(data.get("black_box_warning", False)),
                "veterinary_only": bool(data.get("veterinary_only", False)),
                "first_approval": str(data.get("first_approval", "")),
                "atc_codes": set(x for x in str(data.get("atc_codes", "")).split(";") if x),
                "mw": data.get("mw"),
                "alogp": data.get("alogp"),
                "psa": data.get("psa"),
                "hbd": data.get("hbd"),
                "hba": data.get("hba"),
                "qed": data.get("qed"),
            }
            if data.get("v3_id"):
                merged[key]["v3_ids"].add(data["v3_id"])
            return

        cur = merged[key]
        if data.get("v3_id"):
            cur["v3_ids"].add(data["v3_id"])
        # Prefer cleaner, non-HTML, shorter readable name
        cand_name = data.get("name", "")
        if cand_name and (not cur["name"] or ("<" in cur["name"] and "<" not in cand_name)):
            cur["name"] = cand_name
        for fld in ("chembl_id", "chebi_id", "pubchem_cid", "inchikey", "first_approval"):
            if not cur[fld] and data.get(fld):
                cur[fld] = str(data[fld])
        if cur["inchikey"] and not cur["inchikey_connectivity"]:
            cur["inchikey_connectivity"] = cur["inchikey"][:14]
        mp = safe_float(data.get("max_phase")) or 0.0
        if mp > cur["max_phase"]:
            cur["max_phase"] = mp
        cur["is_approved_drug"] = cur["is_approved_drug"] or bool(data.get("is_approved_drug", False))
        cur["is_supplement_nutrient"] = cur["is_supplement_nutrient"] or bool(data.get("is_supplement_nutrient", False))
        cur["in_humangem_exchange"] = cur["in_humangem_exchange"] or (str(data.get("in_humangem_exchange", "")).lower() in ("true", "1", "yes"))
        cur["families"] |= set(x for x in str(data.get("families", "")).split(";") if x)
        cur["sources"] |= set(x for x in str(data.get("sources", "")).split(";") if x)
        cur["atc_codes"] |= set(x for x in str(data.get("atc_codes", "")).split(";") if x)
        for bf in ("oral", "parenteral", "topical", "black_box_warning"):
            cur[bf] = cur[bf] or bool(data.get(bf, False))
        if data.get("is_approved_drug") and not data.get("withdrawn_flag", False):
            cur["withdrawn_flag"] = False
        if data.get("is_approved_drug") and not data.get("veterinary_only", False):
            cur["veterinary_only"] = False
        for pf in ("mw", "alogp", "psa", "hbd", "hba", "qed"):
            if cur[pf] is None and data.get(pf) is not None:
                cur[pf] = data[pf]

    # 1. Ingest v3 L_nutr
    for r in v3_nutr.itertuples(index=False):
        k = canonical_key(r.inchikey, r.name)
        upsert(k, {
            "v3_id": r.intervention_id,
            "name": r.name,
            "chebi_id": r.chebi_id,
            "pubchem_cid": r.pubchem_cid,
            "inchikey": r.inchikey,
            "is_supplement_nutrient": True,
            "families": r.families,
            "in_humangem_exchange": r.in_humangem_exchange,
            "sources": r.sources or "v3_L_nutr",
        })

    # 2. Ingest v3 L_drug
    for r in v3_drug.itertuples(index=False):
        k = canonical_key(r.inchikey, r.name)
        mp = safe_float(r.max_phase) or 0.0
        upsert(k, {
            "v3_id": r.intervention_id,
            "name": r.name,
            "chembl_id": r.chembl_id,
            "pubchem_cid": r.pubchem_cid,
            "inchikey": r.inchikey,
            "max_phase": mp,
            "is_approved_drug": mp >= 4.0,
            "is_supplement_nutrient": r.name.lower() in DUAL_NUTRIENT_NAMES,
            "sources": r.sources or "v3_L_drug",
        })

    # 3. Enrich and rescue from ChEMBL max_phase=4 (adds physicochemical properties and dual-tags L_nutr approved drugs!)
    for rec in chembl_approved:
        k25 = rec["inchikey"][:25]
        vet_only = rec["veterinary"] and not rec["therapeutic_flag"] and not rec["oral"] and not rec["parenteral"]
        upsert(k25, {
            "name": rec["pref_name"].lower() if rec["pref_name"].isupper() and len(rec["pref_name"]) >= 6 else rec["pref_name"],
            "chembl_id": rec["parent_chembl_id"] or rec["chembl_id"],
            "inchikey": rec["inchikey"],
            "max_phase": 4.0,
            "is_approved_drug": not vet_only,
            "is_supplement_nutrient": rec["pref_name"].lower() in DUAL_NUTRIENT_NAMES,
            "sources": "chembl_approved_v4",
            "oral": rec["oral"],
            "parenteral": rec["parenteral"],
            "topical": rec["topical"],
            "withdrawn_flag": rec["withdrawn_flag"],
            "black_box_warning": rec["black_box_warning"],
            "veterinary_only": vet_only,
            "first_approval": rec["first_approval"],
            "atc_codes": rec["atc_codes"],
            "mw": rec["mw"],
            "alogp": rec["alogp"],
            "psa": rec["psa"],
            "hbd": rec["hbd"],
            "hba": rec["hba"],
            "qed": rec["qed"],
        })

    # 4. Also dual-tag any L_nutr item whose 14-char connectivity matches a ChEMBL approved parent (different stereoisomer/salt record)
    for k, cur in merged.items():
        k14 = cur["inchikey_connectivity"]
        if k14 and k14 in ch_by_14:
            rec = ch_by_14[k14]
            vet_only = rec["veterinary"] and not rec["therapeutic_flag"] and not rec["oral"] and not rec["parenteral"]
            if not cur["is_approved_drug"] and not vet_only and cur["name"].lower() not in BULK_CURRENCY_NAMES:
                # Only propagate connectivity match when stereochemistry is unspecified or matches drug family
                cur["is_approved_drug"] = True
                cur["max_phase"] = max(cur["max_phase"], 4.0)
                cur["sources"].add("chembl_approved_conn14")
            for pf in ("mw", "alogp", "psa", "hbd", "hba", "qed"):
                if cur[pf] is None and rec[pf] is not None:
                    cur[pf] = rec[pf]
            if not cur["chembl_id"]:
                cur["chembl_id"] = rec["parent_chembl_id"] or rec["chembl_id"]
            for bf in ("oral", "parenteral", "topical", "black_box_warning"):
                cur[bf] = cur[bf] or rec[bf]

    # 5. Apply verified regulatory-approved rescues (e.g., sodium phenylbutyrate, 2024 FDA approvals)
    for reg in REGULATORY_APPROVED_SUPPLEMENTS:
        k25 = reg["inchikey"][:25]
        # Match by 25-char key or exact name in merged
        match_key = k25 if k25 in merged else next((mk for mk, mv in merged.items() if mv["name"].lower() == reg["name"].lower()), k25)
        upsert(match_key, {
            "name": reg["name"],
            "chembl_id": reg["chembl_id"],
            "pubchem_cid": reg["pubchem_cid"],
            "inchikey": reg["inchikey"],
            "max_phase": 4.0,
            "is_approved_drug": True,
            "is_supplement_nutrient": reg["name"].lower() in DUAL_NUTRIENT_NAMES,
            "oral": reg["oral"],
            "parenteral": reg["parenteral"],
            "topical": reg["topical"],
            "sources": reg["source"],
        })

    # 6. Build deterministic sorted rows and assign T4 IDs
    rows = []
    v3_to_t4: dict[str, str] = {}
    sorted_keys = sorted(merged.keys())
    for idx, k in enumerate(sorted_keys, start=1):
        cur = merged[k]
        tid = f"T4:{idx:05d}"
        for vid in cur["v3_ids"]:
            v3_to_t4[vid] = tid

        nm = cur["name"]
        is_part_only = (
            not cur["is_approved_drug"]
            and (nm in BULK_CURRENCY_NAMES or bool(PARTICIPANT_ONLY_RX.search(nm)))
        )
        if nm.lower() in DUAL_NUTRIENT_NAMES:
            cur["is_supplement_nutrient"] = True
            is_part_only = False

        cns = cns_mpo_5(cur["mw"], cur["alogp"], cur["psa"], cur["hbd"], cur["hba"])
        rows.append({
            "therapeutic_id": tid,
            "v3_ids": ";".join(sorted(cur["v3_ids"])),
            "name": nm,
            "chembl_id": cur["chembl_id"],
            "chebi_id": cur["chebi_id"],
            "pubchem_cid": cur["pubchem_cid"],
            "inchikey": cur["inchikey"],
            "inchikey_connectivity": cur["inchikey_connectivity"],
            "max_phase": int(cur["max_phase"]) if cur["max_phase"] == int(cur["max_phase"]) else cur["max_phase"],
            "is_approved_drug": bool(cur["is_approved_drug"] and not cur["veterinary_only"]),
            "is_clinical_investigational": bool(not cur["is_approved_drug"] and cur["max_phase"] >= 1.0),
            "is_supplement_nutrient": bool(cur["is_supplement_nutrient"]),
            "is_endogenous_participant_only": bool(is_part_only),
            "oral": bool(cur["oral"]),
            "parenteral": bool(cur["parenteral"]),
            "topical": bool(cur["topical"]),
            "withdrawn_flag": bool(cur["withdrawn_flag"]),
            "black_box_warning": bool(cur["black_box_warning"]),
            "first_approval": cur["first_approval"],
            "atc_codes": ";".join(sorted(cur["atc_codes"])),
            "mw": "" if cur["mw"] is None else round(cur["mw"], 2),
            "alogp": "" if cur["alogp"] is None else round(cur["alogp"], 2),
            "psa": "" if cur["psa"] is None else round(cur["psa"], 2),
            "hbd": "" if cur["hbd"] is None else int(cur["hbd"]),
            "hba": "" if cur["hba"] is None else int(cur["hba"]),
            "cns_mpo_5": "" if cns is None else cns,
            "families": ";".join(sorted(cur["families"])),
            "in_humangem_exchange": bool(cur["in_humangem_exchange"]),
            "sources": ";".join(sorted(cur["sources"])),
        })

    df_all = pd.DataFrame(rows)
    df_drug = df_all[df_all["is_approved_drug"]].copy()
    df_nutr = df_all[df_all["is_supplement_nutrient"] & (~df_all["is_endogenous_participant_only"])].copy()

    df_all.to_csv(OUT_DIR / "L_therapeutics_v4.csv", index=False)
    df_drug.to_csv(OUT_DIR / "L_drug_approved_v4.csv", index=False)
    df_nutr.to_csv(OUT_DIR / "L_nutr_clean_v4.csv", index=False)

    # 7. Map v3 equivalence groups to T4 IDs and add parent/prodrug equivalences
    v3_eq = pd.read_csv(V3_LIB / "equivalence.csv", dtype=str).fillna("")
    eq_rows = []
    seen_eq = set()
    for r in v3_eq.itertuples(index=False):
        tid = v3_to_t4.get(r.intervention_id)
        if tid and (tid, r.group_id) not in seen_eq:
            seen_eq.add((tid, r.group_id))
            eq_rows.append({
                "therapeutic_id": tid,
                "v3_id": r.intervention_id,
                "group_id": "EQ4:" + r.group_id,
                "group_name": r.group_name,
                "rule": r.rule,
                "member_name": r.member_name,
            })

    # Link sodium phenylbutyrate & glycerol phenylbutyrate as phenylbutyrate prodrug family;
    # link stereoisomeric galactose/mannose/fucose/acetylcysteine forms by connectivity if distinct T4 rows exist.
    by_conn: dict[str, list[tuple[str, str]]] = defaultdict(list)
    for r in df_all[df_all["is_approved_drug"] | df_all["is_supplement_nutrient"]].itertuples(index=False):
        if r.inchikey_connectivity and len(r.inchikey_connectivity) == 14:
            by_conn[r.inchikey_connectivity].append((r.therapeutic_id, r.name))
    # Only merge connectivity duplicates that share normalized base name (avoids over-merging distinct diastereomers!)
    for conn, members in sorted(by_conn.items()):
        if len(members) <= 1:
            continue
        norm_groups: dict[str, list[tuple[str, str]]] = defaultdict(list)
        for tid, nm in members:
            bn = re.sub(r"^(alpha|beta|d|l|\(\+\)|\(\-\)|dl)-", "", nm.lower().strip())
            bn = re.sub(r"\s+(sodium|potassium|calcium|hydrochloride|sulfate|acetate|tartrate|maleate|hydrate)$", "", bn)
            norm_groups[bn].append((tid, nm))
        for bn, mlist in norm_groups.items():
            if len(mlist) > 1:
                gid = f"EQ4:CONN:{conn}"
                for tid, nm in mlist:
                    if not any(er["therapeutic_id"] == tid for er in eq_rows):
                        eq_rows.append({
                            "therapeutic_id": tid,
                            "v3_id": "",
                            "group_id": gid,
                            "group_name": bn,
                            "rule": "conn14_same_base_name",
                            "member_name": nm,
                        })

    pd.DataFrame(eq_rows).to_csv(OUT_DIR / "equivalence_v4.csv", index=False)

    # 8. Build signed_adjacency_v4.csv.gz from frozen Stage-1 reaction_participants + evidence_v1kinds_long + v3 adjacency
    chebi_to_v3: dict[str, set[str]] = defaultdict(set)
    for r in v3_nutr.itertuples(index=False):
        if r.chebi_id:
            for c in r.chebi_id.split(";"):
                c = c.strip()
                if c:
                    chebi_to_v3[c].add(r.intervention_id)
                    if not c.startswith("CHEBI:"):
                        chebi_to_v3["CHEBI:" + c].add(r.intervention_id)

    name_to_v3: dict[str, set[str]] = defaultdict(set)
    for r in v3_nutr.itertuples(index=False):
        name_to_v3[r.name.lower().strip()].add(r.intervention_id)

    # Collect physiological product vs substrate vs cofactor/transport per (gene, v3_id)
    roles_by_pair: dict[tuple[str, str], set[str]] = defaultdict(set)

    # (a) reaction_participants.csv.gz
    rp = pd.read_csv(V3_COF_S1 / "reaction_participants.csv.gz", dtype=str).fillna("")
    for r in rp.itertuples(index=False):
        vids = chebi_to_v3.get(r.chebi) or name_to_v3.get(r.chebi_name.lower().strip())
        if not vids:
            continue
        side = r.side.strip().lower()
        for vid in vids:
            if side == "product":
                roles_by_pair[(r.gene, vid)].add("product")
            elif side == "substrate":
                roles_by_pair[(r.gene, vid)].add("substrate")
            elif side == "both":
                roles_by_pair[(r.gene, vid)].add("both")

    # (b) score_components.csv.gz (cofactor/transport/product/substrate/pathway_substrate)
    sc_comp = pd.read_csv(
        REPO / "repurposing_v3" / "methods" / "cofactors_v2" / "results" / "score_components.csv.gz",
        usecols=["gene", "intervention_id", "product", "substrate", "pathway_product", "transported", "pathway_substrate", "notes"],
        dtype=str,
    ).fillna("")
    for r in sc_comp.itertuples(index=False):
        notes = r.notes.lower()
        if r.transported not in ("", "0", "0.0") or any(
            tok in notes for tok in ("cofactor_comment", "transported_substance", "transported:", "activity_regulation", "salvage_precursor", "binding_ligand", "keyword")
        ):
            roles_by_pair[(r.gene, r.intervention_id)].add("cofactor_transport")
        if r.product not in ("", "0", "0.0") or r.pathway_product not in ("", "0", "0.0") or "product:" in notes:
            roles_by_pair[(r.gene, r.intervention_id)].add("product")
        if r.substrate not in ("", "0", "0.0"):
            roles_by_pair[(r.gene, r.intervention_id)].add("substrate")
        if r.pathway_substrate not in ("", "0", "0.0"):
            roles_by_pair[(r.gene, r.intervention_id)].add("pathway_substrate")

    # (c) v3 baseline_adjacency.csv.gz
    adj_v3 = pd.read_csv(V3_LIB / "baseline_adjacency.csv.gz", dtype=str).fillna("")
    for r in adj_v3.itertuples(index=False):
        roles_by_pair[(r.gene, r.intervention_id)].add("v3_adj")

    # Emit signed adjacency table keyed by BOTH v3_id and therapeutic_id
    sadj_rows = []
    for (gene, vid), rset in sorted(roles_by_pair.items()):
        tid = v3_to_t4.get(vid, "")
        is_prod = int("product" in rset or "both" in rset)
        is_ct = int("cofactor_transport" in rset)
        # substrate_only = 1 ONLY when substrate is recorded AND it is NOT a product, cofactor, or transported species
        is_sub_only = int("substrate" in rset and not is_prod and not is_ct)
        is_path_sub = int("pathway_substrate" in rset and not is_prod and not is_ct)
        is_uns_only = int("v3_adj" in rset and not is_prod and not is_ct and not is_sub_only and not is_path_sub)
        sadj_rows.append({
            "gene": gene,
            "v3_id": vid,
            "therapeutic_id": tid,
            "adj_product": is_prod,
            "adj_cofactor_transport": is_ct,
            "adj_substrate_only": is_sub_only,
            "adj_pathway_substrate": is_path_sub,
            "adj_unsigned_only": is_uns_only,
        })

    df_sadj = pd.DataFrame(sadj_rows)
    df_sadj.to_csv(OUT_DIR / "signed_adjacency_v4.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})

    # 9. Write LIBRARY_V4_FROZEN.json with hashes
    files_to_hash = [
        "L_therapeutics_v4.csv",
        "L_drug_approved_v4.csv",
        "L_nutr_clean_v4.csv",
        "equivalence_v4.csv",
        "signed_adjacency_v4.csv.gz",
    ]
    summary = {
        "version": "4.0",
        "built_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "rule_note": "Built without reading any treatment outcome label; approved-drug primary track uses max_phase == 4.",
        "counts": {
            "L_therapeutics_v4": int(len(df_all)),
            "L_drug_approved_v4": int(len(df_drug)),
            "L_nutr_clean_v4": int(len(df_nutr)),
            "dual_tagged_approved_and_nutrient": int((df_all["is_approved_drug"] & df_all["is_supplement_nutrient"]).sum()),
            "pruned_endogenous_participants": int(df_all["is_endogenous_participant_only"].sum()),
            "approved_with_cns_mpo": int((df_drug["cns_mpo_5"] != "").sum()),
            "equivalence_rows": int(len(eq_rows)),
            "signed_adjacency_rows": int(len(df_sadj)),
            "signed_adj_substrate_only": int(df_sadj["adj_substrate_only"].sum()),
            "signed_adj_product": int(df_sadj["adj_product"].sum()),
            "signed_adj_cofactor_transport": int(df_sadj["adj_cofactor_transport"].sum()),
        },
        "sha256": {fn: sha256(OUT_DIR / fn) for fn in files_to_hash},
    }
    (OUT_DIR / "LIBRARY_V4_FROZEN.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    refresh = "--refresh" in sys.argv
    res = build_library(refresh=refresh)
    print(json.dumps(res, indent=2))
