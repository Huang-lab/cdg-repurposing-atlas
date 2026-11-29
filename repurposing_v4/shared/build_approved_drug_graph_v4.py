#!/usr/bin/env python3
"""Build gene_universe_v4, the global reviewed human UniProt genetic-mechanism index,
the approved-drug human targetome (ChEMBL mechanisms + quantitative <= 3.16 uM bioactivities
for L_drug_approved_v4), and conflict-resolved directed signed OmniPath.

Strictly uses NO treatment outcome labels and NEVER reads any truth_v4 split file.
All outputs are cached compactly under repurposing_v4/shared/library_v4/ (< 5 MB each).
"""
from __future__ import annotations

import datetime as dt
import gzip
import hashlib
import io
import json
import re
import sys
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[2]
V3_LIB = REPO / "repurposing_v3" / "shared" / "library_v2"
V4_LIB = REPO / "repurposing_v4" / "shared" / "library_v4"

HEADERS = {"User-Agent": "cdg-repurposing-v4-research/1.0"}

# Strictly genetic disease mechanism patterns (zero drug/treatment terms!).
# Note: dominant-negative is a loss-of-function (LoF) mechanism, NOT GoF!
GOF_PAT = re.compile(
    r"gain[- ]of[- ]function|constitutive\w* activ\w*|overactiv\w*|amyloid(osis)?|"
    r"activating mutation|somatic activating|increase[sd]? \w* activit|increase[sd]? transcriptional|"
    r"increase[sd]? transactivation|increase[sd]? kinase|increase[sd]? channel|increase[sd]? current|"
    r"malignant hyperthermia|autoinflammatory|pro-inflammatory|autoactivat|overgrowth",
    re.I,
)
LOF_PAT = re.compile(
    r"loss[- ]of[- ]function|dominant[- ]negative|deficienc\w*|inactivat\w*|haploinsufficien\w*|"
    r"autosomal recessive|(?:abolish\w*|reduce[sd]?|decrease[sd]?|diminish\w*|impair\w*|loss of)\s+"
    r"(?:[\w-]+\s+){0,3}(?:activit|current|conductance|channel|function|trafficking|expression|abundance|transport|stability|folding)",
    re.I,
)


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def get_json(url: str, params: dict | None = None, retries: int = 3) -> dict:
    for attempt in range(retries):
        try:
            r = requests.get(url, params=params, headers=HEADERS, timeout=45)
            r.raise_for_status()
            return r.json()
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(1.0 * (attempt + 1))
    return {}


def classify_uniprot_direction(dis_txt: str, var_txt: str) -> str:
    """Classify genetic disease mechanism direction strictly from UniProt cc_disease + ft_variant."""
    full_txt = (dis_txt or "") + " " + (var_txt or "")
    n_gof = len(GOF_PAT.findall(full_txt))
    n_lof = len(LOF_PAT.findall(full_txt))
    dis_l = (dis_txt or "").lower()
    is_ad = "autosomal dominant" in dis_l
    is_ar = "autosomal recessive" in dis_l

    if n_gof > 0 and n_lof == 0:
        return "GoF"
    if n_gof > 0 and n_lof > 0:
        if n_gof >= 2 and n_gof >= 0.05 * n_lof:
            return "mixed"
        if n_lof >= 2 and n_lof >= 0.05 * n_gof:
            return "LoF"
        return "mixed"
    if n_lof > 0:
        return "LoF"
    if is_ad and not is_ar:
        return "mixed"
    return "LoF"


def fetch_uniprot_human_reviewed(refresh: bool = False) -> pd.DataFrame:
    """Fetch the complete reviewed human UniProtKB proteome (~20,400 entries) in a single bulk
    stream so 100% of universe genes are annotated uniformly with zero truth-split coupling.
    """
    out_p = V4_LIB / "uniprot_human_reviewed.csv.gz"
    if out_p.exists() and not refresh:
        return pd.read_csv(out_p, dtype=str).fillna("")

    r = requests.get(
        "https://rest.uniprot.org/uniprotkb/stream",
        params={
            "query": "organism_id:9606 AND reviewed:true",
            "format": "tsv",
            "fields": "accession,gene_primary,gene_synonym,xref_ensembl,cc_disease,ft_variant",
            "compressed": "true",
        },
        headers=HEADERS,
        timeout=90,
    )
    r.raise_for_status()
    raw = gzip.decompress(r.content).decode("utf-8", errors="replace")
    df_raw = pd.read_csv(io.StringIO(raw), sep="\t", dtype=str).fillna("")

    rows = []
    ensg_rx = re.compile(r"ENSG\d{11}")
    for rec in df_raw.itertuples(index=False):
        acc = str(rec[0]).strip()
        g_prim = str(rec[1]).strip()
        g_syns = " ".join(str(rec[2]).split())
        ens_raw = str(rec[3])
        dis_txt = str(rec[4])
        var_txt = str(rec[5])
        ens_ids = ";".join(sorted(set(ensg_rx.findall(ens_raw))))
        has_disease = "yes" if dis_txt.strip() else "no"
        gdir = classify_uniprot_direction(dis_txt, var_txt) if (dis_txt.strip() or var_txt.strip()) else "LoF"
        if acc:
            rows.append({
                "uniprot_acc": acc,
                "gene_primary": g_prim,
                "gene_synonyms": g_syns,
                "ensembl_gene_ids": ens_ids,
                "has_uniprot_disease": has_disease,
                "genetic_direction": gdir,
            })

    df = pd.DataFrame(rows).sort_values(["gene_primary", "uniprot_acc"]).reset_index(drop=True)
    df.to_csv(out_p, index=False, compression={"method": "gzip", "mtime": 0})
    return df


def fetch_omnipath_directed(refresh: bool = False) -> pd.DataFrame:
    out_p = V4_LIB / "omnipath_directed_human.csv.gz"
    if out_p.exists() and not refresh:
        return pd.read_csv(out_p, dtype=str).fillna("")

    url = "https://omnipathdb.org/interactions"
    params = {
        "datasets": "omnipath,pathwayextra",
        "organisms": "9606",
        "genesymbols": "1",
        "fields": "sources,references,curation_effort",
    }
    r = requests.get(url, params=params, headers=HEADERS, timeout=60)
    r.raise_for_status()
    lines = r.text.splitlines()
    header = lines[0].split("\t")
    idx = {c: i for i, c in enumerate(header)}
    rows = []
    for ln in lines[1:]:
        parts = ln.split("\t")
        if len(parts) < len(header):
            continue
        is_dir = parts[idx["is_directed"]] == "True"
        is_stim = parts[idx["consensus_stimulation"]] == "True" or parts[idx["is_stimulation"]] == "True"
        is_inh = parts[idx["consensus_inhibition"]] == "True" or parts[idx["is_inhibition"]] == "True"
        if not is_dir or (is_stim == is_inh):
            continue
        sign = 1 if is_stim else -1
        srcs = parts[idx["sources"]]
        refs = parts[idx["references"]] if "references" in idx else ""
        ce = int(parts[idx["curation_effort"]]) if parts[idx["curation_effort"]].isdigit() else 1
        src_sym = parts[idx["source_genesymbol"]].strip()
        tgt_sym = parts[idx["target_genesymbol"]].strip()
        if not src_sym or not tgt_sym or src_sym == tgt_sym:
            continue
        src_list = src_sym.split("_") if ("_" in src_sym and len(src_sym.split("_")) <= 4) else ([src_sym] if "_" not in src_sym else [])
        tgt_list = tgt_sym.split("_") if ("_" in tgt_sym and len(tgt_sym.split("_")) <= 4) else ([tgt_sym] if "_" not in tgt_sym else [])
        n_refs = len([x for x in refs.split(";") if x]) if refs else 0
        is_signor = "SIGNOR" in srcs or "KEGG" in srcs or "Reactome" in srcs or "PhosphoSite" in srcs
        for s_g in src_list:
            for t_g in tgt_list:
                if s_g != t_g:
                    rows.append({
                        "source_gene": s_g,
                        "target_gene": t_g,
                        "sign": sign,
                        "is_curated_core": int(is_signor),
                        "curation_effort": ce,
                        "n_refs": n_refs,
                        "sources": srcs[:120],
                    })

    df = pd.DataFrame(rows)
    df = df.sort_values(["curation_effort", "n_refs", "is_curated_core"], ascending=False).drop_duplicates(["source_gene", "target_gene", "sign"])

    # Resolve conflicting dual-sign (source_gene, target_gene) edges: keep strict majority curation_effort, drop exact ties
    resolved = []
    for (_sg, _tg), grp in df.groupby(["source_gene", "target_gene"], sort=False):
        if len(grp) == 1:
            resolved.append(grp.iloc[0])
        else:
            grp_s = grp.sort_values(["curation_effort", "n_refs"], ascending=False)
            top, runner = grp_s.iloc[0], grp_s.iloc[1]
            if int(top["curation_effort"]) > int(runner["curation_effort"]):
                resolved.append(top)
    df = pd.DataFrame(resolved).sort_values(["source_gene", "target_gene", "sign"]).reset_index(drop=True)
    df.to_csv(out_p, index=False, compression={"method": "gzip", "mtime": 0})
    return df


def fetch_human_chembl_targets(refresh: bool = False) -> pd.DataFrame:
    """Fetch mapping of ChEMBL human targets (SINGLE PROTEIN, PROTEIN COMPLEX, PROTEIN FAMILY) to HGNC symbols."""
    out_p = V4_LIB / "chembl_human_targets.csv.gz"
    if out_p.exists() and not refresh:
        return pd.read_csv(out_p, dtype=str).fillna("")

    rows = []
    base = "https://www.ebi.ac.uk/chembl/api/data/target.json"
    for ttype in ("SINGLE PROTEIN", "PROTEIN COMPLEX", "PROTEIN COMPLEX GROUP", "PROTEIN FAMILY"):
        offset = 0
        limit = 1000
        while True:
            payload = get_json(base, {"organism": "Homo sapiens", "target_type": ttype, "limit": limit, "offset": offset})
            tgts = payload.get("targets", [])
            if not tgts:
                break
            for t in tgts:
                tid = t.get("target_chembl_id") or ""
                pref = t.get("pref_name") or ""
                comps = t.get("target_components") or []
                for comp in comps:
                    acc = comp.get("accession") or ""
                    syns = comp.get("target_component_synonyms") or []
                    gsym = ""
                    for sy in syns:
                        if sy.get("syn_type") == "GENE_SYMBOL":
                            gsym = (sy.get("component_synonym") or "").strip()
                            break
                    if gsym:
                        rows.append({
                            "target_chembl_id": tid,
                            "target_type": ttype,
                            "target_pref_name": pref,
                            "uniprot_acc": acc,
                            "gene": gsym,
                            "n_components": len(comps),
                        })
            total = payload.get("page_meta", {}).get("total_count", 0)
            offset += limit
            if offset >= total:
                break
            time.sleep(0.1)
    df = pd.DataFrame(rows).drop_duplicates(["target_chembl_id", "gene"]).sort_values(["target_chembl_id", "gene"]).reset_index(drop=True)
    df.to_csv(out_p, index=False, compression={"method": "gzip", "mtime": 0})
    return df


def fetch_chembl_mechanisms(df_drug: pd.DataFrame, df_tgts: pd.DataFrame, refresh: bool = False) -> pd.DataFrame:
    out_p = V4_LIB / "chembl_approved_mechanisms.csv.gz"
    if out_p.exists() and not refresh:
        return pd.read_csv(out_p, dtype=str).fillna("")

    # Build 1-to-many lookup from ChEMBL ID (parent AND salt child IDs) to ALL matching therapeutic_ids
    chembl_to_t4s: dict[str, set[str]] = defaultdict(set)
    for r in df_drug.itertuples(index=False):
        if r.chembl_id:
            chembl_to_t4s[r.chembl_id].add(r.therapeutic_id)
    cache_p = V4_LIB / "chembl_approved_cache.json.gz"
    if cache_p.exists():
        with gzip.open(cache_p, "rt", encoding="utf-8") as f:
            c_recs = json.load(f)
        for rec in c_recs:
            p_id = rec.get("parent_chembl_id") or ""
            c_id = rec.get("chembl_id") or ""
            if p_id in chembl_to_t4s and c_id:
                chembl_to_t4s[c_id] |= chembl_to_t4s[p_id]

    tgt_to_genes: dict[str, list[dict]] = defaultdict(list)
    for r in df_tgts.itertuples(index=False):
        tgt_to_genes[r.target_chembl_id].append({
            "gene": r.gene,
            "target_type": r.target_type,
            "n_components": int(r.n_components),
        })

    base = "https://www.ebi.ac.uk/chembl/api/data/mechanism.json"
    offset = 0
    limit = 1000
    rows = []
    while True:
        payload = get_json(base, {"limit": limit, "offset": offset})
        mechs = payload.get("mechanisms", [])
        if not mechs:
            break
        for m in mechs:
            pmid = m.get("parent_molecule_chembl_id") or ""
            mid = m.get("molecule_chembl_id") or ""
            mcid = pmid or mid
            t4s = chembl_to_t4s.get(pmid, set()) | chembl_to_t4s.get(mid, set())
            if not t4s:
                continue
            tcid = m.get("target_chembl_id") or ""
            tinfos = tgt_to_genes.get(tcid)
            if not tinfos:
                continue
            atype = (m.get("action_type") or "OTHER").strip().upper()
            moa = (m.get("mechanism_of_action") or "").strip()
            direct = int(m.get("direct_interaction") or 0)
            for t4 in sorted(t4s):
                for ti in tinfos:
                    rows.append({
                        "therapeutic_id": t4,
                        "molecule_chembl_id": mcid,
                        "gene": ti["gene"],
                        "target_chembl_id": tcid,
                        "target_type": ti["target_type"],
                        "n_components": ti["n_components"],
                        "action_type": atype,
                        "direct_interaction": direct,
                        "mechanism_of_action": moa[:160],
                    })
        total = payload.get("page_meta", {}).get("total_count", 0)
        offset += limit
        if offset >= total:
            break
        time.sleep(0.1)

    df = pd.DataFrame(rows)
    # Deterministic sort before deduplication: prefer direct interaction, smallest n_components, lexical target ID
    df = df.sort_values(
        ["direct_interaction", "n_components", "target_chembl_id"],
        ascending=[False, True, True],
    ).drop_duplicates(["therapeutic_id", "gene", "action_type", "target_type"])
    df = df.sort_values(["gene", "therapeutic_id", "target_type", "action_type"]).reset_index(drop=True)
    df.to_csv(out_p, index=False, compression={"method": "gzip", "mtime": 0})
    return df


BIOACT_COLS = [
    "therapeutic_id",
    "molecule_chembl_id",
    "gene",
    "median_pchembl",
    "max_pchembl",
    "n_assays",
    "standard_types",
    "action_types",
    "drug_n_targets_ge55",
]


def expand_bioactivities_to_all_salts(df_act: pd.DataFrame, df_drug: pd.DataFrame) -> pd.DataFrame:
    """Propagate cached bioactivity rows across all therapeutic_ids sharing the same parent chembl_id."""
    if df_act.empty:
        return pd.DataFrame(columns=BIOACT_COLS)
    t4_to_cid = dict(zip(df_drug["therapeutic_id"], df_drug["chembl_id"]))
    cid_to_t4s: dict[str, list[str]] = defaultdict(list)
    for r in df_drug.itertuples(index=False):
        if r.chembl_id:
            cid_to_t4s[r.chembl_id].append(r.therapeutic_id)
    out_rows = []
    for r in df_act.itertuples(index=False):
        base_d = r._asdict()
        cid = base_d.get("molecule_chembl_id") or t4_to_cid.get(r.therapeutic_id, "")
        targets = cid_to_t4s.get(cid, [r.therapeutic_id]) if cid else [r.therapeutic_id]
        base_d["molecule_chembl_id"] = cid
        for t4 in targets:
            d = dict(base_d)
            d["therapeutic_id"] = t4
            out_rows.append({c: d.get(c, "") for c in BIOACT_COLS})
    df_out = pd.DataFrame(out_rows, columns=BIOACT_COLS)
    df_out["_n"] = pd.to_numeric(df_out["n_assays"], errors="coerce").fillna(0)
    df_out["_p"] = pd.to_numeric(df_out["median_pchembl"], errors="coerce").fillna(0.0)
    df_out = (
        df_out.sort_values(["_n", "_p"], ascending=[False, False])
        .drop_duplicates(["therapeutic_id", "gene"])
        .drop(columns=["_n", "_p"])
        .sort_values(["therapeutic_id", "gene"])
        .reset_index(drop=True)
    )
    return df_out


def fetch_chembl_approved_bioactivities(df_drug: pd.DataFrame, df_tgts: pd.DataFrame, refresh: bool = False) -> pd.DataFrame:
    """Fetch direct human single-protein binding bioactivities (pChEMBL >= 5.5, <= 3.16 uM)
    for all approved drugs in L_drug_approved_v4 across the entire human proteome.
    Queries parent_molecule_chembl_id__in (capturing salt assays too) with server-side standard_type filtering.
    """
    out_p = V4_LIB / "chembl_approved_bioactivities.csv.gz"
    if out_p.exists() and not refresh:
        df_existing = pd.read_csv(out_p, dtype=str).fillna("")
        if list(df_existing.columns) != BIOACT_COLS:
            df_existing = expand_bioactivities_to_all_salts(df_existing, df_drug)
            df_existing.to_csv(out_p, index=False, compression={"method": "gzip", "mtime": 0})
        return df_existing

    sp_tgts = df_tgts[df_tgts["target_type"] == "SINGLE PROTEIN"]
    tgt_to_gene = dict(zip(sp_tgts["target_chembl_id"], sp_tgts["gene"]))

    chembl_to_t4s: dict[str, set[str]] = defaultdict(set)
    for r in df_drug.itertuples(index=False):
        if r.chembl_id:
            chembl_to_t4s[r.chembl_id].add(r.therapeutic_id)
    cids = sorted(chembl_to_t4s.keys())

    base = "https://www.ebi.ac.uk/chembl/api/data/activity.json"
    valid_types = ("IC50", "Ki", "Kd", "EC50", "AC50", "Potency")

    def fetch_batch(batch: list[str]) -> list[tuple[str, str, float, str, str]]:
        hits: list[tuple[str, str, float, str, str]] = []
        offset = 0
        limit = 1000
        while True:
            payload = get_json(
                base,
                {
                    "parent_molecule_chembl_id__in": ",".join(batch),
                    "pchembl_value__gte": "5.5",
                    "assay_type": "B",
                    "standard_type__in": ",".join(valid_types),
                    "target_organism": "Homo sapiens",
                    "limit": limit,
                    "offset": offset,
                },
            )
            acts = payload.get("activities", [])
            if not acts:
                break
            for a in acts:
                if a.get("data_validity_comment"):
                    continue
                tcid = a.get("target_chembl_id") or ""
                gene = tgt_to_gene.get(tcid)
                if not gene:
                    continue
                pmid = a.get("parent_molecule_chembl_id") or ""
                mid = a.get("molecule_chembl_id") or ""
                mcid = pmid if pmid in chembl_to_t4s else (mid if mid in chembl_to_t4s else "")
                if not mcid:
                    continue
                try:
                    pv = float(a["pchembl_value"])
                except (ValueError, TypeError, KeyError):
                    continue
                stype = a.get("standard_type") or ""
                atype = (a.get("action_type") or {}).get("action_type", "") if isinstance(a.get("action_type"), dict) else ""
                hits.append((mcid, gene, pv, stype, atype))
            total = payload.get("page_meta", {}).get("total_count", 0)
            offset += limit
            if offset >= total:
                break
        return hits

    batches = [cids[i : i + 15] for i in range(0, len(cids), 15)]
    agg_vals: dict[tuple[str, str], list[float]] = defaultdict(list)
    agg_types: dict[tuple[str, str], set[str]] = defaultdict(set)
    agg_actions: dict[tuple[str, str], set[str]] = defaultdict(set)

    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = [ex.submit(fetch_batch, b) for b in batches]
        for fut in as_completed(futs):
            for mcid, gene, pv, stype, atype in fut.result():
                agg_vals[(mcid, gene)].append(pv)
                agg_types[(mcid, gene)].add(stype)
                if atype:
                    agg_actions[(mcid, gene)].add(atype)

    targets_per_cid: dict[str, int] = defaultdict(int)
    for mcid, _gene in agg_vals:
        targets_per_cid[mcid] += 1

    rows = []
    for (mcid, gene), pvs in sorted(agg_vals.items()):
        med_p = round(float(np.median(pvs)), 3)
        max_p = round(float(np.max(pvs)), 3)
        st_s = ";".join(sorted(agg_types[(mcid, gene)]))
        at_s = ";".join(sorted(agg_actions[(mcid, gene)]))
        nt = targets_per_cid[mcid]
        for t4 in sorted(chembl_to_t4s[mcid]):
            rows.append({
                "therapeutic_id": t4,
                "molecule_chembl_id": mcid,
                "gene": gene,
                "median_pchembl": med_p,
                "max_pchembl": max_p,
                "n_assays": len(pvs),
                "standard_types": st_s,
                "action_types": at_s,
                "drug_n_targets_ge55": nt,
            })

    df = pd.DataFrame(rows, columns=BIOACT_COLS).sort_values(["therapeutic_id", "gene"]).reset_index(drop=True)
    df.to_csv(out_p, index=False, compression={"method": "gzip", "mtime": 0})
    return df


def build_universe_and_graph(
    refresh: bool = False,
    refresh_mech: bool = False,
    refresh_uniprot: bool = False,
    refresh_omnipath: bool = False,
) -> dict:
    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str).fillna("")
    df_up = fetch_uniprot_human_reviewed(refresh=refresh or refresh_uniprot)
    df_op = fetch_omnipath_directed(refresh=refresh or refresh_omnipath)
    df_tgts = fetch_human_chembl_targets(refresh=refresh)
    df_mech = fetch_chembl_mechanisms(df_drug, df_tgts, refresh=refresh or refresh_mech)
    df_act = fetch_chembl_approved_bioactivities(df_drug, df_tgts, refresh=refresh)

    # Index reviewed human UniProt strictly matching primary symbol first, NEVER letting a synonym overwrite primary!
    up_primary: dict[str, tuple[str, str]] = {}
    up_synonym: dict[str, tuple[str, str]] = {}
    for r in df_up.itertuples(index=False):
        if r.gene_primary and r.gene_primary not in up_primary:
            up_primary[r.gene_primary] = (r.uniprot_acc, r.genetic_direction)
        for sy in (r.gene_synonyms or "").split():
            sy = sy.strip()
            if sy and sy not in up_synonym:
                up_synonym[sy] = (r.uniprot_acc, r.genetic_direction)

    # Build unbiased gene_universe_v4.csv purely from public biology (ZERO truth_v4 input!):
    # Union of v3 universe + reviewed human UniProt primary symbols + ChEMBL human drug targets/bioactivities + OmniPath
    gu_v3 = pd.read_csv(V3_LIB / "gene_universe.csv", dtype=str).fillna("")
    v3_map = {r.hgnc_symbol: r._asdict() for r in gu_v3.itertuples(index=False)}
    cdg198 = {g for g, r in v3_map.items() if r["in_cdg198"] == "yes"}

    mech_genes = set(df_mech["gene"])
    act_genes = set(df_act["gene"])
    op_genes = set(df_op["source_gene"]) | set(df_op["target_gene"])
    up_genes = set(up_primary.keys())
    all_genes = sorted(set(v3_map.keys()) | up_genes | mech_genes | act_genes | op_genes)
    all_genes = [g for g in all_genes if re.fullmatch(r"[A-Z][A-Z0-9-]{0,23}", g)]

    tgt_acc = dict(zip(df_tgts["gene"], df_tgts["uniprot_acc"]))
    rows = []
    for g in all_genes:
        # Strict priority: UniProt primary symbol -> v3 accession -> UniProt synonym (only if not primary elsewhere) -> ChEMBL target
        up_hit = up_primary.get(g) or (up_synonym.get(g) if g not in up_primary else None)
        if g in cdg198:
            r = v3_map[g]
            rows.append({
                "hgnc_symbol": g,
                "uniprot_acc": r["uniprot_acc"] or (up_hit[0] if up_hit else ""),
                "in_cdg198": "yes",
                "in_v3_universe": "yes",
                "in_chembl_mech": "yes" if g in mech_genes else "no",
                "in_omnipath": "yes" if g in op_genes else "no",
                "default_direction": r["default_direction"],
            })
        elif g in v3_map:
            r = v3_map[g]
            u_acc = r["uniprot_acc"] or (up_hit[0] if up_hit else tgt_acc.get(g, ""))
            # Uniformly upgrade placeholder v3 LoF direction using unbiased bulk UniProt genetic mechanism
            u_dir = up_hit[1] if up_hit else r["default_direction"]
            final_dir = u_dir if (up_hit and u_dir in ("GoF", "mixed")) else r["default_direction"]
            rows.append({
                "hgnc_symbol": g,
                "uniprot_acc": u_acc,
                "in_cdg198": "no",
                "in_v3_universe": "yes",
                "in_chembl_mech": "yes" if g in mech_genes else "no",
                "in_omnipath": "yes" if g in op_genes else "no",
                "default_direction": final_dir,
            })
        else:
            acc = (up_hit[0] if up_hit else "") or tgt_acc.get(g, "")
            d = up_hit[1] if up_hit else "LoF"
            rows.append({
                "hgnc_symbol": g,
                "uniprot_acc": acc,
                "in_cdg198": "no",
                "in_v3_universe": "no",
                "in_chembl_mech": "yes" if g in mech_genes else "no",
                "in_omnipath": "yes" if g in op_genes else "no",
                "default_direction": d,
            })

    df_gu = pd.DataFrame(rows)
    df_gu.to_csv(V4_LIB / "gene_universe_v4.csv", index=False)

    cdg_mech = df_mech[df_mech["gene"].isin(cdg198)]
    cdg_act = df_act[df_act["gene"].isin(cdg198)]

    files = [
        "uniprot_human_reviewed.csv.gz",
        "gene_universe_v4.csv",
        "omnipath_directed_human.csv.gz",
        "chembl_human_targets.csv.gz",
        "chembl_approved_mechanisms.csv.gz",
        "chembl_approved_bioactivities.csv.gz",
    ]
    summary = {
        "built_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "counts": {
            "uniprot_human_reviewed": int(len(df_up)),
            "gene_universe_v4": int(len(df_gu)),
            "gene_universe_v4_with_uniprot": int((df_gu["uniprot_acc"] != "").sum()),
            "omnipath_directed_edges": int(len(df_op)),
            "chembl_human_target_rows": int(len(df_tgts)),
            "approved_mechanism_rows": int(len(df_mech)),
            "approved_mechanism_unique_tids": int(df_mech["therapeutic_id"].nunique()),
            "approved_mechanism_genes": int(df_mech["gene"].nunique()),
            "approved_bioactivity_rows_p55": int(len(df_act)),
            "approved_bioactivity_unique_tids": int(df_act["therapeutic_id"].nunique()),
            "approved_bioactivity_genes_p55": int(df_act["gene"].nunique()),
            "cdg198_with_approved_mechanism": int(cdg_mech["gene"].nunique()),
            "cdg198_with_approved_bioactivity_p55": int(cdg_act["gene"].nunique()),
        },
        "sha256": {fn: sha256(V4_LIB / fn) for fn in files},
    }
    (V4_LIB / "DRUG_GRAPH_V4_FROZEN.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    refresh = "--refresh" in sys.argv
    refresh_mech = "--refresh-mech" in sys.argv
    refresh_uniprot = "--refresh-uniprot" in sys.argv
    refresh_omnipath = "--refresh-omnipath" in sys.argv
    res = build_universe_and_graph(
        refresh=refresh,
        refresh_mech=refresh_mech,
        refresh_uniprot=refresh_uniprot,
        refresh_omnipath=refresh_omnipath,
    )
    print(json.dumps(res, indent=2))
