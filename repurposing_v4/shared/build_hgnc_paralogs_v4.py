#!/usr/bin/env python3
"""Fetch and cache the uniform genome-wide HGNC gene-group and paralog map for repurposing_v4.

Covers ALL 20,012 genes in gene_universe_v4.csv uniformly (ZERO v3_universe bias, ZERO truth_v4
coupling). Excludes heteromeric protein complex co-subunits (via EBI ComplexPortal 9606) and
domain-only / multi-subunit complex groups so only genuine sequence/family paralogs remain.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import io
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[2]
V4_LIB = REPO / "repurposing_v4" / "shared" / "library_v4"
HEADERS = {"User-Agent": "cdg-repurposing-v4-research/1.0"}

NON_PARALOG_GROUP_RX = re.compile(
    r"(domain containing|\bcomplex\b|\btranslocon\b|\btethering\b|\bcoatomer\b|\bproteasome\b|"
    r"\bribosom\w*\b|\bchaperonin\b|\bspliceosom\w*\b|\bmediator\b|\bintegrator\b|\bexosome\b|"
    r"\bescrts?\b|\bvacuolar\b|\bv-atpase\b|\bbiosynthesis\b|\bpathway\b|\bsynthesis\b|"
    r"\bprocessing\b|\bhistocompatibility\b|\bimmunoglobulin\b|\bolfactory\b|\bzinc fingers?\b|"
    r"\bHAD Asp-based\b)",
    re.I,
)
REGULATORY_OR_NONCAT_RX = re.compile(r"\b(regulatory subunit|non-catalytic|inhibitory|modulator subunit)\b", re.I)


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def hgnc_isoform_root(sym: str) -> str:
    """Extract strict HGNC paralog root WITHOUT ever splitting a multi-digit number:
    - SEC23A / SEC23B -> SEC23
    - STT3A / STT3B -> STT3
    - ALG10 / ALG10B -> ALG10
    - B4GALT1 / B4GALT2 -> B4GALT
    - SLC35A1 / SLC35A2 -> SLC35A
    - CA5A / CA5B -> CA5
    - ALG11 vs ALG12 -> ALG (but excluded unless sharing a specific non-domain HGNC group!)
    """
    m_ab = re.match(r"^([A-Z][A-Z0-9]*\d)[A-Z]$", sym)
    if m_ab:
        return m_ab.group(1)
    m_num = re.match(r"^([A-Z][A-Z0-9]*?[A-Z])\d+$", sym)
    if m_num and len(m_num.group(1)) >= 3:
        return m_num.group(1)
    m_let = re.match(r"^([A-Z]{3,})[AB]$", sym)
    if m_let:
        return m_let.group(1)
    return sym


def build(refresh: bool = False) -> dict:
    V4_LIB.mkdir(parents=True, exist_ok=True)
    grp_p = V4_LIB / "hgnc_gene_groups_v4.csv.gz"
    par_p = V4_LIB / "hgnc_paralog_pairs_v4.csv.gz"

    df_gu = pd.read_csv(V4_LIB / "gene_universe_v4.csv", dtype=str).fillna("")
    universe_set = set(df_gu["hgnc_symbol"])

    # Load ComplexPortal heteromeric co-subunits so obligate heteromers (DPM1/2/3, SSR1-4, EXT1/2,
    # GMPPA-GMPPB, COG1-8, TRAPPC*, ATP6V*) are NEVER treated as redundant compensating paralogs!
    acc_to_genes: dict[str, set[str]] = defaultdict(set)
    for r in df_gu.itertuples(index=False):
        if r.uniprot_acc:
            acc_to_genes[r.uniprot_acc.split("-")[0]].add(r.hgnc_symbol)
    complex_pairs: set[tuple[str, str]] = set()
    cp_p = V4_LIB / "complexportal_human.csv.gz"
    if cp_p.exists():
        df_cp = pd.read_csv(cp_p, dtype=str).fillna("")
        for r in df_cp.itertuples(index=False):
            members = sorted({g for a in r.uniprot_accs.split(";") for g in acc_to_genes.get(a, ())})
            for i in range(len(members)):
                for j in range(i + 1, len(members)):
                    complex_pairs.add((members[i], members[j]))
                    complex_pairs.add((members[j], members[i]))

    if not grp_p.exists() or refresh:
        r = requests.get(
            "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
            headers=HEADERS,
            timeout=90,
        )
        r.raise_for_status()
        df_raw = pd.read_csv(
            io.StringIO(r.text),
            sep="\t",
            usecols=["symbol", "name", "status", "locus_group", "gene_group", "gene_group_id"],
            dtype=str,
        ).fillna("")
        rows = []
        for rec in df_raw.itertuples(index=False):
            if rec.status != "Approved" or rec.symbol not in universe_set:
                continue
            if not rec.gene_group_id:
                continue
            gids = [x.strip() for x in rec.gene_group_id.split("|") if x.strip()]
            gnames = [x.strip() for x in rec.gene_group.split("|") if x.strip()]
            for gid, gname in zip(gids, gnames):
                rows.append({
                    "symbol": rec.symbol,
                    "gene_name": rec.name[:160],
                    "gene_group_id": gid,
                    "gene_group": gname[:160],
                })
        df_grp = pd.DataFrame(rows).drop_duplicates(["symbol", "gene_group_id"]).sort_values(["gene_group_id", "symbol"]).reset_index(drop=True)
        df_grp.to_csv(grp_p, index=False, compression={"method": "gzip", "mtime": 0})
    else:
        df_grp = pd.read_csv(grp_p, dtype=str).fillna("")

    gene_full_name = dict(zip(df_grp["symbol"], df_grp["gene_name"]))
    grp_members: dict[str, set[str]] = defaultdict(set)
    grp_name: dict[str, str] = {}
    for r in df_grp.itertuples(index=False):
        grp_members[r.gene_group_id].add(r.symbol)
        grp_name[r.gene_group_id] = r.gene_group

    # Build uniform compensating paralog pairs (strictly verified by HGNC group membership + ComplexPortal exclusion):
    # - Case A: tight specific HGNC gene family (2 <= size <= 6, not domain/complex/pathway)
    # - Case B: mutually-exclusive HGNC isoform pair (same isoform root, e.g. SEC23A<->SEC23B, STT3A<->STT3B,
    #           B4GALT1..7, SLC35A1..5, CA5A<->CA5B) sharing an HGNC gene group (size <= 45, not domain-only)
    pair_best: dict[tuple[str, str], tuple[int, str, str, int]] = {}
    for gid, members in grp_members.items():
        sz = len(members)
        if not (2 <= sz <= 45):
            continue
        gname = grp_name[gid]
        is_domain_only = "domain containing" in gname.lower()
        is_non_paralog = bool(NON_PARALOG_GROUP_RX.search(gname))
        if is_domain_only:
            continue
        mlist = sorted(members)
        for i in range(len(mlist)):
            for j in range(i + 1, len(mlist)):
                a, b = mlist[i], mlist[j]
                if (a, b) in complex_pairs:
                    continue
                if REGULATORY_OR_NONCAT_RX.search(gene_full_name.get(a, "")) or REGULATORY_OR_NONCAT_RX.search(gene_full_name.get(b, "")):
                    continue
                ra, rb = hgnc_isoform_root(a), hgnc_isoform_root(b)
                same_root = (ra == rb) and (ra != a or rb != b)
                is_comp_paralog = (
                    (sz <= 6 and not is_non_paralog)
                    or (same_root and not re.search(r"\b(biosynthesis|pathway|olfactory|zinc finger|immunoglobulin|histocompatibility)\b", gname, re.I))
                )
                if not is_comp_paralog:
                    continue
                prev = pair_best.get((a, b))
                if prev is None or sz < prev[0]:
                    pair_best[(a, b)] = (sz, gid, gname, 1 if same_root else 0)

    par_rows = [
        {"gene_a": a, "gene_b": b, "group_size": sz, "same_root": sr, "group_id": gid, "group_name": gname}
        for (a, b), (sz, gid, gname, sr) in sorted(pair_best.items())
    ]
    df_par = pd.DataFrame(par_rows)
    df_par.to_csv(par_p, index=False, compression={"method": "gzip", "mtime": 0})

    summary = {
        "built_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "hgnc_gene_group_rows": int(len(df_grp)),
        "hgnc_unique_genes_in_groups": int(df_grp["symbol"].nunique()),
        "hgnc_paralog_pairs": int(len(df_par)),
        "hgnc_paralog_unique_genes": int(len(set(df_par["gene_a"]) | set(df_par["gene_b"]))),
        "sha256": {grp_p.name: sha256(grp_p), par_p.name: sha256(par_p)},
    }
    (V4_LIB / "HGNC_PARALOGS_V4_FROZEN.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    print(json.dumps(build(refresh="--refresh" in sys.argv), indent=2))
