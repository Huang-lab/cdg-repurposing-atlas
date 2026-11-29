#!/usr/bin/env python3
"""Fetch and cache unbiased human protein-complex and pathway resources for repurposing_v4:
1. EBI ComplexPortal 9606 (curated human protein complexes)          -> complexportal_human.csv.gz
2. Reactome UniProt2Reactome + official Metabolism/Transport DAG     -> reactome_uniprot_pathways.csv.gz
3. Reactome ChEBI2Reactome (Homo sapiens leaf pathways)              -> reactome_chebi_pathways.csv.gz

Strictly uses NO treatment outcome labels and uses the complete bulk reviewed human UniProtKB
mapping (1-to-many) so zero Reactome or ComplexPortal entries are silently dropped.
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import re
import sys
from collections import defaultdict, deque
from pathlib import Path

import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[2]
V4_LIB = REPO / "repurposing_v4" / "shared" / "library_v4"
V3_LIB = REPO / "repurposing_v3" / "shared" / "library_v2"
HEADERS = {"User-Agent": "cdg-repurposing-v4-research/1.0"}

# Official Reactome top-level roots for metabolic and small-molecule transport biochemistry:
# R-HSA-1430728 = Metabolism; R-HSA-382551 = Transport of small molecules; R-HSA-392499 = Metabolism of proteins (glycan sub-roots only)
REACTOME_METABOLIC_ROOTS = {
    "R-HSA-1430728",  # Metabolism (carbohydrates, lipids, amino acids, nucleotides, vitamins/cofactors, porphyrins, etc.)
    "R-HSA-382551",   # Transport of small molecules (SLC, ABC, ion/metal/vitamin transport)
    "R-HSA-597592",   # Post-translational protein modification (includes N-/O-glycosylation, GPI anchor!)
}
# Sub-branches under Post-translational protein modification that are strictly non-metabolic ubiquitin/SUMO/proteasome/NEDD8/ISG15
REACTOME_EXCLUDED_SUBTREES = {
    "R-HSA-983168",   # Antigen processing: Ubiquitination & Proteasome degradation
    "R-HSA-2990846",  # SUMOylation
    "R-HSA-8951664",  # Neddylation
    "R-HSA-1169408",  # ISG15 antiviral mechanism
    "R-HSA-8852135",  # Protein ubiquitination
    "R-HSA-5688426",  # Deubiquitination
    "R-HSA-163125",   # Post-translational modification: synthesis of GPI-anchored proteins -> keep! (not excluded)
}
REACTOME_EXCLUDED_SUBTREES.discard("R-HSA-163125")


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_reactome_metabolic_pathway_ids() -> set[str]:
    """Compute exact Reactome metabolic & small-molecule-transport pathway IDs from ReactomePathwaysRelation.txt."""
    r = requests.get("https://reactome.org/download/current/ReactomePathwaysRelation.txt", headers=HEADERS, timeout=60)
    r.raise_for_status()
    children: dict[str, list[str]] = defaultdict(list)
    for ln in r.text.splitlines():
        parts = ln.split("\t")
        if len(parts) >= 2 and parts[0].startswith("R-HSA-") and parts[1].startswith("R-HSA-"):
            children[parts[0].strip()].append(parts[1].strip())

    # First collect excluded subtrees
    excluded: set[str] = set()
    q_ex: deque[str] = deque(REACTOME_EXCLUDED_SUBTREES)
    while q_ex:
        cur = q_ex.popleft()
        if cur in excluded:
            continue
        excluded.add(cur)
        for ch in children.get(cur, ()):
            if ch not in excluded:
                q_ex.append(ch)

    # Collect allowed metabolic/transport/glycosylation subtrees minus excluded subtrees
    allowed: set[str] = set()
    q: deque[str] = deque(REACTOME_METABOLIC_ROOTS)
    while q:
        cur = q.popleft()
        if cur in allowed or cur in excluded:
            continue
        allowed.add(cur)
        for ch in children.get(cur, ()):
            if ch not in allowed and ch not in excluded:
                q.append(ch)
    return allowed


def build(refresh: bool = False) -> dict:
    V4_LIB.mkdir(parents=True, exist_ok=True)

    # Build complete 1-to-many UniProt -> HGNC symbol map from bulk reviewed human UniProt + v3 + ChEMBL targets
    acc_to_genes: dict[str, set[str]] = defaultdict(set)
    up_p = V4_LIB / "uniprot_human_reviewed.csv.gz"
    if up_p.exists():
        df_up = pd.read_csv(up_p, dtype=str).fillna("")
        for r in df_up.itertuples(index=False):
            if r.uniprot_acc and r.gene_primary:
                acc_to_genes[r.uniprot_acc.split("-")[0]].add(r.gene_primary)
    gu3 = pd.read_csv(V3_LIB / "gene_universe.csv", dtype=str).fillna("")
    for r in gu3.itertuples(index=False):
        if r.uniprot_acc and r.hgnc_symbol:
            acc_to_genes[r.uniprot_acc.split("-")[0]].add(r.hgnc_symbol)
    if (V4_LIB / "chembl_human_targets.csv.gz").exists():
        ct = pd.read_csv(V4_LIB / "chembl_human_targets.csv.gz", dtype=str).fillna("")
        for r in ct.itertuples(index=False):
            if r.uniprot_acc and r.gene:
                acc_to_genes[r.uniprot_acc.split("-")[0]].add(r.gene)

    # 1. ComplexPortal 9606.tsv
    cp_out = V4_LIB / "complexportal_human.csv.gz"
    if not cp_out.exists() or refresh:
        r = requests.get("https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/9606.tsv", headers=HEADERS, timeout=60)
        r.raise_for_status()
        lines = r.text.splitlines()
        rows = []
        for ln in lines[1:]:
            parts = ln.split("\t")
            if len(parts) < 5:
                continue
            cid = parts[0].strip()
            cname = parts[1].strip()
            mols = parts[4]
            accs = sorted({m.split("(")[0].split("-")[0].strip() for m in mols.split("|") if re.match(r"^[OPQ][0-9][A-Z0-9]{3}[0-9]|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}", m)})
            genes = sorted({g for a in accs for g in acc_to_genes.get(a, ())})
            if len(accs) >= 2:
                rows.append({
                    "complex_id": cid,
                    "complex_name": cname[:160],
                    "n_uniprot": len(accs),
                    "uniprot_accs": ";".join(accs),
                    "genes": ";".join(genes),
                })
        df_cp = pd.DataFrame(rows).sort_values("complex_id").reset_index(drop=True)
        df_cp.to_csv(cp_out, index=False, compression={"method": "gzip", "mtime": 0})
    else:
        df_cp = pd.read_csv(cp_out, dtype=str).fillna("")

    # 2. Reactome UniProt2Reactome.txt + official metabolic/transport ancestry flag
    ru_out = V4_LIB / "reactome_uniprot_pathways.csv.gz"
    if not ru_out.exists() or refresh:
        met_pids = fetch_reactome_metabolic_pathway_ids()
        r = requests.get("https://reactome.org/download/current/UniProt2Reactome.txt", headers=HEADERS, timeout=60)
        r.raise_for_status()
        rows = []
        for ln in r.text.splitlines():
            parts = ln.split("\t")
            if len(parts) < 6 or parts[5].strip() != "Homo sapiens":
                continue
            acc = parts[0].strip().split("-")[0]
            pid = parts[1].strip()
            pname = parts[3].strip()
            is_met = "1" if pid in met_pids else "0"
            genes_for_acc = sorted(acc_to_genes.get(acc, ())) or [""]
            for gsym in genes_for_acc:
                rows.append({
                    "uniprot_acc": acc,
                    "gene": gsym,
                    "pathway_id": pid,
                    "pathway_name": pname[:160],
                    "is_metabolic_or_transport": is_met,
                })
        df_ru = pd.DataFrame(rows).drop_duplicates(["uniprot_acc", "gene", "pathway_id"]).sort_values(["pathway_id", "uniprot_acc", "gene"]).reset_index(drop=True)
        df_ru.to_csv(ru_out, index=False, compression={"method": "gzip", "mtime": 0})
    else:
        df_ru = pd.read_csv(ru_out, dtype=str).fillna("")

    # 3. Reactome ChEBI2Reactome.txt (Homo sapiens only)
    rc_out = V4_LIB / "reactome_chebi_pathways.csv.gz"
    if not rc_out.exists() or refresh:
        r = requests.get("https://reactome.org/download/current/ChEBI2Reactome.txt", headers=HEADERS, timeout=60)
        r.raise_for_status()
        rows = []
        for ln in r.text.splitlines():
            parts = ln.split("\t")
            if len(parts) < 6 or parts[5].strip() != "Homo sapiens":
                continue
            chebi = "CHEBI:" + parts[0].strip() if not parts[0].strip().startswith("CHEBI:") else parts[0].strip()
            pid = parts[1].strip()
            pname = parts[3].strip()
            rows.append({"chebi_id": chebi, "pathway_id": pid, "pathway_name": pname[:160]})
        df_rc = pd.DataFrame(rows).drop_duplicates(["chebi_id", "pathway_id"]).sort_values(["pathway_id", "chebi_id"]).reset_index(drop=True)
        df_rc.to_csv(rc_out, index=False, compression={"method": "gzip", "mtime": 0})
    else:
        df_rc = pd.read_csv(rc_out, dtype=str).fillna("")

    summary = {
        "built_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "complexportal_human_complexes": int(len(df_cp)),
        "reactome_uniprot_pathway_rows": int(len(df_ru)),
        "reactome_uniprot_mapped_gene_pct": round(100.0 * float((df_ru["gene"] != "").mean()), 2) if len(df_ru) else 0.0,
        "reactome_unique_pathways": int(df_ru["pathway_id"].nunique()),
        "reactome_metabolic_transport_pathways": int(df_ru[df_ru["is_metabolic_or_transport"] == "1"]["pathway_id"].nunique()) if "is_metabolic_or_transport" in df_ru.columns else 0,
        "reactome_chebi_pathway_rows": int(len(df_rc)),
        "sha256": {p.name: sha256(p) for p in (cp_out, ru_out, rc_out)},
    }
    (V4_LIB / "PATHWAY_COMPLEX_V4_FROZEN.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    print(json.dumps(build(refresh="--refresh" in sys.argv), indent=2))
