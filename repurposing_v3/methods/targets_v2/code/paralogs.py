"""Paralog / isozyme tier (T2): same family AND same reaction, with the frozen criteria in protocol.py.

1. Candidate paralogs: Ensembl Compara human-human paralogues from Open Targets `homologues`
   (types within_species_paralog and other_paralog) with min(query %id, target %id) >= PARALOG_MIN_PCT_ID.
2. 'Same reaction' (UniProt):
   - both proteins have a full 4-level EC number and share at least one  -> reason `shared_EC:<ec>`
   - neither protein has an EC number, they share the UniProt protein-family string and
     min %id >= PARALOG_MIN_PCT_ID_NO_EC                                  -> reason `same_family_no_EC`
   Anything else is NOT a T2 paralog (it is kept in paralog_candidates.csv with the rejection reason).
"""
from __future__ import annotations

import csv

import fetch
import protocol as P
from common import RESULTS, log


def _full_ec(ecs):
    return {e for e in ecs if e.count(".") == 3 and "-" not in e and "n" not in e.split(".")[-1].lower()}


def candidate_table(genes: dict, ot_tier1: dict) -> list[dict]:
    """All human paralogue candidates passing the identity floor, one row per (gene, paralog)."""
    out = []
    for g in genes.values():
        rec = ot_tier1.get(g["ensembl"])
        if not rec:
            continue
        for h in rec.get("homologues") or []:
            if h["speciesId"] != P.PARALOG_SPECIES_ID or h["homologyType"] not in P.PARALOG_HOMOLOGY_TYPES:
                continue
            if h["targetGeneId"] == g["ensembl"]:
                continue
            mid = min(h["queryPercentageIdentity"], h["targetPercentageIdentity"])
            if mid < P.PARALOG_MIN_PCT_ID:
                continue
            out.append({
                "gene": g["gene"], "gene_ensembl": g["ensembl"],
                "paralog": h["targetGeneSymbol"], "paralog_ensembl": h["targetGeneId"],
                "homology_type": h["homologyType"],
                "query_pct_id": h["queryPercentageIdentity"], "target_pct_id": h["targetPercentageIdentity"],
                "min_pct_id": round(mid, 2),
            })
    return out


def paralog_uniprot(ot_par: dict) -> dict[str, str]:
    """{paralog ensembl: reviewed UniProt accession} from the Open Targets proteinIds."""
    m = {}
    for eid, rec in ot_par.items():
        if not rec:
            continue
        sw = [p["id"] for p in rec.get("proteinIds") or [] if p["source"] == "uniprot_swissprot"]
        if sw:
            m[eid] = sorted(sw)[0]
    return m


def select_paralogs(genes: dict, uni_tier1: dict, cands: list[dict], par_acc: dict, uni_par: dict) -> list[dict]:
    """Apply the 'same reaction' criterion; returns the candidate rows with `selected` and `reason`."""
    rows = []
    for c in cands:
        g = genes[c["gene"]]
        u1 = uni_tier1.get(g["uniprot"], {})
        acc = par_acc.get(c["paralog_ensembl"])
        u2 = uni_par.get(acc, {}) if acc else {}
        ec1, ec2 = _full_ec(u1.get("ec", [])), _full_ec(u2.get("ec", []))
        fam1, fam2 = (u1.get("family") or "").strip(), (u2.get("family") or "").strip()
        shared = sorted(ec1 & ec2)
        row = dict(c)
        row.update({"paralog_uniprot": acc or "", "gene_ec": ";".join(sorted(ec1)), "paralog_ec": ";".join(sorted(ec2)),
                    "gene_family": fam1, "paralog_family": fam2})
        if not acc:
            row.update(selected=False, reason="no_reviewed_uniprot_for_paralog")
        elif shared:
            row.update(selected=True, reason="shared_EC:" + "|".join(shared))
        elif not ec1 and not ec2 and fam1 and fam1 == fam2 and c["min_pct_id"] >= P.PARALOG_MIN_PCT_ID_NO_EC:
            row.update(selected=True, reason="same_family_no_EC")
        elif ec1 and ec2:
            row.update(selected=False, reason="different_EC")
        elif ec1 or ec2:
            row.update(selected=False, reason="EC_on_one_protein_only")
        else:
            row.update(selected=False, reason="no_EC_and_family_or_identity_criterion_not_met")
        rows.append(row)
    return rows


def write_table(rows: list[dict]):
    cols = list(rows[0].keys()) if rows else []
    with open(RESULTS / "paralog_candidates.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)


def run(genes: dict, uni_tier1: dict, ot_tier1: dict):
    """Fetch what is needed and return the paralog table (all candidates with decision)."""
    cands = candidate_table(genes, ot_tier1)
    ids = sorted({c["paralog_ensembl"] for c in cands})
    log(f"paralog candidates: {len(cands)} gene-paralog pairs, {len(ids)} unique paralog genes (min identity >= {P.PARALOG_MIN_PCT_ID})")
    ot_par = fetch.fetch_ot_many(ids, with_homologues=False)
    par_acc = paralog_uniprot(ot_par)
    uni_par = fetch.fetch_uniprot(par_acc.values())
    rows = select_paralogs(genes, uni_tier1, cands, par_acc, uni_par)
    write_table(rows)
    sel = [r for r in rows if r["selected"]]
    log(f"paralogs selected: {len(sel)} gene-paralog pairs, {len({r['paralog_ensembl'] for r in sel})} unique paralog genes")
    return rows, ot_par, uni_par
