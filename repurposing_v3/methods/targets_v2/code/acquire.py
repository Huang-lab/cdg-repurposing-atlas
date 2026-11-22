"""Acquisition stages. Every call is cached, so reruns are free and `CDG_OFFLINE=1` works.

Stages
  fast      UniProt + Open Targets + DGIdb for the 198 tier-1 genes (fast services)
  paralogs  derive the T2 paralog set (needs fast), fetch OT/UniProt/DGIdb for paralogs
  chembl    ChEMBL REST for tier-1 targets and selected paralog targets (slow, intermittent service)
"""
from __future__ import annotations

import argparse
import random
import time

import fetch
import paralogs
import protocol as P
from common import log
from inputs import gene_table, load_rows


def stage_fast():
    rows = load_rows()
    genes = gene_table(rows)
    accs = [g["uniprot"] for g in genes.values()]
    log(f"UniProt: {len(accs)} accessions")
    uni = fetch.fetch_uniprot(accs)
    log("Open Targets: tier-1 targets with homologues")
    ot = fetch.fetch_ot_many([g["ensembl"] for g in genes.values()], with_homologues=True)
    log(f"OT records: {sum(1 for v in ot.values() if v)} / {len(ot)}")
    dg = fetch.fetch_dgidb([g["gene"] for g in genes.values()])
    log(f"DGIdb gene nodes: {len(dg)} / {len(genes)}")
    return genes, uni, ot, dg


def stage_paralogs(genes, uni, ot):
    rows, ot_par, uni_par = paralogs.run(genes, uni, ot)
    sel = [r for r in rows if r["selected"]]
    syms = sorted({r["paralog"] for r in sel})
    dg_par = fetch.fetch_dgidb(syms)
    log(f"DGIdb paralog nodes: {len(dg_par)} / {len(syms)}")
    return rows, ot_par, uni_par, dg_par


def stage_chembl(genes, uni, par_rows, uni_par):
    t0 = time.time()
    log(f"ChEMBL status: {fetch.chembl_status()}")
    t1 = {g["gene"]: list(uni[g["uniprot"]]["chembl_xref"]) for g in genes.values()}
    par_acc = sorted({r["paralog_uniprot"] for r in par_rows if r["selected"]})
    t2 = {a: list(uni_par[a]["chembl_xref"]) for a in par_acc if a in uni_par}
    tier1_tids = sorted({t for v in t1.values() for t in v})
    tier2_tids = sorted({t for v in t2.values() for t in v} - set(tier1_tids))
    log(f"ChEMBL targets from UniProt xref: tier1={len(tier1_tids)} (genes with a target: {sum(1 for v in t1.values() if v)}), tier2 extra={len(tier2_tids)}")
    all_tids = tier1_tids + tier2_tids
    log(f"ChEMBL mechanisms for {len(all_tids)} targets (batches of 5)")
    mechs = fetch.chembl_mechanisms(all_tids)
    log(f"ChEMBL mechanism rows: {len(mechs)}")
    mol_ids = sorted({m["molecule_chembl_id"] for m in mechs} | {m["parent_molecule_chembl_id"] for m in mechs if m.get("parent_molecule_chembl_id")})
    log(f"ChEMBL molecules: {len(mol_ids)}")
    mols = fetch.chembl_molecules(mol_ids)
    log(f"ChEMBL molecules fetched: {len(mols)}")
    log(f"ChEMBL potent-activity sweep for {len(tier1_tids)} tier-1 single-protein targets")
    acts = fetch.chembl_activities_many(tier1_tids)
    log(f"ChEMBL sweep done in {time.time()-t0:.0f}s")
    return t1, t2, mechs, mols, acts


def chembl_spotcheck(genes, uni, n=12, seed=17):
    """Check that genes WITHOUT a UniProt ChEMBL xref really have no ChEMBL single-protein target."""
    nox = sorted(g["uniprot"] for g in genes.values() if not uni[g["uniprot"]]["chembl_xref"])
    random.Random(seed).shuffle(nox)
    res = {}
    for acc in nox[:n]:
        recs, _t, _tr = fetch.chembl_list("target", {"target_components__accession": acc}, "targets")
        res[acc] = [(t["target_chembl_id"], t["target_type"]) for t in recs]
    return res


def write_spotcheck(genes, uni):
    """results/chembl_xref_spotcheck.csv: ChEMBL target-by-accession for a seeded sample of genes with no UniProt ChEMBL cross-reference."""
    import csv

    from common import RESULTS, CacheMiss

    try:
        res = chembl_spotcheck(genes, uni, n=12, seed=17)
    except CacheMiss:
        log("ChEMBL spot check not in cache (service unavailable); keeping the previous file if any")
        return None
    acc2gene = {g["uniprot"]: g["gene"] for g in genes.values()}
    with open(RESULTS / "chembl_xref_spotcheck.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["gene", "uniprot", "chembl_targets_by_accession_endpoint", "agrees_with_uniprot_xref_none"])
        for acc, t in res.items():
            w.writerow([acc2gene[acc], acc, ";".join(f"{a}:{b}" for a, b in t) or "none", "yes" if not t else "NO"])
    return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="fast", choices=["fast", "paralogs", "chembl", "spotcheck", "all"])
    a = ap.parse_args()
    genes, uni, ot, dg = stage_fast()
    if a.stage in ("paralogs", "chembl", "all"):
        par_rows, ot_par, uni_par, dg_par = stage_paralogs(genes, uni, ot)
    if a.stage in ("chembl", "all"):
        stage_chembl(genes, uni, par_rows, uni_par)
        log("CHEMBL ACQUISITION DONE")
    if a.stage in ("spotcheck", "chembl", "all"):
        write_spotcheck(genes, uni)
