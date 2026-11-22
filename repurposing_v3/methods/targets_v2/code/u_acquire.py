"""Acquisition and context for the universe run (mirror of the frozen match.load_context, on the 3,395-gene universe).

Stages (each cached on disk; a rerun resumes, and CDG_OFFLINE=1 reads the cache only):
  1. UniProt records of every universe accession (EC numbers, family, ChEMBL cross-reference, location);
  2. Open Targets target records with homologues (batched) and DGIdb nodes for every universe gene;
  3. paralog tier T2: frozen candidate and selection rules, then Open Targets, UniProt and DGIdb for the selected paralogs;
  4. ChEMBL REST mechanisms and molecules for the single-protein targets of the genes and of the selected paralogs.
The ChEMBL potency sweep, PubChem and Pharos of the first program are not run: they feed only the coverage tables, never a hit or a score.
"""
from __future__ import annotations

import u_boot  # noqa: F401
import u_fetch_batched  # noqa: F401
import acquire
import common
import fetch
from common import ApiError, log


class Ctx:
    pass


def build_context(genes: dict, rows: list[dict], mapping: dict, chembl: bool = True) -> Ctx:
    c = Ctx()
    c.genes, c.rows, c.mapping = genes, rows, mapping
    accs = sorted({g["uniprot"] for g in genes.values() if g["uniprot"]})
    log(f"UniProt: {len(accs)} accessions for {len(genes)} genes")
    c.uni = fetch.fetch_uniprot(accs)
    log(f"UniProt records: {len(c.uni)}")
    log("Open Targets: universe targets with homologues")
    c.ot = fetch.fetch_ot_many([g["ensembl"] for g in genes.values()], with_homologues=True)
    log(f"OT records: {sum(1 for v in c.ot.values() if v)} / {len(c.ot)}")
    c.dg = fetch.fetch_dgidb([g["gene"] for g in genes.values()])
    log(f"DGIdb gene nodes: {len(c.dg)} / {len(genes)}")
    c.par_rows, c.ot_par, c.uni_par, c.dg_par = acquire.stage_paralogs(c.genes, c.uni, c.ot)
    c.par_sel = [r for r in c.par_rows if r["selected"]]
    c.par_loc = {}
    for r in c.par_sel:
        gu = c.genes[r["gene"]]["uniprot"]
        c.par_loc[(r["gene"], r["paralog"])] = (c.uni.get(gu, {}).get("location", ""), c.uni_par.get(r["paralog_uniprot"], {}).get("location", ""))
    c.t1_targets = {g["gene"]: list(c.uni.get(g["uniprot"], {}).get("chembl_xref", [])) for g in genes.values()}
    c.t2_targets = {a: list(c.uni_par[a]["chembl_xref"]) for a in {r["paralog_uniprot"] for r in c.par_sel} if a in c.uni_par}
    tier1_tids = sorted({t for v in c.t1_targets.values() for t in v})
    tier2_tids = sorted({t for v in c.t2_targets.values() for t in v} - set(tier1_tids))
    c.all_tids = tier1_tids + tier2_tids
    c.tier1_tids = tier1_tids
    log(f"ChEMBL targets from the UniProt cross-reference: tier1={len(tier1_tids)} "
        f"(genes with a target: {sum(1 for v in c.t1_targets.values() if v)}), tier2 extra={len(tier2_tids)}")
    fetch.MISSING.clear()
    if chembl:
        c.chembl_mechs = _patient(lambda: fetch.chembl_mechanisms(c.all_tids), "ChEMBL mechanisms")
        mol_ids = sorted({m["molecule_chembl_id"] for m in c.chembl_mechs} |
                         {m["parent_molecule_chembl_id"] for m in c.chembl_mechs if m.get("parent_molecule_chembl_id")})
        log(f"ChEMBL mechanism rows: {len(c.chembl_mechs)}; molecules to fetch: {len(mol_ids)}")
        c.chembl_mols = _patient(lambda: fetch.chembl_molecules(mol_ids), "ChEMBL molecules") if mol_ids else {}
    else:
        c.chembl_mechs, c.chembl_mols = [], {}
    c.missing = {k: list(v) for k, v in fetch.MISSING.items()}
    return c


def _patient(fn, label: str, attempts: int = 4):
    """The ChEMBL REST service is intermittent: re-run the (cached, resumable) stage a few times before giving up on it."""
    last = None
    for i in range(1, attempts + 1):
        try:
            return fn()
        except ApiError as exc:
            last = exc
            log(f"{label}: attempt {i}/{attempts} failed ({str(exc)[:160]}); the cache keeps everything fetched so far")
    raise last
