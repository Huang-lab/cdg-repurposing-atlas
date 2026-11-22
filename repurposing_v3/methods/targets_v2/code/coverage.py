"""Step 4: per-gene chemical-matter and direction-compatibility coverage, with an exact reason when no
compatible agent exists. Also verifies single-source DGIdb claims against the drug's recorded
mechanism (Open Targets drug-level MoA) to catch symbol collisions and cross-species mappings.
"""
from __future__ import annotations

import collections
import csv

import fetch
import protocol as P
from common import RESULTS, log


# ---------------------------------------------------------------------------------------------
# Verification of DGIdb-only typed claims against drug-level mechanisms (Open Targets / ChEMBL)
# ---------------------------------------------------------------------------------------------
def verify_dgidb_only(recs: list[dict]) -> dict[tuple, dict]:
    """For typed records whose only sources are DGIdb, look the drug up in Open Targets and check whether the
    protein appears among its recorded mechanism targets. Returns {(gene, target_gene, agent_key): verdict}."""
    todo = [r for r in recs if r["typed"] and not r["has_moa"] and r["sources"] == ["DGIdb"]]
    if not todo:
        return {}
    ids, names = {}, []
    for r in todo:
        if r["agent_id"]:
            ids[(r["gene"], r["target_gene"], r["agent_key"])] = r["agent_id"]
        else:
            names.append(r["agent_name"])
    mapped = fetch.ot_map_drug_names(names) if names else {}
    out = {}
    drug_cache = {}
    for r in todo:
        k = (r["gene"], r["target_gene"], r["agent_key"])
        cid = ids.get(k)
        if not cid:
            hits = mapped.get(r["agent_name"], [])
            cid = hits[0]["id"] if hits else None
        if not cid:
            out[k] = {"verdict": "unverifiable", "detail": "no Open Targets drug record for this name", "chembl_id": ""}
            continue
        if cid not in drug_cache:
            drug_cache[cid] = fetch.ot_drug(cid)
        d = drug_cache[cid]
        if not d:
            out[k] = {"verdict": "unverifiable", "detail": "Open Targets has no drug entity", "chembl_id": cid}
            continue
        tg = [(t["approvedSymbol"], m["actionType"]) for m in (d["mechanismsOfAction"] or {}).get("rows", []) for t in m["targets"]]
        syms = {s for s, _ in tg}
        if r["target_gene"] in syms:
            out[k] = {"verdict": "confirmed", "detail": f"OT drug MoA lists {r['target_gene']}", "chembl_id": cid}
        elif tg:
            out[k] = {"verdict": "contradicted", "detail": f"{d['name']} recorded targets in OT/ChEMBL: {sorted(syms)}", "chembl_id": cid}
        else:
            out[k] = {"verdict": "unverifiable", "detail": f"{d['name']} has no mechanism rows in Open Targets", "chembl_id": cid}
    return out


# ---------------------------------------------------------------------------------------------
# Coverage tables
# ---------------------------------------------------------------------------------------------
def potency_summary(c, gene: str) -> dict:
    tids = c.t1_targets.get(gene, [])
    if not tids:
        return {"status": "no_chembl_target", "n_records": 0, "n_compounds": 0, "types": "", "truncated": False}
    tot, comps, types, trunc, missing = 0, set(), collections.Counter(), False, False
    for t in tids:
        res = c.chembl_acts.get(t)
        if res is None:
            missing = True
            continue
        recs, total, tr = res
        tot += total
        trunc |= tr or total > len(recs)
        for a in recs:
            comps.add(a["molecule_chembl_id"])
            types[a["standard_type"]] += 1
    if missing and tot == 0:
        return {"status": "not_retrieved", "n_records": None, "n_compounds": None, "types": "", "truncated": False}
    return {"status": "ok" if not missing else "partial", "n_records": tot, "n_compounds": len(comps),
            "types": ";".join(f"{k}:{v}" for k, v in types.most_common(6)), "truncated": trunc}


def build_coverage(c, hits: list[dict], untyped: list[dict], verdicts: dict):
    by_gene_hits = collections.defaultdict(list)
    for h in hits:
        by_gene_hits[h["gene"]].append(h)
    by_gene_untyped = collections.defaultdict(list)
    for h in untyped:
        by_gene_untyped[h["gene"]].append(h)
    ot_probes = {g["gene"]: [p for p in (c.ot.get(g["ensembl"]) or {}).get("chemicalProbes", [])] for g in c.genes.values()}
    sm_tract = {}
    for g in c.genes.values():
        labs = [t["label"] for t in (c.ot.get(g["ensembl"]) or {}).get("tractability", []) if t["modality"] == "SM" and t["value"]]
        order = ["Approved Drug", "Advanced Clinical", "Phase 1 Clinical", "Structure with Ligand", "High-Quality Ligand", "High-Quality Pocket",
                 "Med-Quality Pocket", "Druggable Family"]
        sm_tract[g["gene"]] = next((o for o in order if o in labs), "none")

    gene_rows = []
    row_rows = []
    chembl_missing = bool(c.missing)
    for gene, g in c.genes.items():
        rows = [c.mapping[r] for r in g["row_ids"]]
        classes = sorted({m["direction_class"] for m in rows})
        gh = by_gene_hits.get(gene, [])
        t1 = [h for h in gh if h["tier"] in (P.TIER_DIRECT, P.TIER_COMPLEX)]
        t2 = [h for h in gh if h["tier"] == P.TIER_PARALOG]
        # unique agents (a hit appears once per row of the gene)
        def uniq(lst):
            return {h["intervention_id"]: h for h in lst}.values()
        t1u, t2u = list(uniq(t1)), list(uniq(t2))
        pot = potency_summary(c, gene)
        pc = c.pubchem.get(g["uniprot"]) or {"status": "not_retrieved", "n_potent_cids": 0, "n_rows": 0, "types": "", "n_ec50_like_cids": 0, "n_potent_cids_qc": 0}
        ph = c.pharos.get(g["uniprot"]) or {}
        ph_lig = {x["name"]: x["value"] for x in ph.get("ligandCounts", [])} if ph else {}
        dg_node = c.dg.get(gene) or {"interactions": []}
        n_quarantined = sum(1 for (vg, vt, _k), v in verdicts.items() if vg == gene and vt == gene and v["verdict"] == "contradicted")
        n_dg = max(0, len(dg_node["interactions"]) - n_quarantined)  # claims contradicted by the drug's own recorded targets do not count
        n_probes = len(ot_probes[gene])
        # layers of chemical matter
        has_moa = any(h["typed_mechanism"] and h["tier"] in (P.TIER_DIRECT, P.TIER_COMPLEX) and "ChEMBL" in h["lineages"] and
                      ({"OpenTargets", "ChEMBL_REST"} & set(h["sources_list"].split("|"))) for h in gh)
        L1 = has_moa
        L2_chembl = bool(pot["n_records"])
        L2_pubchem = bool(pc["n_potent_cids"])
        chembl_conclusive = pot["status"] in ("ok", "no_chembl_target")  # ChEMBL answered (a gene with no ChEMBL target has no ChEMBL bioactivity)
        if chembl_conclusive:
            L2 = L2_chembl  # primary layer per the brief: potency of at most 10 uM in ChEMBL
            potency_basis = "ChEMBL" if L2_chembl else "none_found_in_ChEMBL"
        else:
            L2 = L2_pubchem  # fallback only when ChEMBL could not be retrieved for this gene
            potency_basis = "PubChem_fallback_ChEMBL_not_retrieved" if L2_pubchem else "none_found_in_PubChem; ChEMBL_not_retrieved"
        pubchem_only = L2_pubchem and not L2_chembl and chembl_conclusive  # PubChem potent compounds that ChEMBL does not have
        L3 = n_dg > 0 or n_probes > 0 or bool(t1)
        any_cm = L1 or L2 or L3
        any_cm_incl_pubchem_only = any_cm or pubchem_only
        strict_cm = L1 or (pc.get("n_potent_cids_qc", 0) > 0)  # recorded mechanism, or a potent compound from a target-named non-profiling assay
        n_agents_t1 = len(t1u)
        # compatible agents (any row)
        comp1 = sorted({h["intervention"] for h in t1 if h["direction_compatible"] == "yes"})
        comp2 = sorted({h["intervention"] for h in t2 if h["direction_compatible"] == "yes"})
        unres1 = sorted({h["intervention"] for h in t1 if h["direction_compatible"] == "unresolved"})
        no1 = sorted({h["intervention"] for h in t1 if h["direction_compatible"] == "no"})
        # reason when no tier-1 compatible agent
        if comp1:
            reason = "compatible_tier1_agent_present"
        elif classes == [P.UNRESOLVED]:
            reason = "row_direction_unresolved_or_blocked" + ("; chemical matter exists but cannot be judged" if any_cm else "; no chemical matter")
        elif t1u and no1 and not unres1:
            reason = "only_direction_incompatible_agents (inhibitors/antagonists of a deficient protein)"
        elif t1u and unres1:
            reason = "agents_with_unsigned_or_substrate_action (direction unresolved)" + ("; plus inhibitors" if no1 else "")
        elif L2 and not t1u:
            reason = "bioactive_compounds_only (potency <=10 uM in ChEMBL/PubChem; no recorded drug mechanism, so action direction unknown)"
        elif (n_dg > 0 or n_probes > 0) and not L2:
            reason = "annotation_or_screen_claims_only (DGIdb/probe claims; no recorded mechanism, no potent bioactivity)"
        elif pot["status"] == "not_retrieved" and pc["status"] == "not_retrieved":
            reason = "potency_not_retrieved (ChEMBL service unavailable)"
        else:
            reason = "no_chemical_matter_found_in_any_source"
        if not comp1 and comp2:
            reason += "; paralog-tier compatible agent exists (hypothesis grade)"
        gene_rows.append({
            "gene": gene, "n_rows": len(rows), "row_mechanism_labels": "; ".join(g["row_ids"]).replace(gene + "|", ""),
            "direction_classes": "|".join(classes), "uniprot": g["uniprot"], "ensembl": g["ensembl"],
            "chembl_single_protein_target": ";".join(c.t1_targets.get(gene, [])) or "none",
            "chemical_matter": "yes" if any_cm else "no",
            "chemical_matter_strict": "yes" if strict_cm else "no",
            "chemical_matter_incl_pubchem_only": "yes" if any_cm_incl_pubchem_only else "no",
            "pubchem_potent_but_absent_from_chembl": "yes" if pubchem_only else "no",
            "cm_layer_recorded_drug_mechanism": "yes" if L1 else "no",
            "cm_layer_potent_bioactive": "yes" if L2 else ("no" if potency_basis != "not_retrieved" else "not_retrieved"),
            "potency_basis": potency_basis,
            "pubchem_status": pc["status"], "pubchem_potent_leq10uM_distinct_compounds": pc["n_potent_cids"], "pubchem_potent_types": pc["types"],
            "pubchem_ec50_ac50_leq10uM_compounds": pc["n_ec50_like_cids"],
            "pubchem_potent_compounds_after_QC": pc.get("n_potent_cids_qc", 0),
            "pubchem_assay_cue_activator_like": (pc.get("assay_cue") or {}).get("activator_like", 0),
            "pubchem_assay_cue_inhibitor_like": (pc.get("assay_cue") or {}).get("inhibitor_like", 0),
            "pubchem_assay_cue_unlabelled": (pc.get("assay_cue") or {}).get("unlabelled", 0), "pubchem_qc_dropped": pc.get("qc_dropped", ""), "pubchem_top_target_directed_assay": pc.get("top_assay", ""),
            "pharos_tdl": ph.get("tdl", "NA"), "pharos_ligand_count": ph_lig.get("ligand", "NA"), "pharos_drug_count": ph_lig.get("drug", "NA"),
            "pharos_tchem_without_other_chemical_matter": "yes" if (ph.get("tdl") in ("Tchem", "Tclin") and not any_cm) else "no",
            "cm_layer_other_claims": "yes" if L3 else "no",
            "chembl_potent_activity_records": pot["n_records"] if pot["n_records"] is not None else "NA",
            "chembl_potent_distinct_compounds_listed": pot["n_compounds"] if pot["n_compounds"] is not None else "NA",
            "chembl_potent_standard_types": pot["types"], "chembl_potency_status": pot["status"],
            "dgidb_interactions": n_dg, "dgidb_claims_quarantined_as_contradicted": n_quarantined, "ot_chemical_probes": n_probes, "ot_small_molecule_tractability": sm_tract[gene],
            "t1_agents_with_recorded_mechanism": n_agents_t1,
            "t1_compatible_yes": len(comp1), "t1_compatible_agents": "; ".join(comp1),
            "t1_unresolved_agents": "; ".join(unres1), "t1_direction_incompatible_agents": "; ".join(no1),
            "t2_paralogs_selected": len({r["paralog"] for r in c.par_sel if r["gene"] == gene}),
            "t2_paralogs": ";".join(sorted({r["paralog"] for r in c.par_sel if r["gene"] == gene})),
            "t2_agents": len(t2u), "t2_compatible_agents": "; ".join(comp2),
            "any_compatible_agent_t1": "yes" if comp1 else "no", "any_compatible_agent_t1_or_t2": "yes" if (comp1 or comp2) else "no",
            "reason_none": "" if comp1 else reason,
        })
    # row-level table (209 rows): same logic restricted to the row's own direction class
    for r in c.rows:
        m = c.mapping[r["row_id"]]
        rh = [h for h in hits if h["row_id"] == r["row_id"]]
        t1 = [h for h in rh if h["tier"] in (P.TIER_DIRECT, P.TIER_COMPLEX)]
        t2 = [h for h in rh if h["tier"] == P.TIER_PARALOG]
        row_rows.append({
            "row_id": r["row_id"], "gene": r["gene"], "mechanism_label": r["mechanism_label"], "direction_class": m["direction_class"],
            "t1_agents": len({h["intervention_id"] for h in t1}),
            "t1_yes": "; ".join(sorted({h["intervention"] for h in t1 if h["direction_compatible"] == "yes"})),
            "t1_unresolved": "; ".join(sorted({h["intervention"] for h in t1 if h["direction_compatible"] == "unresolved"})),
            "t1_no": "; ".join(sorted({h["intervention"] for h in t1 if h["direction_compatible"] == "no"})),
            "t2_agents": len({h["intervention_id"] for h in t2}),
            "t2_yes": "; ".join(sorted({h["intervention"] for h in t2 if h["direction_compatible"] == "yes"})),
            "t2_no": "; ".join(sorted({h["intervention"] for h in t2 if h["direction_compatible"] == "no"})),
        })
    return gene_rows, row_rows


def write_coverage(gene_rows, row_rows):
    for name, data in (("gene_coverage.csv", gene_rows), ("row_coverage.csv", row_rows)):
        with open(RESULTS / name, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(data[0].keys()))
            w.writeheader()
            w.writerows(data)


def tier_counts(hits: list[dict]) -> list[dict]:
    """Counts by tier x direction (unique agent-row pairs and unique agents)."""
    out = []
    for tier in (P.TIER_DIRECT, P.TIER_COMPLEX, P.TIER_PARALOG, P.TIER_SIGNED):
        for d in ("yes", "no", "unresolved"):
            sel = [h for h in hits if h["tier"] == tier and h["direction_compatible"] == d]
            out.append({"tier": tier, "direction_compatible": d, "gene_row_agent_pairs": len(sel),
                        "unique_gene_agent_pairs": len({(h["gene"], h["intervention_id"], h["target_gene"]) for h in sel}),
                        "unique_genes": len({h["gene"] for h in sel}), "unique_agents": len({h["intervention_id"] for h in sel})})
    return out
