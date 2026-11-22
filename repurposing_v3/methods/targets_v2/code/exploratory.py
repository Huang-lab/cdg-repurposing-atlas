"""Optional exploratory tier T3 (hypothesis grade, low evidence).

Signed upstream regulators of a panel gene from OmniPath (which integrates SIGNOR, SignaLink, SPIKE, CollecTRI ...):
  - a regulator that STIMULATES the gene (is_stimulation) mapped to approved agents with effect +1 on the regulator
    (agonists/activators/PAMs) => net effect +1 on the deficient protein's expression or activity
  - a regulator that INHIBITS the gene (is_inhibition) mapped to approved agents with effect -1 on the regulator
    (inhibitors/antagonists) => net effect +1
  (for the REDUCE row the opposite combinations are compatible; handled by the same net-effect logic).
Evidence floor: directed + signed (exactly one of stimulation/inhibition) + at least one PubMed reference.
Agents: approved only (max stage 'approved'). Typed action required (recorded mechanism on the regulator).
"""
from __future__ import annotations

import collections
import csv
import io

import fetch
import protocol as P
from common import RESULTS, cached_request, chunks, log

OMNIPATH_URL = "https://omnipathdb.org/interactions"


def fetch_omnipath(symbols):
    syms = sorted(set(symbols))
    text = cached_request(
        "omnipath", "GET", OMNIPATH_URL,
        params={"targets": ",".join(syms), "genesymbols": 1, "datasets": "omnipath,pathwayextra,kinaseextra,collectri",
                "types": "post_translational,transcriptional", "fields": "sources,references,type,datasets", "format": "tsv"},
        expect="text",
    )
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def signed_edges(edges, panel_symbols):
    out = []
    for e in edges:
        if e["target_genesymbol"] not in panel_symbols:
            continue
        stim, inh = e["is_stimulation"] == "True", e["is_inhibition"] == "True"
        if e["is_directed"] != "True" or stim == inh:  # undirected, unsigned or ambiguous (both signs)
            continue
        raw = [r.strip() for r in (e.get("references") or "").split(";") if r.strip()]
        # PMIDs have at most 8 digits; longer digit strings are concatenation artefacts in some OmniPath resources (e.g. Baccin2019)
        valid = [(r.split(":", 1)[0], r.split(":", 1)[1]) for r in raw if ":" in r and r.split(":", 1)[1].isdigit() and len(r.split(":", 1)[1]) <= 8]
        pm = sorted({v for _s, v in valid})
        if not pm:
            continue
        pm_signor = sorted({v for src, v in valid if src == "SIGNOR"})
        srcs = sorted({s.split("_")[0] for s in (e.get("sources") or "").split(";") if s})
        out.append({"regulator": e["source_genesymbol"], "regulator_uniprot": e["source"], "gene": e["target_genesymbol"],
                    "sign": +1 if stim else -1, "type": e.get("type", ""), "sources": ";".join(srcs), "signor": "SIGNOR" in (e.get("sources") or ""),
                    "n_pubmed": len(pm), "pubmed": ";".join((pm_signor or pm)[:5]), "dataset": e.get("datasets", "")})
    return out


def build_t3(c):
    """Return (claims, edge_table). SIGNOR-curated signed edges only; approved agents with a recorded action on the regulator."""
    import match as M  # local import: match imports this module's siblings
    from common import OT_URL, graphql

    panel = set(c.genes)
    edges_all = signed_edges(fetch_omnipath(list(panel)), panel)
    with open(RESULTS / "omnipath_signed_edges_all.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(edges_all[0].keys()))
        w.writeheader()
        w.writerows(edges_all)
    edges = [e for e in edges_all if (e["signor"] or not P.T3_REQUIRE_SIGNOR)]
    regs = sorted({e["regulator"] for e in edges})
    log(f"T3: {len(edges_all)} signed edges in total, {len(edges)} SIGNOR-curated, {len(regs)} regulators")
    dg = fetch.fetch_dgidb(regs)
    q = 'query($t:[String!]!){ mapIds(queryTerms:$t, entityNames:["target"]){ mappings { term hits { id name entity } } } }'
    sym2ens = {}
    for b in chunks(regs, 40):
        d = graphql("ot", OT_URL, q, {"t": b})
        for m in d["data"]["mapIds"]["mappings"]:
            hit = [h for h in (m["hits"] or []) if h["entity"] == "target"]
            if hit:
                sym2ens[m["term"]] = hit[0]["id"]
    ot = fetch.fetch_ot_many(sym2ens.values(), with_homologues=False)
    claims = []
    for e in edges:
        reg, gene, sign = e["regulator"], e["gene"], e["sign"]
        eid = sym2ens.get(reg, "")
        base = M._claim
        edge_note = (f"SIGNOR edge: {reg} {'stimulates' if sign > 0 else 'inhibits'} {gene} ({e['type']}; PMID {e['pubmed']})")
        # Open Targets drug rows on the regulator
        for r in ((ot.get(eid) or {}).get("drugAndClinicalCandidates", {}).get("rows", []) or []):
            d = r["drug"]
            stage = P.max_stage(P.stage_from_ot(d.get("maximumClinicalStage")), P.stage_from_ot(r.get("maxClinicalStage")))
            for m in [m for m in (d.get("mechanismsOfAction") or {}).get("rows", []) if any(t["id"] == eid for t in m["targets"])]:
                cls, eff, raw = M.norm_action("chembl", m["actionType"], text=m["mechanismOfAction"])
                if eff == 0 or stage != P.T3_AGENT_STAGE:
                    continue
                claims.append(base(gene=gene, tier=P.TIER_SIGNED, target_gene=reg, target_ensembl=eid, agent_id=d["id"], agent_name=d["name"],
                                   source="OpenTargets", lineage="ChEMBL", action_class=f"{cls}_of_regulator", effect=sign * eff, action_raw=raw,
                                   mech_text=f"{m['mechanismOfAction']} || {edge_note}", stage=stage,
                                   multi_target=len(m["targets"]) > 1, extra=edge_note + f"; regulator_action_sign={eff}"))
        for i in (dg.get(reg) or {}).get("interactions", []) or []:
            dr = i["drug"]
            cls, eff, raw = M.norm_action("dgidb", None, types=i["interactionTypes"])
            if eff == 0 or (P.T3_AGENT_STAGE == "approved" and not dr.get("approved")):
                continue
            cid = dr["conceptId"] or ""
            claims.append(base(gene=gene, tier=P.TIER_SIGNED, target_gene=reg, target_ensembl=eid,
                               agent_id=cid.split(":", 1)[1] if cid.lower().startswith("chembl:") else "", agent_name=dr["name"], concept_id=cid,
                               source="DGIdb", lineage="|".join(sorted({s["sourceDbName"] for s in i["sources"]})),
                               action_class=f"{cls}_of_regulator", effect=sign * eff, action_raw=raw, stage="approved",
                               mech_text=edge_note, extra=edge_note + f"; regulator_action_sign={eff}"))
    log(f"T3 claims: {len(claims)}")
    return claims, edges_all
