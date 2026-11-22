"""Combine supplement hits and substrate-redirect inhibitor candidates into hits.csv and
suppressor_targets.csv; summarise the literal suppressor LP verification.  No truth-set access."""
from __future__ import annotations

import csv
import os
import pickle
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import protocol as P          # noqa: E402
import hgem_core as C         # noqa: E402
import annotate as A          # noqa: E402

BUILD, RESULTS, SHARED = C.BUILD, C.RESULTS, C.SHARED
STAGE = {4: "approved", 3: "phase3", 2: "phase2", 1: "phase1", 0: "preclinical"}


def load(name):
    with open(BUILD / name, "rb") as f:
        return pickle.load(f)


def fmt(x, nd=4):
    if isinstance(x, float):
        return "" if np.isnan(x) else f"{x:.{nd}g}"
    return x


def main():
    system = C.get_system()
    base = load("baseline.pkl")
    covd = load("coverage.pkl")
    prox = load("suppressor_proxy.pkl")
    ver = load("suppressor_verify.pkl")
    genes, cov = covd["genes"], covd["res"]
    gann = C.gene_annotations()
    rescue_map = C.read_tsv_csv(SHARED / "cdg_gene_rescue_map.csv")
    rows_by_gene = A.gene_rows(rescue_map)

    # ------------------------------------------------------------ literal LP verification of suppressors
    vrows = []
    for r in ver:
        res = [(c, lev, J) for c, lev, J in r["results"] if J == J]
        ref = r["ref"]
        lost = ref - r["J_def"]
        deltas = [(J - r["J0"]) / lost for c, lev, J in res] if lost > 0 else [0.0]
        n_up = sum(1 for d in deltas if d > P.RESTORED_NOISE)
        vrows.append([r["gene"], r["oid"], r["rho"], f"{r['J_def']:.6g}", f"{ref:.6g}", len(res),
                      f"{max(deltas):.3g}", f"{min(deltas):.3g}", n_up])
    with open(RESULTS / "suppressor_lp_verification.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["deficient_gene", "objective", "residual_activity", "J_deficient", "J_wild_type", "n_inhibitions_tested",
                    "max_restored_fraction", "min_restored_fraction", "n_inhibitions_with_restoration_above_noise"])
        w.writerows(vrows)

    # ------------------------------------------------------------ proxy aggregation
    tol, agents = prox["tolerance"], prox["agents"]
    agg = {}
    for p in prox["pairs"]:
        key = (p["gene"], p["target_ens"])
        a = agg.setdefault(key, dict(oids=set(), substrates=set(), rxns=set()))
        a["oids"].add(p["oid"]); a["substrates"].add(p["substrate"]); a["rxns"].add(p["rxn"])

    sup_rows = []
    inhib_hits = []
    lost_n = {g["gene"]: sum(1 for e in cov[g["gene"]]["states"][0.0].values() if e["lost"]) for g in genes if g["gene"] in cov}
    for (gene, T), a in sorted(agg.items()):
        sym = gann[T]["geneSymbols"] or T
        t = tol[T]
        ags = agents.get(T)
        ag_txt = ""
        if ags:
            ag_txt = "; ".join(f"{x['name']} ({x['id']}, phase {x['max_phase']:g})" for x in
                               sorted(ags, key=lambda x: -x["max_phase"]) if x["max_phase"] >= P.CHEMBL_MIN_PHASE)[:600]
        support = len(a["oids"]) / max(1, lost_n[gene])
        sup_rows.append([gene, sym, ";".join(sorted(a["oids"])), f"{support:.3f}", ";".join(sorted(a["substrates"])),
                         ";".join(sorted(a["rxns"]))[:300], str(t["tolerable"]).lower(), fmt(t["min_objective_retained"]),
                         t["worst_objective"], fmt(t["min_biomass_retained"]),
                         "no lookup (not tolerable)" if ags is None and not t["tolerable"] else ("lookup failed" if ags is None else ""),
                         ag_txt, "topological competition + FBA tolerability proxy; LP restoration = 0 by construction"])
        if t["tolerable"] and ags:
            rows = rows_by_gene.get(gene, [])
            labels = " | ".join(r["mechanism_label"] for r in rows)
            for x in ags:
                if x["max_phase"] < P.CHEMBL_MIN_PHASE:
                    continue
                stage = STAGE.get(int(x["max_phase"]), "unknown")
                icls = "approved_drug" if x["max_phase"] >= 4 else "clinical_candidate"
                ev = (f"inhibits {sym} ({x.get('mechanism','')}); {sym} reaction(s) {';'.join(sorted(a['rxns']))[:120]} compete with the deficient "
                      f"{gene} step for {';'.join(sorted(a['substrates']))[:120]}; lost objectives supported: {';'.join(sorted(a['oids']))}; "
                      f"WT tolerability at 90% inhibition: objectives >= {t['min_objective_retained']:.2f}, growth >= {t['min_biomass_retained']:.2f}; "
                      f"source: {x['source']}")
                cav = ["direction-compatible only as substrate redirect (inhibits a non-deficient enzyme)",
                       "not an FBA prediction: in FBA an inhibition cannot raise a maximised flux; competition is topological",
                       "no evidence that the competitor limits flux in CDG tissue; target essentiality and toxicity not assessed beyond the WT model"]
                if stage == "approved":
                    cav.append("approved for another indication; CDG use would be off-label")
                inhib_hits.append(dict(gene=gene, labels=labels, name=x["name"], id=x["id"], icls=icls, stage=stage,
                                       support=support, ev=ev, cav="; ".join(cav), phase=x["max_phase"], target=sym))
    with open(RESULTS / "suppressor_targets.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["deficient_gene", "competitor_target_gene", "supported_lost_objectives", "support_fraction",
                    "competing_substrates", "competitor_reactions", "tolerable_in_wild_type", "min_objective_retained_at_90pct",
                    "worst_objective", "min_biomass_retained_at_90pct", "lookup_note", "approved_or_clinical_inhibitors", "method_note"])
        w.writerows(sup_rows)

    # ------------------------------------------------------------ hits.csv
    with open(BUILD / "hits_supplements.csv", newline="", encoding="utf-8") as f:
        rd = csv.DictReader(f)
        header = rd.fieldnames
        sup_hits = list(rd)
    # ChEMBL / Open Targets identifiers of the supplement agents (build/supplement_agents.csv, optional)
    agent_map = {}
    amap = BUILD / "supplement_agents.csv"
    if amap.exists():
        with open(amap, newline="") as f:
            for r in csv.DictReader(f):
                if r["chembl_id"]:
                    agent_map[r["intervention"]] = (r["chembl_id"], r["max_clinical_stage_label"])
    for r in sup_hits:
        if r["intervention"] in agent_map:
            cid, stg = agent_map[r["intervention"]]
            r["intervention_id"] = f"{cid};{r['intervention_id']}"
            r["evidence_note"] += f"; agent record: {cid} (Open Targets/ChEMBL maximum clinical stage label {stg})"
    by_gene = defaultdict(list)
    for r in sup_hits:
        by_gene[r["gene"]].append(r)
    out = []
    for gene, rs in by_gene.items():
        rs.sort(key=lambda r: int(r["rank_within_gene"]))
        out.extend(rs)
    nsup = {g: len(v) for g, v in by_gene.items()}
    ih_by_gene = defaultdict(list)
    for h in inhib_hits:
        ih_by_gene[h["gene"]].append(h)
    for gene, hs in ih_by_gene.items():
        # rank: higher clinical stage first, then support, then name; duplicates of the same agent keep best support
        best = {}
        for h in hs:
            k = h["name"]
            if k not in best or h["support"] > best[k]["support"]:
                best[k] = h
        hs2 = sorted(best.values(), key=lambda h: (-h["phase"], -h["support"], h["name"]))
        for i, h in enumerate(hs2, start=1):
            out.append(dict(method="metabolic_bypass", gene=gene, mechanism_label=h["labels"], intervention=h["name"],
                            intervention_id=h["id"], intervention_class=h["icls"], max_clinical_stage=h["stage"],
                            mechanism_class="enzyme_inhibition_substrate_redirect", direction_compatible="unresolved",
                            score_name="competition_support_fraction", score_value=fmt(float(h["support"])),
                            rank_within_gene=nsup.get(gene, 0) + i, evidence_note=h["ev"], caveats=h["cav"],
                            source=f"Human-GEM {P.MODEL_TAG} topology + tolerability; {h['target']} inhibitor; protocol {P.PROTOCOL_VERSION}"))
    with open(RESULTS / "hits.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=header)
        w.writeheader()
        for r in out:
            w.writerow({k: r.get(k, "") for k in header})
    print(f"hits.csv rows: {len(out)} (supplement {len(sup_hits)}, inhibitor {len(out)-len(sup_hits)}); "
          f"suppressor_targets rows: {len(sup_rows)}")


if __name__ == "__main__":
    main()
