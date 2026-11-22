"""Substrate-redirect candidates for deficient states (proxy for the suppressor screen).

Why a proxy: in flux balance analysis the objective is a MAXIMISED flux, and an inhibition only tightens
a bound, so it can never raise the maximum (verified exhaustively on several states, see
build/suppressor_verify.pkl).  A substrate-redirect rationale needs enzyme kinetics (competition for a
shared substrate pool), which FBA does not represent.  The proxy therefore does three things:

 1. topology: for every deficient state (strict knockout, lost objective j), take the non-hub substrates of
    the deficient reactions that carry wild-type flux for j, and list the OTHER gene-annotated reactions that
    consume the same substrate (competitors);
 2. FBA tolerability: a single-gene inhibitor of a competitor is "tolerable" if, with the gene's reactions
    held at 10 % pooled activity (90 % inhibition), the wild-type model keeps >= 90 % of its growth and
    >= 80 % of every precursor objective;
 3. agents: genes of tolerable competitors are mapped to approved / clinical-stage inhibitors
    (ChEMBL mechanism endpoint, action_type INHIBITOR; Open Targets fallback when ChEMBL is unavailable).

These are hypotheses about substrate redirect only; they are not FBA predictions.
"""
from __future__ import annotations

import multiprocessing as mp
import os
import pickle
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import protocol as P          # noqa: E402
import hgem_core as C         # noqa: E402
import annotate as A          # noqa: E402
import workers as W           # noqa: E402
import workers_suppressor as WS   # noqa: E402
import agents as AG           # noqa: E402

BUILD = C.BUILD
EXCLUDED_SUBSYSTEMS = {"Exchange/demand reactions", "Artificial reactions", "Pool reactions", "Isolated",
                       "Added demand (this study)", "Miscellaneous"}


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def main():
    agents_only = "--agents-only" in sys.argv
    system = C.get_system()
    with open(BUILD / "baseline.pkl", "rb") as f:
        base = pickle.load(f)
    with open(BUILD / "coverage.pkl", "rb") as f:
        covd = pickle.load(f)
    genes, cov = covd["genes"], covd["res"]
    gann = C.gene_annotations()
    S = system["S"]
    Sr, Sc = S.tocsr(), S.tocsc()
    hubs = A.hub_metabolites(system, P.HUB_DEGREE)
    rxn_info = system["rxn_info"]
    lb, ub = system["lb"], system["ub"]
    ridx_genes = system["rxn_genes"]
    gprko = system["gene_rxn_gprko"]

    # reaction -> single-gene targets whose inhibition disables it
    rxn_targets = defaultdict(set)
    for ens, cols in gprko.items():
        for c in cols:
            rxn_targets[c].add(ens)

    if agents_only:
        prev = pickle.load(open(BUILD / "suppressor_proxy.pkl", "rb"))
        pairs, tol = prev["pairs"], prev["tolerance"]
        targets = sorted({p["target_ens"] for p in pairs})
        log("agents-only mode: reusing", len(pairs), "competitor records")
    pairs = pairs if agents_only else []   # one record per (deficient gene, lost objective, substrate, competitor reaction, target gene)
    for g in ([] if agents_only else genes):
        gene = g["gene"]
        if not g["cols"] or gene not in cov:
            continue
        ko = cov[gene]["states"][0.0]
        gcols = set(g["cols"])
        gens = {g["ensembl_model"]}
        for oid, ev in ko.items():
            if not ev["lost"]:
                continue
            v_ref = base["objectives"][oid]["v_ref"]
            if v_ref is None:
                continue
            for c in g["cols"]:
                v = v_ref[c]
                if abs(v) <= P.FLUX_TOL:
                    continue
                rows = Sc.indices[Sc.indptr[c]:Sc.indptr[c + 1]]
                coefs = Sc.data[Sc.indptr[c]:Sc.indptr[c + 1]]
                for i, a in zip(rows, coefs):
                    if a * np.sign(v) >= 0 or int(i) in hubs:
                        continue
                    sname = system["met_info"][i]["name"]
                    # competitors: other gene-annotated reactions consuming this metabolite
                    for j, cj in zip(Sr.indices[Sr.indptr[i]:Sr.indptr[i + 1]], Sr.data[Sr.indptr[i]:Sr.indptr[i + 1]]):
                        if j in gcols or not ridx_genes[j]:
                            continue
                        if rxn_info[j]["subsystem"] in EXCLUDED_SUBSYSTEMS:
                            continue
                        if not ((cj < 0 and ub[j] > 0) or (cj > 0 and lb[j] < 0)):
                            continue
                        for T in rxn_targets.get(int(j), ()):
                            if T in gens:
                                continue
                            pairs.append(dict(gene=gene, oid=oid, substrate=sname, rxn=system["rxn_ids"][j],
                                              rxn_subsystem=rxn_info[j]["subsystem"], target_ens=T))
    log(f"candidate competitor records: {len(pairs)}")
    targets = sorted({p["target_ens"] for p in pairs})
    log(f"unique competitor target genes: {len(targets)}")

    # tolerability in WT (parallel)
    if not agents_only:
        tasks = [(gann[T]["geneSymbols"] or T, gprko[T]) for T in targets]
        ctx = mp.get_context("spawn")
        tol = {}
        t0 = time.time()
        with ProcessPoolExecutor(max_workers=int(os.environ.get("CDG_WORKERS", "9")), mp_context=ctx,
                                 initializer=W.init_worker, initargs=(system, base, [])) as ex:
            for T, r in zip(targets, ex.map(WS.task_tolerance, tasks, chunksize=1)):
                r["tolerable"] = bool(r["min_objective_retained"] >= P.SUPPRESSOR_OBJECTIVE_RETAIN
                                      and r["min_biomass_retained"] >= P.SUPPRESSOR_BIOMASS_RETAIN)
                tol[T] = r
        log(f"tolerability done in {time.time()-t0:.0f}s; tolerable targets: {sum(1 for r in tol.values() if r['tolerable'])}")

    # agents for tolerable targets (ChEMBL REST first, Open Targets fallback per target)
    use_chembl = True      # always try ChEMBL REST first per target (one 25 s attempt); Open Targets is the per-target fallback
    from concurrent.futures import ThreadPoolExecutor

    def lookup(T):
        sym = gann[T]["geneSymbols"]
        errs = []
        if use_chembl:
            try:
                return T, AG.chembl_inhibitors(sym, gann[T]["geneUniProtID"])
            except AG.Unavailable as e:
                errs.append(str(e))
        try:
            return T, AG.ot_inhibitors(sym, T)
        except AG.Unavailable as e2:
            errs.append(str(e2))
        log("agent lookup failed for", sym, errs)
        return T, None

    todo = [T for T in targets if tol[T]["tolerable"]]
    agents = {}
    with ThreadPoolExecutor(max_workers=4) as tp:
        for T, res in tp.map(lookup, todo):
            agents[T] = res
    # targets that have inhibitors: re-query ChEMBL REST (up to 6 attempts) so that the reported records are ChEMBL's
    for T, v in list(agents.items()):
        if v and not v[0]["source"].startswith("ChEMBL"):
            for attempt in range(6):
                try:
                    cv = AG.chembl_inhibitors(gann[T]["geneSymbols"], gann[T]["geneUniProtID"])
                    if cv:
                        agents[T] = cv
                    break
                except AG.Unavailable:
                    time.sleep(5)
    log(f"agent lookups: {len(todo)} targets; with >=1 inhibitor record: {sum(1 for v in agents.values() if v)}; "
        f"ChEMBL-sourced: {sum(1 for v in agents.values() if v and v[0]['source'].startswith('ChEMBL'))}")
    with open(BUILD / "suppressor_proxy.pkl", "wb") as f:
        pickle.dump(dict(pairs=pairs, tolerance=tol, agents=agents, chembl_rest_used=use_chembl), f)
    log("saved suppressor_proxy.pkl")


if __name__ == "__main__":
    main()
