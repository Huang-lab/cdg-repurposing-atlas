"""Write results/: scores_long.csv.gz (primary, strict isozyme rule), scores_long_relaxed.csv.gz (sensitivity), scope.json,
universe_genes.txt, hits.csv (CDG genes), lever and accumulation tables, universe summary.

Usage: .venv/bin/python -I code/make_results.py [--tag primary] [--outdir results]
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import acc_screen as SC  # noqa: E402
import acc_system as AS  # noqa: E402
import assemble as A  # noqa: E402

SHARED = ROOT.parent / "shared"
STAGE = {4: "approved", 3: "phase3", 2: "phase2", 1: "phase1"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="primary")
    ap.add_argument("--outdir", default=str(ROOT / "results"))
    ap.add_argument("--tol", default=str(ROOT / "build" / "tolerance.json"))
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    recs = A.load_final(a.tag)
    tol = A.load_tolerance(a.tol)
    s = AS.get_system()
    family_sets = {frozenset(s["sym2ens"][x] for x in syms if x in s["sym2ens"]) for syms in SC.FAMILY_LEVER.values()}
    gi = A.gene_info()
    genes = sorted(recs)
    (out / "universe_genes.txt").write_text("\n".join(genes) + "\n", encoding="utf-8")
    scope = {"genes_file": "universe_genes.txt", "libraries": ["L_drug"], "mechanism_classes": ["substrate_reduction_or_blocking"],
             "notes": "Substrate reduction and by-product blocking by flux balance on the frozen extended Human-GEM (strict knockout state, or the 10 % "
                      "residual state when the knockout allows no growth; forced inputs, minimum forced accumulation, reaction levers, ChEMBL inhibitor mapping). genes_file lists all 723 genes screened, "
                      "including the genes without a metabolite that piles up, which receive no score. Pairs without a beneficial lever are unscored."}
    (out / "scope.json").write_text(json.dumps(scope, indent=1), encoding="utf-8")
    strict = A.build_pairs(recs, tol, "strict", family_sets=family_sets)
    relaxed = A.build_pairs(recs, tol, "relaxed", family_sets=family_sets)
    n1 = A.write_scores(strict, out / "scores_long.csv.gz", gi)
    n2 = A.write_scores(relaxed, out / "scores_long_relaxed.csv.gz", gi)
    drugs, d2g, g2d, d2act = A.load_drugs()
    # lever and accumulation tables
    mech = {}
    with open(ROOT / "build" / "drug_targets.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            mech[(r["intervention_id"], r["ensembl"])] = r["mechanism"]
    ens2sym = s["sym_of"]
    with open(out / "levers.csv", "w", newline="", encoding="utf-8") as f, open(out / "accumulation_by_gene.csv", "w", newline="", encoding="utf-8") as g:
        w = csv.writer(f)
        w.writerow(["gene", "accumulating_metabolite", "A_state", "A_wt", "lever_genes", "steps", "reactions", "strict_addressable",
                    "n_reactions_blocked", "A_at_100", "benefit_100", "benefit_50", "wt_growth_kept_100", "wt_growth_kept_50", "infeasible"])
        w2 = csv.writer(g)
        w2.writerow(["gene", "in_cdg198", "n_blocked_reactions", "growth_state", "n_candidates", "n_accumulating", "accumulating",
                     "n_levers_evaluated", "n_beneficial_levers", "n_scored_pairs_strict", "n_scored_pairs_relaxed"])
        npairs_s = Counter(k[0] for k in strict)
        npairs_r = Counter(k[0] for k in relaxed)
        for gene in genes:
            r = recs[gene]
            nlev = nben = 0
            for acc in r["accumulating"]:
                for lev in acc["levers"]:
                    nlev += 1
                    b = lev.get("benefit100")
                    if b is not None and b > A.BENEFIT_MIN:
                        nben += 1
                    t = tol.get(A.lever_key(lev["genes"]), {})
                    w.writerow([gene, f"{acc['name']}[{acc['comp']}]", f"{acc['A_state']:.5g}", f"{acc['A_wt']:.3g}", ";".join(lev["symbols"]), lev["steps"],
                                ";".join(lev["rxns"][:5]), int(lev["strict_addressable"]), lev["n_blocked_rxn"], lev.get("A100"), b,
                                lev.get("benefit50"), t.get("ret100"), t.get("ret50"), int(bool(lev.get("infeasible")))])
            w2.writerow([gene, gi.get(gene, {}).get("in_cdg198", ""), r["n_blocked"], f"{r['B_state']:.4f}", r["n_candidates"], len(r["accumulating"]),
                         "; ".join(f"{x['name']}[{x['comp']}] {x['A_state']:.3g}" for x in r["accumulating"][:6]), nlev, nben,
                         npairs_s.get(gene, 0), npairs_r.get(gene, 0)])
    # hits.csv for the CDG genes
    rescue = {}
    with open(SHARED / "cdg_gene_rescue_map.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rescue[r["gene"]] = r
    rows = []
    by_gene = defaultdict(list)
    for (gene, d), p in strict.items():
        if gi.get(gene, {}).get("in_cdg198") == "yes":
            by_gene[gene].append(p)
    for gene, ps in by_gene.items():
        ps.sort(key=lambda x: (-x["score"], x["drug"]))        # ties by drug id: the order must not depend on the hash seed
        for rank, p in enumerate(ps, 1):
            d = p["drug"]
            ph = int(drugs[d]["phase"])
            lever_ens = [e for e in d2g[d] if ens2sym.get(e) in p["lever_genes"].split(";")]
            mtext = "; ".join(sorted({mech.get((d, e), "") for e in lever_ens if mech.get((d, e))}))[:200]
            fam = "SGLT" in p["lever_genes"] or "SLC5A" in p["lever_genes"] and p["steps"] >= 2 and "MCX_UPT" in p["lever_rxns"]
            note = (f"Strict knockout of {gene}; {p['metabolite']} is forced to pile up ({p['A_state']:.3g} mmol/gDW/h under the declared forced inputs, "
                    f"wild type 0); lever {p['lever_genes']} ({p['steps']} reaction steps from the metabolite; reactions {p['lever_rxns']}) lowers "
                    f"the accumulation by {p['benefit']:.0%} at {p['level']:.0%} inhibition; the wild type keeps "
                    f"{'n/a' if p['ret100'] is None else format(p['ret100'], '.0%')} of its growth at 100 % and "
                    f"{'n/a' if p['ret50'] is None else format(p['ret50'], '.0%')} at 50 %; ChEMBL mechanism: {mtext}")
            rows.append(dict(method="accumulation_v2", gene=gene, mechanism_label=rescue.get(gene, {}).get("mechanism_label", ""),
                             intervention=drugs[d]["name"], intervention_id=d,
                             intervention_class="approved_drug" if ph >= 4 else "clinical_candidate",
                             max_clinical_stage=STAGE.get(ph, "unknown"),
                             mechanism_class="metabolite_lowering" if "MCX_UPT" in p["lever_rxns"] else "enzyme_inhibition_substrate_redirect",
                             direction_compatible="yes" if gi.get(gene, {}).get("default_direction", "LoF") == "LoF" else "unresolved",
                             score_name="lever_score", score_value=f"{p['score']:.3f}", rank_within_gene=rank, evidence_note=note,
                             caveats="Flux balance hypothesis on a lumped model with declared forced inputs and no kinetics; paralogs assumed expressed "
                                     "(strict isozyme rule); knockout state (10 % residual state when the knockout allows no growth); not a recommendation"
                                     + ("; the gene-free 1,5-anhydroglucitol uptake route is attributed to the SGLT family by analogy "
                                        "(truth-motivated, see MOTIVATED_BY_TRUTH.csv)" if "MCX_UPT" in p["lever_rxns"] else ""),
                             source="accumulation_v2 (ChEMBL drug-mechanism records, frozen extended Human-GEM)"))
    rows.sort(key=lambda r: (r["gene"], r["rank_within_gene"]))
    fields = ["method", "gene", "mechanism_label", "intervention", "intervention_id", "intervention_class", "max_clinical_stage", "mechanism_class",
              "direction_compatible", "score_name", "score_value", "rank_within_gene", "evidence_note", "caveats", "source"]
    with open(out / "hits.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    acc_genes = [g for g in genes if recs[g]["accumulating"]]
    lev_genes = sorted({k[0] for k in strict})
    summary = dict(genes_screened=len(genes), genes_with_accumulation=len(acc_genes), genes_with_beneficial_lever_and_drug_strict=len(lev_genes),
                   genes_with_beneficial_lever_and_drug_relaxed=len({k[0] for k in relaxed}),
                   accumulating_metabolites=sum(len(recs[g]["accumulating"]) for g in genes),
                   scored_pairs_strict=n1, scored_pairs_relaxed=n2, distinct_drugs_strict=len({k[1] for k in strict}),
                   cdg_genes_screened=sum(1 for g in genes if gi.get(g, {}).get("in_cdg198") == "yes"),
                   cdg_genes_with_accumulation=sum(1 for g in acc_genes if gi.get(g, {}).get("in_cdg198") == "yes"),
                   cdg_genes_with_scored_pairs=len({r["gene"] for r in rows}), genes_with_accumulation_list=acc_genes,
                   genes_with_scored_pairs_list=lev_genes, lethal_states=[g for g in genes if recs[g]["B_state"] < 1e-9])
    (out / "universe_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if not k.endswith("_list")}, indent=1))


if __name__ == "__main__":
    main()
