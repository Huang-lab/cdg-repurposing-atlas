"""Assemble Stage 2a deliverables from a screen: scores_long.csv.gz, scope.json, universe_genes.txt, hits.csv.

Usage: .venv/bin/python -I code/assemble_v2.py <screen name> [--outdir results]
"""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import pickle
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LIB = ROOT.parent / "shared" / "library_v2"
sys.path.insert(0, str(ROOT / "code"))
import cdgx_core as X   # noqa: E402

ROUTE_NAME = {2: "known_transporter", 1: "humangem_genefree_route", 0: "gapfilled_unknown"}


def route_rank(model, ann):
    gap = {a["reaction"] for a in ann if a["route_class"] == "gapfilled_unknown"}
    out = {}
    for m in model.metabolites:
        if m.compartment != "e":
            continue
        best = -1
        for r in m.reactions:
            if len(r.metabolites) < 2:
                continue
            c = r.metabolites[m]
            if not ((c < 0 and r.upper_bound > 0) or (c > 0 and r.lower_bound < 0)):
                continue
            if not any(x.id[:-1] == m.id[:-1] and x.compartment != "e" for x in r.metabolites):
                continue
            rk = 0 if r.id in gap else (2 if r.genes else 1)
            best = max(best, rk)
        out[m.id] = best
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("screen", nargs="+", help="screen names; a later screen replaces the genes it covers")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--gap-weight", type=float, default=1.0, help="multiplier for species whose only uptake route is gap-filled")
    ap.add_argument("--trivial-weight", type=float, default=1.0, help="multiplier for trivial end-product rescues")
    ap.add_argument("--genes-file", default=None, help="attempted genes (symbols); default: universe genes in the model")
    a = ap.parse_args()
    outdir = ROOT / a.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    sc = pickle.load(open(ROOT / "build" / f"screen_{a.screen[0]}.pkl", "rb"))
    tag = sc["tag"]
    model = X.load_model(tag)
    ann = list(csv.DictReader(open(ROOT / "build" / f"cdgx_{tag}_reaction_annotations.tsv"), delimiter="\t"))
    rr = route_rank(model, ann)
    objmet = {o: t for o, t, _ in sc["objectives"]}
    uni = list(csv.DictReader(open(LIB / "gene_universe.csv")))
    ens2sym = {}
    gid = {r["symbol"]: r["ensembl_gene_id"] for r in csv.DictReader(open(ROOT / "extension" / "gene_ids.tsv"), delimiter="\t")}
    hg = {r["geneSymbols"]: r["genes"] for r in csv.DictReader(open(ROOT / "data" / "humangem_v2.1.1" / "genes.tsv"), delimiter="\t")}
    model_genes = {g.id for g in model.genes if g.reactions}
    attempted = []
    for u in uni:
        s = u["hgnc_symbol"]
        e = next((x for x in (u["ensembl_gene_id"], hg.get(s), gid.get(s)) if x and x in model_genes), "")
        if e:
            ens2sym[e] = s
            attempted.append(s)
    # per gene: blocked objectives and restored fractions
    blocked = defaultdict(dict)
    for r in sc["res"]:
        blocked[r["gene"]][r["oid"]] = r
    for name in a.screen[1:]:
        s2 = pickle.load(open(ROOT / "build" / f"screen_{name}.pkl", "rb"))
        for g in s2["cov_genes"]:
            blocked.pop(g, None)
        for r in s2["res"]:
            blocked[r["gene"]][r["oid"]] = r
    lmap = list(csv.DictReader(open(ROOT / "build" / "library_map.csv")))
    sp2ids = defaultdict(list)
    for r in lmap:
        if r["exchange_species"]:
            sp2ids[r["exchange_species"]].append((r["intervention_id"], r["name"]))
    rows, hitrows = [], []
    cdg = {u["hgnc_symbol"] for u in uni if u["in_cdg198"] == "yes"}
    for g, objs in blocked.items():
        sym = ens2sym.get(g)
        if not sym:
            continue
        n = len(objs)
        agg = defaultdict(lambda: [0.0, False, {}])
        for oid, r in objs.items():
            for sp, f in r["restored"].items():
                agg[sp][0] += f / n
                agg[sp][2][oid] = f
                if objmet.get(oid, "")[:-1] != sp[:-1]:
                    agg[sp][1] = True
        ranked = []
        for sp, (mean, bypass, per) in agg.items():
            if mean < 1e-4:
                continue
            rk = max(rr.get(sp, 0), 0)
            w = (1.0 if bypass else a.trivial_weight) * (a.gap_weight if rk == 0 else 1.0)
            if w * mean < 1e-4:
                continue
            score = round(w * mean, 4) + (1e-5 if bypass else 0.0) + 1e-6 * rk
            ranked.append((score, sp, mean, bypass, rk, per))
        ranked.sort(key=lambda x: (-x[0], x[1]))
        for i, (score, sp, mean, bypass, rk, per) in enumerate(ranked, 1):
            for iid, name in sp2ids.get(sp, []):
                rows.append(dict(gene=sym, intervention_id=iid, score=f"{score:.7f}", direction_ok="yes",
                                 species=sp, mean_restored=f"{mean:.4f}", true_bypass=bypass, route=ROUTE_NAME[rk],
                                 n_blocked=n))
            if sym in cdg and mean >= 0.5:
                iid, name = sp2ids[sp][0] if sp2ids.get(sp) else ("", sp)
                hitrows.append(dict(
                    method="metabolic_bypass_v2", gene=sym, mechanism_label=f"{sym}-CDG", intervention=name,
                    intervention_id=";".join(x for x, _ in sp2ids.get(sp, [])), intervention_class="nutrient",
                    max_clinical_stage="nutrient_supplement", mechanism_class="bypass_supplementation",
                    direction_compatible="yes", score_name="mean_restored_fraction_strict_KO_blocked", score_value=f"{mean:.4f}",
                    rank_within_gene=i,
                    evidence_note=f"FBA strict knockout, {n} blocked objective(s); restored fraction per objective: "
                                  + ";".join(f"{o}:{f:.2f}" for o, f in sorted(per.items()))
                                  + f"; {'true bypass' if bypass else 'trivial end-product rescue'}; uptake route {ROUTE_NAME[rk]}; model species {sp}",
                    caveats="FBA has no kinetics, transporter saturation, dose, tissue exposure or toxicity; uptake capped at 15x the objective flux; strict knockout (isozymes not buffering); a hit is a hypothesis",
                    source=f"Human-GEM v2.1.1 + cdgx extension ({tag}); protocol {sc.get('protocol', '2.0-stage2a')}"))
    with gzip.open(outdir / "scores_long.csv.gz", "wt", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["gene", "intervention_id", "score", "direction_ok", "species", "mean_restored",
                                          "true_bypass", "route", "n_blocked"])
        w.writeheader(); w.writerows(rows)
    if a.genes_file:
        attempted = [l.strip() for l in open(a.genes_file) if l.strip()]
    (outdir / "universe_genes.txt").write_text("\n".join(sorted(set(attempted))) + "\n")
    scope = dict(genes_file="universe_genes.txt", libraries=["L_nutr"],
                 mechanism_classes=["product_replacement_or_bypass", "cofactor_or_vitamin_responsive", "transport_or_uptake_support"],
                 notes=f"Flux balance bypass screen on Human-GEM v2.1.1 + cdgx extension ({tag}); genes attempted = universe genes "
                       "with at least one reaction in the extended model; scores only for genes with an objective blocked in the strict "
                       "knockout; unlisted pairs are unscored (tied at the minimum). "
                       f"gap_weight={a.gap_weight}, trivial_weight={a.trivial_weight}.")
    json.dump(scope, open(outdir / "scope.json", "w"), indent=1)
    with open(outdir / "hits.csv", "w", newline="") as f:
        cols = ["method", "gene", "mechanism_label", "intervention", "intervention_id", "intervention_class", "max_clinical_stage",
                "mechanism_class", "direction_compatible", "score_name", "score_value", "rank_within_gene", "evidence_note", "caveats", "source"]
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(hitrows)
    print(f"scores rows {len(rows)}, genes scored {len({r['gene'] for r in rows})}, attempted {len(set(attempted))}, "
          f"genes with blocked objective {len(blocked)}, CDG hit rows {len(hitrows)} over {len({h['gene'] for h in hitrows})} genes")


if __name__ == "__main__":
    main()
