"""Assemble scores from the stage A records and the tolerability table (stage B).

Score of a (gene, drug) pair = best lever over every accumulating metabolite of the gene:
    1000 * benefit + 100 * tolerated + 10 / steps + 4 * max_phase / 4 + 1 / n_model_targets
benefit    relative reduction of the minimum forced accumulation at the chosen inhibition level (1.0 if the wild type tolerates a
           100 % inhibition of the lever, else 0.5 if it tolerates 50 %, else the 50 % value of an intolerable lever);
tolerated  1 when the wild type keeps at least TOL of its growth at that level;
steps      reaction steps between the lever and the accumulating metabolite (closer is better);
the last two terms are documented tie-breaks (clinical stage of the drug, selectivity for the metabolic model's genes).
A drug is eligible for a lever when it hits every gene of the lever's isozyme group ('strict', primary) or any gene of it ('relaxed',
sensitivity only).
"""
from __future__ import annotations

import csv
import gzip
import io
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

TOL = 0.90
BENEFIT_MIN = 1e-3
SHARED = ROOT.parent / "shared"


def load_parts(tag="primary"):
    recs = {}
    for f in sorted((ROOT / "build" / f"acc_parts_{tag}").glob("*.json")):
        r = json.loads(f.read_text())
        recs[r["gene"]] = r
    return recs


def load_final(ko_tag="primary", res_tag=None):
    """One record per gene: the strict knockout state, or the 10 % residual state when the knockout allows no growth."""
    res_tag = res_tag or ("res10" if ko_tag == "primary" else f"{ko_tag}_res10")
    ko = load_parts(ko_tag)
    try:
        rs = load_parts(res_tag)
    except FileNotFoundError:
        rs = {}
    out = {}
    for g, r in ko.items():
        if r["B_state"] > 1e-9:
            r = dict(r, state_used="ko")
        elif g in rs and rs[g]["B_state"] > 1e-9:
            r = dict(rs[g], state_used="res10", B_state_ko=r["B_state"])
        else:
            continue                                  # neither state allows growth: the gene is not handled and not in the scope
        out[g] = r
    return out


def load_final_with_fallback(tag, fallback="primary"):
    """Records of a restricted sensitivity run; genes that the variant did not screen keep their primary record."""
    base = load_final(fallback)
    base.update(load_final(tag))
    return base


def load_tolerance(path=None):
    p = Path(path or ROOT / "build" / "tolerance.json")
    return json.loads(p.read_text()) if p.exists() else {}


def lever_key(genes):
    return "|".join(sorted(genes))


def load_drugs():
    drugs = {}
    with open(SHARED / "library_v2" / "L_drug.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            drugs[r["intervention_id"]] = dict(name=r["name"], chembl=r["chembl_id"], phase=float(r["max_phase"] or 0))
    d2g, d2act = defaultdict(set), defaultdict(set)
    with open(ROOT / "build" / "drug_targets.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["ensembl"]:
                d2g[r["intervention_id"]].add(r["ensembl"])
                d2act[r["intervention_id"]].add(r["action_type"])
    g2d = defaultdict(set)
    for d, gs in d2g.items():
        for g in gs:
            g2d[g].add(d)
    return drugs, d2g, g2d, d2act


def eligible(U, g2d, d2g, rule, family=None):
    sets = [g2d.get(g, set()) for g in U]
    if family:                                   # family-level lever (gene-free uptake route attributed by analogy)
        return set().union(*sets) if sets else set()
    if rule == "strict":
        return set.intersection(*sets) if sets and all(sets) else set()
    return set().union(*sets)


def build_pairs(recs, tol, rule="strict", tol_threshold=TOL, max_steps=99, family_sets=None):
    """Return {(gene, drug): best record}."""
    drugs, d2g, g2d, _ = load_drugs()
    family_sets = family_sets or set()
    best = {}
    for gene, rec in recs.items():
        for acc in rec.get("accumulating", []):
            for lev in acc["levers"]:
                b100 = lev.get("benefit100")
                if b100 is None or b100 <= BENEFIT_MIN or lev["steps"] > max_steps:
                    continue
                key = lever_key(lev["genes"])
                t = tol.get(key, {})
                r100, r50 = t.get("ret100"), t.get("ret50")
                if r100 is not None and r100 >= tol_threshold:
                    ben, tolerated, level = b100, 1, 1.0
                elif r50 is not None and r50 >= tol_threshold and lev.get("benefit50") is not None:
                    ben, tolerated, level = lev["benefit50"], 1, 0.5
                else:
                    ben, tolerated, level = (lev.get("benefit50") if lev.get("benefit50") is not None else 0.5 * b100), 0, 0.5
                is_family = frozenset(lev["genes"]) in family_sets
                for d in eligible(lev["genes"], g2d, d2g, rule, family=is_family):
                    if d not in drugs:
                        continue
                    nt = max(1, len(d2g[d]))
                    score = (1000.0 * ben + 100.0 * tolerated + 10.0 / lev["steps"] + 4.0 * drugs[d]["phase"] / 4.0 + 1.0 / nt)
                    cur = best.get((gene, d))
                    if cur is None or score > cur["score"]:
                        best[(gene, d)] = dict(gene=gene, drug=d, score=score, benefit=ben, level=level, tolerated=tolerated,
                                               steps=lev["steps"], metabolite=f"{acc['name']}[{acc['comp']}]", A_state=acc["A_state"],
                                               lever_genes=";".join(lev["symbols"]), lever_rxns=";".join(lev["rxns"][:4]),
                                               ret100=r100, ret50=r50, strict=int(set(lev["genes"]) <= d2g[d]),
                                               n_model_targets=nt)
    return best


def write_scores(best, out_path, gene_info):
    drugs, *_ = load_drugs()
    rows = sorted(best.values(), key=lambda r: (r["gene"], -r["score"], r["drug"]))
    with open(out_path, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz, \
            io.TextIOWrapper(gz, encoding="utf-8", newline="") as f:          # mtime 0: the archive bytes are reproducible
        w = csv.writer(f)
        w.writerow(["gene", "intervention_id", "score", "direction_ok", "drug", "benefit", "inhibition_level", "tolerated", "steps",
                    "accumulating_metabolite", "lever_genes", "lever_reactions", "wt_growth_kept_at_100", "wt_growth_kept_at_50"])
        for r in rows:
            dirok = "yes" if gene_info.get(r["gene"], {}).get("default_direction", "LoF") == "LoF" else "unresolved"
            w.writerow([r["gene"], r["drug"], f"{r['score']:.4f}", dirok, drugs[r["drug"]]["name"], f"{r['benefit']:.4f}", r["level"],
                        r["tolerated"], r["steps"], r["metabolite"], r["lever_genes"], r["lever_rxns"],
                        "" if r["ret100"] is None else f"{r['ret100']:.3f}", "" if r["ret50"] is None else f"{r['ret50']:.3f}"])
    return len(rows)


def gene_info():
    out = {}
    with open(SHARED / "library_v2" / "gene_universe.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            out[r["hgnc_symbol"]] = r
    return out
