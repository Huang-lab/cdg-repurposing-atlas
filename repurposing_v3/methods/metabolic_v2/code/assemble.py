"""Assemble gene_coverage.csv, rescue_matrix.csv and the supplement part of hits.csv.

No truth-set access.  Inputs: build/baseline.pkl, build/coverage.pkl, build/rescue.pkl.
"""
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
import screen as S            # noqa: E402
from run_pipeline import GLYCO_SUBSYSTEMS   # noqa: E402

BUILD, RESULTS, SHARED = C.BUILD, C.RESULTS, C.SHARED


def load(name):
    with open(BUILD / name, "rb") as f:
        return pickle.load(f)


def write_csv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def fmt(x, nd=4):
    if x is None:
        return ""
    if isinstance(x, float):
        if np.isnan(x):
            return ""
        return f"{x:.{nd}g}"
    return x


def main():
    system = C.get_system()
    base = load("baseline.pkl")
    covd = load("coverage.pkl")
    resd = load("rescue.pkl")
    effd = load("efficiency.pkl")
    genes, cov = covd["genes"], covd["res"]
    rescue_map = C.read_tsv_csv(SHARED / "cdg_gene_rescue_map.csv")
    rows_by_gene = A.gene_rows(rescue_map)
    universe = {r["gene"]: r for r in C.read_tsv_csv(SHARED / "cdg_gene_universe_v2.csv")}
    gann = C.gene_annotations()
    objectives = list(system["demand_cols"].keys())
    Bmin = base["B_min"]
    RESULTS.mkdir(exist_ok=True)

    # ------------------------------------------------------------------ gene coverage
    header = ["gene", "mechanism_labels", "pathway_category", "ensembl_universe", "ensembl_model", "map_method",
              "status", "defect_class", "n_reactions_annotated", "n_reactions_gpr_knockout", "gpr_buffered",
              "reaction_ids", "reaction_subsystems", "n_glycosylation_subsystem_reactions", "growth_ratio_KO",
              "growth_lethal_KO", "n_lost_KO", "n_lost_residual10", "n_lost_KO_gpr_aware",
              "lost_objectives_KO", "lost_objectives_residual10", "lost_objectives_KO_gpr_aware", "note"]
    header += [f"KO:{o}" for o in objectives] + [f"R10:{o}" for o in objectives]
    cov_rows = []
    status_of = {}
    for g in genes:
        gene = g["gene"]
        rows = rows_by_gene.get(gene, [])
        labels = " | ".join(r["mechanism_label"] for r in rows)
        cat = " | ".join(sorted({r["pathway_category"] for r in rows}))
        base_row = [gene, labels, cat, g["ensembl_universe"], g["ensembl_model"], g["map_method"]]
        if not g["cols"] or gene not in cov:
            status = "not_modelled"
            status_of[gene] = status
            cov_rows.append(base_row + [status, "", 0, 0, "", "", "", 0, "", "", "", "", "", "", "", "",
                                       "gene absent from Human-GEM v2.1.1"] + [""] * (2 * len(objectives)))
            continue
        r = cov[gene]
        ko, r10, gko = r["states"][0.0], r["states"][P.RESIDUAL_ACTIVITY], r["gprko"]
        lost_ko = [o for o in objectives if o in ko and ko[o]["lost"]]
        lost_10 = [o for o in objectives if o in r10 and r10[o]["lost"]]
        lost_gko = [o for o in objectives if o in gko and gko[o]["lost"]]
        lethal = r["B_ko"] < Bmin
        cols = g["cols"]
        rxn_ids = [system["rxn_ids"][c] for c in cols]
        subs = sorted({system["rxn_info"][c]["subsystem"] for c in cols})
        n_gly = sum(1 for c in cols if system["rxn_info"][c]["subsystem"] in GLYCO_SUBSYSTEMS)
        buffered = len(g["cols_gprko"]) < len(cols)
        if lost_ko:
            status = "modelled_defect"
            if lethal:
                dclass = "defect_with_growth_lethal_knockout"
            elif not lost_gko:
                dclass = "defect_only_when_isozymes_also_removed"
            else:
                dclass = "precursor_defect"
        else:
            status = "modelled_no_defect"
            dclass = ""
        note = ""
        if status == "modelled_no_defect" and n_gly == 0:
            note = "annotated only to non-glycosylation reactions in the model"
        elif status == "modelled_no_defect":
            note = "glycosylation-related reaction(s) present but no loss of the modelled precursors (downstream step, alternative route or gene-free reaction)"
        status_of[gene] = status
        row = base_row + [status, dclass, len(cols), len(g["cols_gprko"]), str(buffered).lower(),
                          ";".join(rxn_ids[:15]) + ("..." if len(rxn_ids) > 15 else ""), " | ".join(subs[:6]),
                          n_gly, fmt(r["B_ko"] / base["B_wt"]), str(lethal).lower(), len(lost_ko), len(lost_10),
                          len(lost_gko), ";".join(lost_ko), ";".join(lost_10), ";".join(lost_gko), note]
        row += [fmt(ko[o]["ratio"]) if o in ko else "" for o in objectives]
        row += [fmt(r10[o]["ratio"]) if o in r10 else "" for o in objectives]
        cov_rows.append(row)
    write_csv(RESULTS / "gene_coverage.csv", header, cov_rows)

    # ------------------------------------------------------------------ rescue matrix
    cand_info = {c: mi for c, mi in resd["cand_info"]}
    cat_cache = {c: A.categorize(mi) for c, mi in cand_info.items()}
    gapfill = system.get("gapfill_uptake", {})
    gap_cols = {system["ridx"][ex] for ex in gapfill}

    def implausible(c):
        cat = cat_cache[c][0]
        nl = cand_info[c]["name"].lower()
        return cat in P.EXCLUDE_FROM_HITS or any(pat in nl for pat in P.EXCLUDE_NAME_PATTERNS)

    def uptake_route(c):
        return "gap_filled_passive" if c in gap_cols else "in_model"
    hubs = A.hub_metabolites(system)
    gene_by_name = {g["gene"]: g for g in genes}
    route_cache = {}
    path_cache = {}

    def route_set(gene, oid):
        key = (gene, oid)
        if key not in route_cache:
            v_ref = base["objectives"][oid]["v_ref"]
            route_cache[key] = A.route_downstream(system, v_ref, gene_by_name[gene]["cols"], hubs) if v_ref is not None else set()
        return route_cache[key]

    obj_met_name = {oid: system["met_info"][system["midx"][mid]]["name"].lower() for oid, mid, _ in P.OBJECTIVES}

    # restored[(gene, rho)][oid][col] = f
    restored = defaultdict(lambda: defaultdict(dict))
    for r in resd["out"]:
        restored[(r["gene"], r["rho"])][r["oid"]] = r["restored"]

    mat_header = ["gene", "residual_activity", "objective", "objective_mode", "J_wt_reference", "J_deficient",
                  "defect_fraction", "intervention", "model_metabolite", "exchange_reaction", "intervention_id",
                  "category", "needs_prodrug_or_transporter", "uptake_route", "excluded_from_hits", "route_class", "restored_fraction",
                  "mean_restored_over_lost_objectives", "wt_capacity_ratio_with_supplement"]
    mat_rows = []
    agg = {}        # (gene, rho, col) -> dict
    for (gene, rho), per_obj in restored.items():
        st = cov[gene]["states"][rho]
        lost = [o for o in objectives if o in st and st[o]["lost"]]
        cols_all = set()
        for oid in per_obj:
            cols_all.update(per_obj[oid].keys())
        for c in cols_all:
            fs = {oid: per_obj.get(oid, {}).get(c, 0.0) for oid in lost}
            mean_f = float(np.mean(list(fs.values()))) if lost else 0.0
            mi = cand_info[c]
            cat, icls, needs, note = cat_cache[c]
            # route class: trivial if the candidate is the objective itself or a downstream route metabolite
            nm = mi["name"].lower()
            votes = []
            for oid, f in fs.items():
                if f <= 0:
                    continue
                trivial = (nm == obj_met_name[oid]) or (nm in route_set(gene, oid))
                votes.append(trivial)
            route_class = "trivial_downstream" if votes and sum(votes) >= len(votes) / 2.0 else "true_bypass"
            agg[(gene, rho, c)] = dict(fs=fs, mean=mean_f, route=route_class)
            for oid, f in fs.items():
                if f <= 0:
                    continue
                ev = st[oid]
                mat_rows.append([gene, rho, oid, ev["mode"], fmt(ev["J_ref"]), fmt(ev["J_def"]), fmt(1 - ev["ratio"]),
                                 A.standard_name(mi["name"]), mi["name"], system["rxn_ids"][c], A.intervention_id(mi),
                                 cat, str(needs).lower(), uptake_route(c), str(implausible(c)).lower(), route_class, fmt(f), fmt(mean_f),
                                 fmt(effd.get((gene, c), {}).get("wt_ratio")) if rho == 0.0 else ""])
    write_csv(RESULTS / "rescue_matrix.csv", mat_header, mat_rows)

    # ------------------------------------------------------------------ hits (supplements)
    # promiscuity: number of distinct genes rescued by each candidate (KO state, mean >= threshold)
    rescued_by = defaultdict(set)
    for (gene, rho, c), a in agg.items():
        if rho == 0.0 and a["mean"] >= P.RESTORED_HIT_THRESHOLD:
            rescued_by[c].add(gene)

    hit_rows = []
    n_excluded = 0
    n_nonspecific = 0
    n_partial_skipped = 0
    nonspecific_pairs = set()
    hits_by_gene = defaultdict(list)
    for (gene, rho, c), a in agg.items():
        if rho != 0.0 or a["mean"] < P.RESTORED_HIT_THRESHOLD:
            continue
        mi = cand_info[c]
        cat, icls, needs, note = cat_cache[c]
        # bypass hits need a completely blocked objective (J_def <= 5 % of J_wt); a partially lost objective
        # can be 'restored' by any carbon source (carbon sparing) and stays in rescue_matrix.csv only
        if not any(e["lost"] and e["ratio"] <= 0.05 for e in cov[gene]["states"][0.0].values()):
            n_partial_skipped += 1
            continue
        if implausible(c):
            n_excluded += 1
            continue
        e = effd.get((gene, c))
        # nonspecific carbon / energy source: raises the wild-type maximum AND the objective is only partially blocked
        # (a completely blocked objective cannot be restored by a generic carbon source, so it is a true bypass)
        if (e and e["wt_ratio"] == e["wt_ratio"] and e["wt_ratio"] > 1.0 + P.NONSPECIFIC_WT_GAIN
                and cov[gene]["states"][0.0][e["oid"]]["ratio"] > 0.05):
            n_nonspecific += 1
            nonspecific_pairs.add((gene, c))
            continue
        r10 = agg.get((gene, P.RESIDUAL_ACTIVITY, c))
        hits_by_gene[gene].append((c, a, r10, mi, cat, icls, needs, note))

    for gene, items in hits_by_gene.items():
        def tier(it):
            c, a, r10, mi, cat, icls, needs, note = it
            if needs:
                return 3
            return 1 if a["route"] == "true_bypass" else 2
        def eff_of(it):
            """(efficiency, route length) of a hit; efficiency = mol precursor per mol supplement; route length =
            reaction steps from the supplement to the objective along the flux-carrying reactions of the parsimonious
            (pFBA) solution that delivers the restored flux"""
            e = effd.get((gene, it[0]))
            if not e or not (e["uptake"] == e["uptake"]) or e["uptake"] <= 0:
                return 0.0, 99
            f = it[1]["fs"].get(e["oid"], 0.0)
            return round(f * e["lost"] / e["uptake"], 2), int(e.get("plen", 99))

        # rank: tier (true bypass < trivial < needs prodrug), restored fraction, efficiency (mol precursor
        # per mol supplement), route length in the parsimonious solution (most direct bypass first), then name
        items.sort(key=lambda it: (tier(it), -round(it[1]["mean"], 2), -eff_of(it)[0], eff_of(it)[1], it[3]["name"]))
        rows = rows_by_gene.get(gene, [])
        dir_status, dir_caveat = A.direction_for_gene(rows)
        labels = " | ".join(r["mechanism_label"] for r in rows)
        st = cov[gene]["states"][0.0]
        lethal = cov[gene]["B_ko"] < Bmin
        buffered = len(gene_by_name[gene]["cols_gprko"]) < len(gene_by_name[gene]["cols"])
        n_lost = sum(1 for e in st.values() if e["lost"])
        for rank, (c, a, r10, mi, cat, icls, needs, note) in enumerate(items, start=1):
            detail = ";".join(f"{o}:{v:.2f}" for o, v in a["fs"].items())
            cls = "cofactor" if icls == "cofactor" else ("nutrient" if icls == "nutrient" else "other")
            stage = "nutrient_supplement" if icls in ("nutrient", "cofactor") and cat not in ("lipid_or_large",) else "unknown"
            mech = "cofactor_replacement" if cat == "vitamin_or_cofactor" else "bypass_supplementation"
            tr = a["route"]
            eff, nnew = eff_of((c, a, r10, mi, cat, icls, needs, note))
            ev = (f"FBA knockout state ({n_lost} lost precursor objectives); restored fraction per lost objective: {detail}; "
                  f"route={tr}; efficiency={eff} mol precursor per mol supplement; route length (reaction steps, pFBA)={nnew}; residual-10% mean restored="
                  f"{fmt(r10['mean']) if r10 else 'n/a'}; model metabolite '{mi['name']}' via {system['rxn_ids'][c]}; "
                  f"uptake route={uptake_route(c)}; rescues {len(rescued_by[c])} genes in total")
            cav = ["FBA has no enzyme kinetics, transporter saturation, tissue exposure or toxicity",
                   f"supplement uptake capped at {P.SUPPLEMENT_CAP_FACTOR:g}x the lost flux"]
            if needs:
                cav.append("needs a prodrug or transporter (" + (note or "phosphorylated/nucleotide species") + ")")
            if uptake_route(c) == "gap_filled_passive":
                cav.append("no extracellular-to-cell transport reaction for this metabolite in Human-GEM; a passive uptake reaction was added (amendment A2)")
            if tr == "trivial_downstream":
                cav.append("trivial rescue: supplies the end product or a pathway intermediate downstream of the block")
            if lethal:
                cav.append("knockout is growth-lethal in the model; precursor capacity evaluated without the growth constraint")
            if buffered:
                cav.append("deficient reaction(s) are isozyme-buffered in the GPR; strict (all-annotated-reaction) knockout used")
            if len(rescued_by[c]) >= 8:
                cav.append(f"non-specific: rescues {len(rescued_by[c])} different gene states")
            if dir_caveat:
                cav.append(dir_caveat)
            hit_rows.append(["metabolic_bypass", gene, labels, A.standard_name(mi["name"]), A.intervention_id(mi), cls, stage,
                             mech, dir_status, "mean_restored_fraction_KO", fmt(a["mean"], 4), rank, ev, "; ".join(cav),
                             f"Human-GEM {P.MODEL_TAG} FBA (HiGHS); protocol {P.PROTOCOL_VERSION}"])
    hit_header = ["method", "gene", "mechanism_label", "intervention", "intervention_id", "intervention_class",
                  "max_clinical_stage", "mechanism_class", "direction_compatible", "score_name", "score_value",
                  "rank_within_gene", "evidence_note", "caveats", "source"]
    write_csv(BUILD / "hits_supplements.csv", hit_header, hit_rows)
    print(f"coverage rows {len(cov_rows)}; rescue matrix rows {len(mat_rows)}; supplement hits {len(hit_rows)} "
          f"for {len(hits_by_gene)} genes; gene-candidate pairs excluded as implausible supplements: {n_excluded}; excluded as nonspecific carbon sources: {n_nonspecific}; skipped (only partially blocked objectives): {n_partial_skipped}")
    n_status = defaultdict(int)
    for s in status_of.values():
        n_status[s] += 1
    print(dict(n_status))


if __name__ == "__main__":
    main()
