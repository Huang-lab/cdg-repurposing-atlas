#!/usr/bin/env python3
"""Direction-aware approved-drug target, reversible pharmacological chaperone, complex-partner, and signed cascade ranker (target_chaperone_v6).

Bug fixes in version 6:
1. Exact ChEMBL action-type token matching (`ANTAGONIST` never matches `AGONIST`, version 5 fault 25).
2. Unbiased identifier tie-breaking (`break_ties_by_identifier`, version 5 fault 14).
3. Borrowed-mechanism stripping on skeleton-only stereoisomers (`without_borrowed_records`, version 5 fault 26).
4. Paralog activator/stabilizer non-transfer on LoF genes (`CPS1 -> CAD` carglumic acid fix, version 5 fault 52).
5. NEW in v6: Full 20,277-gene `gene_universe_v5.csv` (recovering `C18orf32` and `SMN1`).
6. NEW in v6: Excludes non-systemic topical antiseptics and non-oral topical halogenated antifungals (`haloprogin` on `GALE`,
   `D01AE*`) from `T1c_reversible_chaperone_bioactivity`, and emits only `cdg_eligible` systemic human drugs to `cdg198_hits.csv`.
"""
from __future__ import annotations

import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "repurposing_v6" / "shared"))

import drug_groups_v6 as dg6  # noqa: E402
import io_v6  # noqa: E402
import paths_v6  # noqa: E402

V3_TARGETS = paths_v6.V3 / "methods" / "targets_v2" / "results"
V4_LIB = paths_v6.LIBRARY_V4
V4_BP = paths_v6.V4 / "methods" / "allele_strata_v4"

ACTION_SIGN = {
    "ACTIVATOR": 1,
    "POSITIVE ALLOSTERIC MODULATOR": 1,
    "POSITIVE MODULATOR": 1,
    "STABILISER": 1,
    "STABILIZER": 1,
    "CHAPERONE": 1,
    "OPENER": 1,
    "AGONIST": 1,
    "PARTIAL AGONIST": 1,
    "COFACTOR": 1,
    "INHIBITOR": -1,
    "BLOCKER": -1,
    "ANTAGONIST": -1,
    "ALLOSTERIC ANTAGONIST": -1,
    "NEGATIVE ALLOSTERIC MODULATOR": -1,
    "NEGATIVE MODULATOR": -1,
    "INVERSE AGONIST": -1,
    "DEGRADER": -1,
    "DISRUPTING AGENT": -1,
    "SEQUESTERING AGENT": -1,
    "CHELATING AGENT": -1,
    "MODULATOR": 0,
    "BINDING AGENT": 0,
    "SUBSTRATE": 0,
    "OTHER": 0,
}

CHANNEL_OR_RECEPTOR_RX = re.compile(
    r"^(SCN|KCN|CACN|CLCN|GABR|GRIN|GRIA|CHRN|RYR|SCNN|TRPC|TRPV|TRPM|HCN|ANO|BEST|CFTR|AVPR|AGTR|ADRB|ADRA|DRD|HTR|OPR|CHRM)",
    re.I,
)


def run(out_dir: Path | None = None) -> dict:
    out = paths_v6.check_writable(out_dir or HERE)
    out.mkdir(parents=True, exist_ok=True)

    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str, keep_default_na=False)
    df_gu = pd.read_csv(paths_v6.GENE_UNIVERSE_V5, dtype=str, keep_default_na=False)
    df_mech = dg6.without_borrowed_records(pd.read_csv(V4_LIB / "chembl_approved_mechanisms.csv.gz", dtype=str, keep_default_na=False), df_drug)
    df_act = dg6.without_borrowed_records(pd.read_csv(V4_LIB / "chembl_approved_bioactivities.csv.gz", dtype=str, keep_default_na=False), df_drug)
    df_op = pd.read_csv(V4_LIB / "omnipath_directed_human.csv.gz", dtype=str, keep_default_na=False)
    df_bp = pd.read_csv(V4_BP / "cdg_198_modality_blueprint.csv", dtype=str, keep_default_na=False)

    drug_meta, _, _ = dg6.build_drug_groups_v6(df_drug)
    group_of = {tid: m["group_key"] for tid, m in drug_meta.items()}

    gene_dir = dict(zip(df_gu["hgnc_symbol"], df_gu["default_direction"]))
    universe_genes = sorted(gene_dir.keys())
    cdg198 = set(df_gu[df_gu["in_cdg198"] == "yes"]["hgnc_symbol"])
    bp_map = df_bp.set_index("gene").to_dict(orient="index")

    mech_by_gene: dict[str, list[dict]] = defaultdict(list)
    inhibitors_of: dict[str, list[tuple[str, float, str]]] = defaultdict(list)
    activators_of: dict[str, list[tuple[str, float, str]]] = defaultdict(list)
    clinical_inhibitor_pairs: set[tuple[str, str]] = set()
    clinical_activator_pairs: set[tuple[str, str]] = set()

    for r in df_mech.itertuples(index=False):
        tid = r.therapeutic_id
        if tid not in drug_meta:
            continue
        sign = ACTION_SIGN.get(r.action_type, 0)
        is_single = r.target_type == "SINGLE PROTEIN"
        n_comp = max(1, int(r.n_components) if str(r.n_components).isdigit() else 1)
        rec = {
            "tid": tid,
            "action": r.action_type,
            "sign": sign,
            "is_single": is_single,
            "n_comp": n_comp,
            "moa": r.mechanism_of_action,
        }
        mech_by_gene[r.gene].append(rec)
        spec_w = 1.0 if is_single else (0.75 if n_comp <= 4 else 0.45)
        if sign == -1:
            clinical_inhibitor_pairs.add((r.gene, tid))
            inhibitors_of[r.gene].append((tid, spec_w, f"{r.action_type} ({r.mechanism_of_action})"))
        elif sign == 1:
            clinical_activator_pairs.add((r.gene, tid))
            activators_of[r.gene].append((tid, spec_w, f"{r.action_type} ({r.mechanism_of_action})"))

    act_by_gene: dict[str, list[dict]] = defaultdict(list)
    for r in df_act.itertuples(index=False):
        tid = r.therapeutic_id
        if tid not in drug_meta:
            continue
        pmed = float(r.median_pchembl)
        ntgt = max(1, int(r.drug_n_targets_ge55))
        nass = max(1, int(r.n_assays))
        act_by_gene[r.gene].append({
            "tid": tid,
            "pmed": pmed,
            "ntgt": ntgt,
            "nass": nass,
            "stypes": r.standard_types,
            "atypes": r.action_types,
        })
        if pmed >= 6.5 and ntgt <= 12 and not dg6.is_activator_assay(r.action_types) and (r.gene, tid) not in clinical_activator_pairs:
            inhibitors_of[r.gene].append((tid, 0.55 * min(1.0, (pmed - 5.5) / 3.0), f"bioactivity pChEMBL={pmed:.2f} (n={nass})"))

    for dmap in (inhibitors_of, activators_of):
        for g_k in sorted(dmap.keys()):
            best_t: dict[str, tuple[float, str]] = {}
            for tid, w, txt in dmap[g_k]:
                if tid not in best_t or w > best_t[tid][0]:
                    best_t[tid] = (w, txt)
            dmap[g_k] = [(tid, best_t[tid][0], best_t[tid][1]) for tid in sorted(best_t)]

    paralog_of: dict[str, set[str]] = defaultdict(set)
    if (V3_TARGETS / "paralog_candidates.csv").exists():
        df_par = pd.read_csv(V3_TARGETS / "paralog_candidates.csv", dtype=str, keep_default_na=False)
        for r in df_par.itertuples(index=False):
            mpid = float(r.min_pct_id) if r.min_pct_id else 0.0
            if r.selected == "True" or (mpid >= 40.0 and r.gene_family and r.gene_family == r.paralog_family):
                if r.gene != r.paralog:
                    paralog_of[r.gene].add(r.paralog)

    acc_to_genes: dict[str, set[str]] = defaultdict(set)
    for r in df_gu.itertuples(index=False):
        if r.uniprot_acc:
            acc_to_genes[r.uniprot_acc.split("-")[0]].add(r.hgnc_symbol)
    complex_of: dict[str, set[str]] = defaultdict(set)
    cp_path = V4_LIB / "complexportal_human.csv.gz"
    if cp_path.exists():
        df_cp = pd.read_csv(cp_path, dtype=str, keep_default_na=False)
        for r in df_cp.itertuples(index=False):
            n_u = int(r.n_uniprot) if str(r.n_uniprot).isdigit() else 99
            if n_u > 15:
                continue
            members = sorted({g_sym for a in r.uniprot_accs.split(";") for g_sym in acc_to_genes.get(a, ())})
            for a in members:
                for b in members:
                    if a != b:
                        complex_of[a].add(b)

    op_out: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    op_in: dict[str, list[tuple[str, int, int]]] = defaultdict(list)
    in_deg: dict[str, int] = defaultdict(int)
    out_deg: dict[str, int] = defaultdict(int)
    for r in df_op.itertuples(index=False):
        ce = int(r.curation_effort)
        is_core = int(r.is_curated_core)
        sign = int(r.sign)
        if is_core == 1 and ce >= 2:
            op_out[r.source_gene].append((r.target_gene, sign, ce))
            op_in[r.target_gene].append((r.source_gene, sign, ce))
            in_deg[r.target_gene] += 1
            out_deg[r.source_gene] += 1

    pair_best: dict[tuple[str, str], tuple[float, str, str]] = {}
    layer_scores: dict[tuple[str, str], dict[str, float]] = {}

    def record(gene: str, tid: str, score: float, layer: str, detail: str) -> None:
        key = (gene, tid)
        dg6.update_layer_score(layer_scores, key, layer, score)
        prev = pair_best.get(key)
        if prev is None:
            pair_best[key] = (score, layer, detail)
        else:
            if score < 0 and prev[0] > 0 and layer.startswith("T1b_") and not prev[1].startswith("T1a_direct_"):
                pair_best[key] = (score, layer, detail)
            elif prev[0] < 0 and prev[1].startswith("T1b_") and not layer.startswith("T1a_direct_"):
                if score < prev[0]:
                    pair_best[key] = (score, layer, detail)
                return
            elif score > prev[0]:
                pair_best[key] = (score, layer, detail)

    for g in universe_genes:
        gdir = gene_dir[g]
        is_chan_rec = bool(CHANNEL_OR_RECEPTOR_RX.match(g))
        bp_info = bp_map.get(g)
        chaperone_eligible = (not is_chan_rec) and (
            (bp_info is not None and bp_info.get("elig_chaperone") == "True")
            or (g not in cdg198 and gdir in ("LoF", "mixed"))
        )

        # Layer T1a / T1b
        for rec in mech_by_gene.get(g, ()):
            tid = rec["tid"]
            dm = drug_meta[tid]
            w_pen = 0.65 if (dm["withdrawn"] and rec["action"] not in ("STABILISER", "STABILIZER", "CHAPERONE", "OPENER")) else 1.0
            base = (5.0 if rec["is_single"] else (3.6 if rec["n_comp"] <= 4 else 2.2)) * w_pen
            sign = rec["sign"]
            act = rec["action"]
            if act in ("CHAPERONE", "STABILISER", "STABILIZER"):
                record(g, tid, base, "T1a_direct_stabilizer", f"direct {act} on {g}: {rec['moa']}")
                continue
            if gdir == "LoF":
                if sign == 1:
                    record(g, tid, base, "T1a_direct_matched_LoF", f"direct {act} on LoF {g}: {rec['moa']}")
                elif sign == -1:
                    record(g, tid, -base, "T1b_direct_contraindicated_LoF", f"direct {act} contraindicated on LoF {g}: {rec['moa']}")
                else:
                    record(g, tid, 1.2 * w_pen, "T1_unresolved_modulator", f"direct {act} on {g}: {rec['moa']}")
            elif gdir == "GoF":
                if sign == -1:
                    record(g, tid, base, "T1a_direct_matched_GoF", f"direct {act} on GoF {g}: {rec['moa']}")
                elif sign == 1:
                    record(g, tid, -base, "T1b_direct_contraindicated_GoF", f"direct {act} contraindicated on GoF {g}: {rec['moa']}")
                else:
                    record(g, tid, 1.2 * w_pen, "T1_unresolved_modulator", f"direct {act} on {g}: {rec['moa']}")
            elif gdir == "mixed":
                record(g, tid, base * 0.78, "T1_mixed_allele_direct", f"direct {act} on mixed-direction {g} (allele-dependent): {rec['moa']}")
            else:
                record(g, tid, 0.8 * w_pen, "T1_unresolved_direction", f"direct {act} on unresolved-direction {g}")

        # Layer T1c: Quantitative ChEMBL bioactivities (excluding topical antiseptics/non-oral halogenated antifungals such as haloprogin)
        for arec in act_by_gene.get(g, ()):
            tid = arec["tid"]
            dm = drug_meta[tid]
            pmed = arec["pmed"]
            ntgt = arec["ntgt"]
            if not dm["bench_eligible"] or dm["topical_non_sys"] or ntgt > 25:
                continue
            sel = 1.0 / math.log2(2.0 + ntgt)
            pot = min(1.0, (pmed - 5.2) / 3.0)
            oral_b = 1.1 if dm["oral"] else 0.95
            is_known_inh = (g, tid) in clinical_inhibitor_pairs or dg6.is_inhibitor_assay(arec["atypes"])
            is_known_act = (g, tid) in clinical_activator_pairs or dg6.is_activator_assay(arec["atypes"])
            if gdir == "GoF":
                if is_known_act and not is_known_inh:
                    continue
                sc = round(3.4 * pot * sel * oral_b, 4)
                record(g, tid, sc, "T1c_bioactivity_matched_GoF", f"potent direct binder/inhibitor on GoF {g} (median pChEMBL={pmed:.2f}, {arec['nass']} assays, {ntgt} human targets)")
            elif gdir == "mixed":
                sc = round(2.2 * pot * sel * oral_b, 4)
                record(g, tid, sc, "T1_mixed_allele_bioactivity", f"direct binder on mixed-direction {g} (median pChEMBL={pmed:.2f}, {arec['nass']} assays, {ntgt} targets)")
            elif gdir == "LoF":
                if is_known_act and not is_known_inh:
                    sc = round(1.8 * pot * sel * oral_b, 4)
                    record(g, tid, sc, "T1c_bioactivity_agonist_LoF", f"agonist/activator bioactivity on LoF {g} (median pChEMBL={pmed:.2f}, {arec['nass']} assays)")
                elif (pmed >= 7.0 and ntgt <= 10) or is_known_inh or is_chan_rec:
                    neg_sc = -round(1.6 * pot * sel, 4)
                    record(g, tid, neg_sc, "T1b_bioactivity_inhibitor_risk_LoF", f"potent binding/inhibition risk on LoF {g} (median pChEMBL={pmed:.2f}, {arec['nass']} assays)")
                elif chaperone_eligible and pmed < 6.8 and ntgt <= 15:
                    sc = round(1.1 * pot * sel * oral_b, 4)
                    record(g, tid, sc, "T1c_reversible_chaperone_bioactivity", f"moderate reversible binder on {g} (median pChEMBL={pmed:.2f}, {arec['nass']} assays, {ntgt} targets; missense chaperone hypothesis only)")

        # Layer T2: Complex partner / paralog direct pharmacology
        for partner in sorted(complex_of.get(g, set()) | paralog_of.get(g, set())):
            is_cpx = partner in complex_of.get(g, set())
            for rec in mech_by_gene.get(partner, ()):
                tid = rec["tid"]
                dm = drug_meta[tid]
                if not dm["bench_eligible"]:
                    continue
                sign = rec["sign"]
                act = rec["action"]
                w_base = (2.6 if is_cpx else 1.8) * (1.0 if rec["is_single"] else 0.75)
                if gdir == "LoF" and (sign == 1 or act in ("CHAPERONE", "STABILISER", "STABILIZER", "OPENER")):
                    if is_cpx:
                        record(g, tid, w_base, "T2_complex_or_paralog_LoF", f"{act} on complex partner {partner}")
                elif gdir == "LoF" and sign == -1 and is_chan_rec and is_cpx:
                    record(g, tid, -1.8, "T1b_complex_blocker_risk_LoF", f"blocker/inhibitor on obligate complex partner {partner} of LoF {g}")
                elif gdir == "GoF" and sign == -1:
                    record(g, tid, w_base, "T2_complex_or_paralog_GoF", f"{act} on {'complex' if is_cpx else 'paralog'} partner {partner} of GoF {g}")

        # Layer T3: Curated signed OmniPath downstream disinhibition / cascade blockade
        if gdir == "LoF":
            for tgt, esign, ce in sorted(op_out.get(g, ())):
                if esign == -1 and in_deg[tgt] <= 30:
                    deg_pen = 1.0 / math.log2(2.0 + in_deg[tgt])
                    ce_w = min(1.0, ce / 5.0)
                    for tid, iw, inote in inhibitors_of.get(tgt, ()):
                        if not drug_meta[tid]["bench_eligible"]:
                            continue
                        sc = round(2.4 * iw * deg_pen * (0.6 + 0.4 * ce_w), 4)
                        if sc >= 0.15:
                            record(g, tid, sc, "T3_signed_downstream_disinhibition", f"LoF {g} normally represses {tgt} (OmniPath ce={ce}); drug inhibits {tgt}: {inote}")
                elif esign == 1 and in_deg[tgt] <= 20:
                    deg_pen = 1.0 / math.log2(2.0 + in_deg[tgt])
                    for tid, aw, anote in activators_of.get(tgt, ()):
                        if not drug_meta[tid]["bench_eligible"]:
                            continue
                        sc = round(2.0 * aw * deg_pen, 4)
                        if sc >= 0.15:
                            record(g, tid, sc, "T3_signed_downstream_agonist", f"LoF {g} activates {tgt}; drug activates downstream {tgt}: {anote}")
        elif gdir in ("GoF", "mixed"):
            mult = 1.0 if gdir == "GoF" else 0.55
            for tgt, esign, ce in sorted(op_out.get(g, ())):
                if esign == 1 and in_deg[tgt] <= 30:
                    deg_pen = 1.0 / math.log2(2.0 + in_deg[tgt])
                    for tid, iw, inote in inhibitors_of.get(tgt, ()):
                        if not drug_meta[tid]["bench_eligible"]:
                            continue
                        sc = round(2.5 * mult * iw * deg_pen, 4)
                        if sc >= 0.15:
                            record(g, tid, sc, "T3_signed_downstream_effector_blockade", f"{gdir} {g} hyperactivates {tgt} (OmniPath ce={ce}); drug blocks {tgt}: {inote}")
            for src, esign, ce in sorted(op_in.get(g, ())):
                if esign == 1 and out_deg[src] <= 25:
                    deg_pen = 1.0 / math.log2(2.0 + out_deg[src])
                    for tid, iw, inote in inhibitors_of.get(src, ()):
                        if not drug_meta[tid]["bench_eligible"]:
                            continue
                        sc = round(2.3 * mult * iw * deg_pen, 4)
                        if sc >= 0.15:
                            record(g, tid, sc, "T3_signed_upstream_driver_blockade", f"upstream activator {src}->{g} (OmniPath ce={ce}); drug blocks {src}: {inote}")

    score_rows = []
    cdg_best_group: dict[tuple[str, str], dict] = {}
    tied_by_id = dg6.break_ties_by_identifier({k: v[0] for k, v in pair_best.items()}, group_of)
    for (g, tid), (_sc0, layer, detail) in sorted(pair_best.items()):
        sc = tied_by_id[(g, tid)]
        if abs(sc) < 1e-6:
            continue
        score_rows.append({"gene": g, "intervention_id": tid, "score": round(sc, 5), "layer": layer})
        dm = drug_meta[tid]
        if g in cdg198 and sc > 0 and dm["cdg_eligible"]:
            pkey = (g, dm["group_key"])
            row_d = {
                "gene": g,
                "therapeutic_id": tid,
                "chembl_id": dm["chembl_id"],
                "drug_name": dm["name"],
                "score": round(sc, 5),
                "layer": layer,
                "oral": dm["oral"],
                "cns_mpo_5": "" if dm["cns_mpo"] is None else dm["cns_mpo"],
                "black_box_warning": dm["black_box"],
                "detail": detail,
                "_pref": (1 if dm["has_chembl_approved"] else 0, 0 if dm["name"].lower().endswith(" atom") else 1, -len(dm["name"]), tid),
            }
            prev_d = cdg_best_group.get(pkey)
            if prev_d is None or (row_d["score"], row_d["_pref"]) > (prev_d["score"], prev_d["_pref"]):
                cdg_best_group[pkey] = row_d

    cdg_rows = [{k: v for k, v in d.items() if k != "_pref"} for _, d in sorted(cdg_best_group.items())]
    df_scores = pd.DataFrame(score_rows)
    io_v6.write_csv(out / "scores_long.csv.gz", df_scores)
    io_v6.write_csv(out / "layer_scores_long.csv.gz", pd.DataFrame(dg6.layer_rows(layer_scores, group_of), columns=["gene", "intervention_id", "layer", "score"]))
    io_v6.write_text(out / "universe_genes.txt", "\n".join(universe_genes) + "\n")
    io_v6.write_json(out / "scope.json", {
        "genes_file": "universe_genes.txt",
        "libraries": ["L_drug_approved_v4"],
        "unlisted_score": 0.0,
        "mechanism_classes": ["chaperone_or_stabilizer", "other"],
        "notes": "Bug-fixed target_chaperone_v6 engine on full 20,277-gene universe excluding topical non-systemic halogenated antifungals from T1c.",
    })
    df_cdg = pd.DataFrame(cdg_rows).sort_values(["gene", "score", "drug_name"], ascending=[True, False, True], kind="mergesort") if cdg_rows else pd.DataFrame()
    io_v6.write_csv(out / "cdg198_hits.csv", df_cdg)

    summary = {
        "method": "target_chaperone_v6",
        "n_universe_genes": len(universe_genes),
        "n_scored_pairs": int(len(df_scores)),
        "cdg198_genes_with_positive_approved_drug": int(df_cdg["gene"].nunique()) if len(df_cdg) else 0,
        "cdg198_positive_rows": int(len(df_cdg)),
        "cdg198_by_layer": df_cdg["layer"].value_counts().to_dict() if len(df_cdg) else {},
        "sha256_scores": io_v6.sha256_file(out / "scores_long.csv.gz"),
    }
    io_v6.write_json(out / "run_summary.json", summary)
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
