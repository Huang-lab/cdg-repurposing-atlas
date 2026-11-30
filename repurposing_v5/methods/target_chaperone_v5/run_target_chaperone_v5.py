#!/usr/bin/env python3
"""WS4: Direction-aware approved-drug target, reversible pharmacological chaperone,
paralog/complex, and signed downstream-disinhibition ranker (target_chaperone_v4).

Scope: L_drug_approved_v4 (approved human drugs max_phase == 4 ONLY), full gene_universe_v4.
Strictly uses NO treatment outcome labels.
Sets unlisted_score = 0.0 so wrong-direction / contraindicated channel & receptor blockers
rank strictly BELOW neutral unlisted drugs (negative scores < 0.0).
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[3]
V3_TARGETS = REPO / "repurposing_v3" / "methods" / "targets_v2" / "results"
V4_LIB = REPO / "repurposing_v4" / "shared" / "library_v4"
V4_BP = REPO / "repurposing_v4" / "methods" / "allele_strata_v4"
sys.path.insert(0, str(REPO / "repurposing_v5" / "shared"))
from paths_v5 import check_writable  # noqa: E402
sys.path.insert(0, str(REPO / "repurposing_v5" / "methods"))
from engine_common_v5 import break_ties_by_identifier, is_activator_assay, is_inhibitor_assay, layer_rows, stereo_group_of, update_layer_score, without_borrowed_records  # noqa: E402


def _out_dir(default: Path) -> Path:
    """The output folder: the package folder, or the folder given after --out (a work folder, for the reproduction check)."""
    given = Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv else default
    return check_writable(given)


OUT_DIR = _out_dir(REPO / "repurposing_v5" / "methods" / "target_chaperone_v5")

# Action type directionality (+1 restores/activates/stabilizes, -1 inhibits/blocks, 0 neutral/modulator)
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

# Gene symbol prefixes/patterns representing voltage/ligand-gated ion channels or GPCR receptors
# where inhibiting a LoF protein is physiologically contraindicated (not a metabolic enzyme chaperone!).
CHANNEL_OR_RECEPTOR_RX = re.compile(
    r"^(SCN|KCN|CACN|CLCN|GABR|GRIN|GRIA|CHRN|RYR|SCNN|TRPC|TRPV|TRPM|HCN|ANO|BEST|CFTR|AVPR|AGTR|ADRB|ADRA|DRD|HTR|OPR|CHRM)",
    re.I,
)


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def is_cytotoxic_atc(atc_str: str) -> bool:
    """Flag classic DNA-damaging / antimetabolite / mitotic-poison cytotoxic agents (ATC L01A/B/C/D)."""
    for code in (atc_str or "").split(";"):
        c = code.strip().upper()
        if c.startswith(("L01A", "L01B", "L01C", "L01D")):
            return True
    return False


def run() -> dict:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str).fillna("")
    df_gu = pd.read_csv(V4_LIB / "gene_universe_v4.csv", dtype=str).fillna("")
    df_mech = pd.read_csv(V4_LIB / "chembl_approved_mechanisms.csv.gz", dtype=str).fillna("")
    df_act = pd.read_csv(V4_LIB / "chembl_approved_bioactivities.csv.gz", dtype=str).fillna("")
    df_mech = without_borrowed_records(df_mech, df_drug)   # known defect 26: a row that borrows another drug's identifier inherits no record
    df_act = without_borrowed_records(df_act, df_drug)
    df_op = pd.read_csv(V4_LIB / "omnipath_directed_human.csv.gz", dtype=str).fillna("")
    df_bp = pd.read_csv(V4_BP / "cdg_198_modality_blueprint.csv", dtype=str).fillna("")

    drug_meta = {}
    for r in df_drug.itertuples(index=False):
        drug_meta[r.therapeutic_id] = {
            "name": r.name,
            "chembl_id": r.chembl_id or r.therapeutic_id,
            "has_v3": bool(r.v3_ids),
            "oral": r.oral == "True",
            "parenteral": r.parenteral == "True",
            "withdrawn": r.withdrawn_flag == "True",
            "black_box": r.black_box_warning == "True",
            "cytotoxic": is_cytotoxic_atc(r.atc_codes),
            "cns_mpo": float(r.cns_mpo_5) if r.cns_mpo_5 != "" else None,
        }

    gene_dir = dict(zip(df_gu["hgnc_symbol"], df_gu["default_direction"]))
    universe_genes = sorted(gene_dir.keys())
    cdg198 = set(df_gu[df_gu["in_cdg198"] == "yes"]["hgnc_symbol"])
    bp_map = df_bp.set_index("gene").to_dict(orient="index")

    # Index mechanisms per gene and inhibitors/activators per target gene (for downstream disinhibition & bioactivity guards)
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
            "direct": r.direct_interaction == "1",
        }
        mech_by_gene[r.gene].append(rec)
        # Weight by target specificity (single protein > small complex > broad family)
        spec_w = 1.0 if is_single else (0.75 if n_comp <= 4 else 0.45)
        if sign == -1:
            clinical_inhibitor_pairs.add((r.gene, tid))
            inhibitors_of[r.gene].append((tid, spec_w, f"{r.action_type} ({r.mechanism_of_action})"))
        elif sign == 1:
            clinical_activator_pairs.add((r.gene, tid))
            activators_of[r.gene].append((tid, spec_w, f"{r.action_type} ({r.mechanism_of_action})"))

    # Also index quantitative potent bioactivities (pChEMBL >= 5.5) per gene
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
        # High-potency selective bioactivity inhibitors (pChEMBL >= 6.5, <= 12 targets) enrich downstream blockade,
        # strictly excluding known clinical activators/agonists/PAMs/openers!
        is_act_assay = is_activator_assay(r.action_types)   # exact tokens: ANTAGONIST is not an activator (known defect 25)
        if pmed >= 6.5 and ntgt <= 12 and not is_act_assay and (r.gene, tid) not in clinical_activator_pairs:
            inhibitors_of[r.gene].append((tid, 0.55 * min(1.0, (pmed - 5.5) / 3.0), f"bioactivity pChEMBL={pmed:.2f} (n={nass})"))

    # Deduplicate inhibitors_of and activators_of per (gene, tid) keeping max weight
    for dmap in (inhibitors_of, activators_of):
        for g_k in list(dmap.keys()):
            best_t: dict[str, tuple[float, str]] = {}
            for tid, w, txt in dmap[g_k]:
                if tid not in best_t or w > best_t[tid][0]:
                    best_t[tid] = (w, txt)
            dmap[g_k] = [(tid, wt[0], wt[1]) for tid, wt in best_t.items()]

    # Load paralogs from v3 targets_v2 (selected or high-identity same-family paralogs) + complex groups
    paralog_of: dict[str, set[str]] = defaultdict(set)
    if (V3_TARGETS / "paralog_candidates.csv").exists():
        df_par = pd.read_csv(V3_TARGETS / "paralog_candidates.csv", dtype=str).fillna("")
        for r in df_par.itertuples(index=False):
            mpid = float(r.min_pct_id) if r.min_pct_id else 0.0
            if r.selected == "True" or (mpid >= 40.0 and r.gene_family and r.gene_family == r.paralog_family):
                if r.gene != r.paralog:
                    paralog_of[r.gene].add(r.paralog)
    # Load curated human protein complexes strictly from EBI ComplexPortal 9606 (<= 15 subunits, 1-to-many UniProt mapping)
    acc_to_genes: dict[str, set[str]] = defaultdict(set)
    for r in df_gu.itertuples(index=False):
        if r.uniprot_acc:
            acc_to_genes[r.uniprot_acc.split("-")[0]].add(r.hgnc_symbol)
    complex_of: dict[str, set[str]] = defaultdict(set)
    cp_path = V4_LIB / "complexportal_human.csv.gz"
    if cp_path.exists():
        df_cp = pd.read_csv(cp_path, dtype=str).fillna("")
        for r in df_cp.itertuples(index=False):
            n_u = int(r.n_uniprot) if str(r.n_uniprot).isdigit() else 99
            if n_u > 15:
                continue
            members = sorted({g_sym for a in r.uniprot_accs.split(";") for g_sym in acc_to_genes.get(a, ())})
            for a in members:
                for b in members:
                    if a != b:
                        complex_of[a].add(b)

    # Index curated directed OmniPath edges for downstream disinhibition & obligate upstream kinase suppression
    # Filter to curated_core == 1 and curation_effort >= 2 to prevent noisy low-confidence signaling spam.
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

    # Score every (gene, approved_drug) pair across all layers
    pair_best: dict[tuple[str, str], tuple[float, str, str]] = {}
    layer_scores: dict[tuple[str, str], dict[str, float]] = {}   # every rule that fires for a pair, with its own score

    def record(gene: str, tid: str, score: float, layer: str, detail: str) -> None:
        key = (gene, tid)
        update_layer_score(layer_scores, key, layer, score)
        prev = pair_best.get(key)
        if prev is None:
            pair_best[key] = (score, layer, detail)
        else:
            # Direct clinical contraindication (T1b_) overrides bioactivity/indirect layers; only T1a_direct_ overrides T1b_
            if score < 0 and prev[0] > 0 and layer.startswith("T1b_") and not prev[1].startswith("T1a_direct_"):
                pair_best[key] = (score, layer, detail)
            elif prev[0] < 0 and prev[1].startswith("T1b_") and not layer.startswith("T1a_direct_"):
                if score < prev[0]:
                    pair_best[key] = (score, layer, detail)
                return
            elif score > prev[0]:
                pair_best[key] = (score, layer, detail)

    for g in universe_genes:
        gdir = gene_dir[g]  # LoF, GoF, mixed, unresolved
        is_chan_rec = bool(CHANNEL_OR_RECEPTOR_RX.match(g))
        bp_info = bp_map.get(g)
        chaperone_eligible = (not is_chan_rec) and (
            (bp_info is not None and bp_info.get("elig_chaperone") == "True")
            or (g not in cdg198 and gdir in ("LoF", "mixed"))
        )

        # ---- Layer T1a (matched), T1b (wrong-direction contraindicated), T1c (explicit stabilizer/chaperone) ----
        for rec in mech_by_gene.get(g, ()):
            tid = rec["tid"]
            dm = drug_meta[tid]
            if dm["withdrawn"] and rec["action"] not in ("STABILISER", "STABILIZER", "CHAPERONE", "OPENER"):
                w_pen = 0.65
            else:
                w_pen = 1.0
            base = (5.0 if rec["is_single"] else (3.6 if rec["n_comp"] <= 4 else 2.2)) * w_pen
            sign = rec["sign"]
            act = rec["action"]

            # Direct folding chaperone / kinetic stabilizer (e.g., migalastat/GLA, tafamidis/TTR, lumacaftor/CFTR)
            # is valid across LoF and amyloid GoF; channel OPENER/PAM/PM must respect gdir (contraindicated on GoF!).
            if act in ("CHAPERONE", "STABILISER", "STABILIZER"):
                record(g, tid, base, "T1a_direct_stabilizer", f"direct {act} on {g}: {rec['moa']}")
                continue

            if gdir == "LoF":
                if sign == 1:
                    record(g, tid, base, "T1a_direct_matched_LoF", f"direct {act} on LoF {g}: {rec['moa']}")
                elif sign == -1:
                    # Clinical active-site INHIBITOR / BLOCKER / ANTAGONIST on a LoF gene is CONTRAINDICATED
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
                # Mixed GoF/LoF genes (e.g. RYR1, ABCC8, KCNJ11, STAT1, STAT3): both directions match distinct alleles
                record(g, tid, base * 0.78, "T1_mixed_allele_direct", f"direct {act} on mixed-direction {g} (allele-dependent): {rec['moa']}")
            else:
                record(g, tid, 0.8 * w_pen, "T1_unresolved_direction", f"direct {act} on unresolved-direction {g}")

        # ---- Layer T1c (Quantitative ChEMBL pChEMBL >= 5.5 binding bioactivities) ----
        for arec in act_by_gene.get(g, ()):
            tid = arec["tid"]
            dm = drug_meta[tid]
            pmed = arec["pmed"]
            ntgt = arec["ntgt"]
            if dm["withdrawn"] or dm["cytotoxic"]:
                continue
            if ntgt > 25:
                continue
            sel = 1.0 / math.log2(2.0 + ntgt)
            pot = min(1.0, (pmed - 5.2) / 3.0)
            oral_b = 1.1 if dm["oral"] else 0.95
            is_known_inh = (g, tid) in clinical_inhibitor_pairs or is_inhibitor_assay(arec["atypes"])
            is_known_act = (g, tid) in clinical_activator_pairs or is_activator_assay(arec["atypes"])
            if gdir == "GoF":
                # Never score clinical or assay activators/agonists positive on GoF genes!
                if is_known_act and not is_known_inh:
                    continue
                sc = round(3.4 * pot * sel * oral_b, 4)
                record(g, tid, sc, "T1c_bioactivity_matched_GoF", f"potent direct binder/inhibitor on GoF {g} (median pChEMBL={pmed:.2f}, {arec['nass']} assays, {ntgt} human targets)")
            elif gdir == "mixed":
                sc = round(2.2 * pot * sel * oral_b, 4)
                record(g, tid, sc, "T1_mixed_allele_bioactivity", f"direct binder on mixed-direction {g} (median pChEMBL={pmed:.2f}, {arec['nass']} assays, {ntgt} targets)")
            elif gdir == "LoF":
                # Do not penalize known agonists/activators on LoF genes!
                if is_known_act and not is_known_inh:
                    sc = round(1.8 * pot * sel * oral_b, 4)
                    record(g, tid, sc, "T1c_bioactivity_agonist_LoF", f"agonist/activator bioactivity on LoF {g} (median pChEMBL={pmed:.2f}, {arec['nass']} assays)")
                elif (pmed >= 7.0 and ntgt <= 10) or is_known_inh or is_chan_rec:
                    neg_sc = -round(1.6 * pot * sel, 4)
                    record(g, tid, neg_sc, "T1b_bioactivity_inhibitor_risk_LoF", f"potent binding/inhibition risk on LoF {g} (median pChEMBL={pmed:.2f}, {arec['nass']} assays)")
                elif chaperone_eligible and pmed < 6.8 and ntgt <= 15:
                    # Moderate reversible sub-micromolar-to-micromolar binder (5.5 <= pChEMBL < 6.8) -> testable chaperone hypothesis
                    sc = round(1.1 * pot * sel * oral_b, 4)
                    record(g, tid, sc, "T1c_reversible_chaperone_bioactivity", f"moderate reversible binder on {g} (median pChEMBL={pmed:.2f}, {arec['nass']} assays, {ntgt} targets; missense chaperone hypothesis only)")

        # ---- Layer T2 (Functional complex partner / same-family paralog direct pharmacology) ----
        for partner in sorted(complex_of.get(g, set()) | paralog_of.get(g, set())):
            is_cpx = partner in complex_of.get(g, set())
            for rec in mech_by_gene.get(partner, ()):
                tid = rec["tid"]
                dm = drug_meta[tid]
                if dm["withdrawn"] or dm["cytotoxic"]:
                    continue
                sign = rec["sign"]
                act = rec["action"]
                w_base = 2.6 if is_cpx else 1.8
                if not rec["is_single"]:
                    w_base *= 0.75
                if gdir == "LoF" and (sign == 1 or act in ("CHAPERONE", "STABILISER", "STABILIZER", "OPENER")):
                    # An activator or stabiliser of a paralog is no lead for a loss-of-function gene: it acts at a regulatory or binding site that is specific to
                    # the paralog (carglumic acid mimics N-acetylglutamate, the activator of CPS1 only, so it is no activator of CAD, which shares an EC number with CPS1).
                    # The shared catalytic site is what an inhibitor binds, so the paralog rule for gain of function is unchanged; a complex partner keeps its rule.
                    if is_cpx:
                        record(g, tid, w_base, "T2_complex_or_paralog_LoF", f"{act} on complex partner {partner}")
                elif gdir == "LoF" and sign == -1 and is_chan_rec and is_cpx:
                    # Blocking an obligate complex partner of a LoF channel/receptor is also contraindicated
                    record(g, tid, -w_base * 0.7, "T1b_complex_contraindicated_LoF", f"{act} on complex partner {partner} contraindicated in LoF {g}")
                elif gdir == "GoF" and sign == -1:
                    record(g, tid, w_base, "T2_complex_or_paralog_GoF", f"{act} on {'complex partner' if is_cpx else 'paralog'} {partner}")
                elif gdir == "mixed" and sign != 0:
                    record(g, tid, w_base * 0.75, "T2_complex_or_paralog_mixed", f"{act} on {'complex partner' if is_cpx else 'paralog'} {partner}")

        # ---- Layer T3_DOWNSTREAM (Signed OmniPath downstream disinhibition & cascade blockade) ----
        seen_eff: dict[str, tuple[float, str]] = {}
        for h, s1, ce1 in op_out.get(g, ()):
            if h == g:
                continue
            eff_dir = None
            if gdir == "LoF" and s1 == -1:
                eff_dir = "inhibit"
            elif gdir == "GoF" and s1 == 1:
                eff_dir = "inhibit"
            elif gdir == "LoF" and s1 == 1:
                eff_dir = "activate"
            elif gdir == "mixed" and s1 == 1 and ce1 >= 4:
                eff_dir = "inhibit"
            if eff_dir:
                mult = 0.55 if gdir == "mixed" else 1.0
                edge_w = mult * min(1.0, math.log2(1.0 + ce1) / 3.0) / math.log2(2.0 + in_deg[h])
                cur_e = seen_eff.get(h)
                if cur_e is None or edge_w > cur_e[0]:
                    seen_eff[h] = (edge_w, f"1-hop {g}({'--|' if s1 == -1 else '-->'}){h} [{eff_dir}]")
            # 2-hop through curated core signaling relays (e.g. WNK1/4 -> STK39/OXSR1 -> SLC12A3)
            if ce1 >= 2 and len(op_out.get(h, ())) <= 35:
                for h2, s2, ce2 in op_out.get(h, ()):
                    if h2 in (g, h) or ce2 < 2:
                        continue
                    net_s = s1 * s2
                    eff2 = "inhibit" if ((gdir == "LoF" and net_s == -1) or (gdir == "GoF" and net_s == 1)) else None
                    if eff2:
                        ew2 = 0.55 * min(1.0, math.log2(1.0 + min(ce1, ce2)) / 3.0) / math.log2(2.0 + in_deg[h2])
                        cur_e = seen_eff.get(h2)
                        if cur_e is None or ew2 > cur_e[0]:
                            seen_eff[h2] = (ew2, f"2-hop {g}->{h}->{h2} [{eff2}]")

        # Obligate direct upstream activating kinase for GoF/mixed (u --> g with ce >= 4 -> inhibit u, e.g. JAK1/2 --> STAT1/3!)
        if gdir in ("GoF", "mixed"):
            mult = 0.85 if gdir == "GoF" else 0.55
            for u, su, ceu in op_in.get(g, ()):
                if su == 1 and ceu >= 4 and u != g:
                    ew = mult * min(1.0, math.log2(1.0 + ceu) / 3.0) / math.log2(2.0 + out_deg[u])
                    cur_e = seen_eff.get(u)
                    if cur_e is None or ew > cur_e[0]:
                        seen_eff[u] = (ew, f"upstream activator {u}-->{gdir} {g} [inhibit]")

        for eff_gene, (ew, path_txt) in seen_eff.items():
            want_inh = "[inhibit]" in path_txt
            cand_drugs = inhibitors_of.get(eff_gene, ()) if want_inh else activators_of.get(eff_gene, ())
            if not cand_drugs:
                continue
            # Anti-hub drug specificity penalty counted by unique parent ChEMBL ID (not inflated by salts!)
            n_d = len({drug_meta[x[0]]["chembl_id"] for x in cand_drugs})
            hub_damp = 1.0 / math.log2(2.0 + n_d)
            for tid, spec_w, d_txt in cand_drugs:
                dm = drug_meta[tid]
                if dm["withdrawn"] or dm["cytotoxic"]:
                    continue
                sc = round(3.8 * ew * spec_w * hub_damp, 4)
                if sc >= 0.08:
                    record(g, tid, sc, "T3_signed_downstream_cascade", f"{path_txt}; {d_txt}")

    # Emit scores_long.csv.gz (only non-zero entries; unlisted_score = 0.0) and deduplicated CDG-198 hits.csv
    score_rows = []
    cdg_best_parent: dict[tuple[str, str], dict] = {}
    tied_by_id = break_ties_by_identifier({k: v[0] for k, v in pair_best.items()}, stereo_group_of(df_drug))   # ties among forms of one drug, by identifier (known defect 14)
    for (g, tid), (_sc0, layer, detail) in sorted(pair_best.items()):
        sc = tied_by_id[(g, tid)]
        if abs(sc) < 1e-6:
            continue
        score_rows.append({"gene": g, "intervention_id": tid, "score": round(sc, 5), "layer": layer})
        if g in cdg198 and sc > 0:
            dm = drug_meta[tid]
            pkey = (g, dm["chembl_id"])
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
                "_pref": (-len(dm["name"]), -int(tid.split(":")[1])),
            }
            prev_d = cdg_best_parent.get(pkey)
            if prev_d is None or (row_d["score"], row_d["_pref"]) > (prev_d["score"], prev_d["_pref"]):
                cdg_best_parent[pkey] = row_d

    cdg_rows = [{k: v for k, v in d.items() if k != "_pref"} for d in cdg_best_parent.values()]

    df_scores = pd.DataFrame(score_rows)
    df_scores.to_csv(OUT_DIR / "scores_long.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    pd.DataFrame(layer_rows(layer_scores, stereo_group_of(df_drug)), columns=["gene", "intervention_id", "layer", "score"]).to_csv(
        OUT_DIR / "layer_scores_long.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    (OUT_DIR / "universe_genes.txt").write_text("\n".join(universe_genes) + "\n", encoding="utf-8")
    (OUT_DIR / "scope.json").write_text(
        json.dumps({
            "genes_file": "universe_genes.txt",
            "libraries": ["L_drug_approved_v4"],
            "unlisted_score": 0.0,
            "mechanism_classes": ["chaperone_or_stabilizer", "substrate_reduction_or_blocking", "other"],
            "notes": "WS4 approved-drug target, reversible active-site chaperone, paralog/complex, and signed downstream disinhibition ranker.",
        }, indent=2) + "\n",
        encoding="utf-8",
    )

    df_cdg = pd.DataFrame(cdg_rows).sort_values(["gene", "score"], ascending=[True, False]) if cdg_rows else pd.DataFrame()
    df_cdg.to_csv(OUT_DIR / "cdg198_hits.csv", index=False)

    summary = {
        "method": "target_chaperone_v4",
        "built_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_universe_genes": len(universe_genes),
        "n_scored_pairs": int(len(df_scores)),
        "n_positive_pairs": int((df_scores["score"] > 0).sum()),
        "n_negative_contraindicated_pairs": int((df_scores["score"] < 0).sum()),
        "n_genes_with_positive_drug": int(df_scores[df_scores["score"] > 0]["gene"].nunique()),
        "cdg198_genes_with_positive_approved_drug": int(df_cdg["gene"].nunique()) if len(df_cdg) else 0,
        "cdg198_positive_rows": int(len(df_cdg)),
        "cdg198_by_layer": df_cdg["layer"].value_counts().to_dict() if len(df_cdg) else {},
        "sha256_scores": sha256(OUT_DIR / "scores_long.csv.gz"),
    }
    (OUT_DIR / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
