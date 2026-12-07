#!/usr/bin/env python3
"""Experimental physical-interaction, protein-complex, signed-suppressor, and organellar-module approved-drug rescuer engine (suppressor_drug_v6).

Bug fixes in version 6:
1. Unbiased identifier tie-breaking (`break_ties_by_identifier`, version 5 fault 14).
2. Borrowed-mechanism stripping on skeleton-only stereoisomers (`without_borrowed_records`, version 5 fault 26).
3. NEW in v6: Full 20,277-gene `gene_universe_v5.csv` (recovering `C18orf32` and `SMN1`).
4. NEW in v6: Fixes the `STRING_db` pathway-coannotation bug in `S1_ppi_or_complex_activator`. In STRING, the `database` channel (`db >= 700`)
   links non-interacting metabolic enzymes simply because they appear on the same KEGG/Reactome map (`CAD <-> CPS1`, `GALM <-> GLA`,
   `A4GALT <-> GLA`, `CANT1 <-> PKLR`), which falsely transferred allosteric activators/chaperones (`carglumic acid -> CAD`, `migalastat -> GALM`,
   `mitapivat -> CANT1`). `S1` LoF activator/stabilizer transfer now requires physical interaction (`cpx > 0` or `exp >= 0.46`) or tight
   organellar trafficking module membership (`org > 0`) and excludes non-complex paralogs (`same_isoform_family`).
5. NEW in v6: Emits only `cdg_eligible` systemic human drugs to `cdg198_hits.csv` (excluding L01E oncology drugs such as midostaurin).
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

V4_LIB = paths_v6.LIBRARY_V4
V3_TARGETS = paths_v6.V3 / "methods" / "targets_v2" / "results"
STRING_CACHE_DIR = paths_v6.V4 / "methods" / "suppressor_drug_v4"

INHIBITOR_ACTIONS = {
    "INHIBITOR", "BLOCKER", "ANTAGONIST", "NEGATIVE ALLOSTERIC MODULATOR",
    "NEGATIVE MODULATOR", "DEGRADER", "DISRUPTING AGENT",
    "INVERSE AGONIST", "ALLOSTERIC ANTAGONIST",
}
ACTIVATOR_ACTIONS = {
    "ACTIVATOR", "AGONIST", "PARTIAL AGONIST", "OPENER",
    "POSITIVE ALLOSTERIC MODULATOR", "POSITIVE MODULATOR", "STABILISER", "STABILIZER", "CHAPERONE",
}
NON_INHIBITOR_ASSAY_TOKENS = ("ACTIVATOR", "AGONIST", "OPENER", "POSITIVE", "STABIL", "CHAPER", "RELEAS", "MODULAT", "SUBSTRAT")
EXPLICIT_INHIBITOR_ASSAY_TOKENS = ("INHIBITOR", "ANTAGONIST", "BLOCKER", "DEGRADER", "INVERSE AGONIST")

ORGANELLAR_PW_ALLOW_RX = re.compile(
    r"(vesicle|golgi|endoplasmic reticulum|copi|copii|er-to-golgi|intra-golgi|retrograde|"
    r"unfolded protein|upr|erad|chaperone|protein folding|autophagy|lysosom|endosom|"
    r"vacuolar|v-atpase|proton|membrane trafficking|rab geranyl|snare|clathrin|"
    r"exocytosis|endocytosis|trafficking|ion homeostasis|calcium signaling)",
    re.I,
)
NON_ORGANELLAR_BLOCK_RX = re.compile(
    r"(cardiac|conduction|muscle contraction|synap|action potential|repolarization|depolarization|"
    r"hemostasis|platelet|coagulation|complement cascade|potassium channel|sodium channel)",
    re.I,
)
ISOFORM_SUPERFAMILY_RXS = (
    re.compile(r"^CA\d+[A-Z]?$"),
    re.compile(r"^KCN[A-Z]\d+$"),
    re.compile(r"^SCN\d+[A-Z]$"),
    re.compile(r"^CACN[A-Z]\d+[A-Z]?$"),
    re.compile(r"^GABR[A-Z]\d*$"),
    re.compile(r"^GRIN\d+[A-Z]?$"),
    re.compile(r"^GRIA\d+$"),
    re.compile(r"^CHRN[A-Z]\d+$"),
)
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
    df_cp = pd.read_csv(V4_LIB / "complexportal_human.csv.gz", dtype=str, keep_default_na=False)
    df_ru = pd.read_csv(V4_LIB / "reactome_uniprot_pathways.csv.gz", dtype=str, keep_default_na=False)
    df_op = pd.read_csv(V4_LIB / "omnipath_directed_human.csv.gz", dtype=str, keep_default_na=False)

    df_str = pd.read_csv(STRING_CACHE_DIR / "string_v12_exp_db_edges_v4.csv.gz", dtype=str, keep_default_na=False)
    df_deg = pd.read_csv(STRING_CACHE_DIR / "string_v12_degrees_v4.csv.gz", dtype=str, keep_default_na=False)
    full_str_deg = {r.gene: int(r.string_deg) for r in df_deg.itertuples(index=False)}

    gene_dir = dict(zip(df_gu["hgnc_symbol"], df_gu["default_direction"]))
    universe_genes = sorted(gene_dir.keys())
    universe_set = set(universe_genes)
    cdg198 = set(df_gu[df_gu["in_cdg198"] == "yes"]["hgnc_symbol"])

    drug_meta, gkey_to_all_tids, gkey_to_cdg_tids = dg6.build_drug_groups_v6(df_drug)
    group_of = {tid: m["group_key"] for tid, m in drug_meta.items()}

    clinical_act_gkeys: set[tuple[str, str]] = set()
    gkey_has_any_act_mech: set[str] = set()
    gkey_has_any_inh_mech: set[str] = set()
    inh_by_gene: dict[str, dict[str, tuple[float, str]]] = defaultdict(dict)
    act_by_gene: dict[str, dict[str, tuple[float, str]]] = defaultdict(dict)

    for r in df_mech.itertuples(index=False):
        dm = drug_meta.get(r.therapeutic_id)
        if dm is None or not dm["bench_eligible"]:
            continue
        gkey = dm["group_key"]
        spec = 1.0 if r.target_type == "SINGLE PROTEIN" else 0.72
        if r.action_type in ACTIVATOR_ACTIONS:
            clinical_act_gkeys.add((r.gene, gkey))
            gkey_has_any_act_mech.add(gkey)
            prev = act_by_gene[r.gene].get(gkey)
            if prev is None or spec > prev[0]:
                act_by_gene[r.gene][gkey] = (spec, f"ChEMBL {r.action_type} on {r.gene}")
        elif r.action_type in INHIBITOR_ACTIONS:
            gkey_has_any_inh_mech.add(gkey)
            prev = inh_by_gene[r.gene].get(gkey)
            if prev is None or spec > prev[0]:
                inh_by_gene[r.gene][gkey] = (spec, f"ChEMBL {r.action_type} on {r.gene}")

    pure_clinical_activator_gkeys = gkey_has_any_act_mech - gkey_has_any_inh_mech

    for r in df_act.itertuples(index=False):
        dm = drug_meta.get(r.therapeutic_id)
        if dm is None or not dm["bench_eligible"]:
            continue
        gkey = dm["group_key"]
        if (r.gene, gkey) in clinical_act_gkeys:
            continue
        atypes = (r.action_types or "").upper()
        if any(tok in atypes for tok in NON_INHIBITOR_ASSAY_TOKENS) and not dg6.is_inhibitor_assay(r.action_types):
            continue
        has_explicit_inh = any(tok in atypes for tok in EXPLICIT_INHIBITOR_ASSAY_TOKENS) or dg6.is_inhibitor_assay(r.action_types)
        if gkey in pure_clinical_activator_gkeys and not has_explicit_inh:
            continue
        pmed = float(r.median_pchembl)
        ntgt = int(r.drug_n_targets_ge55)
        if pmed >= 6.5 and ntgt <= 10:
            w = 0.60 * min(1.0, (pmed - 5.5) / 3.0) / math.log2(2.0 + ntgt)
            prev = inh_by_gene[r.gene].get(gkey)
            if prev is None or w > prev[0]:
                inh_by_gene[r.gene][gkey] = (w, f"ChEMBL pChEMBL={pmed:.2f} on {r.gene}")

    gkey_target_sets: dict[str, set[str]] = defaultdict(set)
    for dmap in (inh_by_gene, act_by_gene):
        for g_t, gdict in dmap.items():
            for gkey in gdict:
                gkey_target_sets[gkey].add(g_t)
    gkey_n_targets = {gkey: len(tset) for gkey, tset in gkey_target_sets.items()}
    druggable_genes = set(inh_by_gene.keys()) | set(act_by_gene.keys())

    met_pw_genes: dict[str, set[str]] = defaultdict(set)
    for r in df_ru.itertuples(index=False):
        if r.gene and r.is_metabolic_or_transport == "1":
            met_pw_genes[r.pathway_id].add(r.gene)
    gene_met_pws: dict[str, set[str]] = defaultdict(set)
    for pid, gset in met_pw_genes.items():
        if len(gset) <= 120:
            for g in gset:
                gene_met_pws[g].add(pid)

    def share_metabolic_pathway(g1: str, g2: str) -> bool:
        return bool(gene_met_pws.get(g1) and gene_met_pws.get(g2) and (gene_met_pws[g1] & gene_met_pws[g2]))

    isoform_pairs: set[tuple[str, str]] = set()
    hgnc_p = V4_LIB / "hgnc_gene_groups_v4.csv.gz"
    if hgnc_p.exists():
        df_hg = pd.read_csv(hgnc_p, dtype=str, keep_default_na=False)
        grp_to_syms: dict[str, list[str]] = defaultdict(list)
        grp_names: dict[str, str] = {}
        for r in df_hg.itertuples(index=False):
            grp_to_syms[r.gene_group_id].append(r.symbol)
            grp_names[r.gene_group_id] = r.gene_group
        for gid, syms in grp_to_syms.items():
            if 2 <= len(syms) <= 45 and "domain containing" not in grp_names[gid].lower():
                for i in range(len(syms)):
                    for j in range(i + 1, len(syms)):
                        isoform_pairs.add((syms[i], syms[j]))
                        isoform_pairs.add((syms[j], syms[i]))
    if (V3_TARGETS / "paralog_candidates.csv").exists():
        df_par = pd.read_csv(V3_TARGETS / "paralog_candidates.csv", dtype=str, keep_default_na=False)
        for r in df_par.itertuples(index=False):
            if r.gene != r.paralog and r.selected == "True":
                isoform_pairs.add((r.gene, r.paralog))
                isoform_pairs.add((r.paralog, r.gene))

    def same_isoform_family(g1: str, g2: str) -> bool:
        if (g1, g2) in isoform_pairs:
            return True
        return any(rxp.match(g1) and rxp.match(g2) for rxp in ISOFORM_SUPERFAMILY_RXS)

    signed_suppressors: dict[str, dict[str, tuple[float, str]]] = defaultdict(dict)
    for r in df_op.itertuples(index=False):
        if int(r.is_curated_core) != 1 or int(r.curation_effort) < 2:
            continue
        if int(r.sign) == -1:
            ce = int(r.curation_effort)
            w = min(1.0, 0.55 + 0.15 * math.log2(1.0 + ce))
            if r.source_gene in druggable_genes and r.target_gene in universe_set:
                prev = signed_suppressors[r.target_gene].get(r.source_gene)
                if prev is None or w > prev[0]:
                    signed_suppressors[r.target_gene][r.source_gene] = (w, f"OmniPath repressor {r.source_gene}--| {r.target_gene} (ce={ce})")
            if r.target_gene in druggable_genes and r.source_gene in universe_set:
                prev = signed_suppressors[r.source_gene].get(r.target_gene)
                if prev is None or w > prev[0]:
                    signed_suppressors[r.source_gene][r.target_gene] = (w, f"OmniPath downstream {r.source_gene}--| {r.target_gene} (ce={ce})")

    neighbors: dict[str, dict[str, dict]] = defaultdict(dict)

    def add_edge(a: str, b: str, chan: str, w: float, lbl: str) -> None:
        if a == b or a not in universe_set or b not in universe_set:
            return
        for u, v in ((a, b), (b, a)):
            rec = neighbors[u].get(v)
            if rec is None:
                rec = {"cpx": 0.0, "exp": 0.0, "db": 0.0, "org": 0.0, "best_w": 0.0, "lbl": "", "phys_lbl": ""}
                neighbors[u][v] = rec
            if w > rec[chan]:
                rec[chan] = w
            if w > rec["best_w"]:
                rec["best_w"] = w
                rec["lbl"] = lbl
            if chan in ("cpx", "exp", "org") and w > max(rec["cpx"], rec["exp"], rec["org"] if chan != "org" else 0.0):
                rec["phys_lbl"] = lbl

    acc_to_genes: dict[str, set[str]] = defaultdict(set)
    for r in df_gu.itertuples(index=False):
        if r.uniprot_acc:
            acc_to_genes[r.uniprot_acc.split("-")[0]].add(r.hgnc_symbol)
    for r in df_cp.itertuples(index=False):
        n_u = int(r.n_uniprot) if str(r.n_uniprot).isdigit() else 99
        if n_u > 15:
            continue
        members = sorted({g for a in r.uniprot_accs.split(";") for g in acc_to_genes.get(a, ()) if g in universe_set})
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                add_edge(members[i], members[j], "cpx", 1.0, f"ComplexPortal:{r.complex_name[:60]}")

    for r in df_str.itertuples(index=False):
        es = int(r.experimental) / 1000.0
        ds_v = int(r.database) / 1000.0
        if int(r.experimental) >= 500:
            add_edge(r.gene_a, r.gene_b, "exp", 0.92 * es, f"STRING_exp={es:.2f}")
        if int(r.database) >= 700:
            add_edge(r.gene_a, r.gene_b, "db", 0.78 * ds_v, f"STRING_db={ds_v:.2f}")

    pw_genes: dict[str, set[str]] = defaultdict(set)
    pw_name: dict[str, str] = {}
    for r in df_ru.itertuples(index=False):
        if not r.gene or r.gene not in universe_set:
            continue
        pw_genes[r.pathway_id].add(r.gene)
        pw_name[r.pathway_id] = r.pathway_name

    for pid in sorted(pw_genes.keys()):
        gset = pw_genes[pid]
        if not (2 <= len(gset) <= 35):
            continue
        pname = pw_name[pid]
        if not ORGANELLAR_PW_ALLOW_RX.search(pname) or NON_ORGANELLAR_BLOCK_RX.search(pname):
            continue
        d_in_pw = sorted(gset & druggable_genes)
        if not d_in_pw:
            continue
        pw_w = 0.60 / math.log2(2.0 + len(gset))
        for g in sorted(gset):
            for dh in d_in_pw:
                if g != dh:
                    add_edge(g, dh, "org", pw_w, f"Reactome_org:{pname[:60]}")

    def true_deg(gene: str) -> int:
        return max(1, full_str_deg.get(gene, 0), len(neighbors.get(gene, ())))

    score_rows = []
    cdg_rows = []
    layer_scores: dict[tuple[str, str], dict[str, float]] = {}
    n_genes_scored = 0

    for g in universe_genes:
        gdir = gene_dir[g]
        if gdir not in ("LoF", "GoF", "mixed"):
            continue
        nb = neighbors.get(g, {})
        sup = signed_suppressors.get(g, {})
        if not nb and not sup:
            continue
        is_chan_rec = bool(CHANNEL_OR_RECEPTOR_RX.match(g))
        dg = true_deg(g)
        self_inh_gkeys = set(inh_by_gene.get(g, {}).keys())
        self_act_gkeys = set(act_by_gene.get(g, {}).keys())

        cand_by_gkey: dict[str, tuple[float, str, str]] = {}
        cand_layers: dict[str, dict[str, float]] = {}

        def add_cand(gkey: str, sc: float, layer: str, detail: str) -> None:
            if gkey not in gkey_to_all_tids or gkey_n_targets.get(gkey, 999) > 18 or sc < 0.025:
                return
            dg6.update_layer_score(cand_layers, gkey, layer, sc)
            prev = cand_by_gkey.get(gkey)
            if prev is None or sc > prev[0]:
                cand_by_gkey[gkey] = (sc, layer, detail)

        # Layer S0: Signed OmniPath negative regulator inhibition
        if gdir in ("LoF", "mixed"):
            mult_s = 1.0 if gdir == "LoF" else 0.7
            for h, (sw, slbl) in sorted(sup.items()):
                if h not in inh_by_gene or same_isoform_family(g, h):
                    continue
                dh = true_deg(h)
                norm_s = sw / math.sqrt(math.log2(2.0 + dg) * math.log2(2.0 + dh))
                hd_i = 1.0 / math.log2(2.0 + len(inh_by_gene[h]))
                for gkey, (spec, dnote) in sorted(inh_by_gene[h].items()):
                    if gdir == "LoF" and gkey in self_inh_gkeys:
                        continue
                    prom_d = 1.0 / math.log2(2.0 + gkey_n_targets[gkey])
                    sc = round(3.0 * mult_s * norm_s * spec * hd_i * prom_d, 5)
                    add_cand(gkey, sc, "S0_signed_suppressor_inhibitor", f"{slbl}; {dnote}")

        # Layer S1: 1-hop direction-compatible partners
        # BUG FIX in v6: LoF activator/stabilizer transfer requires physical complex/experimental PPI or organellar module (`phys_w > 0`),
        # NOT `STRING_db`-only KEGG pathway co-annotation, and excludes non-complex paralogs (`same_isoform_family`).
        for h, erec in sorted(nb.items()):
            if h not in druggable_genes:
                continue
            dh = true_deg(h)
            phys_w = max(erec["cpx"], erec["exp"], erec["org"])
            if h in act_by_gene and gdir in ("LoF", "mixed") and phys_w > 0.0:
                if erec["cpx"] == 0.0 and same_isoform_family(g, h):
                    pass
                else:
                    norm_phys = phys_w / math.sqrt(math.log2(2.0 + dg) * math.log2(2.0 + dh))
                    hd_a = 1.0 / math.log2(2.0 + len(act_by_gene[h]))
                    mult = 1.0 if gdir == "LoF" else 0.7
                    plbl = erec["phys_lbl"] or erec["lbl"]
                    for gkey, (spec, dnote) in sorted(act_by_gene[h].items()):
                        if gdir == "LoF" and gkey in self_inh_gkeys:
                            continue
                        prom_d = 1.0 / math.log2(2.0 + gkey_n_targets[gkey])
                        sc = round(3.4 * mult * norm_phys * spec * hd_a * prom_d, 5)
                        add_cand(gkey, sc, "S1_ppi_or_complex_activator", f"{plbl} partner {h}; {dnote}")

            if h in inh_by_gene and gdir == "GoF":
                ew = erec["best_w"]
                norm_e = ew / math.sqrt(math.log2(2.0 + dg) * math.log2(2.0 + dh))
                hd_i = 1.0 / math.log2(2.0 + len(inh_by_gene[h]))
                for gkey, (spec, dnote) in sorted(inh_by_gene[h].items()):
                    if gkey in self_act_gkeys:
                        continue
                    prom_d = 1.0 / math.log2(2.0 + gkey_n_targets[gkey])
                    sc = round(3.4 * norm_e * spec * hd_i * prom_d, 5)
                    add_cand(gkey, sc, "S1_ppi_or_complex_inhibitor_GoF", f"{erec['lbl']} partner {h} of GoF {g}; {dnote}")

        # Layer S3: 2-hop ComplexPortal / STRING_exp bridge
        if not cand_by_gkey:
            for m, rec1 in sorted(nb.items()):
                ew1 = max(rec1["cpx"], rec1["exp"])
                if ew1 < 0.60 or true_deg(m) > 40:
                    continue
                if same_isoform_family(g, m) or (rec1["cpx"] > 0 and is_chan_rec and gdir == "LoF"):
                    continue
                for h2, rec2 in sorted(neighbors.get(m, {}).items()):
                    if h2 == g or h2 not in druggable_genes:
                        continue
                    ew2 = max(rec2["cpx"], rec2["exp"])
                    if ew2 < 0.60 or same_isoform_family(g, h2) or same_isoform_family(m, h2):
                        continue
                    norm2 = 0.55 * (ew1 * ew2) / ((math.log2(2.0 + dg) * math.log2(2.0 + true_deg(m)) * math.log2(2.0 + true_deg(h2))) ** (1.0 / 3.0))
                    if h2 in act_by_gene and gdir in ("LoF", "mixed"):
                        hd_a = 1.0 / math.log2(2.0 + len(act_by_gene[h2]))
                        for gkey, (spec, dnote) in sorted(act_by_gene[h2].items()):
                            if gdir == "LoF" and gkey in self_inh_gkeys:
                                continue
                            prom_d = 1.0 / math.log2(2.0 + gkey_n_targets[gkey])
                            sc = round(2.6 * norm2 * spec * hd_a * prom_d, 5)
                            add_cand(gkey, sc, "S3_2hop_ppi_activator", f"2-hop {g}-({rec1['lbl']})-{m}-({rec2['lbl']})-{h2}; {dnote}")
                    elif h2 in inh_by_gene and gdir == "GoF":
                        if share_metabolic_pathway(g, m) or share_metabolic_pathway(m, h2) or share_metabolic_pathway(g, h2):
                            continue
                        hd_i = 1.0 / math.log2(2.0 + len(inh_by_gene[h2]))
                        for gkey, (spec, dnote) in sorted(inh_by_gene[h2].items()):
                            if gkey in self_act_gkeys:
                                continue
                            prom_d = 1.0 / math.log2(2.0 + gkey_n_targets[gkey])
                            sc = round(2.2 * norm2 * spec * hd_i * prom_d, 5)
                            add_cand(gkey, sc, "S3_2hop_ppi_inhibitor_GoF", f"2-hop GoF {g}-({rec1['lbl']})-{m}-({rec2['lbl']})-{h2}; {dnote}")

        if not cand_by_gkey:
            continue
        n_genes_scored += 1
        top_gkeys = sorted(cand_by_gkey.items(), key=lambda kv: (-kv[1][0], kv[0]))[:30]
        for gkey, (sc, layer, detail) in top_gkeys:
            tids_sorted = sorted(gkey_to_all_tids[gkey])
            for tid in tids_sorted:
                score_rows.append({"gene": g, "intervention_id": tid, "score": sc, "layer": layer})
                for rule, rule_score in cand_layers.get(gkey, {}).items():
                    dg6.update_layer_score(layer_scores, (g, tid), rule, rule_score)
            if g in cdg198 and gkey in gkey_to_cdg_tids:
                tid0 = dg6.canonical_rep_tid(gkey_to_cdg_tids[gkey], drug_meta)
                dm = drug_meta[tid0]
                cdg_rows.append({
                    "gene": g,
                    "therapeutic_id": tid0,
                    "chembl_id": dm["chembl_id"],
                    "drug_name": dm["name"],
                    "score": sc,
                    "layer": layer,
                    "oral": dm["oral"],
                    "cns_mpo_5": "" if dm["cns_mpo"] is None else dm["cns_mpo"],
                    "black_box_warning": dm["black_box"],
                    "detail": detail,
                })

    tied_by_id = dg6.break_ties_by_identifier({(r["gene"], r["intervention_id"]): r["score"] for r in score_rows}, group_of)
    for r in score_rows:
        r["score"] = tied_by_id[(r["gene"], r["intervention_id"])]
    score_rows.sort(key=lambda r: (r["gene"], -r["score"], r["intervention_id"]))

    df_scores = pd.DataFrame(score_rows)
    io_v6.write_csv(out / "scores_long.csv.gz", df_scores)
    io_v6.write_csv(out / "layer_scores_long.csv.gz", pd.DataFrame(dg6.layer_rows(layer_scores, group_of), columns=["gene", "intervention_id", "layer", "score"]))
    io_v6.write_text(out / "universe_genes.txt", "\n".join(universe_genes) + "\n")
    io_v6.write_json(out / "scope.json", {
        "genes_file": "universe_genes.txt",
        "libraries": ["L_drug_approved_v4"],
        "unlisted_score": 0.0,
        "mechanism_classes": ["other", "chaperone_or_stabilizer", "substrate_reduction_or_blocking"],
        "notes": "Bug-fixed suppressor_drug_v6 engine requiring physical complex/experimental PPI for S1 LoF activator transfer (eliminating STRING_db pathway co-annotation leakage).",
    })
    df_cdg = pd.DataFrame(cdg_rows).sort_values(["gene", "score", "drug_name"], ascending=[True, False, True], kind="mergesort") if cdg_rows else pd.DataFrame()
    io_v6.write_csv(out / "cdg198_hits.csv", df_cdg)

    summary = {
        "method": "suppressor_drug_v6",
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
