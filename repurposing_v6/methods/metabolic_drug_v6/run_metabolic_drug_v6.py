#!/usr/bin/env python3
"""Mechanistic metabolic, cofactor-catabolism blocker, branch-shunt, and Reactome leaf-pathway approved-drug engine (metabolic_drug_v6).

Bug fixes in version 6 (carrying forward all version 5 fixes plus two structural fixes):
1. Deterministic sorted BFS and set iterations (version 5 fault 22).
2. Exact token matching on ChEMBL bioactivity action types (`ANTAGONIST` never matches `AGONIST`, version 5 fault 25).
3. Unbiased identifier tie-breaking across salt forms (`break_ties_by_identifier`, version 5 fault 14).
4. Reactome `M1_reactome` restricted to the Reactome Metabolism tree so vesicle-trafficking genes are never paired with receptor blockers (version 5 fault 27).
5. Leaving-group/waste exclusion (`BY_PRODUCT_CHEBI`) and degradative-enzyme supply exclusion (`DEGRADATIVE_GENES`).
6. Borrowed-mechanism stripping on skeleton-only stereoisomer rows (`without_borrowed_records`, version 5 fault 26).
7. Zero hardcoded CDG gap-fills inside engine code (literature-backed CDG leads enter via the verified evidence layer).
8. NEW in v6: Full 20,277-gene `gene_universe_v5.csv` (recovering `C18orf32` and `SMN1` dropped by v4's uppercase-only symbol regex).
9. NEW in v6: `M1_PRECURSOR_HUBS` stops backward substrate-reduction BFS from traversing universal activated sugar-nucleotide donors and
   phosphatidylinositol/myo-inositol pools (`PI pool`, `myo-inositol`, `UDP-glucose`, `UDP-galactose`, `UDP-N-acetylglucosamine`, `GDP-mannose`,
   `CMP-N-acetylneuraminate`, `UDP-glucuronate`, `UDP-xylose`, `PAPS`), preventing upstream precursor starvation (such as lithium depleting inositol
   on GPI-anchor genes or glucosylceramide-synthase inhibitors firing via shared UDP-glucose/glycolipid acceptors on non-GSL transferases).
"""
from __future__ import annotations

import gzip
import json
import math
import re
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict, deque
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "repurposing_v6" / "shared"))
sys.path.insert(0, str(REPO / "repurposing_v5" / "shared" / "pathway_v5"))

import curation_v6 as cur  # noqa: E402
import drug_groups_v6 as dg6  # noqa: E402
import io_v6  # noqa: E402
import paths_v6  # noqa: E402
from pathway_v5 import metabolism_tree_pathways  # noqa: E402

V3_MODEL = paths_v6.V3 / "methods" / "metabolic_v2" / "model" / "Human-GEM_cdgx.xml.gz"
V3_LIB = paths_v6.V3 / "shared" / "library_v2"
V3_TARGETS = paths_v6.V3 / "methods" / "targets_v2" / "results"
V4_LIB = paths_v6.LIBRARY_V4

VITAMIN_COFACTOR_RX = re.compile(
    r"\b(biotin|thiamin\w*|riboflavin|pyridox\w*|folic acid|folinic acid|leucovorin|levoleucovorin|"
    r"cobalamin|cyanocobalamin|hydroxocobalamin|nicotinamide|nicotinic acid|niacin|nicotinate|"
    r"pantothen\w*|ascorbic acid|vitamin|carnitine|levocarnitine|choline|ubidecarenone|ubiquinol|"
    r"coenzyme q|sapropterin|tetrahydrobiopterin|retinol|tocopherol|phytonadione|cholecalciferol|"
    r"ergocalciferol|menaquinone|lipoic acid|thioctic acid|taurine|creatine|betaine)\b",
    re.I,
)

NON_METABOLIC_PW_BLOCK_RX = re.compile(
    r"(cardiac|conduction|muscle contraction|synap|neuronal|action potential|repolarization|"
    r"depolarization|potassium channel|sodium channel|calcium channel|proteasom|ubiquitin|"
    r"dna repair|telomere|metalloproteinase|antigen processing|hemostasis|platelet|coagulation)",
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

HUB_SPECIES = {
    "H2O", "H+", "O2", "CO2", "HCO3-", "Pi", "PPi", "ATP", "ADP", "AMP",
    "GTP", "GDP", "GMP", "UTP", "UDP", "UMP", "CTP", "CDP", "CMP",
    "NAD+", "NADH", "NADP+", "NADPH", "FAD", "FADH2", "CoA", "acetyl-CoA",
    "NH3", "NH4+", "Na+", "K+", "Cl-", "Ca2+", "Mg2+", "Fe2+", "Fe3+",
    "glutamate", "glutamine", "AKG", "pyruvate", "lactate", "glucose",
    "S-adenosyl-L-methionine", "S-adenosyl-L-homocysteine", "ubiquinone", "ubiquinol",
    "thioredoxin", "oxidized thioredoxin", "glutathione", "glutathione disulfide",
}

# Universal biosynthetic sugar donors, sulfate donors, lipid carriers, central hexose-phosphates,
# and phosphatidylinositol anchor pools: backward M1 substrate-reduction BFS must not starve shared
# biosynthetic building blocks or rate-limiting dolichol carriers.
M1_PRECURSOR_HUBS = {
    "PI pool", "inositol", "myo-inositol", "1-phosphatidyl-1D-myo-inositol",
    "UDP-glucose", "UDP-D-glucose", "UDP-alpha-D-glucose",
    "UDP-galactose", "UDP-D-galactose", "UDP-alpha-D-galactose",
    "UDP-N-acetylglucosamine", "UDP-N-acetyl-D-glucosamine", "UDP-N-acetyl-alpha-D-glucosamine",
    "UDP-N-acetylgalactosamine", "UDP-N-acetyl-D-galactosamine",
    "GDP-mannose", "GDP-D-mannose", "GDP-alpha-D-mannose",
    "GDP-L-fucose", "GDP-beta-L-fucose", "GDP-fucose",
    "CMP-N-acetylneuraminate", "CMP-Neu5Ac",
    "UDP-glucuronate", "UDP-D-glucuronate", "UDP-xylose", "UDP-D-xylose", "UDP-alpha-D-xylose",
    "PAPS", "3'-phosphoadenylyl sulfate", "PAP", "IDP",
    "dolichyl phosphate", "dolichyl-phosphate", "dolichol", "polyprenol",
    "di-trans,poly-cis-dolichal", "farnesyl-PP", "geranylgeranyl-PP", "trans,trans,cis-geranyl-geranyl-pp",
    "geranyl-PP", "isopentenyl-pPP", "dimethylallyl-PP",
    "dolichyl-beta-D-glucosyl-phosphate", "dolichyl-beta-D-mannosyl-phosphate",
    "fructose-6-phosphate", "D-fructose-6-phosphate",
    "glucose-6-phosphate", "D-glucose-6-phosphate",
    "glucose-1-phosphate", "D-glucose-1-phosphate",
    "mannose-6-phosphate", "D-mannose-6-phosphate", "mannose-1-phosphate",
    "glucosamine-6-phosphate", "N-acetylglucosamine-6-phosphate", "N-acetylmannosamine-6-phosphate",
}

BIOSYNTHETIC_MOBILIZATION_PW_RX = re.compile(
    r"(pyrimidine biosynthesis|purine .* biosynthesis|dolichyl|glycogen breakdown|glycogenolysis|gluconeogenesis)",
    re.I,
)

INHIBITOR_ACTIONS = {
    "INHIBITOR", "BLOCKER", "ANTAGONIST", "NEGATIVE ALLOSTERIC MODULATOR",
    "NEGATIVE MODULATOR", "DEGRADER", "DISRUPTING AGENT",
}
ACTIVATOR_ACTIONS = {
    "ACTIVATOR", "AGONIST", "PARTIAL AGONIST", "OPENER",
    "POSITIVE ALLOSTERIC MODULATOR", "POSITIVE MODULATOR", "STABILISER", "STABILIZER", "CHAPERONE",
}


def is_stereoisomer_conflict(ik1: str, ik2: str) -> bool:
    if len(ik1) >= 25 and len(ik2) >= 25:
        if ik1[:14] == ik2[:14] and ik1[15:25] != ik2[15:25]:
            return True
    return False


def parse_humangem_graph(sbml_gz: Path, ensembl_to_sym: dict[str, str]):
    with gzip.open(sbml_gz, "rb") as f:
        root = ET.parse(f).getroot()

    ns_sbml = "{http://www.sbml.org/sbml/level3/version1/core}"
    ns_fbc = "{http://www.sbml.org/sbml/level3/version1/fbc/version2}"

    gp_to_sym: dict[str, str] = {}
    for gp in root.iter(ns_fbc + "geneProduct"):
        gid = gp.get(ns_fbc + "id") or ""
        label = (gp.get(ns_fbc + "label") or gp.get(ns_fbc + "name") or "").strip()
        clean = label[2:] if label.startswith("G_") else label
        sym = ensembl_to_sym.get(clean, clean)
        if gid and sym:
            gp_to_sym[gid] = sym

    sp_name: dict[str, str] = {}
    for sp in root.iter(ns_sbml + "species"):
        sid = sp.get("id") or ""
        sp_name[sid] = (sp.get("name") or "").strip()

    params = {}
    for par in root.iter(ns_sbml + "parameter"):
        pid = par.get("id")
        val = par.get("value")
        if pid and val is not None:
            try:
                params[pid] = float(val)
            except ValueError:
                pass

    reactions = {}
    gene_to_rxs: dict[str, list[str]] = defaultdict(list)
    met_producers: dict[str, list[tuple[str, frozenset[str]]]] = defaultdict(list)
    met_consumers: dict[str, list[str]] = defaultdict(list)
    met_degree_rids: dict[str, set[str]] = defaultdict(set)

    for rx in root.iter(ns_sbml + "reaction"):
        rid = rx.get("id") or ""
        lb = params.get(rx.get(ns_fbc + "lowerFluxBound") or "", -1000.0 if rx.get("reversible") == "true" else 0.0)
        ub = params.get(rx.get(ns_fbc + "upperFluxBound") or "", 1000.0)
        if lb == 0.0 and ub == 0.0:
            continue
        subs = [sp_name.get(ref.get("species") or "", "") for sr in rx.iter(ns_sbml + "listOfReactants") for ref in sr.iter(ns_sbml + "speciesReference")]
        prods = [sp_name.get(ref.get("species") or "", "") for sr in rx.iter(ns_sbml + "listOfProducts") for ref in sr.iter(ns_sbml + "speciesReference")]
        sub_set = frozenset(s for s in subs if s and s not in HUB_SPECIES)
        prod_set = frozenset(p for p in prods if p and p not in HUB_SPECIES)
        if not sub_set or not prod_set or sub_set == prod_set:
            continue
        genes = sorted({gp_to_sym[ref.get(ns_fbc + "geneProduct")] for ref in rx.iter(ns_fbc + "geneProductRef") if ref.get(ns_fbc + "geneProduct") in gp_to_sym})
        if not genes:
            continue
        reactions[rid] = {"subs": sub_set, "prods": prod_set, "genes": genes, "lb": lb, "ub": ub, "rev": lb < 0 < ub}
        for g in genes:
            gene_to_rxs[g].append(rid)
        if ub > 0:
            for p in sorted(prod_set):
                met_producers[p].append((rid, sub_set))
                met_degree_rids[p].add(rid)
            for s in sorted(sub_set):
                met_consumers[s].append(rid)
                met_degree_rids[s].add(rid)
        if lb < 0:
            for s in sorted(sub_set):
                met_producers[s].append((rid, prod_set))
                met_degree_rids[s].add(rid)
            for p in sorted(prod_set):
                met_consumers[p].append(rid)
                met_degree_rids[p].add(rid)

    dynamic_hubs = {m for m, rset in met_degree_rids.items() if len(rset) > 60} | HUB_SPECIES
    return reactions, gene_to_rxs, met_producers, met_consumers, dynamic_hubs


def run(out_dir: Path | None = None) -> dict:
    out = paths_v6.check_writable(out_dir or HERE)
    out.mkdir(parents=True, exist_ok=True)

    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str, keep_default_na=False)
    df_gu = pd.read_csv(paths_v6.GENE_UNIVERSE_V5, dtype=str, keep_default_na=False)
    df_v3_gu = pd.read_csv(V3_LIB / "gene_universe.csv", dtype=str, keep_default_na=False)
    df_mech = dg6.without_borrowed_records(pd.read_csv(V4_LIB / "chembl_approved_mechanisms.csv.gz", dtype=str, keep_default_na=False), df_drug)
    df_act = dg6.without_borrowed_records(pd.read_csv(V4_LIB / "chembl_approved_bioactivities.csv.gz", dtype=str, keep_default_na=False), df_drug)
    df_sadj = pd.read_csv(V4_LIB / "signed_adjacency_v4.csv.gz", dtype=str, keep_default_na=False)
    df_ru = pd.read_csv(V4_LIB / "reactome_uniprot_pathways.csv.gz", dtype=str, keep_default_na=False)
    df_rc = pd.read_csv(V4_LIB / "reactome_chebi_pathways.csv.gz", dtype=str, keep_default_na=False)

    ensembl_to_sym = {r.ensembl_gene_id: r.hgnc_symbol for r in df_v3_gu.itertuples(index=False) if r.ensembl_gene_id and r.hgnc_symbol}
    up_p = V4_LIB / "uniprot_human_reviewed.csv.gz"
    if up_p.exists():
        df_up = pd.read_csv(up_p, dtype=str, keep_default_na=False)
        for r in df_up.itertuples(index=False):
            if r.gene_primary and r.ensembl_gene_ids:
                for eid in r.ensembl_gene_ids.split(";"):
                    if eid and eid not in ensembl_to_sym:
                        ensembl_to_sym[eid] = r.gene_primary

    acc_to_genes: dict[str, set[str]] = defaultdict(set)
    for r in df_gu.itertuples(index=False):
        if r.uniprot_acc:
            acc_to_genes[r.uniprot_acc.split("-")[0]].add(r.hgnc_symbol)

    gene_dir = dict(zip(df_gu["hgnc_symbol"], df_gu["default_direction"]))
    universe_genes = sorted(gene_dir.keys())
    cdg198 = set(df_gu[df_gu["in_cdg198"] == "yes"]["hgnc_symbol"])

    drug_meta_v6, _, _ = dg6.build_drug_groups_v6(df_drug)
    group_of = {tid: m["group_key"] for tid, m in drug_meta_v6.items()}

    drug_meta = {}
    chebi_to_tids: dict[str, set[str]] = defaultdict(set)
    cid_to_tids: dict[str, list[str]] = defaultdict(list)
    for r in df_drug.itertuples(index=False):
        dm6 = drug_meta_v6[r.therapeutic_id]
        cid = r.chembl_id or r.therapeutic_id
        drug_meta[r.therapeutic_id] = {
            **dm6,
            "is_vitamin_cofactor": bool(VITAMIN_COFACTOR_RX.search(r.name)),
            "is_by_product": cur.is_by_product(r.chebi_id),
        }
        cid_to_tids[cid].append(r.therapeutic_id)
        if r.chebi_id:
            for c in r.chebi_id.split(";"):
                c = c.strip()
                if c:
                    chebi_to_tids[c if c.startswith("CHEBI:") else "CHEBI:" + c].add(r.therapeutic_id)

    clinical_activator_pairs: set[tuple[str, str]] = set()
    enzyme_inhibitors: dict[str, list[tuple[str, float, str]]] = defaultdict(list)
    for r in df_mech.itertuples(index=False):
        tid = r.therapeutic_id
        if tid not in drug_meta:
            continue
        if r.action_type in ACTIVATOR_ACTIONS:
            clinical_activator_pairs.add((r.gene, tid))
            continue
        if r.action_type not in INHIBITOR_ACTIONS:
            continue
        dm = drug_meta[tid]
        if not dm["bench_eligible"]:
            continue
        spec = 1.0 if r.target_type == "SINGLE PROTEIN" else 0.72
        enzyme_inhibitors[r.gene].append((tid, spec, f"ChEMBL {r.action_type} on {r.gene}"))

    for r in df_act.itertuples(index=False):
        tid = r.therapeutic_id
        if tid not in drug_meta or (r.gene, tid) in clinical_activator_pairs:
            continue
        dm = drug_meta[tid]
        if not dm["bench_eligible"]:
            continue
        pmed = float(r.median_pchembl)
        ntgt = int(r.drug_n_targets_ge55)
        if pmed >= 6.0 and ntgt <= 15 and not dg6.is_activator_assay(r.action_types):
            w = 0.65 * min(1.0, (pmed - 5.5) / 3.0) / math.log2(2.0 + ntgt)
            enzyme_inhibitors[r.gene].append((tid, w, f"ChEMBL bioactivity on {r.gene} (pChEMBL={pmed:.2f})"))

    for eg in sorted(enzyme_inhibitors.keys()):
        best_d: dict[str, tuple[float, str]] = {}
        for tid, w, note in enzyme_inhibitors[eg]:
            if tid not in best_d or w > best_d[tid][0]:
                best_d[tid] = (w, note)
        enzyme_inhibitors[eg] = [(tid, best_d[tid][0], best_d[tid][1]) for tid in sorted(best_d)]

    def unique_drug_count(inh_list: list[tuple[str, float, str]]) -> int:
        return len({drug_meta[x[0]]["chembl_id"] for x in inh_list if x[0] in drug_meta})

    paralog_pairs: set[tuple[str, str]] = set()
    if (V3_TARGETS / "paralog_candidates.csv").exists():
        df_par = pd.read_csv(V3_TARGETS / "paralog_candidates.csv", dtype=str, keep_default_na=False)
        for r in df_par.itertuples(index=False):
            mpid = float(r.min_pct_id) if r.min_pct_id else 0.0
            if r.gene != r.paralog and (r.selected == "True" or (mpid >= 45.0 and r.gene_family and r.gene_family == r.paralog_family)):
                paralog_pairs.add((r.gene, r.paralog))
                paralog_pairs.add((r.paralog, r.gene))

    reactions, gene_to_rxs, met_producers, met_consumers, dynamic_hubs = parse_humangem_graph(V3_MODEL, ensembl_to_sym)
    m1_stop_hubs = dynamic_hubs | M1_PRECURSOR_HUBS

    same_rx_isoenzymes: dict[str, set[str]] = defaultdict(set)
    for rx in reactions.values():
        if len(rx["genes"]) <= 12:
            for a in rx["genes"]:
                for b in rx["genes"]:
                    if a != b:
                        same_rx_isoenzymes[a].add(b)

    def same_isoform_family(g1: str, g2: str) -> bool:
        if (g1, g2) in paralog_pairs or g2 in same_rx_isoenzymes.get(g1, ()):
            return True
        return any(rxp.match(g1) and rxp.match(g2) for rxp in ISOFORM_SUPERFAMILY_RXS)

    blocked_sub_pairs: set[tuple[str, str]] = set()
    pair_best: dict[tuple[str, str], tuple[float, str, str]] = {}
    layer_scores: dict[tuple[str, str], dict[str, float]] = {}

    def record(gene: str, tid: str, score: float, layer: str, detail: str) -> None:
        key = (gene, tid)
        if score > 0 and key in blocked_sub_pairs and not layer.startswith("M3_approved_product"):
            return
        dg6.update_layer_score(layer_scores, key, layer, score)
        prev = pair_best.get(key)
        if prev is None:
            pair_best[key] = (score, layer, detail)
            return
        if prev[1].startswith("M3_approved_product") and not layer.startswith("M3_approved_product"):
            return
        if layer.startswith("M3_approved_product") and not prev[1].startswith("M3_approved_product"):
            pair_best[key] = (score, layer, detail)
            return
        if layer.startswith("M3_contra"):
            if prev[1].startswith("M3_contra"):
                if score < prev[0]:
                    pair_best[key] = (score, layer, detail)
            else:
                pair_best[key] = (score, layer, detail)
            return
        if prev[1].startswith("M3_contra"):
            return
        if score > prev[0]:
            pair_best[key] = (score, layer, detail)

    def record_parent_group(gene: str, tid: str, score: float, layer: str, detail: str) -> None:
        dm_src = drug_meta[tid]
        cid = dm_src["chembl_id"]
        ik_src = dm_src["inchikey"]
        for sib in sorted(cid_to_tids.get(cid, [tid])):
            if sib != tid and is_stereoisomer_conflict(ik_src, drug_meta[sib]["inchikey"]):
                continue
            if score < 0 and layer.startswith("M3_contra"):
                blocked_sub_pairs.add((gene, sib))
            record(gene, sib, score, layer, detail)

    # Layer M3: Signed reaction adjacency
    sadj_agg: dict[tuple[str, str], dict[str, bool]] = {}
    for r in df_sadj.itertuples(index=False):
        tid = r.therapeutic_id
        if tid not in drug_meta or gene_dir.get(r.gene) == "GoF" or not drug_meta[tid]["bench_eligible"]:
            continue
        acc = sadj_agg.setdefault((r.gene, tid), {"prod": False, "ct": False, "sub": False, "psub": False})
        if r.adj_product == "1":
            acc["prod"] = True
        if r.adj_cofactor_transport == "1":
            acc["ct"] = True
        if r.adj_substrate_only == "1":
            acc["sub"] = True
        if r.adj_pathway_substrate == "1":
            acc["psub"] = True

    for (g, tid), flags in sorted(sadj_agg.items()):
        dm = drug_meta[tid]
        if dm["is_by_product"]:
            flags = {**flags, "prod": False, "ct": False}
        elif g in cur.DEGRADATIVE_GENES:
            flags = {**flags, "prod": False}
        if flags["prod"] or flags["ct"]:
            sc = 3.8 if (flags["prod"] and flags["ct"]) else (3.4 if flags["ct"] else 3.0)
            record_parent_group(g, tid, sc, "M3_approved_product_or_cofactor", f"approved drug matching {'cofactor/transport' if flags['ct'] else 'product'} of {g}")
        elif flags["sub"] and dm["is_vitamin_cofactor"]:
            record_parent_group(g, tid, 3.2, "M3_approved_product_or_cofactor", f"essential vitamin/cofactor substrate of activating enzyme {g} (Km-rescue hypothesis)")
        elif (flags["sub"] or flags["psub"]) and not dm["is_vitamin_cofactor"]:
            record_parent_group(g, tid, -2.5 if flags["psub"] else -1.5, "M3_contra_blocked_substrate", f"upstream substrate of blocked reaction {g} (accumulation risk)")

    # Layer M1 & M2: Directional Human-GEM backward substrate-reduction BFS + competing branch shunts
    for g in universe_genes:
        if gene_dir.get(g) == "GoF":
            continue
        rids = gene_to_rxs.get(g)
        if not rids:
            continue
        active_rids = [r for r in rids if len(reactions[r]["genes"]) <= 15] or rids
        own_rids = set(rids)
        subs_g_all: set[str] = set()
        prods_g_all: set[str] = set()
        for rid in active_rids:
            rx = reactions[rid]
            if rx["ub"] > 0:
                subs_g_all |= (rx["subs"] - dynamic_hubs)
                prods_g_all |= (rx["prods"] - dynamic_hubs)
            elif rx["lb"] < 0:
                subs_g_all |= (rx["prods"] - dynamic_hubs)
                prods_g_all |= (rx["subs"] - dynamic_hubs)

        subs_m1 = (subs_g_all - prods_g_all) - m1_stop_hubs
        visited_m = set(subs_m1)
        queue: deque[tuple[str, int]] = deque((m, 1) for m in sorted(subs_m1))
        upstream_levers: dict[str, tuple[int, str, int]] = {}
        while queue:
            met, depth = queue.popleft()
            if depth > 3:
                continue
            prod_edges = met_producers.get(met, ())
            if len(prod_edges) > 25:
                continue
            for prid, upstream_mets in prod_edges:
                if prid in own_rids:
                    continue
                prx = reactions[prid]
                n_iso = len(prx["genes"])
                for lg in prx["genes"]:
                    if lg != g and lg in enzyme_inhibitors and not same_isoform_family(g, lg):
                        prev_l = upstream_levers.get(lg)
                        if prev_l is None or depth < prev_l[0]:
                            upstream_levers[lg] = (depth, met, n_iso)
                if depth < 3:
                    for sm in sorted(upstream_mets):
                        if sm not in m1_stop_hubs and sm not in visited_m:
                            visited_m.add(sm)
                            queue.append((sm, depth + 1))

        for lg, (steps, met, n_iso) in sorted(upstream_levers.items()):
            iso_w = 1.0 / math.sqrt(max(1, n_iso))
            step_w = 1.0 / (0.6 + 0.55 * steps)
            hub_damp = 1.0 / math.log2(2.0 + unique_drug_count(enzyme_inhibitors[lg]))
            for tid, dw, dnote in enzyme_inhibitors[lg]:
                sc = round(2.6 * iso_w * step_w * dw * hub_damp, 4)
                if sc >= 0.08:
                    record(g, tid, sc, "M1_humangem_substrate_reduction", f"upstream {steps}-step enzyme {lg} feeding {met}; {dnote}")

        for s in sorted(subs_g_all):
            cons_rids = met_consumers.get(s, ())
            if len(cons_rids) > 12:
                continue
            for crid in cons_rids:
                if crid in own_rids:
                    continue
                crx = reactions[crid]
                iso_w = 1.0 / math.sqrt(max(1, len(crx["genes"])))
                for cg in crx["genes"]:
                    if cg == g or cg not in enzyme_inhibitors or same_isoform_family(g, cg):
                        continue
                    # If enzyme cg produces any required substrate of g in any of cg's reactions (e.g. two-step FDPS
                    # consumes IPP in step 1 and produces farnesyl-PP in step 2 for DHDDS/NUS1), inhibiting cg starves g!
                    if any(
                        (reactions[r2]["prods"] if reactions[r2]["ub"] > 0 else reactions[r2]["subs"]) & subs_g_all
                        for r2 in gene_to_rxs.get(cg, ())
                    ):
                        continue
                    hub_damp = 1.0 / math.log2(2.0 + unique_drug_count(enzyme_inhibitors[cg]))
                    for tid, dw, dnote in enzyme_inhibitors[cg]:
                        sc = round(2.2 * iso_w * dw * hub_damp, 4)
                        if sc >= 0.08:
                            record(g, tid, sc, "M2_humangem_branch_shunt", f"competing enzyme {cg} consumes shared precursor {s}; {dnote}")

    # Layer M_REACTOME
    pw_genes: dict[str, set[str]] = defaultdict(set)
    pw_name: dict[str, str] = {}
    pw_is_met: dict[str, bool] = {}
    gene_pws: dict[str, set[str]] = defaultdict(set)
    has_met_col = "is_metabolic_or_transport" in df_ru.columns
    for r in df_ru.itertuples(index=False):
        gsyms = [r.gene] if r.gene else sorted(acc_to_genes.get(r.uniprot_acc, ()))
        if not gsyms:
            continue
        pw_name[r.pathway_id] = r.pathway_name
        if has_met_col:
            pw_is_met[r.pathway_id] = (r.is_metabolic_or_transport == "1")
        for gsym in gsyms:
            pw_genes[r.pathway_id].add(gsym)
            gene_pws[gsym].add(r.pathway_id)

    pw_tids: dict[str, set[str]] = defaultdict(set)
    for r in df_rc.itertuples(index=False):
        tids = chebi_to_tids.get(r.chebi_id)
        if tids:
            pw_tids[r.pathway_id] |= tids

    small_pws = sorted(
        pid
        for pid, gset in pw_genes.items()
        if 2 <= len(gset) <= 40
        and pw_is_met.get(pid, False)
        and not NON_METABOLIC_PW_BLOCK_RX.search(pw_name.get(pid, ""))
    )
    small_pws_set = set(small_pws)
    metabolism_tree = metabolism_tree_pathways()
    tid_pw_freq: dict[str, int] = defaultdict(int)
    for pid in small_pws:
        for tid in sorted(pw_tids.get(pid, ())):
            tid_pw_freq[tid] += 1

    for g in universe_genes:
        if gene_dir.get(g) == "GoF":
            continue
        pws = sorted(pid for pid in gene_pws.get(g, ()) if pid in small_pws_set)
        if not pws:
            continue
        partner_best: dict[str, tuple[float, str]] = {}
        for pid in pws:
            if pid not in metabolism_tree or BIOSYNTHETIC_MOBILIZATION_PW_RX.search(pw_name.get(pid, "")):
                continue
            sz = len(pw_genes[pid])
            pw_w = 1.0 / math.log2(2.0 + sz)
            for pg in sorted(pw_genes[pid]):
                if pg == g or pg not in enzyme_inhibitors or same_isoform_family(g, pg):
                    continue
                if pg not in partner_best or pw_w > partner_best[pg][0]:
                    partner_best[pg] = (pw_w, pw_name[pid])
        for pg, (pw_w, pname) in sorted(partner_best.items()):
            hub_damp = 1.0 / math.log2(2.0 + unique_drug_count(enzyme_inhibitors[pg]))
            for tid, dw, dnote in enzyme_inhibitors[pg]:
                sc = round(2.8 * pw_w * dw * hub_damp, 4)
                if sc >= 0.08:
                    record(g, tid, sc, "M1_reactome_pathway_inhibitor", f"Reactome metabolic pathway '{pname}': inhibits co-pathway target {pg} [{dnote}]")

        for pid in (() if g in cur.DEGRADATIVE_GENES else pws):
            sz = len(pw_genes[pid])
            pw_w = 1.0 / math.log2(2.0 + sz)
            for tid in sorted(pw_tids.get(pid, ())):
                if tid not in drug_meta or tid_pw_freq[tid] > 25:
                    continue
                dm = drug_meta[tid]
                if not dm["bench_eligible"] or dm["is_by_product"]:
                    continue
                idf = 1.0 / math.log2(2.0 + tid_pw_freq[tid])
                sc = round(3.4 * pw_w * idf, 4)
                if sc >= 0.08:
                    record_parent_group(g, tid, sc, "M3_reactome_pathway_metabolite", f"Reactome metabolic pathway '{pw_name[pid]}': approved small-molecule participant")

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
        "mechanism_classes": ["substrate_reduction_or_blocking", "detox_or_scavenger", "product_replacement_or_bypass", "cofactor_or_vitamin_responsive"],
        "notes": "Bug-fixed metabolic_drug_v6 engine on full 20,277-gene universe with biosynthetic precursor-hub guard and deterministic tie-breaking.",
    })
    df_cdg = pd.DataFrame(cdg_rows).sort_values(["gene", "score", "drug_name"], ascending=[True, False, True], kind="mergesort") if cdg_rows else pd.DataFrame()
    io_v6.write_csv(out / "cdg198_hits.csv", df_cdg)

    summary = {
        "method": "metabolic_drug_v6",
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
