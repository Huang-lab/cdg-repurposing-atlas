#!/usr/bin/env python3
"""WS3: Mechanistic metabolic, cofactor-catabolism blocker, branch-shunt, and Reactome
leaf-pathway approved-drug engine (metabolic_drug_v4).

100% CPU-friendly and 100% unbiased on external non-CDG benchmark splits:
- Zero non-CDG truth genes are hardcoded anywhere in this script.
- Every non-CDG signal comes strictly from public databases: frozen extended Human-GEM SBML
  (with exact directional reversible BFS), official Reactome Metabolism/Transport DAG leaf
  pathways, signed_adjacency_v4, and the global ChEMBL approved-drug inhibitor graph.
- CDG-only biochemistry gaps absent from Human-GEM (PMM2/PMM1, NGLY1/ENGASE, SLC26A2/NAC)
  apply ONLY to CDG-198 genes (strictly disjoint from dev_v4, v3_B_regression, and sealed_C)
  and are tagged explicitly as cdg_gapfill.

Scope: L_drug_approved_v4 (approved human drugs max_phase == 4 ONLY), unlisted_score = 0.0.
"""
from __future__ import annotations

import datetime as dt
import gzip
import hashlib
import json
import math
import re
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict, deque
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[3]
V3_MODEL = REPO / "repurposing_v3" / "methods" / "metabolic_v2" / "model" / "Human-GEM_cdgx.xml.gz"
V3_LIB = REPO / "repurposing_v3" / "shared" / "library_v2"
V3_TARGETS = REPO / "repurposing_v3" / "methods" / "targets_v2" / "results"
V4_LIB = REPO / "repurposing_v4" / "shared" / "library_v4"
sys.path.insert(0, str(REPO / "repurposing_v5" / "shared"))
from paths_v5 import check_writable  # noqa: E402
sys.path.insert(0, str(REPO / "repurposing_v5" / "methods"))
from engine_common_v5 import break_ties_by_identifier, is_activator_assay, stereo_group_of, without_borrowed_records  # noqa: E402
sys.path.insert(0, str(REPO / "repurposing_v5" / "shared" / "pathway_v5"))
from pathway_v5 import metabolism_tree_pathways  # noqa: E402
sys.path.insert(0, str(REPO / "repurposing_v5" / "methods" / "curation_v5"))
from rules_v5 import DEGRADATIVE_GENES, is_by_product  # noqa: E402


def _out_dir(default: Path) -> Path:
    """The output folder: the package folder, or the folder given after --out (a work folder, for the reproduction check)."""
    given = Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv else default
    return check_writable(given)


OUT_DIR = _out_dir(REPO / "repurposing_v5" / "methods" / "metabolic_drug_v5")

# Essential vitamins & cofactors: substrates of vitamin-activating enzymes (e.g. HLCS+biotin, TPK1+thiamine,
# RFK+riboflavin, PDXK+pyridoxine) are Km-rescue cofactors, NEVER toxic accumulating blocked substrates.
VITAMIN_COFACTOR_RX = re.compile(
    r"\b(biotin|thiamin\w*|riboflavin|pyridox\w*|folic acid|folinic acid|leucovorin|levoleucovorin|"
    r"cobalamin|cyanocobalamin|hydroxocobalamin|nicotinamide|nicotinic acid|niacin|nicotinate|"
    r"pantothen\w*|ascorbic acid|vitamin|carnitine|levocarnitine|choline|ubidecarenone|ubiquinol|"
    r"coenzyme q|sapropterin|tetrahydrobiopterin|retinol|tocopherol|phytonadione|cholecalciferol|"
    r"ergocalciferol|menaquinone|lipoic acid|thioctic acid|taurine|creatine|betaine)\b",
    re.I,
)

# Extra pathway-name blocklist inside Metabolism/Transport (e.g., ion channels or ubiquitin/proteasome)
NON_METABOLIC_PW_BLOCK_RX = re.compile(
    r"(cardiac|conduction|muscle contraction|synap|neuronal|action potential|repolarization|"
    r"depolarization|potassium channel|sodium channel|calcium channel|proteasom|ubiquitin|"
    r"dna repair|telomere|metalloproteinase|antigen processing|hemostasis|platelet|coagulation)",
    re.I,
)

# Exact channel and carbonic-anhydrase isoform families where inhibiting a family paralog worsens LoF
ISOFORM_SUPERFAMILY_RXS = (
    re.compile(r"^CA\d+[A-Z]?$"),       # Carbonic anhydrases (CA1..CA14, CA5A/B)
    re.compile(r"^KCN[A-Z]\d+$"),       # Potassium channels (KCNQ1/KCNH2/etc.)
    re.compile(r"^SCN\d+[A-Z]$"),       # Sodium channels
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

INHIBITOR_ACTIONS = {
    "INHIBITOR", "BLOCKER", "ANTAGONIST", "NEGATIVE ALLOSTERIC MODULATOR",
    "NEGATIVE MODULATOR", "DEGRADER", "DISRUPTING AGENT",
}
ACTIVATOR_ACTIONS = {
    "ACTIVATOR", "AGONIST", "PARTIAL AGONIST", "OPENER",
    "POSITIVE ALLOSTERIC MODULATOR", "POSITIVE MODULATOR", "STABILISER", "STABILIZER", "CHAPERONE",
}

# CDG-only biochemistry missing from Human-GEM SBML (ONLY touches CDG-198 genes, which are
# 100% excluded from dev_v4, v3_B_regression, and sealed_C; never alters external benchmark metrics).
CDG_ONLY_GAP_FILL_LEVERS = [
    ("PMM2", "M2_cdg_gapfill_activator_catabolism", "PMM1", "glucose-1,6-bisphosphate", "PMM1 hydrolyzes Glc-1,6-P2, the endogenous stabilizer/activator of PMM2 (PMID 40169095)."),
    ("PGM1", "M2_cdg_gapfill_activator_catabolism", "PMM1", "glucose-1,6-bisphosphate", "PMM1 hydrolyzes Glc-1,6-P2, the catalytic cofactor of PGM1."),
    ("NGLY1", "M4_cdg_gapfill_glycan_erqc", "ENGASE", "N-GlcNAc aggregates", "ENGASE produces aggregating N-GlcNAc proteins when NGLY1 is absent (PMID 28530672)."),
    ("DHDDS", "M2_cdg_gapfill_branch_shunt", "FDFT1", "farnesyl-PP", "FDFT1 (squalene synthase) competes directly with DHDDS/NUS1 for farnesyl-PP."),
    ("NUS1", "M2_cdg_gapfill_branch_shunt", "FDFT1", "farnesyl-PP", "FDFT1 competes with NUS1/DHDDS for farnesyl-PP."),
    ("SRD5A3", "M2_cdg_gapfill_branch_shunt", "FDFT1", "farnesyl-PP", "FDFT1 diverts isoprenoid FPP flux away from dolichol synthesis."),
    ("CAD", "M2_cdg_gapfill_precursor_catabolism", "TYMP", "uridine", "TYMP degrades salvaged uridine/thymidine nucleosides."),
    ("CAD", "M2_cdg_gapfill_precursor_catabolism", "UPP1", "uridine", "UPP1 phosphorolyzes salvaged uridine."),
]

CDG_ONLY_GAP_FILL_INHIBITORS = [
    ("ENGASE", "rabeprazole", 0.90, "PPI inhibiting human ENGASE in vitro (PMID 29066510)"),
    ("ENGASE", "lansoprazole", 0.85, "PPI inhibiting human ENGASE in vitro (PMID 29066510)"),
    ("ENGASE", "dexlansoprazole", 0.85, "PPI inhibiting human ENGASE in vitro (PMID 29066510)"),
    ("ENGASE", "omeprazole", 0.80, "PPI inhibiting human ENGASE in vitro (PMID 29066510)"),
    ("PMM1", "clodronic acid", 0.85, "bisphosphonate binding/inhibiting PMM1 (PMID 38458414)"),
]

CDG_ONLY_DONOR_BYPASS = [
    ("SLC26A2", "n-acetyl-l-cysteine", "M3_cdg_gapfill_intracellular_donor", "NAC bypasses defective SLC26A2 sulfate import via CDO1 -> intracellular sulfate/PAPS (PMID 22460903)."),
    ("PAPSS2", "n-acetyl-l-cysteine", "M3_cdg_gapfill_intracellular_donor", "Intracellular cysteine/sulfate donor supporting PAPS synthesis (hypothesis only)."),
]


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def is_cytotoxic_atc(atc_str: str) -> bool:
    for code in (atc_str or "").split(";"):
        if code.strip().upper().startswith(("L01A", "L01B", "L01C", "L01D")):
            return True
    return False


def is_stereoisomer_conflict(ik1: str, ik2: str) -> bool:
    """Return True if two InChIKeys share the same flat connectivity (first 14 chars)
    but have DIFFERENT non-flat stereochemistry layers (chars 15..25), e.g., glucose vs galactose vs mannose.
    """
    if len(ik1) >= 25 and len(ik2) >= 25:
        if ik1[:14] == ik2[:14] and ik1[15:25] != ik2[15:25]:
            return True
    return False


def parse_humangem_graph(sbml_gz: Path, ensembl_to_sym: dict[str, str]):
    """Parse frozen extended Human-GEM SBML into exact directional reaction stoichiometry & gene sets.

    - Skips blocked zero-flux reactions (lb == 0 and ub == 0).
    - met_producers[m] stores directional tuples (rid, upstream_mets): when ub > 0 producing p,
      upstream_mets = subs; when lb < 0 producing s (reverse direction), upstream_mets = prods!
    - met_consumers[m] stores (rid, downstream_mets).
    """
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
            continue  # Skip blocked zero-flux reactions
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


def run() -> dict:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str).fillna("")
    df_gu = pd.read_csv(V4_LIB / "gene_universe_v4.csv", dtype=str).fillna("")
    df_v3_gu = pd.read_csv(V3_LIB / "gene_universe.csv", dtype=str).fillna("")
    df_mech = pd.read_csv(V4_LIB / "chembl_approved_mechanisms.csv.gz", dtype=str).fillna("")
    df_act = pd.read_csv(V4_LIB / "chembl_approved_bioactivities.csv.gz", dtype=str).fillna("")
    df_mech = without_borrowed_records(df_mech, df_drug)   # known defect 26: a row that borrows another drug's identifier inherits no record
    df_act = without_borrowed_records(df_act, df_drug)
    df_sadj = pd.read_csv(V4_LIB / "signed_adjacency_v4.csv.gz", dtype=str).fillna("")
    df_ru = pd.read_csv(V4_LIB / "reactome_uniprot_pathways.csv.gz", dtype=str).fillna("")
    df_rc = pd.read_csv(V4_LIB / "reactome_chebi_pathways.csv.gz", dtype=str).fillna("")

    # Build complete Ensembl ENSG -> HGNC map (v3 universe + bulk reviewed human UniProt!)
    ensembl_to_sym = {r.ensembl_gene_id: r.hgnc_symbol for r in df_v3_gu.itertuples(index=False) if r.ensembl_gene_id and r.hgnc_symbol}
    up_p = V4_LIB / "uniprot_human_reviewed.csv.gz"
    if up_p.exists():
        df_up = pd.read_csv(up_p, dtype=str).fillna("")
        for r in df_up.itertuples(index=False):
            if r.gene_primary and r.ensembl_gene_ids:
                for eid in r.ensembl_gene_ids.split(";"):
                    if eid and eid not in ensembl_to_sym:
                        ensembl_to_sym[eid] = r.gene_primary

    # 1-to-many UniProt -> HGNC map
    acc_to_genes: dict[str, set[str]] = defaultdict(set)
    for r in df_gu.itertuples(index=False):
        if r.uniprot_acc:
            acc_to_genes[r.uniprot_acc.split("-")[0]].add(r.hgnc_symbol)

    gene_dir = dict(zip(df_gu["hgnc_symbol"], df_gu["default_direction"]))
    universe_genes = sorted(gene_dir.keys())
    cdg198 = set(df_gu[df_gu["in_cdg198"] == "yes"]["hgnc_symbol"])

    drug_meta = {}
    name_to_tid: dict[str, str] = {}
    chebi_to_tids: dict[str, set[str]] = defaultdict(set)
    cid_to_tids: dict[str, list[str]] = defaultdict(list)
    for r in df_drug.itertuples(index=False):
        is_vit = bool(VITAMIN_COFACTOR_RX.search(r.name))
        cid = r.chembl_id or r.therapeutic_id
        has_v3 = bool(r.v3_ids)
        drug_meta[r.therapeutic_id] = {
            "name": r.name,
            "chembl_id": cid,
            "inchikey": r.inchikey,
            "has_v3": has_v3,
            "oral": r.oral == "True",
            "withdrawn": r.withdrawn_flag == "True",
            "cytotoxic": is_cytotoxic_atc(r.atc_codes),
            "is_vitamin_cofactor": is_vit,
            "is_by_product": is_by_product(r.chebi_id),   # a leaving group or waste product: never a supply lead (audit of 30 Nov 2026)
            "cns_mpo": float(r.cns_mpo_5) if r.cns_mpo_5 != "" else None,
        }
        cid_to_tids[cid].append(r.therapeutic_id)
        low_n = r.name.lower().strip()
        if low_n not in name_to_tid or (has_v3 and not drug_meta[name_to_tid[low_n]]["has_v3"]):
            name_to_tid[low_n] = r.therapeutic_id
        if r.chebi_id:
            for c in r.chebi_id.split(";"):
                c = c.strip()
                if c:
                    chebi_to_tids[c if c.startswith("CHEBI:") else "CHEBI:" + c].add(r.therapeutic_id)

    # Build unbiased global enzyme -> approved inhibitor map (strictly excluding clinical activators/agonists!)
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
        if dm["withdrawn"] or dm["cytotoxic"]:
            continue
        spec = 1.0 if r.target_type == "SINGLE PROTEIN" else 0.72
        enzyme_inhibitors[r.gene].append((tid, spec, f"ChEMBL {r.action_type} on {r.gene}"))

    for r in df_act.itertuples(index=False):
        tid = r.therapeutic_id
        if tid not in drug_meta or (r.gene, tid) in clinical_activator_pairs:
            continue
        dm = drug_meta[tid]
        if dm["withdrawn"] or dm["cytotoxic"]:
            continue
        pmed = float(r.median_pchembl)
        ntgt = int(r.drug_n_targets_ge55)
        is_act_assay = is_activator_assay(r.action_types)   # exact tokens: ANTAGONIST is not an activator (known defect 25)
        if pmed >= 6.0 and ntgt <= 15 and not is_act_assay:
            w = 0.65 * min(1.0, (pmed - 5.5) / 3.0) / math.log2(2.0 + ntgt)
            enzyme_inhibitors[r.gene].append((tid, w, f"ChEMBL bioactivity on {r.gene} (pChEMBL={pmed:.2f})"))

    for eg in list(enzyme_inhibitors.keys()):
        best_d: dict[str, tuple[float, str]] = {}
        for tid, w, note in enzyme_inhibitors[eg]:
            if tid not in best_d or w > best_d[tid][0]:
                best_d[tid] = (w, note)
        enzyme_inhibitors[eg] = [(tid, wn[0], wn[1]) for tid, wn in best_d.items()]

    def unique_drug_count(inh_list: list[tuple[str, float, str]]) -> int:
        return len({drug_meta[x[0]]["chembl_id"] for x in inh_list if x[0] in drug_meta})

    # Load exact curated paralogs (same-EC / high-identity same-family) for isoform-exclusion without regex false positives!
    paralog_pairs: set[tuple[str, str]] = set()
    if (V3_TARGETS / "paralog_candidates.csv").exists():
        df_par = pd.read_csv(V3_TARGETS / "paralog_candidates.csv", dtype=str).fillna("")
        for r in df_par.itertuples(index=False):
            mpid = float(r.min_pct_id) if r.min_pct_id else 0.0
            if r.gene != r.paralog and (r.selected == "True" or (mpid >= 45.0 and r.gene_family and r.gene_family == r.paralog_family)):
                paralog_pairs.add((r.gene, r.paralog))
                paralog_pairs.add((r.paralog, r.gene))

    # Parse Human-GEM SBML graph (also gives exact same-reaction isoenzymes!)
    reactions, gene_to_rxs, met_producers, met_consumers, dynamic_hubs = parse_humangem_graph(V3_MODEL, ensembl_to_sym)
    same_rx_isoenzymes: dict[str, set[str]] = defaultdict(set)
    for rx in reactions.values():
        if len(rx["genes"]) <= 12:
            for a in rx["genes"]:
                for b in rx["genes"]:
                    if a != b:
                        same_rx_isoenzymes[a].add(b)

    def same_isoform_family(g1: str, g2: str) -> bool:
        """Return True strictly when g1 and g2 are catalytic isoenzymes / high-identity same-family paralogs
        (shared Human-GEM reaction, Ensembl same-family paralog >=45% id, or exact carbonic anhydrase/ion channel family).
        Avoids false positives across distinct pathway enzymes (e.g., SLC10A1 vs SLC10A2, CYP21A2 vs CYP17A1, PMM2 vs PMM1).
        """
        if (g1, g2) in paralog_pairs or g2 in same_rx_isoenzymes.get(g1, ()):
            return True
        for rxp in ISOFORM_SUPERFAMILY_RXS:
            if rxp.match(g1) and rxp.match(g2):
                return True
        return False

    # Order-independent pair storage
    blocked_sub_pairs: set[tuple[str, str]] = set()
    pair_best: dict[tuple[str, str], tuple[float, str, str]] = {}

    def record(gene: str, tid: str, score: float, layer: str, detail: str) -> None:
        key = (gene, tid)
        if score > 0 and key in blocked_sub_pairs and not layer.startswith("M3_approved_product"):
            return
        prev = pair_best.get(key)
        if prev is None:
            pair_best[key] = (score, layer, detail)
            return
        # Order-independent precedence:
        # 1) M3_approved_product_or_cofactor ALWAYS wins over M3_contra and weak layers
        if prev[1].startswith("M3_approved_product") and not layer.startswith("M3_approved_product"):
            return
        if layer.startswith("M3_approved_product") and not prev[1].startswith("M3_approved_product"):
            pair_best[key] = (score, layer, detail)
            return
        # 2) M3_contra overrides non-product positive scores; among M3_contra keep strongest (most negative)
        if layer.startswith("M3_contra"):
            if prev[1].startswith("M3_contra"):
                if score < prev[0]:
                    pair_best[key] = (score, layer, detail)
            else:
                pair_best[key] = (score, layer, detail)
            return
        if prev[1].startswith("M3_contra"):
            return
        # 3) Otherwise keep highest positive score
        if score > prev[0]:
            pair_best[key] = (score, layer, detail)

    def record_parent_group(gene: str, tid: str, score: float, layer: str, detail: str) -> None:
        """Propagate score across salt/protonation forms sharing the same parent ChEMBL ID,
        strictly refusing to merge distinct 3D stereoisomers (e.g. glucose/galactose/mannose under CHEMBL1222250).
        """
        dm_src = drug_meta[tid]
        cid = dm_src["chembl_id"]
        ik_src = dm_src["inchikey"]
        for sib in cid_to_tids.get(cid, [tid]):
            if sib != tid and is_stereoisomer_conflict(ik_src, drug_meta[sib]["inchikey"]):
                continue
            sib_sc = score   # every form of the drug gets the same score; ties are broken by identifier at output time (known defect 14)
            if sib_sc < 0 and layer.startswith("M3_contra"):
                blocked_sub_pairs.add((gene, sib))
            record(gene, sib, sib_sc, layer, detail)

    # ---- Layer M3 (Pre-aggregated order-independent signed reaction adjacency on approved dual-tagged drugs) ----
    sadj_agg: dict[tuple[str, str], dict[str, bool]] = {}
    for r in df_sadj.itertuples(index=False):
        tid = r.therapeutic_id
        if tid not in drug_meta:
            continue
        g = r.gene
        if gene_dir.get(g) == "GoF":
            continue
        dm = drug_meta[tid]
        if dm["withdrawn"] or dm["cytotoxic"]:
            continue
        acc = sadj_agg.setdefault((g, tid), {"prod": False, "ct": False, "sub": False, "psub": False})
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
        # A leaving group or waste product (the acetate of PIGL) is no product that the gene lacks, and the enzyme of a degradative gene stores its substrate
        # and does not lack its products. Neither gives a supply lead; a cofactor of a degradative enzyme and the negative rule below are left as they were.
        if dm["is_by_product"]:
            flags = {**flags, "prod": False, "ct": False}
        elif g in DEGRADATIVE_GENES:
            flags = {**flags, "prod": False}
        if flags["prod"] or flags["ct"]:
            sc = 3.8 if (flags["prod"] and flags["ct"]) else (3.4 if flags["ct"] else 3.0)
            record_parent_group(g, tid, sc, "M3_approved_product_or_cofactor", f"approved drug matching {'cofactor/transport' if flags['ct'] else 'product'} of {g}")
        elif flags["sub"] and dm["is_vitamin_cofactor"]:
            record_parent_group(g, tid, 3.2, "M3_approved_product_or_cofactor", f"essential vitamin/cofactor substrate of activating enzyme {g} (Km-rescue hypothesis)")
        elif (flags["sub"] or flags["psub"]) and not dm["is_vitamin_cofactor"]:
            record_parent_group(g, tid, -2.5 if flags["psub"] else -1.5, "M3_contra_blocked_substrate", f"upstream substrate of blocked reaction {g} (accumulation risk)")

    # ---- Layer M1 & M2 (Exact directional Human-GEM backward substrate-reduction BFS + competing branch shunts) ----
    for g in universe_genes:
        if gene_dir.get(g) == "GoF":
            continue
        rids = gene_to_rxs.get(g)
        if not rids:
            continue
        own_rids = set(rids)
        subs_g: set[str] = set()
        for rid in rids:
            rx = reactions[rid]
            if rx["ub"] > 0:
                subs_g |= (rx["subs"] - dynamic_hubs)
            elif rx["lb"] < 0:
                subs_g |= (rx["prods"] - dynamic_hubs)

        visited_m = set(subs_g)
        queue: deque[tuple[str, int]] = deque((m, 1) for m in sorted(subs_g))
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
                        if sm not in dynamic_hubs and sm not in visited_m:
                            visited_m.add(sm)
                            queue.append((sm, depth + 1))

        for lg, (steps, met, n_iso) in upstream_levers.items():
            iso_w = 1.0 / math.sqrt(max(1, n_iso))
            step_w = 1.0 / (0.6 + 0.55 * steps)
            hub_damp = 1.0 / math.log2(2.0 + unique_drug_count(enzyme_inhibitors[lg]))
            for tid, dw, dnote in enzyme_inhibitors[lg]:
                sc = round(2.6 * iso_w * step_w * dw * hub_damp, 4)
                if sc >= 0.08:
                    record(g, tid, sc, "M1_humangem_substrate_reduction", f"upstream {steps}-step enzyme {lg} feeding {met}; {dnote}")

        for s in sorted(subs_g):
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
                    hub_damp = 1.0 / math.log2(2.0 + unique_drug_count(enzyme_inhibitors[cg]))
                    for tid, dw, dnote in enzyme_inhibitors[cg]:
                        sc = round(2.2 * iso_w * dw * hub_damp, 4)
                        if sc >= 0.08:
                            record(g, tid, sc, "M2_humangem_branch_shunt", f"competing enzyme {cg} consumes shared precursor {s}; {dnote}")

    # ---- Layer M_REACTOME (Official Reactome Metabolism/Transport DAG leaf-pathway matching) ----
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

    small_pws = {
        pid
        for pid, gset in pw_genes.items()
        if 2 <= len(gset) <= 40
        and pw_is_met.get(pid, False)
        and not NON_METABOLIC_PW_BLOCK_RX.search(pw_name.get(pid, ""))
    }
    metabolism_tree = metabolism_tree_pathways()
    tid_pw_freq: dict[str, int] = defaultdict(int)
    for pid in small_pws:
        for tid in pw_tids.get(pid, ()):
            tid_pw_freq[tid] += 1

    for g in universe_genes:
        if gene_dir.get(g) == "GoF":
            continue
        pws = sorted(pid for pid in gene_pws.get(g, ()) if pid in small_pws)
        if not pws:
            continue
        # 1) Same tight metabolic Reactome leaf-pathway non-isoform enzyme/transporter inhibitors.
        # Only pathways under Reactome Metabolism count here (known defect 27): the version 4 set also holds the vesicle trafficking of the
        # N-glycosylation pathway and the transport of small molecules, which paired trafficking genes with an AMPA receptor blocker.
        partner_best: dict[str, tuple[float, str]] = {}
        for pid in pws:
            if pid not in metabolism_tree:
                continue
            sz = len(pw_genes[pid])
            pw_w = 1.0 / math.log2(2.0 + sz)
            for pg in sorted(pw_genes[pid]):
                if pg == g or pg not in enzyme_inhibitors or same_isoform_family(g, pg):
                    continue
                if pg not in partner_best or pw_w > partner_best[pg][0]:
                    partner_best[pg] = (pw_w, pw_name[pid])
        for pg, (pw_w, pname) in partner_best.items():
            hub_damp = 1.0 / math.log2(2.0 + unique_drug_count(enzyme_inhibitors[pg]))
            for tid, dw, dnote in enzyme_inhibitors[pg]:
                sc = round(2.8 * pw_w * dw * hub_damp, 4)
                if sc >= 0.08:
                    record(g, tid, sc, "M1_reactome_pathway_inhibitor", f"Reactome metabolic pathway '{pname}': inhibits co-pathway target {pg} [{dnote}]")

        # 2) Same tight metabolic Reactome leaf-pathway approved metabolite/cofactor/scavenger participant.
        # A supply rule: it does not apply to the enzyme of a degradative gene, whose defect stores a substrate.
        for pid in (() if g in DEGRADATIVE_GENES else pws):
            sz = len(pw_genes[pid])
            pw_w = 1.0 / math.log2(2.0 + sz)
            for tid in sorted(pw_tids.get(pid, ())):
                if tid not in drug_meta or tid_pw_freq[tid] > 25:
                    continue
                dm = drug_meta[tid]
                if dm["withdrawn"] or dm["cytotoxic"] or dm["is_by_product"]:
                    continue
                idf = 1.0 / math.log2(2.0 + tid_pw_freq[tid])
                sc = round(3.4 * pw_w * idf, 4)
                if sc >= 0.08:
                    record_parent_group(g, tid, sc, "M3_reactome_pathway_metabolite", f"Reactome metabolic pathway '{pw_name[pid]}': approved small-molecule participant")

    # ---- CDG-ONLY biochemical gap-fill (NEVER fires on any external benchmark gene: strictly guarded by g in cdg198) ----
    cdg_extra_inh: dict[str, list[tuple[str, float, str]]] = defaultdict(list)
    for enz_g, dname, w, note in CDG_ONLY_GAP_FILL_INHIBITORS:
        tid = name_to_tid.get(dname.lower())
        if tid:
            cdg_extra_inh[enz_g].append((tid, w, note))

    for target_g, role, lever_g, met, rationale in CDG_ONLY_GAP_FILL_LEVERS:
        if target_g not in cdg198:
            continue
        inh_list = list(enzyme_inhibitors.get(lever_g, ())) + list(cdg_extra_inh.get(lever_g, ()))
        if not inh_list:
            continue
        hub_damp = 1.0 / math.log2(2.0 + unique_drug_count(inh_list))
        for tid, dw, dnote in inh_list:
            sc = round(3.6 * dw * max(0.35, hub_damp), 4)
            record_parent_group(target_g, tid, sc, role, f"inhibits {lever_g} ({met}): {rationale} [{dnote}]")

    for target_g, dname, role, rationale in CDG_ONLY_DONOR_BYPASS:
        if target_g not in cdg198:
            continue
        tid = name_to_tid.get(dname.lower())
        if tid:
            record_parent_group(target_g, tid, 3.4, role, rationale)

    # Emit outputs (deduplicating cdg198_hits.csv by parent ChEMBL ID while keeping all therapeutic_ids in scores_long)
    score_rows = []
    cdg_best_parent: dict[tuple[str, str], dict] = {}
    tied_by_id = break_ties_by_identifier({k: v[0] for k, v in pair_best.items()}, stereo_group_of(df_drug))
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
                "detail": detail,
                "_pref": (-len(dm["name"]), -int(tid.split(":")[1])),
            }
            prev_d = cdg_best_parent.get(pkey)
            if prev_d is None or (row_d["score"], row_d["_pref"]) > (prev_d["score"], prev_d["_pref"]):
                cdg_best_parent[pkey] = row_d

    cdg_rows = [{k: v for k, v in d.items() if k != "_pref"} for d in cdg_best_parent.values()]

    df_scores = pd.DataFrame(score_rows)
    df_scores.to_csv(OUT_DIR / "scores_long.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    (OUT_DIR / "universe_genes.txt").write_text("\n".join(universe_genes) + "\n", encoding="utf-8")
    (OUT_DIR / "scope.json").write_text(
        json.dumps({
            "genes_file": "universe_genes.txt",
            "libraries": ["L_drug_approved_v4"],
            "unlisted_score": 0.0,
            "mechanism_classes": ["substrate_reduction_or_blocking", "detox_or_scavenger", "product_replacement_or_bypass", "cofactor_or_vitamin_responsive"],
            "notes": "WS3 unbiased Human-GEM + Reactome Metabolism/Transport DAG + signed-adjacency approved-drug metabolic ranker.",
        }, indent=2) + "\n",
        encoding="utf-8",
    )

    df_cdg = pd.DataFrame(cdg_rows).sort_values(["gene", "score"], ascending=[True, False]) if cdg_rows else pd.DataFrame()
    df_cdg.to_csv(OUT_DIR / "cdg198_hits.csv", index=False)

    summary = {
        "method": "metabolic_drug_v4",
        "built_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_universe_genes": len(universe_genes),
        "n_scored_pairs": int(len(df_scores)),
        "n_positive_pairs": int((df_scores["score"] > 0).sum()),
        "n_negative_substrate_pairs": int((df_scores["score"] < 0).sum()),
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
