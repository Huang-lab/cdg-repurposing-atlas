#!/usr/bin/env python3
"""WS5b: Experimental physical-interaction, protein-complex, signed-suppressor, and organellar-module
approved-drug rescuer engine (suppressor_drug_v4).

100% CPU-friendly, 100% uniform across all 20,012 human genes (ZERO truth_v4 coupling,
ZERO cdg198 asymmetry in STRING graph construction, ZERO text-mining leakage):
- Streams STRING v12 human detailed links and keeps STRICTLY high-confidence experimental (>= 500)
  and curated-database (>= 700) interactions (textmining channel completely ignored!), accumulating
  true full-graph degrees across ALL 20,012 universe genes while caching only edges incident on
  `druggable_genes` (100% symmetric between CDG-198 and external benchmark genes!).
- Uses stereo-safe drug groups (`drug_safety_v4.py`) so cytotoxic L01A-D and withdrawn flags
  propagate across salts while chiral stereoisomers (cytarabine vs cytidine, L-dopa vs D-dopa)
  never leak pharmacology.
- Strictly separates directed/signed evidence from undirected co-membership:
  - On LoF genes: scores curated signed negative-regulator inhibitors (OmniPath sign == -1:
    h --| g or g --| h) AND activators/stabilizers/chaperones of physical/complex/pathway partners.
    NEVER recommends undirected STRING/ComplexPortal inhibitors on LoF cooperative partners
    (eliminating self-sabotage like CAD+leflunomide, DHDDS+alendronate, PRKCSH+miglitol,
    GANAB+lomitapide, POGLUT1+apixaban, COG3+opioids!).
  - On GoF genes: scores inhibitors of direct 1-hop and high-confidence 2-hop complex/experimental
    physical partners.

Scope: L_drug_approved_v4, unlisted_score = 0.0.
"""
from __future__ import annotations

import datetime as dt
import gzip
import hashlib
import io
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[3]
V4_SHARED = REPO / "repurposing_v4" / "shared"
V4_LIB = V4_SHARED / "library_v4"
sys.path.insert(0, str(REPO / "repurposing_v5" / "shared"))
from paths_v5 import check_writable  # noqa: E402
sys.path.insert(0, str(REPO / "repurposing_v5" / "methods"))
from engine_common_v5 import break_ties_by_identifier, layer_rows, update_layer_score, without_borrowed_records  # noqa: E402


def _out_dir(default: Path) -> Path:
    """The output folder: the package folder, or the folder given after --out (a work folder, for the reproduction check)."""
    given = Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv else default
    return check_writable(given)


OUT_DIR = _out_dir(REPO / "repurposing_v5" / "methods" / "suppressor_drug_v5")
# The STRING caches of version 4 are frozen inputs: read from there, never written; a refresh writes into OUT_DIR.
STRING_CACHE_DIR = REPO / "repurposing_v4" / "methods" / "suppressor_drug_v4"

sys.path.insert(0, str(V4_SHARED))
import drug_safety_v4 as ds  # noqa: E402

HEADERS = {"User-Agent": "cdg-repurposing-v4-research/1.0"}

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


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_string_v12_exp_db_edges(
    universe_set: set[str],
    druggable_genes: set[str],
    refresh: bool = False,
) -> tuple[pd.DataFrame, dict[str, int]]:
    """Stream STRING v12 human protein.info + protein.links.detailed uniformly across ALL 20,012
    universe genes (ZERO cdg198 coupling, ZERO textmining!):
    - Accumulates true full-graph STRING degree for every universe gene at exp >= 500 | db >= 700.
    - Caches strictly edges incident on `druggable_genes` (100% symmetric between CDG-198 & external genes).
    """
    cache_p = OUT_DIR / "string_v12_exp_db_edges_v4.csv.gz"
    deg_p = OUT_DIR / "string_v12_degrees_v4.csv.gz"
    frozen_e, frozen_d = STRING_CACHE_DIR / cache_p.name, STRING_CACHE_DIR / deg_p.name
    if not refresh and not (cache_p.exists() and deg_p.exists()) and frozen_e.exists() and frozen_d.exists():
        cache_p, deg_p = frozen_e, frozen_d
    if cache_p.exists() and deg_p.exists() and not refresh:
        df_e = pd.read_csv(cache_p, dtype=str).fillna("")
        df_d = pd.read_csv(deg_p, dtype=str).fillna("")
        return df_e, {r.gene: int(r.string_deg) for r in df_d.itertuples(index=False)}

    r_info = requests.get(
        "https://stringdb-downloads.org/download/protein.info.v12.0/9606.protein.info.v12.0.txt.gz",
        headers=HEADERS,
        timeout=90,
    )
    r_info.raise_for_status()
    ensp_to_gene: dict[str, str] = {}
    with gzip.GzipFile(fileobj=io.BytesIO(r_info.content)) as gz:
        _ = gz.readline()
        for raw_ln in gz:
            parts = raw_ln.decode("utf-8", errors="replace").split("\t")
            if len(parts) >= 2:
                pid, pname = parts[0].strip(), parts[1].strip()
                if pname in universe_set:
                    ensp_to_gene[pid] = pname

    r_links = requests.get(
        "https://stringdb-downloads.org/download/protein.links.detailed.v12.0/9606.protein.links.detailed.v12.0.txt.gz",
        headers=HEADERS,
        stream=True,
        timeout=180,
    )
    r_links.raise_for_status()
    r_links.raw.decode_content = False

    best_edges: dict[tuple[str, str], tuple[int, int]] = {}
    full_deg_neighbors: dict[str, set[str]] = defaultdict(set)
    with gzip.GzipFile(fileobj=r_links.raw) as gz:
        hdr = gz.readline().decode("utf-8", errors="replace").strip().split()
        idx_exp = hdr.index("experimental")
        idx_db = hdr.index("database")
        for raw_ln in gz:
            parts = raw_ln.decode("utf-8", errors="replace").split()
            if len(parts) <= max(idx_exp, idx_db):
                continue
            exp_s = int(parts[idx_exp])
            db_s = int(parts[idx_db])
            if exp_s < 500 and db_s < 700:
                continue
            ga = ensp_to_gene.get(parts[0])
            gb = ensp_to_gene.get(parts[1])
            if not ga or not gb or ga == gb:
                continue
            full_deg_neighbors[ga].add(gb)
            full_deg_neighbors[gb].add(ga)
            if ga not in druggable_genes and gb not in druggable_genes:
                continue
            key = (ga, gb) if ga < gb else (gb, ga)
            prev = best_edges.get(key)
            if prev is None or (exp_s, db_s) > prev:
                best_edges[key] = (exp_s, db_s)
    r_links.close()

    rows = [
        {"gene_a": ga, "gene_b": gb, "experimental": es, "database": ds}
        for (ga, gb), (es, ds) in sorted(best_edges.items())
    ]
    df_edges = pd.DataFrame(rows)
    df_edges.to_csv(cache_p, index=False, compression={"method": "gzip", "mtime": 0})

    deg_rows = [{"gene": g, "string_deg": len(nb)} for g, nb in sorted(full_deg_neighbors.items())]
    df_deg = pd.DataFrame(deg_rows)
    df_deg.to_csv(deg_p, index=False, compression={"method": "gzip", "mtime": 0})
    return df_edges, {g: len(nb) for g, nb in full_deg_neighbors.items()}


def run(refresh: bool = False) -> dict:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str).fillna("")
    df_gu = pd.read_csv(V4_LIB / "gene_universe_v4.csv", dtype=str).fillna("")
    df_mech = pd.read_csv(V4_LIB / "chembl_approved_mechanisms.csv.gz", dtype=str).fillna("")
    df_act = pd.read_csv(V4_LIB / "chembl_approved_bioactivities.csv.gz", dtype=str).fillna("")
    df_mech = without_borrowed_records(df_mech, df_drug)   # known defect 26: a row that borrows another drug's identifier inherits no record
    df_act = without_borrowed_records(df_act, df_drug)
    df_cp = pd.read_csv(V4_LIB / "complexportal_human.csv.gz", dtype=str).fillna("")
    df_ru = pd.read_csv(V4_LIB / "reactome_uniprot_pathways.csv.gz", dtype=str).fillna("")
    df_op = pd.read_csv(V4_LIB / "omnipath_directed_human.csv.gz", dtype=str).fillna("")

    gene_dir = dict(zip(df_gu["hgnc_symbol"], df_gu["default_direction"]))
    universe_genes = sorted(gene_dir.keys())
    universe_set = set(universe_genes)
    cdg198 = set(df_gu[df_gu["in_cdg198"] == "yes"]["hgnc_symbol"])

    drug_meta, gkey_to_tids = ds.build_stereo_safe_drug_groups(df_drug)

    # Index approved-drug activators and inhibitors per target gene (by stereo-safe group_key!)
    clinical_act_gkeys: set[tuple[str, str]] = set()
    clinical_inh_gkeys: set[tuple[str, str]] = set()
    gkey_has_any_act_mech: set[str] = set()
    gkey_has_any_inh_mech: set[str] = set()
    inh_by_gene: dict[str, dict[str, tuple[float, str]]] = defaultdict(dict)
    act_by_gene: dict[str, dict[str, tuple[float, str]]] = defaultdict(dict)

    for r in df_mech.itertuples(index=False):
        dm = drug_meta.get(r.therapeutic_id)
        if dm is None or not dm["eligible"]:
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
            clinical_inh_gkeys.add((r.gene, gkey))
            gkey_has_any_inh_mech.add(gkey)
            prev = inh_by_gene[r.gene].get(gkey)
            if prev is None or spec > prev[0]:
                inh_by_gene[r.gene][gkey] = (spec, f"ChEMBL {r.action_type} on {r.gene}")

    pure_clinical_activator_gkeys = gkey_has_any_act_mech - gkey_has_any_inh_mech

    # Selective high-potency bioactivities (pChEMBL >= 6.5, <= 10 human targets) strictly excluding
    # clinical activators/stabilizers and unsigned binding assays of pure clinical agonist drugs!
    for r in df_act.itertuples(index=False):
        dm = drug_meta.get(r.therapeutic_id)
        if dm is None or not dm["eligible"]:
            continue
        gkey = dm["group_key"]
        if (r.gene, gkey) in clinical_act_gkeys:
            continue
        atypes = (r.action_types or "").upper()
        if any(tok in atypes for tok in NON_INHIBITOR_ASSAY_TOKENS):
            continue
        has_explicit_inh = any(tok in atypes for tok in EXPLICIT_INHIBITOR_ASSAY_TOKENS)
        if gkey in pure_clinical_activator_gkeys and not has_explicit_inh:
            continue
        pmed = float(r.median_pchembl)
        ntgt = int(r.drug_n_targets_ge55)
        if pmed >= 6.5 and ntgt <= 10:
            w = 0.60 * min(1.0, (pmed - 5.5) / 3.0) / math.log2(2.0 + ntgt)
            prev = inh_by_gene[r.gene].get(gkey)
            if prev is None or w > prev[0]:
                inh_by_gene[r.gene][gkey] = (w, f"ChEMBL pChEMBL={pmed:.2f} on {r.gene}")

    # Exact deduplicated target count per stereo-safe drug group (no double-counting across inh/act!)
    gkey_target_sets: dict[str, set[str]] = defaultdict(set)
    for dmap in (inh_by_gene, act_by_gene):
        for g_t, gdict in dmap.items():
            for gkey in gdict:
                gkey_target_sets[gkey].add(g_t)
    gkey_n_targets = {gkey: len(tset) for gkey, tset in gkey_target_sets.items()}

    druggable_genes = set(inh_by_gene.keys()) | set(act_by_gene.keys())
    df_str, full_str_deg = fetch_string_v12_exp_db_edges(universe_set, druggable_genes, refresh=refresh)

    # Metabolic Reactome co-pathway set (cap raised to 120 so GPI synthesis & ER folding are protected!)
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

    # Uniform genome-wide HGNC isoform/family set (20,012 genes, ZERO v3_universe bias!)
    isoform_pairs: set[tuple[str, str]] = set()
    hgnc_p = V4_LIB / "hgnc_gene_groups_v4.csv.gz"
    if hgnc_p.exists():
        df_hg = pd.read_csv(hgnc_p, dtype=str).fillna("")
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

    def same_isoform_family(g1: str, g2: str) -> bool:
        if (g1, g2) in isoform_pairs:
            return True
        for rxp in ISOFORM_SUPERFAMILY_RXS:
            if rxp.match(g1) and rxp.match(g2):
                return True
        return False

    # Index signed OmniPath negative regulators (h --| g [upstream repressor] and g --| h [downstream effector])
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

    # Separate edge weights cleanly per provenance channel (ZERO weight/flag decoupling!)
    # neighbors[g][h] = {"cpx": float, "exp": float, "db": float, "org": float, "lbl": str}
    neighbors: dict[str, dict[str, dict]] = defaultdict(dict)

    def add_edge(a: str, b: str, chan: str, w: float, lbl: str) -> None:
        if a == b or a not in universe_set or b not in universe_set:
            return
        for u, v in ((a, b), (b, a)):
            rec = neighbors[u].get(v)
            if rec is None:
                rec = {"cpx": 0.0, "exp": 0.0, "db": 0.0, "org": 0.0, "best_w": 0.0, "lbl": ""}
                neighbors[u][v] = rec
            if w > rec[chan]:
                rec[chan] = w
            if w > rec["best_w"]:
                rec["best_w"] = w
                rec["lbl"] = lbl

    # Layer 1: EBI ComplexPortal 9606 (<= 15 subunits)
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

    # Layer 2: STRING v12 experimental (>= 500) + curated database (>= 700), ZERO textmining, ZERO cdg198 bias
    for r in df_str.itertuples(index=False):
        es = int(r.experimental) / 1000.0
        ds_v = int(r.database) / 1000.0
        if int(r.experimental) >= 500:
            add_edge(r.gene_a, r.gene_b, "exp", 0.92 * es, f"STRING_exp={es:.2f}")
        if int(r.database) >= 700:
            add_edge(r.gene_a, r.gene_b, "db", 0.78 * ds_v, f"STRING_db={ds_v:.2f}")

    # Layer 3: Organellar / Trafficking / ERQC / Proteostasis Reactome leaf pathways (2 <= size <= 35)
    pw_genes: dict[str, set[str]] = defaultdict(set)
    pw_name: dict[str, str] = {}
    for r in df_ru.itertuples(index=False):
        if not r.gene or r.gene not in universe_set:
            continue
        pw_genes[r.pathway_id].add(r.gene)
        pw_name[r.pathway_id] = r.pathway_name

    for pid, gset in pw_genes.items():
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

    # True uniform degree combining full STRING degree + local complex/organellar degree
    def true_deg(gene: str) -> int:
        return max(1, full_str_deg.get(gene, 0), len(neighbors.get(gene, ())))

    score_rows = []
    cdg_rows = []
    layer_scores: dict[tuple[str, str], dict[str, float]] = {}   # every rule that fires for a pair, with its own score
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
        cand_layers: dict[str, dict[str, float]] = {}   # the strongest score of every rule that fires for a drug, not only the winning one

        def add_cand(gkey: str, sc: float, layer: str, detail: str) -> None:
            if gkey not in gkey_to_tids or gkey_n_targets.get(gkey, 999) > 18:
                return
            if sc < 0.025:
                return
            update_layer_score(cand_layers, gkey, layer, sc)
            prev = cand_by_gkey.get(gkey)
            if prev is None or sc > prev[0]:
                cand_by_gkey[gkey] = (sc, layer, detail)

        # Layer S0: Curated signed OmniPath suppressor inhibition (h --| g or g --| h) for LoF/mixed genes
        if gdir in ("LoF", "mixed"):
            mult_s = 1.0 if gdir == "LoF" else 0.7
            for h, (sw, slbl) in sup.items():
                if h not in inh_by_gene or same_isoform_family(g, h):
                    continue
                dh = true_deg(h)
                norm_s = sw / math.sqrt(math.log2(2.0 + dg) * math.log2(2.0 + dh))
                hd_i = 1.0 / math.log2(2.0 + len(inh_by_gene[h]))
                for gkey, (spec, dnote) in inh_by_gene[h].items():
                    if gdir == "LoF" and gkey in self_inh_gkeys:
                        continue
                    prom_d = 1.0 / math.log2(2.0 + gkey_n_targets[gkey])
                    sc = round(3.0 * mult_s * norm_s * spec * hd_i * prom_d, 5)
                    add_cand(gkey, sc, "S0_signed_suppressor_inhibitor", f"{slbl}; {dnote}")

        # Layer S1: 1-hop direction-compatible complex / STRING / organellar partners
        for h, erec in nb.items():
            if h not in druggable_genes:
                continue
            dh = true_deg(h)
            ew = erec["best_w"]
            lbl = erec["lbl"]
            norm_e = ew / math.sqrt(math.log2(2.0 + dg) * math.log2(2.0 + dh))

            # LoF / mixed: Activators, stabilizers, chaperones, openers of physical/complex/pathway partners
            if h in act_by_gene and gdir in ("LoF", "mixed"):
                hd_a = 1.0 / math.log2(2.0 + len(act_by_gene[h]))
                mult = 1.0 if gdir == "LoF" else 0.7
                for gkey, (spec, dnote) in act_by_gene[h].items():
                    if gdir == "LoF" and gkey in self_inh_gkeys:
                        continue
                    prom_d = 1.0 / math.log2(2.0 + gkey_n_targets[gkey])
                    sc = round(3.4 * mult * norm_e * spec * hd_a * prom_d, 5)
                    add_cand(gkey, sc, "S1_ppi_or_complex_activator", f"{lbl} partner {h}; {dnote}")

            # GoF (and mixed allele-dependent ONLY for non-channel, non-metabolic physical complexes):
            # Strictly NO undirected inhibitors on LoF cooperative physical/pathway partners!
            if h in inh_by_gene and gdir == "GoF":
                hd_i = 1.0 / math.log2(2.0 + len(inh_by_gene[h]))
                for gkey, (spec, dnote) in inh_by_gene[h].items():
                    if gkey in self_act_gkeys:
                        continue
                    prom_d = 1.0 / math.log2(2.0 + gkey_n_targets[gkey])
                    sc = round(3.4 * norm_e * spec * hd_i * prom_d, 5)
                    add_cand(gkey, sc, "S1_ppi_or_complex_inhibitor_GoF", f"{lbl} partner {h} of GoF {g}; {dnote}")

        # Layer S3: Uniform high-confidence 2-hop ComplexPortal / STRING_exp bridge for genes with 0 1-hop hits
        # Strictly direction-compatible: LoF -> activators only; GoF -> inhibitors only!
        if not cand_by_gkey:
            for m, rec1 in nb.items():
                ew1 = max(rec1["cpx"], rec1["exp"])
                if ew1 < 0.60 or true_deg(m) > 40:
                    continue
                if same_isoform_family(g, m) or (rec1["cpx"] > 0 and is_chan_rec and gdir == "LoF"):
                    continue
                for h2, rec2 in neighbors.get(m, {}).items():
                    if h2 == g or h2 not in druggable_genes:
                        continue
                    ew2 = max(rec2["cpx"], rec2["exp"])
                    if ew2 < 0.60:
                        continue
                    if same_isoform_family(g, h2) or same_isoform_family(m, h2):
                        continue
                    norm2 = 0.55 * (ew1 * ew2) / ((math.log2(2.0 + dg) * math.log2(2.0 + true_deg(m)) * math.log2(2.0 + true_deg(h2))) ** (1.0 / 3.0))
                    if h2 in act_by_gene and gdir in ("LoF", "mixed"):
                        hd_a = 1.0 / math.log2(2.0 + len(act_by_gene[h2]))
                        for gkey, (spec, dnote) in act_by_gene[h2].items():
                            if gdir == "LoF" and gkey in self_inh_gkeys:
                                continue
                            prom_d = 1.0 / math.log2(2.0 + gkey_n_targets[gkey])
                            sc = round(2.6 * norm2 * spec * hd_a * prom_d, 5)
                            add_cand(gkey, sc, "S3_2hop_ppi_activator", f"2-hop {g}-({rec1['lbl']})-{m}-({rec2['lbl']})-{h2}; {dnote}")
                    elif h2 in inh_by_gene and gdir == "GoF":
                        if share_metabolic_pathway(g, m) or share_metabolic_pathway(m, h2) or share_metabolic_pathway(g, h2):
                            continue
                        hd_i = 1.0 / math.log2(2.0 + len(inh_by_gene[h2]))
                        for gkey, (spec, dnote) in inh_by_gene[h2].items():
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
            tids_sorted = sorted(gkey_to_tids[gkey])   # forms of one drug: every form gets the same score, ties are broken by identifier below (known defect 14)
            for tid in tids_sorted:
                score_rows.append({"gene": g, "intervention_id": tid, "score": sc, "layer": layer})
                for rule, rule_score in cand_layers.get(gkey, {}).items():
                    update_layer_score(layer_scores, (g, tid), rule, rule_score)
            if g in cdg198:
                tid0 = tids_sorted[0]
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

    tied_by_id = break_ties_by_identifier({(r["gene"], r["intervention_id"]): r["score"] for r in score_rows}, {t: m["group_key"] for t, m in drug_meta.items()})
    for r in score_rows:
        r["score"] = tied_by_id[(r["gene"], r["intervention_id"])]
    df_scores = pd.DataFrame(score_rows)
    df_scores.to_csv(OUT_DIR / "scores_long.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    pd.DataFrame(layer_rows(layer_scores, {t: m["group_key"] for t, m in drug_meta.items()}), columns=["gene", "intervention_id", "layer", "score"]).to_csv(
        OUT_DIR / "layer_scores_long.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
    (OUT_DIR / "universe_genes.txt").write_text("\n".join(universe_genes) + "\n", encoding="utf-8")
    (OUT_DIR / "scope.json").write_text(
        json.dumps({
            "genes_file": "universe_genes.txt",
            "libraries": ["L_drug_approved_v4"],
            "unlisted_score": 0.0,
            "mechanism_classes": ["other", "chaperone_or_stabilizer", "substrate_reduction_or_blocking"],
            "notes": "WS5b uniform stereo-safe experimental physical-interaction (STRING v12 exp>=500/db>=700, zero textmining, zero cdg198 bias), ComplexPortal, signed OmniPath suppressor, and organellar Reactome approved-drug ranker.",
        }, indent=2) + "\n",
        encoding="utf-8",
    )

    df_cdg = pd.DataFrame(cdg_rows).sort_values(["gene", "score"], ascending=[True, False]) if cdg_rows else pd.DataFrame()
    df_cdg.to_csv(OUT_DIR / "cdg198_hits.csv", index=False)

    summary = {
        "method": "suppressor_drug_v4",
        "built_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_universe_genes": len(universe_genes),
        "n_string_exp_db_edges": int(len(df_str)),
        "n_scored_pairs": int(len(df_scores)),
        "n_genes_with_positive_drug": n_genes_scored,
        "cdg198_genes_with_positive_approved_drug": int(df_cdg["gene"].nunique()) if len(df_cdg) else 0,
        "cdg198_positive_rows": int(len(df_cdg)),
        "cdg198_by_layer": df_cdg["layer"].value_counts().to_dict() if len(df_cdg) else {},
        "sha256_scores": sha256(OUT_DIR / "scores_long.csv.gz"),
    }
    (OUT_DIR / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    print(json.dumps(run(refresh="--refresh" in sys.argv), indent=2))
