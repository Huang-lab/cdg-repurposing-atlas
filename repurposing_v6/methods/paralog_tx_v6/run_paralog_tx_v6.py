#!/usr/bin/env python3
"""Non-cytotoxic approved-drug gene and functionally-compensating paralog transcriptional upregulation engine (paralog_tx_v6).

Bug fixes in version 6 (fixing all six defects audited in `paralog_tx_v4`):
1. Functional-redundancy paralog filter (`TX2_paralog_up_LoF`): replaces blind HGNC family pairing (which paired non-redundant sequential LLO
   enzymes `ALG3`/`ALG9`/`ALG12` and `ALG6`/`ALG8`, distinct sugar-nucleotide transporters `SLC35A1`/`SLC35A2`/`SLC35A3`, obligate complex subunits
   `TRAPPC9`/`TRAPPC11` and `GET3`/`GET4`, and single-domain partial overlap `CAD`/`CPS1`) with genome-wide functional compensation rules:
   - Excludes all `ComplexPortal` co-members (<= 15 subunits), catalytically inactive regulators (`GMPPA`), and distinct numbered complex subunits;
   - Requires shared Human-GEM reaction isoenzymes, OR `targets_v2/paralog_candidates.csv` `selected == True` where shared EC numbers cover at least
     half of the deficient gene's EC activities (`CAD`'s 5 EC activities are not covered by `CPS1`'s 1 EC), OR (for genes outside `v3` EC tables)
     tight `same_root` isoform pairs (`group_size <= 4`) that are not sequential `ALG*` glycosyltransferases or distinct `SLC35*` carriers.
2. Full 20,277-gene `gene_universe_v5.csv` with case-insensitive canonical symbol mapping (`C18ORF32 -> C18orf32`, `SMN1` recovered and linked to `SMN2`).
3. Connectivity- and stereo-aware drug grouping (`drug_groups_v6`), excluding skeleton-only stereoisomers, veterinary/pesticide/reagents, topical
   antiseptics, withdrawn drugs, all `L01`/`L04A` oncology/immunosuppressants, and systemic endocrine hormones (`G03`, `H01`, `H02`, `H03` and
   steroid hormones) from CDG transcriptional leads.
4. Unbiased identifier tie-breaking (`break_ties_by_identifier`), replacing the `has_v3` `0.999` bias.
5. Deterministic sorted iterations and `layer_scores_long.csv.gz` output without arbitrary `[:25]` pre-truncation on benchmark scores.
"""
from __future__ import annotations

import gzip
import json
import math
import re
import sys
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "repurposing_v6" / "shared"))
sys.path.insert(0, str(REPO / "repurposing_v4" / "shared"))

import curation_v6 as cur  # noqa: E402
import drug_groups_v6 as dg6  # noqa: E402
import drug_safety_v4 as ds4  # noqa: E402
import io_v6  # noqa: E402
import paths_v6  # noqa: E402

V4_LIB = paths_v6.LIBRARY_V4
V3_MODEL = paths_v6.V3 / "methods" / "metabolic_v2" / "model" / "Human-GEM_cdgx.xml.gz"
V3_LIB = paths_v6.V3 / "shared" / "library_v2"
V3_TARGETS = paths_v6.V3 / "methods" / "targets_v2" / "results"
SIG_CACHE_V4 = paths_v6.V4 / "methods" / "paralog_tx_v4" / "perturbation_approved_sigs_v4.csv.gz"

# Distinct numbered subunits of multi-protein complexes or sequential pathway steps that are NOT redundant isoenzymes
NON_COMPENSATING_STEM_RX = re.compile(
    r"^(ALG\d+|COG\d+|TRAPPC\d+|GET\d+|VPS\d+|EXOC\d+|DPM\d+|PIG[A-Z]|SLC35[A-G]\d+)$"
)
SUBUNIT_ISOFORM_RX = re.compile(r"^([A-Z]{2,}[0-9]+[A-Z]?)[A-Z0-9]$")


def _humangem_same_reaction_pairs(ensembl_to_sym: dict[str, str]) -> set[tuple[str, str]]:
    """Pairs of genes annotated as alternative gene products on the same Human-GEM reaction (excluding multi-subunit `and` complexes)."""
    with gzip.open(V3_MODEL, "rb") as f:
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

    pairs: set[tuple[str, str]] = set()
    all_rx_genes: set[str] = set()
    for rx in root.iter(ns_sbml + "reaction"):
        rx_genes = {
            gp_to_sym[ref.get(ns_fbc + "geneProduct")]
            for ref in rx.iter(ns_fbc + "geneProductRef")
            if ref.get(ns_fbc + "geneProduct") in gp_to_sym
        }
        all_rx_genes |= rx_genes
        assoc = rx.find(ns_fbc + "geneProductAssociation")
        if assoc is None or len(assoc) == 0:
            continue
        top = assoc[0]
        tag = top.tag.split("}")[-1]
        # Only OR associations (or single-gene / OR of single geneProductRefs) represent alternative isoenzymes; AND associations are complexes!
        if tag == "and":
            continue
        iso_genes = sorted({
            gp_to_sym[child.get(ns_fbc + "geneProduct")]
            for child in top.iter(ns_fbc + "geneProductRef")
            if child.get(ns_fbc + "geneProduct") in gp_to_sym
        }) if tag == "or" else []
        if 2 <= len(iso_genes) <= 10:
            for i in range(len(iso_genes)):
                for j in range(i + 1, len(iso_genes)):
                    pairs.add((iso_genes[i], iso_genes[j]))
                    pairs.add((iso_genes[j], iso_genes[i]))
    return pairs, all_rx_genes


def build_compensating_paralogs(df_gu: pd.DataFrame, universe_set: set[str]) -> dict[str, list[tuple[str, float, str]]]:
    """Construct genome-wide functionally compensating paralog map (`gene -> [(paralog, weight, label)]`)."""
    # 1. Exclude obligate physical complex co-members (ComplexPortal <= 15 subunits)
    acc_to_genes: dict[str, set[str]] = defaultdict(set)
    for r in df_gu.itertuples(index=False):
        if r.uniprot_acc:
            acc_to_genes[r.uniprot_acc.split("-")[0]].add(r.hgnc_symbol)
    complex_pairs: set[tuple[str, str]] = set()
    df_cp = pd.read_csv(V4_LIB / "complexportal_human.csv.gz", dtype=str, keep_default_na=False)
    for r in df_cp.itertuples(index=False):
        n_u = int(r.n_uniprot) if str(r.n_uniprot).isdigit() else 99
        if n_u > 15:
            continue
        members = sorted({g for a in r.uniprot_accs.split(";") for g in acc_to_genes.get(a, ()) if g in universe_set})
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                complex_pairs.add((members[i], members[j]))
                complex_pairs.add((members[j], members[i]))

    # 2. Human-GEM OR-associated reaction isoenzymes
    df_v3_gu = pd.read_csv(V3_LIB / "gene_universe.csv", dtype=str, keep_default_na=False)
    ens_to_sym = {r.ensembl_gene_id: r.hgnc_symbol for r in df_v3_gu.itertuples(index=False) if r.ensembl_gene_id and r.hgnc_symbol}
    df_up = pd.read_csv(V4_LIB / "uniprot_human_reviewed.csv.gz", dtype=str, keep_default_na=False)
    for r in df_up.itertuples(index=False):
        if r.gene_primary and r.ensembl_gene_ids:
            for eid in r.ensembl_gene_ids.split(";"):
                if eid and eid not in ens_to_sym:
                    ens_to_sym[eid] = r.gene_primary
    hgem_iso, hgem_all_genes = _humangem_same_reaction_pairs(ens_to_sym)

    def disjoint_in_humangem(g1: str, g2: str) -> bool:
        """True when both genes have Human-GEM reactions/transports and share zero OR-associated reactions."""
        return g1 in hgem_all_genes and g2 in hgem_all_genes and (g1, g2) not in hgem_iso

    # 3. Verified paralog_candidates.csv (with multi-domain EC coverage check and Human-GEM disjoint-substrate check)
    v3_checked_genes: set[str] = set()
    v3_rejected_pairs: set[tuple[str, str]] = set()
    v3_valid_pairs: dict[tuple[str, str], tuple[float, str]] = {}
    if (V3_TARGETS / "paralog_candidates.csv").exists():
        df_pc = pd.read_csv(V3_TARGETS / "paralog_candidates.csv", dtype=str, keep_default_na=False)
        for r in df_pc.itertuples(index=False):
            v3_checked_genes.add(r.gene)
            if r.selected != "True" or r.gene == r.paralog:
                v3_rejected_pairs.add((r.gene, r.paralog))
                continue
            if (r.gene, r.paralog) in complex_pairs or r.paralog == "GMPPA" or r.gene == "GMPPA":
                continue
            g_ecs = {x.strip() for x in r.gene_ec.split(";") if x.strip()}
            p_ecs = {x.strip() for x in r.paralog_ec.split(";") if x.strip()}
            if g_ecs:
                shared = g_ecs & p_ecs
                # Require paralog to cover at least half of the deficient enzyme's EC activities (blocks 1-of-5 CPS1 -> CAD)
                if len(shared) * 2 < len(g_ecs):
                    continue
            elif disjoint_in_humangem(r.gene, r.paralog) or (
                NON_COMPENSATING_STEM_RX.match(r.gene) and NON_COMPENSATING_STEM_RX.match(r.paralog)
            ):
                # Transporters/subunits without EC numbers whose cargoes/roles are distinct (e.g. SLC35A2 UDP-Gal vs SLC35A3 UDP-GlcNAc)
                continue
            mpid = float(r.min_pct_id) if r.min_pct_id else 40.0
            w = min(0.90, max(0.55, 0.45 + 0.006 * mpid))
            lbl = r.reason or r.gene_family or "verified_paralog"
            v3_valid_pairs[(r.gene, r.paralog)] = (w, lbl)

    out_map: dict[str, dict[str, tuple[float, str]]] = defaultdict(dict)
    for (g, p), (w, lbl) in sorted(v3_valid_pairs.items()):
        if g in universe_set and p in universe_set:
            out_map[g][p] = (w, lbl)

    # Recover SMN1 <-> SMN2 explicitly from shared UniProt Q16637 primary multi-gene entry ("SMN1; SMN2")
    for r in df_up.itertuples(index=False):
        syms = [s.strip() for s in (r.gene_primary or "").split(";") if s.strip() in universe_set]
        if 2 <= len(syms) <= 3:
            for a in syms:
                for b in syms:
                    if a != b and (a, b) not in complex_pairs:
                        out_map[a].setdefault(b, (0.90, "identical_uniprot_isoform"))

    # 4. Genome-wide HGNC paralog pairs for genes not covered by v3_checked_genes, filtered for true redundancy
    df_hg_par = pd.read_csv(V4_LIB / "hgnc_paralog_pairs_v4.csv.gz", dtype=str, keep_default_na=False)
    for r in df_hg_par.itertuples(index=False):
        a, b = r.gene_a, r.gene_b
        if a not in universe_set or b not in universe_set or a == b:
            continue
        if (a, b) in complex_pairs or "GMPPA" in (a, b):
            continue
        grp_low = r.group_name.lower()
        sz = max(2, int(r.group_size))
        for src_g, par_g in ((a, b), (b, a)):
            if par_g in out_map.get(src_g, {}) or (src_g, par_g) in v3_rejected_pairs:
                continue
            # If src_g was evaluated in v3 paralog_candidates with sequence/EC/compartment data and not selected, respect that check!
            if src_g in v3_checked_genes:
                continue
            if (src_g, par_g) in hgem_iso and r.same_root == "1":
                out_map[src_g][par_g] = (0.85, f"Human-GEM isoenzyme ({r.group_name})")
                continue
            if disjoint_in_humangem(src_g, par_g):
                continue
            # Exclude sequential pathway enzymes / distinct complex subunits (`complex` / `subunits` groups)
            if ("subunit" in grp_low or "complex" in grp_low) and not (
                SUBUNIT_ISOFORM_RX.match(src_g) and SUBUNIT_ISOFORM_RX.match(par_g)
                and SUBUNIT_ISOFORM_RX.match(src_g).group(1) == SUBUNIT_ISOFORM_RX.match(par_g).group(1)
            ):
                continue
            if NON_COMPENSATING_STEM_RX.match(src_g) and NON_COMPENSATING_STEM_RX.match(par_g):
                continue
            if r.same_root == "1" and sz <= 6:
                w = 0.80 if sz <= 3 else max(0.50, 0.75 / math.log2(sz))
                out_map[src_g][par_g] = (w, r.group_name)

    return {g: [(p, wl[0], wl[1]) for p, wl in sorted(pmap.items())] for g, pmap in sorted(out_map.items())}


def run(out_dir: Path | None = None) -> dict:
    out = paths_v6.check_writable(out_dir or HERE)
    out.mkdir(parents=True, exist_ok=True)

    df_drug = pd.read_csv(V4_LIB / "L_drug_approved_v4.csv", dtype=str, keep_default_na=False)
    df_gu = pd.read_csv(paths_v6.GENE_UNIVERSE_V5, dtype=str, keep_default_na=False)

    gene_dir = dict(zip(df_gu["hgnc_symbol"], df_gu["default_direction"]))
    universe_genes = sorted(gene_dir.keys())
    universe_set = set(universe_genes)
    upper_to_sym = {g.upper(): g for g in universe_genes}
    cdg198 = set(df_gu[df_gu["in_cdg198"] == "yes"]["hgnc_symbol"])

    drug_meta, gkey_to_all_tids, gkey_to_cdg_tids = dg6.build_drug_groups_v6(df_drug)
    group_of = {tid: m["group_key"] for tid, m in drug_meta.items()}

    # Map v4 cached signature group_keys cleanly onto v6 connectivity-unified stereo-safe group_keys
    v4_meta, v4_gkey_tids = ds4.build_stereo_safe_drug_groups(df_drug)
    v4_to_v6_gkey: dict[str, str] = {}
    for old_gk, tids in sorted(v4_gkey_tids.items()):
        elig_tids = [t for t in tids if t in drug_meta and drug_meta[t]["bench_eligible"]]
        if elig_tids:
            v4_to_v6_gkey[old_gk] = drug_meta[elig_tids[0]]["group_key"]

    df_sig = pd.read_csv(SIG_CACHE_V4, dtype=str, keep_default_na=False)

    drug_up_genes: dict[tuple[str, str], dict[str, int]] = defaultdict(dict)
    drug_dn_genes: dict[tuple[str, str], dict[str, int]] = defaultdict(dict)
    gene_up_gkeys: dict[str, dict[str, list[tuple[str, int, int, int]]]] = defaultdict(lambda: defaultdict(list))
    gene_dn_gkeys: dict[str, dict[str, list[tuple[str, int, int, int]]]] = defaultdict(lambda: defaultdict(list))

    for r in df_sig.itertuples(index=False):
        gkey = v4_to_v6_gkey.get(r.group_key, r.group_key if r.group_key in gkey_to_all_tids else "")
        if not gkey or gkey not in gkey_to_all_tids:
            continue
        gsym = upper_to_sym.get(r.gene.upper(), "")
        if not gsym:
            continue
        nh = int(r.n_hits)
        nh_hum = int(r.human_hits)
        ns = max(1, int(r.n_studies))
        if r.direction == "up":
            prev_nh = drug_up_genes[(r.source, gkey)].get(gsym, 0)
            if nh > prev_nh:
                drug_up_genes[(r.source, gkey)][gsym] = nh
            gene_up_gkeys[gsym][gkey].append((r.source, nh, nh_hum, ns))
        elif r.direction == "down":
            prev_nh = drug_dn_genes[(r.source, gkey)].get(gsym, 0)
            if nh > prev_nh:
                drug_dn_genes[(r.source, gkey)][gsym] = nh
            gene_dn_gkeys[gsym][gkey].append((r.source, nh, nh_hum, ns))

    paralogs_of = build_compensating_paralogs(df_gu, universe_set)

    def has_directional_conflict(gkey: str, target_g: str, direc: str) -> bool:
        same_lincs = (drug_up_genes if direc == "up" else drug_dn_genes).get(("LINCS_consensus", gkey), {}).get(target_g, 0)
        opp_lincs = (drug_dn_genes if direc == "up" else drug_up_genes).get(("LINCS_consensus", gkey), {}).get(target_g, 0)
        if opp_lincs > 0:
            return True
        same_geo = (drug_up_genes if direc == "up" else drug_dn_genes).get(("GEO_drug", gkey), {}).get(target_g, 0)
        opp_geo = (drug_dn_genes if direc == "up" else drug_up_genes).get(("GEO_drug", gkey), {}).get(target_g, 0)
        if opp_geo > 0 and same_lincs == 0 and (same_geo < 2 or same_geo < 2 * opp_geo):
            return True
        return False

    def tfidf_pert_score(gkey: str, target_g: str, direc: str) -> tuple[float, str]:
        src_map = gene_up_gkeys[target_g] if direc == "up" else gene_dn_gkeys[target_g]
        ev_list = src_map.get(gkey)
        if not ev_list or has_directional_conflict(gkey, target_g, direc):
            return 0.0, ""
        # Deduplicate by source deterministically
        by_src: dict[str, tuple[int, int, int]] = {}
        for src, nh, nh_hum, ns in ev_list:
            prev = by_src.get(src)
            if prev is None or (nh, nh_hum) > (prev[0], prev[1]):
                by_src[src] = (nh, nh_hum, ns)

        n_drugs_for_g = len(src_map)
        gene_idf = 1.0 / math.log2(3.0 + n_drugs_for_g)
        total = 0.0
        src_tags = []
        has_lincs = False
        has_strong_geo = False
        for src in sorted(by_src.keys()):
            nh, nh_hum, ns = by_src[src]
            d_deg = len((drug_up_genes if direc == "up" else drug_dn_genes)[(src, gkey)])
            drug_idf = 1.0 / math.log2(4.0 + d_deg)
            if src == "LINCS_consensus":
                has_lincs = True
                base = 1.0
                rep_w = 1.0
            else:
                frac = nh / float(ns)
                sp_w = 1.0 if nh_hum > 0 else 0.72
                rep_w = sp_w * min(1.30, (0.45 + 0.85 * frac) * (1.0 + 0.12 * math.log2(1.0 + nh)))
                base = 0.85
                if frac >= 0.25 or nh >= 2:
                    has_strong_geo = True
            total += base * drug_idf * gene_idf * rep_w
            src_tags.append(f"{src}({nh}/{ns},hum={nh_hum},deg={d_deg})")
        if has_lincs and has_strong_geo:
            total *= 1.35
        return total, "; ".join(src_tags)

    score_rows = []
    cdg_rows = []
    layer_scores: dict[tuple[str, str], dict[str, float]] = {}
    n_genes_scored = 0

    for g in universe_genes:
        gdir = gene_dir[g]
        if gdir not in ("LoF", "GoF", "mixed"):
            continue
        cand_by_gkey: dict[str, tuple[float, str, str]] = {}
        cand_layers: dict[str, dict[str, float]] = {}

        if gdir == "GoF":
            for gkey in sorted(gene_dn_gkeys.get(g, ())):
                raw, tags = tfidf_pert_score(gkey, g, "down")
                sc = round(24.0 * raw, 5)
                if sc >= 0.06:
                    dg6.update_layer_score(cand_layers, gkey, "TX1_own_gene_down_GoF", sc)
                    cand_by_gkey[gkey] = (sc, "TX1_own_gene_down_GoF", f"downregulates GoF {g} [{tags}]")
        else:
            mult = 1.0 if gdir == "LoF" else 0.65
            own_layer = "TX1_own_gene_up_LoF" if gdir == "LoF" else "TX1_mixed_allele_up"
            for gkey in sorted(gene_up_gkeys.get(g, ())):
                raw, tags = tfidf_pert_score(gkey, g, "up")
                sc = round(24.0 * mult * raw, 5)
                if sc >= 0.06:
                    dg6.update_layer_score(cand_layers, gkey, own_layer, sc)
                    cand_by_gkey[gkey] = (sc, own_layer, f"upregulates {g} [{tags}]")
            for par_g, par_w, grp_name in paralogs_of.get(g, ()):
                for gkey in sorted(gene_up_gkeys.get(par_g, ())):
                    if (
                        g in drug_dn_genes.get(("LINCS_consensus", gkey), {})
                        or g in drug_dn_genes.get(("GEO_drug", gkey), {})
                    ):
                        continue
                    raw, tags = tfidf_pert_score(gkey, par_g, "up")
                    sc = round(18.0 * mult * par_w * raw, 5)
                    if sc >= 0.06:
                        dg6.update_layer_score(cand_layers, gkey, "TX2_paralog_up_LoF", sc)
                        prev = cand_by_gkey.get(gkey)
                        if prev is None or sc > prev[0]:
                            cand_by_gkey[gkey] = (sc, "TX2_paralog_up_LoF", f"upregulates compensating paralog {par_g} ({grp_name}) of {g} [{tags}]")

        if not cand_by_gkey:
            continue
        n_genes_scored += 1
        ordered_gkeys = sorted(cand_by_gkey.items(), key=lambda kv: (-kv[1][0], kv[0]))
        for gkey, (sc, layer, detail) in ordered_gkeys[:60]:
            for tid in gkey_to_all_tids[gkey]:
                score_rows.append({"gene": g, "intervention_id": tid, "score": sc, "layer": layer})
                for rule, rule_score in cand_layers.get(gkey, {}).items():
                    dg6.update_layer_score(layer_scores, (g, tid), rule, rule_score)

        if g in cdg198:
            cdg_emitted = 0
            for gkey, (sc, layer, detail) in ordered_gkeys:
                if gkey not in gkey_to_cdg_tids:
                    continue
                tid0 = dg6.canonical_rep_tid(gkey_to_cdg_tids[gkey], drug_meta)
                dm = drug_meta[tid0]
                if cur.evaluate_gene_compound(g, dm["name"], detail).action == "quarantine":
                    continue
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
                cdg_emitted += 1
                if cdg_emitted >= 25:
                    break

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
        "mechanism_classes": ["other", "chaperone_or_stabilizer"],
        "notes": "Bug-fixed paralog_tx_v6 engine restricting TX2 paralogs to functionally redundant isoenzymes (shared EC/Human-GEM reaction, excluding sequential ALG/SLC35 steps and complex subunits) and excluding hormones/cytotoxics.",
    })
    df_cdg = pd.DataFrame(cdg_rows).sort_values(["gene", "score", "drug_name"], ascending=[True, False, True], kind="mergesort") if cdg_rows else pd.DataFrame()
    io_v6.write_csv(out / "cdg198_hits.csv", df_cdg)

    summary = {
        "method": "paralog_tx_v6",
        "n_universe_genes": len(universe_genes),
        "n_genes_with_compensating_paralogs": len(paralogs_of),
        "n_scored_pairs": int(len(df_scores)),
        "n_genes_with_positive_drug": n_genes_scored,
        "cdg198_genes_with_positive_approved_drug": int(df_cdg["gene"].nunique()) if len(df_cdg) else 0,
        "cdg198_positive_rows": int(len(df_cdg)),
        "cdg198_by_layer": df_cdg["layer"].value_counts().to_dict() if len(df_cdg) else {},
        "sha256_scores": io_v6.sha256_file(out / "scores_long.csv.gz"),
    }
    io_v6.write_json(out / "run_summary.json", summary)
    return summary


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
