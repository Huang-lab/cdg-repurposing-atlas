#!/usr/bin/env python3
"""Build an allele- and protein-architecture-resolved therapeutic modality blueprint for all 198 CDG genes.

CPU-friendly, deterministic, and grounded in:
- repurposing_v3/shared/cdg_gene_universe_v2.csv (198 CDG genes + nosology categories)
- repurposing_v3/shared/cdg_gene_rescue_map.csv (desired direction & compartment)
- repurposing_v3/atlas/inputs/other_methods/targets_gene_coverage.csv (ChEMBL/PubChem binder status & Pharos TDL)
- repurposing_v3/methods/cofactors_v2/results/stage1/km_binding.csv (3-D AlphaFold pocket missense clustering)
- UniProtKB REST (cached in uniprot_cdg198_cache.json.gz) for structured metal-binding, active sites,
  subcellular location, transmembrane topology, and humsavar/UniProt pathogenic missense counts.

Outputs:
- repurposing_v4/methods/allele_strata_v4/cdg_198_modality_blueprint.csv
- repurposing_v4/methods/allele_strata_v4/blueprint_summary.json
"""
from __future__ import annotations

import gzip
import json
import re
import sys
import time
from collections import Counter
from pathlib import Path

import pandas as pd
import requests

REPO = Path(__file__).resolve().parents[3]
V3_SHARED = REPO / "repurposing_v3" / "shared"
V3_OM = REPO / "repurposing_v3" / "atlas" / "inputs" / "other_methods"
V3_COF_S1 = REPO / "repurposing_v3" / "methods" / "cofactors_v2" / "results" / "stage1"
OUT_DIR = REPO / "repurposing_v4" / "methods" / "allele_strata_v4"
UP_CACHE = OUT_DIR / "uniprot_cdg198_cache.json.gz"


def fetch_uniprot_cdg198(accessions: list[str], refresh: bool = False) -> dict[str, dict]:
    """Fetch compact UniProt structural/variant annotations for all 198 CDG accessions in 4 batches."""
    if UP_CACHE.exists() and not refresh:
        with gzip.open(UP_CACHE, "rt", encoding="utf-8") as f:
            return json.load(f)

    out: dict[str, dict] = {}
    accs = sorted({a.strip() for a in accessions if a and a.strip()})
    headers = {"User-Agent": "cdg-repurposing-v4-research/1.0"}
    url = "https://rest.uniprot.org/uniprotkb/search"
    batch_size = 50
    for i in range(0, len(accs), batch_size):
        chunk = accs[i : i + batch_size]
        query = " OR ".join(f"accession:{a}" for a in chunk)
        params = {
            "query": query,
            "format": "json",
            "size": batch_size,
            "fields": "accession,gene_primary,length,cc_subcellular_location,cc_subunit,cc_cofactor,ft_transmem,ft_act_site,ft_binding,ft_variant,ft_zn_fing,ec",
        }
        resp = requests.get(url, params=params, headers=headers, timeout=30)
        resp.raise_for_status()
        for entry in resp.json().get("results", []):
            acc = entry.get("primaryAccession", "")
            feats = entry.get("features") or []
            n_tm = sum(1 for ft in feats if ft.get("type") == "Transmembrane")
            n_act = sum(1 for ft in feats if ft.get("type") == "Active site")
            n_znf = sum(1 for ft in feats if ft.get("type") == "Zinc finger")
            bind_ligands = sorted({
                (ft.get("ligand") or {}).get("name", "")
                for ft in feats
                if ft.get("type") == "Binding site" and (ft.get("ligand") or {}).get("name")
            })
            # Count UniProt disease missense variants (LP/P recorded in Natural variant with disease associations)
            n_dis_var = 0
            for ft in feats:
                if ft.get("type") == "Natural variant":
                    desc = str(ft.get("description") or "")
                    if re.search(r"\bin [A-Z0-9-]+|CDG|syndrome|deficiency|disease|dystrophy|epilepsy|myasthenic|dysplasia|anemia", desc, re.I) and "dbSNP" not in desc[:10]:
                        n_dis_var += 1
                    elif ft.get("evidences") and "disease" in desc.lower():
                        n_dis_var += 1
            comments = entry.get("comments") or []
            subcell = []
            subunit = []
            cofactors = []
            for cm in comments:
                ct = cm.get("commentType")
                if ct == "SUBCELLULAR LOCATION":
                    for sl in cm.get("subcellularLocations") or []:
                        loc = (sl.get("location") or {}).get("value", "")
                        if loc:
                            subcell.append(loc)
                elif ct == "SUBUNIT":
                    for tx in cm.get("texts") or []:
                        subunit.append(tx.get("value", ""))
                elif ct == "COFACTOR":
                    for cf in cm.get("cofactors") or []:
                        if cf.get("name"):
                            cofactors.append(cf["name"])
            ecs = []
            pd_rec = (entry.get("proteinDescription") or {}).get("recommendedName") or {}
            for ec in pd_rec.get("ecNumbers") or []:
                if ec.get("value"):
                    ecs.append(ec["value"])
            out[acc] = {
                "length": (entry.get("sequence") or {}).get("length", 0),
                "n_tm": n_tm,
                "n_active_site": n_act,
                "n_zinc_finger": n_znf,
                "binding_ligands": "; ".join(bind_ligands),
                "n_uniprot_disease_missense": n_dis_var,
                "subcellular_locations": "; ".join(sorted(set(subcell))),
                "is_complex_subunit": bool(re.search(r"complex|heterodimer|heteromer|subunit|oligomer|homodimer", " ".join(subunit), re.I)),
                "is_homodimer": bool(re.search(r"homodimer|homo-oligomer|homotetramer", " ".join(subunit), re.I)),
                "cofactors": "; ".join(sorted(set(cofactors))),
                "ec_numbers": "; ".join(sorted(set(ecs))),
            }
        time.sleep(0.2)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with gzip.GzipFile(filename=UP_CACHE, mode="wb", mtime=0) as gz:
        gz.write(json.dumps(out, sort_keys=True, separators=(",", ":")).encode("utf-8"))
    return out


def classify_architecture(gene: str, category: str, defect: str, up: dict) -> str:
    cat = (category or "").lower()
    dfc = (defect or "").lower()
    n_tm = up.get("n_tm", 0)
    has_ec = bool(up.get("ec_numbers"))

    if "vesicular trafficking" in cat or gene.startswith(("COG", "VPS", "SEC23", "TRAPPC", "GOSR", "STX", "CAMLG", "GET4")):
        return "trafficking_tether_or_coat"
    if "golgi homeostasis" in cat or gene.startswith(("ATP6V", "ATP6AP", "VMA", "TMEM165", "TMEM199", "CCDC115", "SLC9A")):
        return "golgi_ph_or_ion_homeostasis"
    if gene.startswith("SLC") or "transporter" in dfc or "antiporter" in dfc or gene in ("RFT1", "MPDU1", "MAGT1", "TUSC3"):
        return "transporter_or_flippase"
    if "degradation" in cat or gene in ("NGLY1", "MAN2C1", "MAN2B2", "MAN1B1", "EDEM3", "MOGS", "GANAB", "PRKCSH"):
        return "glycan_degradation_or_erqc"
    if gene.startswith(("DDOST", "STT3", "OSTC", "SSR4", "PIG", "GPAA1", "DPM", "ALG13", "ALG14")) and (up.get("is_complex_subunit") or not has_ec):
        return "er_membrane_complex_enzyme" if (has_ec or n_tm >= 1) else "er_complex_subunit"
    if has_ec and n_tm == 0:
        return "soluble_enzyme"
    if has_ec or n_tm >= 1:
        return "membrane_glycosyltransferase_or_enzyme"
    return "other_structural_or_uncharacterized"


def build_blueprint(refresh: bool = False) -> dict:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    univ = pd.read_csv(V3_SHARED / "cdg_gene_universe_v2.csv", dtype=str).fillna("")
    rescue = pd.read_csv(V3_SHARED / "cdg_gene_rescue_map.csv", dtype=str).fillna("")
    tgc = pd.read_csv(V3_OM / "targets_gene_coverage.csv", dtype=str).fillna("").set_index("gene")
    km = pd.read_csv(V3_COF_S1 / "km_binding.csv", dtype=str).fillna("")

    # Aggregate rescue map per gene
    rescue_by_g = {}
    for g, sub in rescue.groupby("gene"):
        dirs = sorted(set(sub["desired_therapeutic_direction"]))
        rescue_by_g[g] = {
            "n_contexts": len(sub),
            "has_gof_or_mixed": any("reduce" in d.lower() or "unresolved" in d.lower() or "allele-specific" in d.lower() for d in dirs),
            "compartment": "; ".join(sorted(set(x for x in sub["compartment"] if x))),
            "outcome": "; ".join(sorted(set(x for x in sub["assessment_outcome"] if x))),
        }

    # Aggregate km_binding per gene (minimum 3D p-value and total disease missense count)
    km_by_g = {}
    for g, sub in km.groupby("gene"):
        pvals = pd.to_numeric(sub.get("p_3d", sub.get("p_window", pd.Series(dtype=float))), errors="coerce").dropna()
        tot_v = pd.to_numeric(sub.get("n_variants", sub.get("total_variants", pd.Series(dtype=float))), errors="coerce").dropna()
        km_by_g[g] = {
            "km_min_p": float(pvals.min()) if len(pvals) else None,
            "km_n_variants": int(tot_v.max()) if len(tot_v) else 0,
            "km_ligands": "; ".join(sorted(set(sub.get("family", pd.Series(dtype=str)).astype(str)))),
        }

    # Fetch UniProt annotations for primary accessions
    prim_accs = [r.uniprot_ids.split(";")[0].split("|")[0].strip() for r in univ.itertuples(index=False)]
    up_map = fetch_uniprot_cdg198(prim_accs, refresh=refresh)

    rows = []
    for r in univ.itertuples(index=False):
        g = r.gene
        acc = r.uniprot_ids.split(";")[0].split("|")[0].strip()
        up = up_map.get(acc, {})
        rm = rescue_by_g.get(g, {})
        km_i = km_by_g.get(g, {})
        tg = tgc.loc[g].to_dict() if g in tgc.index else {}

        arch = classify_architecture(g, r.categories, r.biochemical_defect, up)
        n_missense = max(int(up.get("n_uniprot_disease_missense", 0)), int(km_i.get("km_n_variants", 0)))
        km_p = km_i.get("km_min_p")
        has_binder = tg.get("cm_layer_potent_bioactive") == "yes" or tg.get("chemical_matter_incl_pubchem_only") == "yes"
        n_chembl_potent = int(tg.get("chembl_potent_distinct_compounds_listed") or 0) if str(tg.get("chembl_potent_distinct_compounds_listed") or "").isdigit() else 0
        pharos_tdl = tg.get("pharos_tdl", "")
        has_metal_struct_risk = up.get("n_zinc_finger", 0) > 0 or (g in ("FKRP", "NGLY1", "CAD", "PIGN", "PIGO", "PIGG"))

        # Modality eligibility gates for Phase 2-3 drug engines
        elig_chaperone = arch in ("soluble_enzyme", "membrane_glycosyltransferase_or_enzyme", "er_membrane_complex_enzyme", "transporter_or_flippase") and (
            has_binder or n_missense >= 2 or up.get("is_homodimer", False)
        )
        elig_proteostasis = arch in (
            "soluble_enzyme", "membrane_glycosyltransferase_or_enzyme", "er_membrane_complex_enzyme",
            "er_complex_subunit", "trafficking_tether_or_coat", "glycan_degradation_or_erqc",
        )
        elig_metabolic_drug = arch in ("soluble_enzyme", "membrane_glycosyltransferase_or_enzyme", "transporter_or_flippase", "glycan_degradation_or_erqc") or (
            any(tok in (r.categories or "").lower() for tok in ("monosaccharide", "nucleotide sugar", "dolichol", "glycosaminoglycan", "glycosphingolipid"))
        )
        elig_paralog_tx = True  # Every hypomorphic CDG gene or paralog-bearing family is eligible for non-cytotoxic transcriptional upregulation
        elig_genetic_suppressor = True  # DepMap/BioGRID suppressor mapping covers all 198 genes (especially trafficking/Golgi/GPI/N-glycan!)
        elig_ph_ion = arch == "golgi_ph_or_ion_homeostasis" or g in ("TMEM165", "SLC39A8", "MAGT1", "SLC9A7", "SLC10A7")

        # Assign priority Phase 2-3 drug discovery tracks for this gene
        tracks = []
        if has_binder and elig_chaperone:
            tracks.append("WS4_reversible_chaperone_rescue")
        elif elig_chaperone:
            tracks.append("WS4_pocket_chaperone_screen")
        if elig_metabolic_drug:
            tracks.append("WS3_metabolic_catabolism_and_shunt")
        if elig_ph_ion:
            tracks.append("WS5_golgi_pH_and_ion_modulators")
        if arch in ("trafficking_tether_or_coat", "er_complex_subunit", "er_membrane_complex_enzyme", "golgi_ph_or_ion_homeostasis"):
            tracks.append("WS5_depmap_biogrid_suppressors")
            tracks.append("WS5_paralog_and_sciplex_upregulation")
        else:
            tracks.append("WS5_paralog_and_depmap_secondary")

        rows.append({
            "gene": g,
            "uniprot_acc": acc,
            "category": r.categories,
            "architecture_class": arch,
            "n_contexts": rm.get("n_contexts", 1),
            "has_gof_or_mixed_context": bool(rm.get("has_gof_or_mixed", False)),
            "length_aa": up.get("length", 0),
            "n_transmembrane": up.get("n_tm", 0),
            "is_complex_subunit": bool(up.get("is_complex_subunit", False)),
            "is_homodimer": bool(up.get("is_homodimer", False)),
            "ec_numbers": up.get("ec_numbers", ""),
            "uniprot_cofactors": up.get("cofactors", ""),
            "binding_ligands": up.get("binding_ligands", ""),
            "structural_metal_risk": has_metal_struct_risk,
            "n_disease_missense_known": n_missense,
            "km_pocket_min_p": "" if km_p is None else round(km_p, 6),
            "pharos_tdl": pharos_tdl,
            "has_potent_binder_discarded_in_v3": bool(has_binder),
            "n_chembl_potent_compounds": n_chembl_potent,
            "elig_chaperone": elig_chaperone,
            "elig_proteostasis": elig_proteostasis,
            "elig_metabolic_drug": elig_metabolic_drug,
            "elig_paralog_tx": elig_paralog_tx,
            "elig_genetic_suppressor": elig_genetic_suppressor,
            "elig_golgi_ph_ion": elig_ph_ion,
            "priority_v4_tracks": "; ".join(tracks),
        })

    df = pd.DataFrame(rows).sort_values("gene")
    df.to_csv(OUT_DIR / "cdg_198_modality_blueprint.csv", index=False)

    summary = {
        "n_cdg_genes": int(len(df)),
        "architecture_counts": dict(Counter(df["architecture_class"])),
        "modality_eligibility_counts": {
            "elig_chaperone": int(df["elig_chaperone"].sum()),
            "has_potent_binder_discarded_in_v3": int(df["has_potent_binder_discarded_in_v3"].sum()),
            "elig_metabolic_drug": int(df["elig_metabolic_drug"].sum()),
            "elig_proteostasis": int(df["elig_proteostasis"].sum()),
            "elig_golgi_ph_ion": int(df["elig_golgi_ph_ion"].sum()),
            "elig_paralog_tx": int(df["elig_paralog_tx"].sum()),
            "elig_genetic_suppressor": int(df["elig_genetic_suppressor"].sum()),
        },
        "genes_with_known_missense_ge2": int((df["n_disease_missense_known"] >= 2).sum()),
        "genes_with_structural_metal_risk": int(df["structural_metal_risk"].sum()),
    }
    (OUT_DIR / "blueprint_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


if __name__ == "__main__":
    refresh = "--refresh" in sys.argv
    res = build_blueprint(refresh=refresh)
    print(json.dumps(res, indent=2))
