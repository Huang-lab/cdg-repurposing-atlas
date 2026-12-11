#!/usr/bin/env python3
"""Copy into `repurposing_v7/inputs/` every file version 7 reads, and record where each one came from.

Version 7 is self-contained: it reads nothing outside its own folder.
This script is the bridge that makes that true, and it is the only code in the repository that touches both an archive and version 7, which is why it lives here and not in the package.
Run it once when the package is created, and again only when an archived file it copies is corrected.

usage, from the repository root:
    python3 -I scripts/vendor_v7_inputs.py            copy every file and write inputs/INPUTS_MANIFEST.json
    python3 -I scripts/vendor_v7_inputs.py --check    write nothing; exit 1 when a copy differs from the file it came from

It needs versions 3 to 6, which were removed from the working tree on 10 Dec 2026 and are kept in the history of the repository.
Where they are not present it writes nothing and exits 2; ARCHIVES.md says how to open them from the history at commit 05c2acf, and the script runs there as it always did.

Every copy is byte for byte the file it came from, and the manifest records the hash of both, so `repurposing_v7/tests/test_v7_inputs.py` can prove the copy is faithful whenever the
archives are present, and can check the copies against the manifest when they are not.
One input is not a copy: `cdg_catalog/gene_catalog.csv` is derived here from three archived tables, and the manifest says how, so it can be made again and compared.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
V7 = REPO / "repurposing_v7"
INPUTS = V7 / "inputs"
MANIFEST = INPUTS / "INPUTS_MANIFEST.json"

V3, V4, V5 = REPO / "repurposing_v3", REPO / "repurposing_v4", REPO / "repurposing_v5"
LIB4 = V4 / "shared" / "library_v4"
SAFETY5 = V5 / "shared" / "safety_v5"

# What each upstream resource is, and what the repository records about when it was taken. A field the repository does not record stays empty, and is never guessed.
UPSTREAM = {
    "chembl": {"source": "ChEMBL", "release": "35", "retrieved": "2026-11-28", "record": "repurposing_v4/shared/library_v4/LIBRARY_V4_FROZEN.json"},
    "reactome": {"source": "Reactome", "release": "", "retrieved": "2026-11-28", "record": "repurposing_v4/shared/library_v4/PATHWAY_COMPLEX_V4_FROZEN.json"},
    "reactome_tree": {"source": "Reactome pathway relations", "release": "98", "retrieved": "2026-11-30", "record": "repurposing_v5/shared/pathway_v5/PATHWAY_V5_FROZEN.json"},
    "uniprot": {"source": "UniProt, reviewed human proteins", "release": "", "retrieved": "2026-11-28", "record": "repurposing_v4/shared/library_v4/DRUG_GRAPH_V4_FROZEN.json"},
    "complexportal": {"source": "Complex Portal, human complexes", "release": "", "retrieved": "2026-11-28", "record": "repurposing_v4/shared/library_v4/PATHWAY_COMPLEX_V4_FROZEN.json"},
    "omnipath": {"source": "OmniPath, directed human interactions", "release": "", "retrieved": "2026-11-28", "record": "repurposing_v4/shared/library_v4/DRUG_GRAPH_V4_FROZEN.json"},
    "hgnc": {"source": "HGNC complete set", "release": "", "retrieved": "2026-11-28", "record": "repurposing_v4/shared/library_v4/HGNC_PARALOGS_V4_FROZEN.json"},
    "string": {"source": "STRING", "release": "12.0", "retrieved": "2026-11-28", "record": "repurposing_v4/methods/suppressor_drug_v4/run_summary.json"},
    "enrichr": {"source": "Enrichr, LINCS L1000 consensus signatures and GEO drug perturbations", "release": "", "retrieved": "2026-11-28", "record": "repurposing_v4/methods/paralog_tx_v4/run_summary.json"},
    "humangem": {"source": "Human-GEM, with the CDG patch of version 3", "release": "2.1.1", "retrieved": "", "record": "repurposing_v3/METHODS.md"},
    "safety": {"source": "US DailyMed labels, FDA DILIrank, ChEMBL boxed warnings and NAM upper intake limits", "release": "", "retrieved": "2026-11-30", "record": "repurposing_v5/shared/safety_v5/sources_v5.json"},
    "built_here": {"source": "built by an earlier version of this work from the resources above", "release": "", "retrieved": "", "record": ""},
    "curated_here": {"source": "curated by this work from published literature and trial registries", "release": "", "retrieved": "", "record": ""},
}

# Every file version 7 reads: where it comes from, where it goes, what it is for, and which upstream resource it was built from.
FILES: list[tuple[Path, str, str, str]] = [
    # the two candidate libraries and what makes two entries the same item
    (LIB4 / "L_drug_approved_v4.csv", "library/drug_library.csv", "Track A: the approved human drugs that may be nominated", "built_here"),
    (LIB4 / "L_nutr_clean_v4.csv", "library/nutrient_library.csv", "Track B: the clean supplementable nutrients that may be nominated", "built_here"),
    (LIB4 / "equivalence_v4.csv", "library/equivalence.csv", "which library entries are the same item, so a salt and its base are never counted twice", "built_here"),
    (LIB4 / "mendelian_druggable_universe_v4.txt", "library/mendelian_druggable_universe.txt", "the genes an earlier version scored, one of the sources of the scoring universe", "built_here"),
    (V5 / "shared" / "gene_universe_v5" / "gene_universe_v5.csv", "library/gene_universe.csv", "every human protein-coding gene, which of them are the 198 CDG genes, and the direction of each disease", "built_here"),
    (V3 / "shared" / "library_v2" / "gene_universe.csv", "library/gene_universe_ensembl.csv", "the Ensembl identifier of each gene, which the metabolic model is labelled with", "built_here"),
    # the networks and annotations the methods reason over
    (LIB4 / "signed_adjacency_v4.csv.gz", "networks/signed_adjacency.csv.gz", "which metabolite a gene makes, needs or transports, with the sign of the relation", "built_here"),
    (LIB4 / "chembl_approved_mechanisms.csv.gz", "networks/chembl_mechanisms.csv.gz", "the recorded mechanism of an approved drug on a human target", "chembl"),
    (LIB4 / "chembl_approved_bioactivities.csv.gz", "networks/chembl_bioactivities.csv.gz", "measured binding of an approved drug to a human target", "chembl"),
    (LIB4 / "reactome_uniprot_pathways.csv.gz", "networks/reactome_gene_pathways.csv.gz", "which genes take part in which pathway", "reactome"),
    (LIB4 / "reactome_chebi_pathways.csv.gz", "networks/reactome_metabolite_pathways.csv.gz", "which small molecules take part in which pathway", "reactome"),
    (V5 / "shared" / "pathway_v5" / "reactome_relation_human_v5.csv.gz", "networks/reactome_pathway_tree.csv.gz", "which pathway sits under which, used to keep to the metabolism part of the tree", "reactome_tree"),
    (LIB4 / "uniprot_human_reviewed.csv.gz", "networks/uniprot_human_reviewed.csv.gz", "the reviewed human proteins, their families, their enzyme numbers and the diseases they cause", "uniprot"),
    (LIB4 / "complexportal_human.csv.gz", "networks/complexportal_human.csv.gz", "which proteins sit together in one complex", "complexportal"),
    (LIB4 / "hgnc_gene_groups_v4.csv.gz", "networks/hgnc_gene_groups.csv.gz", "the gene families HGNC names", "hgnc"),
    (LIB4 / "hgnc_paralog_pairs_v4.csv.gz", "networks/hgnc_paralog_pairs.csv.gz", "pairs of genes in one family, the starting point for a backup isoenzyme", "hgnc"),
    (LIB4 / "omnipath_directed_human.csv.gz", "networks/omnipath_directed_human.csv.gz", "signed, directed signalling between human proteins", "omnipath"),
    # the metabolic model
    (V3 / "methods" / "metabolic_v2" / "model" / "Human-GEM_cdgx.xml.gz", "model/human_gem.xml.gz", "the human metabolic model: reactions, the metabolites they use and make, and which genes can run each one", "humangem"),
    # tables an earlier version computed that version 7 reads rather than recomputes
    (V4 / "methods" / "paralog_tx_v4" / "perturbation_approved_sigs_v4.csv.gz", "engine_caches/perturbation_signatures.csv.gz", "which genes a drug raises or lowers in cell lines", "enrichr"),
    (V4 / "methods" / "suppressor_drug_v4" / "string_v12_exp_db_edges_v4.csv.gz", "engine_caches/string_edges.csv.gz", "measured and curated interactions between human proteins", "string"),
    (V4 / "methods" / "suppressor_drug_v4" / "string_v12_degrees_v4.csv.gz", "engine_caches/string_degrees.csv.gz", "how many partners each protein has, so a hub is not mistaken for a specific partner", "string"),
    (V3 / "methods" / "targets_v2" / "results" / "paralog_candidates.csv", "engine_caches/paralog_candidates.csv", "pairs of related genes with their sequence identity and enzyme numbers", "built_here"),
    (V5 / "methods" / "flux_v5" / "flux_accumulation" / "scores_long.csv.gz", "engine_caches/flux_accumulation_scores.csv.gz", "drugs that relieve a metabolite the blocked enzyme lets build up", "built_here"),
    (V5 / "methods" / "flux_v5" / "flux_accumulation" / "scope.json", "engine_caches/flux_accumulation_scope.json", "which genes and items the accumulation scores cover", "built_here"),
    (V5 / "methods" / "flux_v5" / "flux_bypass" / "scores_long.csv.gz", "engine_caches/flux_bypass_scores.csv.gz", "nutrients that feed a route around the blocked step", "built_here"),
    (V5 / "methods" / "flux_v5" / "flux_bypass" / "scope.json", "engine_caches/flux_bypass_scope.json", "which genes and items the bypass scores cover", "built_here"),
    (V5 / "methods" / "cofactors_v5" / "components_long.csv.gz", "engine_caches/cofactor_components.csv.gz", "the parts of each nutrient score: cofactor, reaction product, transported metabolite and the rest", "built_here"),
    (V5 / "methods" / "donor_augmentation_v5" / "donor_pairs_v5.csv", "engine_caches/donor_pairs.csv", "the sugar donor a transferase or a transporter needs, and the nutrient that raises it", "built_here"),
    # the answer keys
    (V4 / "benchmark" / "truth_v4" / "truth_v4_dev.csv", "truth/development.csv", "known treatments of other genetic diseases, used while the methods were built", "curated_here"),
    (V4 / "benchmark" / "truth_v4" / "truth_v4_v3B_regression.csv", "truth/block_b.csv", "a second set of known treatments, opened in version 3", "curated_here"),
    (V4 / "benchmark" / "truth_v4" / "sealed_C" / "truth_v4_sealed_C.csv", "truth/used_blocks/block_c.csv", "a set opened once in version 4; not blind for this version", "curated_here"),
    (V5 / "benchmark" / "truth_v5" / "sealed_D" / "truth_v5_sealed_D.csv", "truth/used_blocks/block_d.csv", "a set built from DDIEM and opened once in version 5; not blind for this version", "curated_here"),
    (V4 / "shared" / "SEALED_C_HASHES.txt", "truth/used_blocks/block_c_hashes.txt", "the hash the block C file had when it was sealed", "curated_here"),
    (V5 / "shared" / "SEALED_D_HASHES.txt", "truth/used_blocks/block_d_hashes.txt", "the hash the block D file had when it was sealed", "curated_here"),
    # the safety tables
    (SAFETY5 / "class_table_v5.csv", "safety/drug_classes.csv", "the drug classes a safety grade may fire on", "safety"),
    (SAFETY5 / "drug_safety_v5.csv.gz", "safety/drug_safety.csv.gz", "boxed warnings, label findings and liver-injury rank for each drug", "safety"),
    (SAFETY5 / "label_quotes_v5.csv.gz", "safety/label_quotes.csv.gz", "the sentence of the label a safety reason is taken from", "safety"),
    (SAFETY5 / "nutrient_hazards_v5.csv", "safety/nutrient_hazards.csv", "the known hazards of a nutrient", "safety"),
    (SAFETY5 / "nutrient_items_v5.csv.gz", "safety/nutrient_items.csv.gz", "which library entries the nutrient limits apply to", "safety"),
    (SAFETY5 / "nutrient_limits_v5.csv", "safety/nutrient_limits.csv", "the upper intake levels", "safety"),
    (SAFETY5 / "organ_flags_v5.csv", "safety/organ_flags.csv", "which organs a disease and a drug each involve, so an overlap can be seen", "safety"),
    (SAFETY5 / "sentences_v5.csv", "safety/sentences.csv", "the plain sentence shown for each safety reason", "safety"),
    (SAFETY5 / "sources_v5.json", "safety/sources.json", "where each safety table was downloaded from, and when", "safety"),
    # the CDG evidence that is shown first on a gene page
    (V5 / "atlas_v5" / "cdg_198_treatment_hypotheses_v5.csv", "cdg_evidence/treatments.csv", "what has been reported for a CDG gene in patients or in the laboratory", "curated_here"),
    (V5 / "atlas_v5" / "cdg_198_tried_or_avoid_v5.csv", "cdg_evidence/tried_or_avoid.csv", "what was tried without benefit, caused harm, or must be avoided", "curated_here"),
    (V5 / "atlas_v5" / "cdg_v5_evidence_sources.csv", "cdg_evidence/sources.csv", "every cited record, with the result of checking that it exists and says what is claimed", "curated_here"),
    (V5 / "atlas_v5" / "cdg_198_per_gene_summary_v5.csv", "cdg_catalog/per_gene_summary.csv", "the disease forms of each CDG gene", "curated_here"),
    (V4 / "methods" / "allele_strata_v4" / "cdg_198_modality_blueprint.csv", "cdg_catalog/modality_blueprint.csv", "for each CDG gene: how many patient variants change one amino acid, what the protein's architecture is, and whether a stabiliser is worth considering", "built_here"),
    # what a page needs
    (V3 / "atlas" / "assets" / "fonts_embed.css", "assets/fonts_embed.css", "the fonts, embedded, so a page needs nothing from outside", "built_here"),
]

ATLAS_JSON = V3 / "atlas" / "data" / "atlas.json"
CATALOG = "cdg_catalog/gene_catalog.csv"
CATALOG_NOTE = (
    "Derived: one row per CDG gene. The name of the disorder, the defect, the pathway, the compartment, the inheritance and what the protein does come from "
    "repurposing_v3/atlas/data/atlas.json; the disease forms from cdg_catalog/per_gene_summary.csv; the direction of the disease and the protein identifier from "
    "library/gene_universe.csv. The whole of atlas.json is 3.5 MB of which version 7 needs seven fields, so it is not copied."
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def release_commit() -> str:
    """The commit the archived files are taken from, so a copy can be checked against git history and not only against the working tree."""
    try:
        done = subprocess.run(["git", "rev-parse", "v6.0^{commit}"], capture_output=True, text=True, cwd=REPO, check=True)
        return done.stdout.strip()
    except (subprocess.CalledProcessError, FileNotFoundError):
        return ""


CATALOG_COLUMNS = ("gene", "disorder", "disease_forms", "defect", "pathway", "compartment", "inheritance", "function", "default_direction", "uniprot_acc")


def build_gene_catalog() -> str:
    """One small table with what a page needs to name a gene and say what it does, instead of the 3.5 MB atlas of version 3."""
    atlas = json.loads(ATLAS_JSON.read_text(encoding="utf-8"))
    described = {g["g"]: g for g in atlas["genes"]}
    forms: dict[str, str] = {}
    with open(V5 / "atlas_v5" / "cdg_198_per_gene_summary_v5.csv", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            forms[row["gene"]] = row.get("disease_forms", "")
    rows = []
    with open(V5 / "shared" / "gene_universe_v5" / "gene_universe_v5.csv", newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            if row.get("in_cdg198") != "yes":
                continue
            gene = row["hgnc_symbol"]
            described_gene = described.get(gene, {})
            rows.append({
                "gene": gene,
                "disorder": described_gene.get("label", ""),
                "disease_forms": forms.get(gene, ""),
                "defect": described_gene.get("defect", ""),
                "pathway": described_gene.get("pathway_full", "") or described_gene.get("pathway", ""),
                "compartment": described_gene.get("compartment", ""),
                "inheritance": described_gene.get("inheritance", ""),
                "function": described_gene.get("function", ""),
                "default_direction": row.get("default_direction", ""),
                "uniprot_acc": row.get("uniprot_acc", ""),
            })
    rows.sort(key=lambda r: r["gene"])
    out = [",".join(CATALOG_COLUMNS)]
    for r in rows:
        out.append(",".join(_csv_field(r[c]) for c in CATALOG_COLUMNS))
    return "\n".join(out) + "\n"


def _csv_field(value: str) -> str:
    return '"' + value.replace('"', '""') + '"' if any(c in value for c in ',"\n') else value


def entries(commit: str) -> list[dict]:
    out = []
    for source, target, role, upstream in FILES:
        if not source.is_file():
            raise SystemExit(f"missing archived file: {source.relative_to(REPO)}")
        digest = sha256_file(source)
        out.append({
            "path": target,
            "kind": "copied",
            "bytes": source.stat().st_size,
            "sha256": digest,
            "role": role,
            "origin": {"path": source.relative_to(REPO).as_posix(), "sha256": digest, "commit": commit},
            "upstream": UPSTREAM[upstream],
        })
    catalog = build_gene_catalog().encode("utf-8")
    out.append({
        "path": CATALOG,
        "kind": "derived",
        "bytes": len(catalog),
        "sha256": hashlib.sha256(catalog).hexdigest(),
        "role": "one row per CDG gene: its disorder, its disease forms and the direction of the disease",
        "origin": {"path": "", "sha256": "", "commit": commit},
        "derivation": CATALOG_NOTE,
        "upstream": UPSTREAM["curated_here"],
    })
    return sorted(out, key=lambda e: e["path"])


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="write nothing; report what differs and exit 1")
    args = ap.parse_args(argv)

    absent = [source for source, _target, _role, _upstream in FILES if not source.is_file()] + ([] if ATLAS_JSON.is_file() else [ATLAS_JSON])
    if absent:
        print(f"{len(absent)} of the archived files this script reads are not in the working tree, for example {absent[0].relative_to(REPO)}.", file=sys.stderr)
        print("Versions 3 to 6 were removed on 10 Dec 2026 and are kept in the history of the repository; ARCHIVES.md says how to open them at commit 05c2acf.", file=sys.stderr)
        return 2

    commit = release_commit()
    listed = entries(commit)
    problems: list[str] = []

    if args.check:
        for entry in listed:
            copy = INPUTS / entry["path"]
            if not copy.is_file():
                problems.append(f"missing copy: inputs/{entry['path']}")
            elif sha256_file(copy) != entry["sha256"]:
                problems.append(f"differs from the file it came from: inputs/{entry['path']}")
        if MANIFEST.is_file():
            recorded = json.loads(MANIFEST.read_text(encoding="utf-8"))["files"]
            if [e["path"] for e in recorded] != [e["path"] for e in listed]:
                problems.append("inputs/INPUTS_MANIFEST.json lists a different set of files")
        else:
            problems.append("inputs/INPUTS_MANIFEST.json is missing")
        for line in problems:
            print(line)
        print("every copied input is the file it came from" if not problems else "run: python3 -I scripts/vendor_v7_inputs.py")
        return 1 if problems else 0

    for source, target, _role, _upstream in FILES:
        copy = INPUTS / target
        copy.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, copy)
    catalog = INPUTS / CATALOG
    catalog.parent.mkdir(parents=True, exist_ok=True)
    catalog.write_text(build_gene_catalog(), encoding="utf-8")

    total = sum(e["bytes"] for e in listed)
    MANIFEST.write_text(json.dumps({
        "note": (
            "Every file version 7 reads. A copied file is byte for byte the file named by its origin; a derived file is made here, and its derivation says how. "
            "Version 7 reads nothing outside its own folder, so this manifest is where a reader finds out what each input is and where it came from."
        ),
        "taken_from_commit": commit,
        "files": listed,
    }, indent=2, sort_keys=True, ensure_ascii=True) + "\n", encoding="utf-8")
    print(f"{len(listed)} inputs in repurposing_v7/inputs/ ({total:,} bytes), largest {max(e['bytes'] for e in listed):,}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
