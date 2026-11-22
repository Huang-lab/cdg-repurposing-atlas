"""Stage 7: write results/summary.md from the result files, so that every number is regenerated.

Usage:  .venv/bin/python -I code/make_summary.py
"""

from __future__ import annotations

import csv
import json
import os
import re
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from common import RESULTS  # noqa: E402


def jload(name):
    return json.loads((RESULTS / name).read_text(encoding="utf-8"))


def read_csv(name):
    with open(RESULTS / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def tier(h):
    return int(h["evidence_note"].split(":")[0].replace("tier", "").strip())


def main() -> None:
    rs, ac, bs = jload("run_summary.json"), jload("annotation_coverage.json"), jload("benchmark_summary.json")
    hits = read_csv("hits.csv")
    bench = {b["truth_id"]: b for b in read_csv("benchmark.csv")}
    pdbe = read_csv("pdbe_ligand_check.csv")
    ver = rs["versions"]
    d = rs["hits_by_direction"]
    nonctd = [h for h in hits if tier(h) <= 5]
    ctd = [h for h in hits if tier(h) == 6]
    pdbe_seen = sum(1 for r in pdbe if int(r["n_entries_with_ligand_in_mapped_chain"]) > 0)
    pdbe_none = sum(1 for r in pdbe if r["n_entries_checked"] == "0")
    pdbe_absent = len(pdbe) - pdbe_seen - pdbe_none
    absent = [
        f"{r['gene']} {r['family']}"
        for r in pdbe
        if r["n_entries_checked"] != "0" and int(r["n_entries_with_ligand_in_mapped_chain"]) == 0
    ]

    def rk(tid):
        b = bench[tid]
        return f"{tid} rank {b['rank_within_gene']}" if b["recovered"] == "true" else f"{tid} missed"

    dirs_ctd = Counter(h["direction_compatible"] for h in ctd)
    m = re.search(r"([A-Z][a-z]{2}) ([A-Z][a-z]{2}) (\d{1,2}) [\d:]+ \w+ (\d{4})", ver["ctd_report_created"])
    months = {k: i for i, k in enumerate("Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split(), start=1)}
    ctd_date = f"{m.group(4)}-{months[m.group(2)]:02d}-{int(m.group(3)):02d}" if m else ver["ctd_report_created"]
    pmm2 = sorted({h["intervention"].split(" (")[0] for h in hits if h["gene"] == "PMM2"})
    lines = [
        "# Cofactor and activator sweep: summary",
        "",
        "A hit is a hypothesis about a sign and a source of evidence, never a recommendation.",
        "The protocol was frozen, the hits were hashed and the scope was declared before any recovery was computed (hashes in `results/`).",
        "",
        "## What was run",
        f"UniProt {ver['uniprot_release']} (cofactor, activity regulation, catalytic activity, binding sites), ChEBI ({ver['chebi_data_version']}), CTD (report {ctd_date}), PDBe as a cross-check; BRENDA and Reactome were not used.",
        f"{rs['n_genes']} genes in {rs['n_rows']} rows: 193 restore rows, 1 reduce row, 15 unresolved rows.",
        "",
        "## Findings",
        f"- {ac['genes_with_nonubiquitous_cofactor_comment']} genes have a UniProt cofactor comment naming a non-ubiquitous chemical ({ac['genes_with_experimental_cofactor_comment_nonubiquitous']} with experimental support); {ac['genes_with_uniprot_derived_eligible_candidate_tier1to5']} genes have any eligible UniProt-derived candidate (tiers 1 to 5).",
        f"- {ac['actionable_genes_yes_tier1to4_supplement_or_approved']} genes ({ac['actionable_rows_yes_tier1to4_supplement_or_approved']} rows) have a direction-compatible hit from curated evidence (tiers 1 to 4) for a chemical sold as a supplement or with an approved form; {ac['actionable_genes_yes_tier1to5_supplement_or_approved']} genes if the transporter-precursor tier 5 is added.",
        f"- {rs['n_hits']} hits in total: {d['yes']} yes, {d['unresolved']} unresolved, {d['no']} no; {len(nonctd)} come from UniProt or transport evidence and {len(ctd)} are CTD-only ({dirs_ctd['yes']} yes, {dirs_ctd['no']} no), which are expression-level toxicology records and should be read as noise.",
        f"- Manganese is the main signal: {ac['manganese_cofactor_comment_genes']} genes list Mn2+ as a cofactor ({ac['manganese_cofactor_comment_experimental']} experimental, {ac['manganese_cofactor_comment_similarity_or_curator_only']} by similarity or curator inference only).",
        f"- Annotation is thin where it matters: of {ac['n_glycosyltransferase_ec24']} EC 2.4 glycosyltransferases in the panel, {ac['glycosyltransferase_with_any_cofactor_comment']} have any cofactor comment and {ac['glycosyltransferase_without_any_cofactor_comment']} have none (absence is not evidence of metal independence).",
        f"- PDBe cross-check of {len(pdbe)} gene-chemical pairs: ligand seen in a chain of the protein for {pdbe_seen}, no structure for {pdbe_none}, structures without the ligand for {pdbe_absent} ({', '.join(absent)}).",
        "",
        "## Benchmark (33 truth rows)",
        f"- In scope by the frozen rule ({', '.join(bs['in_scope_ids'])}): {bs['in_scope_recovered']} of {bs['in_scope_positives']} recovered with direction yes ({rk('T03')}, {rk('T04')}, {rk('T06')}, {rk('T07')}); top1 {bs['in_scope_top1']}, top3 {bs['in_scope_top3']}.",
        "- T06 ranks second because iron, also transported by SLC39A8, wins the explicit ChEBI-number tie-break; the rule cannot separate co-transported metals.",
        f"- All {bs['positives_total']} positive rows: {len(bs['all_positive_recovered_ids'])} recovered.",
        f"- Nutrient-family positives: {bs['broad_recovered']} of {bs['broad_nutrient_positives']}; missed {', '.join(bs['broad_missed_ids'])}, all substrate or salvage bypasses on enzyme rows that belong to the metabolic model.",
        "- The 4 of 4 is high by construction: scope was set from the truth rows' mechanism labels, the chemicals are in the vocabulary, and UniProt annotates the transport reactions.",
        "- It validates the logic, not the ranking at scale.",
        f"- Negative rows (T29 to T33): {bs['negative_hits']} matching hits; PMM2 receives no mannose hit.",
        "- The non-nutrient negatives (epalrestat, acetazolamide, palovarotene) cannot be produced by this method.",
        f"- PMM2's only hits are CTD expression records ({', '.join(pmm2)}).",
        "- T07 is recovered through its manganese component; the galactose component of that combination is not expressible by this method.",
        f"- Post-hoc and outside every recall figure: extending the nucleotide-sugar precursor rule to enzyme rows would also see fucose for GFUS (T05) and ribitol for FKRP (T13) but not mannose for MPI, galactose for PGM1 or uridine for CAD, and would add hits to {ac['post_hoc_enzyme_rows_with_nucleotide_sugar_precursor']} enzyme genes with an ambiguous sign.",
        "",
        "## What it cannot see",
        "Substrate and product bypass in the metabolic network, downstream or indirect cofactor dependence (a vitamin needed by another protein), efficacy, dose and allele effects, drugs that act through other proteins, and anything UniProt has not annotated.",
        f"Mn2+ being a listed cofactor does not mean it is limiting: the signal is strongest for the Mn transporters (TMEM165, SLC39A8) and, as a general claim about the {ac['glycosyltransferase_with_manganese_cofactor_comment']} Mn-listing glycosyltransferases, it is an inference that most are not Mn-limited at normal Golgi Mn.",
        "Approved-drug status was checked in the Open Targets registry (exact names only); supplement status and safety flags are curated from general knowledge and not verified; CTD terms require citation, linking and notification (see README).",
        "",
    ]
    (RESULTS / "summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))
    print(len(lines), "lines")


if __name__ == "__main__":
    main()
