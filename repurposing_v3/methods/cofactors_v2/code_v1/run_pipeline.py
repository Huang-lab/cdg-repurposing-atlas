"""Run the sweep end to end up to results/hits.csv (the benchmark is a separate stage).

Usage:  .venv/bin/python -I code/run_pipeline.py
Reads only data/ and ../shared/cdg_gene_rescue_map.csv (eight columns); never the truth set.
"""

from __future__ import annotations

import json
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import extract  # noqa: E402
import rules  # noqa: E402
from chebi import Chebi  # noqa: E402
from common import DATA, RESULTS, ROOT, read_gene_map, sha256_file, utc_now, write_csv  # noqa: E402
from resolver import ChemResolver  # noqa: E402

import build  # noqa: E402


def frozen_status() -> dict:
    """Compare the pinned files with results/protocol_frozen.sha256."""
    status = {}
    path = RESULTS / "protocol_frozen.sha256"
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        h, name = line.split(None, 1)
        name = name.strip()
        status[name] = sha256_file(ROOT / name) == h
    return status


def versions() -> dict:
    meta = json.loads((DATA / "uniprot" / "fetch_meta.json").read_text(encoding="utf-8"))
    b = meta["batches"][0]
    chebi_ver = ""
    import gzip

    with gzip.open(DATA / "chebi" / "chebi_lite.obo.gz", "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("data-version:"):
                chebi_ver = line.split(":", 1)[1].strip()
                break
    ctd_date = ""
    with gzip.open(DATA / "ctd" / "CTD_chem_gene_ixns.tsv.gz", "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("# Report created"):
                ctd_date = line.split(":", 1)[1].strip()
                break
    return {
        "uniprot_release": b["uniprot_release"],
        "uniprot_release_date": b["uniprot_release_date"],
        "uniprot_retrieved_utc": b["fetched_utc"],
        "chebi_data_version": chebi_ver,
        "ctd_report_created": ctd_date,
    }


def main() -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    ver = versions()
    source_note = f"UniProt {ver['uniprot_release']} (retrieved {ver['uniprot_retrieved_utc'][:10]}); ChEBI {ver['chebi_data_version']}; CTD report {ver['ctd_report_created'][:10]}"
    entries = json.loads((DATA / "uniprot" / "uniprot_entries.json").read_text(encoding="utf-8"))["entries"]
    chebi = Chebi(DATA / "chebi" / "chebi_lite.obo.gz")
    resolver = ChemResolver(chebi)
    gene_rows = read_gene_map()

    records, info, review = extract.uniprot_records(entries, resolver, chebi)
    ctd_rows, ctd_counters = extract.ctd_records(info)
    records += extract.ctd_to_records(ctd_rows, resolver)

    cands = build.group_candidates(records, resolver)

    # ---- long evidence table
    long_rows = []
    acc_to_gene = {}
    for r in gene_rows:
        acc_to_gene.setdefault(r["uniprot_accession"], r["gene"])
    for r in records:
        long_rows.append(
            {
                "gene": acc_to_gene[r["accession"]],
                "uniprot_accession": r["accession"],
                "kind": r["kind"],
                "chebi": r["chebi"] or "",
                "chemical_name": r["chemical_name"],
                "family": r["family"] or "",
                "class": r["klass"] or "",
                "subclass": r["subclass"] or "",
                "role": r["role"],
                "strength": r["strength"],
                "eco_codes": ";".join(r["eco"]),
                "pubmed_ids": ";".join(r["pubmed"][:12]),
                "orientation": r["orientation"] or "",
                "exclusive": "yes" if r["exclusive"] else "no",
                "text": (r["text"] or "")[:400],
                "source_detail": r["source_detail"],
            }
        )
    long_rows.sort(key=lambda d: (d["gene"], d["kind"], d["chemical_name"], d["text"]))
    long_cols = list(long_rows[0].keys())
    write_csv(RESULTS / "evidence_long.csv", long_rows, long_cols)

    # ---- gene-cofactor table
    table = build.table_rows(cands, gene_rows, resolver, source_note=source_note)
    write_csv(RESULTS / "gene_cofactor_table.csv", table, build.TABLE_COLUMNS)

    # ---- hits
    hits: list[dict] = []
    dir_map = []
    for row in gene_rows:
        acc = row["uniprot_accession"]
        cls, quals = rules.row_direction_class(row["desired_therapeutic_direction"])
        dir_map.append(
            {
                "gene": row["gene"],
                "mechanism_label": row["mechanism_label"],
                "row_class": cls,
                "qualifiers": ";".join(quals),
                "membrane_class": rules.membrane_class(row["compartment"]),
                "transporter": "yes" if info[acc]["transporter"] else "no",
                "desired_therapeutic_direction": row["desired_therapeutic_direction"]
                .replace(chr(0x2013), "-")
                .replace(chr(0x2014), "-"),
            }
        )
        hits += build.hits_for_row(row, cands.get(acc, {}), resolver, source_note)
    write_csv(RESULTS / "hits.csv", hits, build.HIT_COLUMNS)
    write_csv(RESULTS / "direction_mapping.csv", dir_map, list(dir_map[0].keys()))

    # ---- review tables
    write_csv(
        RESULTS / "activity_regulation_review.csv",
        [{**r, "gene": acc_to_gene[r["accession"]]} for r in review],
        ["gene", "accession", "sentence", "polarity", "phrase", "resolution", "eco"],
    )
    ctd_out = [
        {
            "gene": acc_to_gene[c["accession"]],
            "uniprot_accession": c["accession"],
            "family": c["family"],
            "sign": c["sign"],
            "object": c["object"],
            "n_pubmed": len(c["pmids"]),
            "pubmed_ids": ";".join(c["pmids"][:10]),
            "ctd_chemical_names": "; ".join(c["chem_names"]),
            "example": c["examples"][0],
        }
        for c in ctd_rows
    ]
    write_csv(
        RESULTS / "ctd_nutrient_interactions.csv",
        ctd_out,
        [
            "gene",
            "uniprot_accession",
            "family",
            "sign",
            "object",
            "n_pubmed",
            "pubmed_ids",
            "ctd_chemical_names",
            "example",
        ],
    )

    # ---- per-gene summary of what the sweep can see
    gsum = []
    seen = set()
    for row in gene_rows:
        acc = row["uniprot_accession"]
        if acc in seen:
            continue
        seen.add(acc)
        cs = cands.get(acc, {})
        elig = [c for c in cs.values() if not build.exclusion_reason(c)]
        gsum.append(
            {
                "gene": row["gene"],
                "uniprot_accession": acc,
                "transporter": "yes" if info[acc]["transporter"] else "no",
                "transport_keywords_no_reaction": ";".join(info[acc]["transport_keywords"])
                if not info[acc]["transporter"]
                else "",
                "n_candidates": len(cs),
                "n_eligible": len(elig),
                "best_tier": min([c["tier"] for c in elig], default=""),
                "eligible_families": ";".join(sorted((c["family"] or c["label"]) for c in elig)),
                "has_cofactor_comment": "yes" if any(rules.KIND_COFACTOR in c["kinds"] for c in cs.values()) else "no",
                "has_activity_regulation": "yes"
                if any(
                    {rules.KIND_ACTIVATOR, rules.KIND_INHIBITOR, rules.KIND_REGULATOR} & set(c["kinds"])
                    for c in cs.values()
                )
                else "no",
                "n_pdb_entries": len(info[acc]["pdb"]),
            }
        )
    write_csv(RESULTS / "gene_summary.csv", gsum, list(gsum[0].keys()))

    # ---- run summary
    by_dir = Counter(h["direction_compatible"] for h in hits)
    by_mech = Counter(h["mechanism_class"] for h in hits)
    yes_rows = {(h["gene"], h["mechanism_label"]) for h in hits if h["direction_compatible"] == "yes"}
    yes_genes = {g for g, _ in yes_rows}
    tier_of = {}
    for acc, cs in cands.items():
        for key, c in cs.items():
            tier_of[(acc_to_gene[acc], key)] = c["tier"]
    summary = {
        "run_utc": utc_now(),
        "versions": ver,
        "frozen_files_match": frozen_status(),
        "n_rows": len(gene_rows),
        "n_genes": len(seen),
        "n_records": len(records),
        "records_by_kind": dict(Counter(r["kind"] for r in records)),
        "n_candidates": sum(len(v) for v in cands.values()),
        "n_hits": len(hits),
        "hits_by_direction": dict(by_dir),
        "hits_by_mechanism": dict(by_mech),
        "genes_with_any_hit": len({h["gene"] for h in hits}),
        "genes_with_yes_hit": len(yes_genes),
        "n_transporter_genes": sum(1 for g in gsum if g["transporter"] == "yes"),
        "ctd_counters": ctd_counters,
        "ctd_gene_family_pairs": len(ctd_out),
        "activity_review_sentences": len({(r["accession"], r["sentence"]) for r in review}),
    }
    (RESULTS / "run_summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True), encoding="utf-8")
    print(json.dumps(summary, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
