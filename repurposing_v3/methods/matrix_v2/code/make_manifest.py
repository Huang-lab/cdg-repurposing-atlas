"""Data manifest of the MATRIX arm: downloads (URL, retrieval time, size, sha256), the MATRIX score shards and lists of the first program (read only), shared inputs.

Output: data_manifest.tsv. The ten score shards are re-hashed here and compared with the sha256 published by the Hugging Face Hub
(kg_controls/data/matrix_cards/expected_sha256.txt, checked by the first program after the download).
Run: python -I code/make_manifest.py
"""
from __future__ import annotations

import csv
import hashlib
import os
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
REPO = pathlib.Path(os.environ.get("REPURPOSING_ROOT", str(ROOT.parent.parent)))
KG = REPO / "kg_controls" / "data"
SHARED = REPO / "shared"


def sha256(p: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    rows = []
    for r in csv.DictReader(open(ROOT / "data" / "MANIFEST.tsv", newline="", encoding="utf-8"), delimiter="\t"):
        p = ROOT / "data" / r["folder"] / r["file"]
        rows.append({"kind": "download", "path": str(p.relative_to(ROOT)), "source": r["url"], "retrieved_utc": r["retrieved_utc"],
                     "last_modified_header": r["last_modified_header"], "bytes": p.stat().st_size, "sha256": sha256(p),
                     "check": "equals the sha256 recorded at download" if sha256(p) == r["sha256"] else "MISMATCH with the download record", "note": r["reason"]})
    expected = {l.split()[1]: l.split()[0] for l in (KG / "matrix_cards" / "expected_sha256.txt").read_text().splitlines() if l.strip()}
    for p in sorted((KG / "matrix_scores").glob("*.parquet")):
        d = sha256(p)
        rows.append({"kind": "matrix_scores_shard", "path": str(p.relative_to(REPO)), "source": "https://huggingface.co/datasets/everycure/matrix-scores (commit 4a53314d0d354844464abd98409a406c42930691)",
                     "retrieved_utc": "2026-11-19 (first program, kg_controls)", "last_modified_header": "", "bytes": p.stat().st_size, "sha256": d,
                     "check": "equals the Hub sha256" if expected.get(p.name) == d else "MISMATCH with the Hub sha256", "note": "read only, first-program copy"})
    for rel, note in (("matrix_lists/drug_list.parquet", "everycure/drug-list commit dc75f85084baf6f014bb8242cacf14e2b301715d"),
                      ("matrix_lists/disease_list.parquet", "everycure/disease-list commit c302a048c4018c94c855635a14849ca4a848e95f"),
                      ("matrix_lists/indications_list.parquet", "everycure/indications-list commit ac939696773dfcf2d3dd9801981bff2ca3fc8fcd (not used for scoring)"),
                      ("derived/disease_rowcounts.parquet", "row counts per disease derived from the shards by the first program (code/07a_build_indexes.py)"),
                      ("derived/drug_stats.parquet", "per-drug counts derived from the shards by the first program (code/07a_build_indexes.py)")):
        p = KG / rel
        rows.append({"kind": "matrix_list_or_derived", "path": str(p.relative_to(REPO)), "source": note, "retrieved_utc": "2026-11-19 (first program, kg_controls)",
                     "last_modified_header": "", "bytes": p.stat().st_size, "sha256": sha256(p), "check": "", "note": "read only, first-program copy"})
    for rel in ("library_v2/gene_universe.csv", "library_v2/L_drug.csv", "library_v2/L_nutr.csv", "library_v2/LIBRARY_FROZEN.json"):
        p = SHARED / rel
        rows.append({"kind": "shared_input", "path": str(p.relative_to(REPO)), "source": "shared (coordinator)", "retrieved_utc": "", "last_modified_header": "",
                     "bytes": p.stat().st_size, "sha256": sha256(p), "check": "", "note": ""})
    cols = list(rows[0].keys())
    with open(ROOT / "data_manifest.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    bad = [r["path"] for r in rows if r["check"].startswith("MISMATCH")]
    print(f"manifest rows: {len(rows)}; mismatches: {bad or 'none'}")
    if bad:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
