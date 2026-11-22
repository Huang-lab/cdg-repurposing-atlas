"""Load the shared (read-only) inputs. Only the copies under repurposing/shared are ever read."""
from __future__ import annotations

import csv

from common import SHARED


def read_csv(name: str) -> list[dict]:
    with open(SHARED / name, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def load_rows() -> list[dict]:
    """The 209 gene-mechanism rows of the rescue map, enriched with Ensembl/HGNC IDs from the universe."""
    rows = read_csv("cdg_gene_rescue_map.csv")
    uni = {r["gene"]: r for r in read_csv("cdg_gene_universe_v2.csv")}
    for i, r in enumerate(rows):
        r["row_id"] = f"{r['gene']}|{r['mechanism_label']}"
        r["row_index"] = i
        u = uni[r["gene"]]
        r["ensembl_gene_id"] = u["ensembl_gene_id"]
        r["hgnc_id"] = u["hgnc_id"]
        r["gene_name"] = u["gene_name"]
        r["gene_groups"] = u["gene_groups"]
    return rows


def gene_table(rows: list[dict]) -> dict[str, dict]:
    """One record per gene (198)."""
    out: dict[str, dict] = {}
    for r in rows:
        g = out.setdefault(
            r["gene"],
            {
                "gene": r["gene"],
                "uniprot": r["uniprot_accession"],
                "ensembl": r["ensembl_gene_id"],
                "hgnc": r["hgnc_id"],
                "gene_name": r["gene_name"],
                "row_ids": [],
            },
        )
        g["row_ids"].append(r["row_id"])
    return out
