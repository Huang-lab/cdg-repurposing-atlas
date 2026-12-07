#!/usr/bin/env python3
"""Build mendelian_druggable_universe_v6.txt without reading any sealed/used evaluation block.

Unites:
  - repurposing_v4/shared/library_v4/mendelian_druggable_universe_v4.txt
  - all 198 CDG genes in gene_universe_v5.csv (including mixed-case C18orf32)
  - all reviewed human UniProt disease genes (has_uniprot_disease == 'yes', including SMN1)
  - all genes in v3 universe or ChEMBL approved target mechanisms
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "repurposing_v6" / "shared"))

import io_v6  # noqa: E402
import paths_v6  # noqa: E402


def build() -> list[str]:
    u4_p = paths_v6.LIBRARY_V4 / "mendelian_druggable_universe_v4.txt"
    u4 = {ln.strip() for ln in u4_p.read_text(encoding="utf-8").splitlines() if ln.strip()}

    df_gu = pd.read_csv(paths_v6.GENE_UNIVERSE_V5, dtype=str, keep_default_na=False)
    valid_gu = set(df_gu["hgnc_symbol"])

    gu_sel = set(
        df_gu[
            (df_gu["in_cdg198"] == "yes")
            | (df_gu["in_v3_universe"] == "yes")
            | (df_gu["in_chembl_mech"] == "yes")
        ]["hgnc_symbol"]
    )

    df_up = pd.read_csv(paths_v6.LIBRARY_V4 / "uniprot_human_reviewed.csv.gz", dtype=str, keep_default_na=False)
    up_dis: set[str] = set()
    for r in df_up.itertuples(index=False):
        if r.has_uniprot_disease == "yes" and r.gene_primary:
            for tok in r.gene_primary.split(";"):
                s = tok.strip()
                if s in valid_gu:
                    up_dis.add(s)

    genes = sorted((u4 | gu_sel | up_dis) & valid_gu | u4)
    out = paths_v6.SHARED / "mendelian_druggable_universe_v6.txt"
    io_v6.write_lines(out, genes)
    return genes


if __name__ == "__main__":
    g = build()
    print(f"wrote {len(g)} genes to repurposing_v6/shared/mendelian_druggable_universe_v6.txt")
