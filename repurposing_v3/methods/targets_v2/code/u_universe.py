"""Universe inputs for the direction-aware target matcher (baselines_v2).

Generic adaptation, no treatment label involved:
  - the gene table comes from shared/library_v2/gene_universe.csv (3,395 genes) instead of the 198-gene rescue map;
  - the direction class of a gene comes from the universe column default_direction:
        LoF -> RESTORE_OR_ACTIVATE, GoF -> REDUCE_OR_INHIBIT, mixed or unresolved -> UNRESOLVED_OR_BLOCKED
    (the same three classes and the same direction logic as the frozen vocabulary; "mixed" means that disease variants of both
     kinds exist, which is the frozen class "variant-level direction unresolved");
  - for the 198 CDG genes the frozen rescue-map rows (209 rows, frozen vocabulary) are available as a second row set, which is
    used only to regenerate results/hits.csv for the CDG genes in the first-program schema and as a regression test.
"""
from __future__ import annotations

import csv

import u_boot  # noqa: F401
import protocol as P
import vocab
from u_boot import SHARED_REAL

UNIVERSE_CSV = SHARED_REAL / "library_v2" / "gene_universe.csv"

DEFAULT_DIRECTION_TO_CLASS = {
    "LoF": (P.RESTORE, "loss_of_function_default"),
    "GoF": (P.REDUCE, "gain_of_function_excess_activity"),
    "mixed": (P.UNRESOLVED, "variant_level_direction_unresolved"),
    "unresolved": (P.UNRESOLVED, "no_direction_assigned"),
}


def load_universe() -> list[dict]:
    with open(UNIVERSE_CSV, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def gene_table(universe: list[dict], row_ids_by_gene: dict[str, list[str]]) -> dict[str, dict]:
    """Same record layout as the frozen inputs.gene_table (gene, uniprot, ensembl, hgnc, gene_name, row_ids)."""
    out = {}
    for u in universe:
        g = u["hgnc_symbol"]
        out[g] = {"gene": g, "uniprot": u["uniprot_acc"], "ensembl": u["ensembl_gene_id"], "hgnc": u["hgnc_id"],
                  "gene_name": g, "row_ids": row_ids_by_gene.get(g, [f"{g}|universe_default"]),
                  "default_direction": u["default_direction"], "in_cdg198": u["in_cdg198"] == "yes"}
    return out


def default_rows(universe: list[dict]) -> tuple[list[dict], dict[str, dict]]:
    """One row per universe gene; returns (rows, mapping) in the layout that frozen match.build_hits expects."""
    rows, mapping = [], {}
    for i, u in enumerate(universe):
        g = u["hgnc_symbol"]
        rid = f"{g}|universe_default"
        cls, qual = DEFAULT_DIRECTION_TO_CLASS[u["default_direction"]]
        rows.append({"gene": g, "mechanism_label": f"{g} (universe default direction {u['default_direction']})", "row_id": rid,
                     "row_index": i, "residual_function_caveat": ""})
        mapping[rid] = {"row_id": rid, "gene": g, "direction_class": cls, "direction_qualifier": qual,
                        "direction_rule_id": "U1", "mapping_rationale": f"universe default_direction={u['default_direction']}"}
    return rows, mapping


def cdg_rescue_rows() -> tuple[list[dict], dict[str, dict]]:
    """The 209 frozen first-program rows with the frozen vocabulary mapping (used for the CDG hits file and the regression test)."""
    import inputs
    rows = inputs.load_rows()
    mapping = {m["row_id"]: m for m in vocab.build_mapping()}
    return rows, mapping
