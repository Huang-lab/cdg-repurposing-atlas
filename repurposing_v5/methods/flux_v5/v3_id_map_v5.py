#!/usr/bin/env python3
"""Projection of version 3 item identifiers onto version 4 identifiers, shared by the flux and the cofactor mappers of version 5.

The version 3 files name an item by its version 3 library identifier (`N:nnn` for a nutrient, `D:nnn` for a drug).
`repurposing_v4/shared/library_v4/L_therapeutics_v4.csv` carries that identifier in its column `v3_ids`, next to the version 4 identifier `T4:nnnnn`.
This is the projection of `repurposing_v4/methods/nutrients_v4/map_v3_nutrients_to_v4.py`, kept in one place and with its drops counted:

- A version 3 identifier that is not in `v3_ids` of any row has no version 4 identifier: its rows are dropped (`v3_id_has_no_v4_id`).
- A version 3 identifier whose version 4 identifiers are all outside the library of the engine is dropped (`v4_id_not_in_target_library`), for example an
  endogenous conjugate that the nutrient library of version 4 pruned, or a drug that is not in the approved-drug library.
- A version 3 identifier with several version 4 identifiers in the library gives one row per identifier (the row is replicated); none occurs today.
- Nothing is fixed by hand, and the equivalence groups of `equivalence_v4.csv` are used only to report, never to merge rows.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
import io_v5  # noqa: E402
import paths_v5  # noqa: E402

THERAPEUTICS = paths_v5.LIBRARY_V4 / "L_therapeutics_v4.csv"
LIBRARY_FILES = {"L_nutr_clean_v4": paths_v5.LIBRARY_V4 / "L_nutr_clean_v4.csv", "L_drug_approved_v4": paths_v5.LIBRARY_V4 / "L_drug_approved_v4.csv"}
EQUIVALENCE = paths_v5.LIBRARY_V4 / "equivalence_v4.csv"
NO_V4_ID = "v3_id_has_no_v4_id"
NOT_IN_LIBRARY = "v4_id_not_in_target_library"
DROP_REASONS = (NO_V4_ID, NOT_IN_LIBRARY)


def read_table(path: Path) -> pd.DataFrame:
    """A table with every cell as text and no cell turned into a missing value."""
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def relative(path: Path) -> str:
    return Path(path).resolve().relative_to(paths_v5.REPO).as_posix()


def describe_source(path: Path, frame: pd.DataFrame, gene_column: str = "gene", item_column: str = "intervention_id") -> dict:
    return {"path": relative(path), "sha256": io_v5.sha256_file(path), "rows": int(len(frame)), "genes": int(frame[gene_column].nunique()), "items": int(frame[item_column].nunique())}


def natural_key(item_id: str) -> tuple[str, int, str]:
    """`N:12` sorts before `N:103`."""
    prefix, _, number = item_id.partition(":")
    return (prefix, int(number) if number.isdigit() else -1, item_id)


def v3_to_v4_map() -> dict[str, list[str]]:
    """Version 3 identifier -> version 4 identifiers, from the column `v3_ids` of `L_therapeutics_v4.csv` (several identifiers in a cell are separated by ';')."""
    table = read_table(THERAPEUTICS)
    mapping: dict[str, list[str]] = {}
    for therapeutic_id, v3_ids in zip(table["therapeutic_id"], table["v3_ids"], strict=True):
        for v3_id in v3_ids.split(";"):
            if v3_id.strip():
                mapping.setdefault(v3_id.strip(), []).append(therapeutic_id)
    return mapping


def library_table(name: str) -> pd.DataFrame:
    return read_table(LIBRARY_FILES[name])


def project(frame: pd.DataFrame, library_ids: set[str], mapping: dict[str, list[str]], id_column: str = "intervention_id") -> tuple[pd.DataFrame, dict]:
    """Replace the version 3 identifier of every row by its version 4 identifier(s) in the library, and count what is dropped.

    The returned table has the columns of `frame`, with `id_column` holding the version 4 identifier, and the extra column `v3_intervention_id`.
    """
    plan: dict[str, tuple[str, list[str]]] = {}
    for v3_id in frame[id_column].drop_duplicates():
        targets = mapping.get(v3_id, [])
        if not targets:
            plan[v3_id] = (NO_V4_ID, [])
            continue
        kept = [t for t in targets if t in library_ids]
        plan[v3_id] = ("", kept) if kept else (NOT_IN_LIBRARY, [])
    reason = frame[id_column].map(lambda v3_id: plan[v3_id][0])
    kept_rows = frame[reason == ""].copy()
    kept_rows["v3_intervention_id"] = kept_rows[id_column]
    kept_rows[id_column] = kept_rows[id_column].map(lambda v3_id: plan[v3_id][1])
    projected = kept_rows.explode(id_column, ignore_index=True)
    report = {
        "rows_in": int(len(frame)),
        "items_in": len(plan),
        "rows_dropped_by_reason": {r: int((reason == r).sum()) for r in DROP_REASONS},
        "items_dropped_by_reason": {r: sum(1 for status, _ in plan.values() if status == r) for r in DROP_REASONS},
        "dropped_v3_ids": {r: sorted((v for v, (status, _) in plan.items() if status == r), key=natural_key) for r in DROP_REASONS},
        "source_rows_replicated_to_several_v4_ids": int(sum(len(plan[v3_id][1]) > 1 for v3_id in frame[id_column])),
        "rows_after_projection": int(len(projected)),
    }
    return projected, report


def equivalence_report(pairs: pd.DataFrame) -> dict:
    """Reporting only: how many output pairs sit in an equivalence group of `equivalence_v4.csv`; the groups never merge rows."""
    groups = read_table(EQUIVALENCE)[["therapeutic_id", "group_id"]]
    joined = pairs[["gene", "intervention_id"]].merge(groups, left_on="intervention_id", right_on="therapeutic_id")
    sizes = joined.groupby(["gene", "group_id"]).size()
    return {
        "rows_in_an_equivalence_group": int(len(joined)),
        "items_in_an_equivalence_group": int(joined["intervention_id"].nunique()),
        "equivalence_groups_touched": int(joined["group_id"].nunique()),
        "gene_group_pairs_with_several_rows": int((sizes > 1).sum()),
        "rows_in_those_pairs": int(sizes[sizes > 1].sum()),
    }


def write_scope_files(out_dir: Path, source_dir: Path, library_name: str, notes: str) -> list[str]:
    """`universe_genes.txt` (the genes of the version 3 file, sorted) and `scope.json` (the format of `repurposing_v4/methods/metabolic_drug_v4/scope.json`).

    `unlisted_score` and `mechanism_classes` are those of the version 3 scope; where version 3 gives no `unlisted_score` it is null: an unlisted pair is unscored.
    """
    genes = sorted({line.strip() for line in (source_dir / "universe_genes.txt").read_text(encoding="utf-8").splitlines() if line.strip()})
    io_v5.write_text(out_dir / "universe_genes.txt", "\n".join(genes) + "\n")
    source_scope = json.loads((source_dir / "scope.json").read_text(encoding="utf-8"))
    scope = {
        "genes_file": "universe_genes.txt",
        "libraries": [library_name],
        "unlisted_score": source_scope.get("unlisted_score"),
        "mechanism_classes": source_scope["mechanism_classes"],
        "notes": notes,
    }
    io_v5.write_json(out_dir / "scope.json", scope)
    return genes


def genes_missing_from_v4_universe(genes: list[str]) -> list[str]:
    """Genes of a version 3 universe that the table `gene_universe_v4.csv` does not hold (the version 4 symbol filter dropped them)."""
    table = read_table(paths_v5.LIBRARY_V4 / "gene_universe_v4.csv")
    return sorted(set(genes) - set(table["hgnc_symbol"]))
