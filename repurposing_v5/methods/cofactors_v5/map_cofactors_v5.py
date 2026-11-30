#!/usr/bin/env python3
"""The per-component cofactor evidence of version 3, mapped to version 4 nutrient identifiers, for the rule table of version 5 (protocol sections 4.2 and 4.3).

Source: `repurposing_v3/methods/cofactors_v2/results/score_components.csv.gz`, one row per gene and library item with at least one component of evidence
(21,316 rows, 14 columns: gene, intervention_id, name, score, tier, km, pathway, keyword, product, substrate, pathway_product, transported, pathway_substrate, notes).
Each component column holds the raw points of that kind of evidence (for example the tier points, signed; the Km p value as -log10, at most 4; the points of the route
of a pathway), and `score` is their weighted sum with the weights of `cofactors_v2/results/scope.json` (substrate and pathway_substrate are subtracted).
Pairs with a total of 0 are kept here: they have evidence of a kind that the version 3 weights set to 0 (substrate), and the rule table may count them.

Output: `components_long.csv.gz`, one row per gene and version 4 identifier in `L_nutr_clean_v4`, with the 14 source columns unchanged (the version 3 `name` and `notes` are
the version 3 text; only `intervention_id` is now `T4:nnnnn`) and the column `is_metal`.
The mapping and its drops are those of `../flux_v5/v3_id_map_v5.py`; no component is recomputed, and no solver or evidence harvest is rerun.
Also written: `universe_genes.txt` and `scope.json` (the version 3 scope: attempted genes, `unlisted_score` 0.0) and `run_summary.json`.

`is_metal`.
The `families` column of the version 4 library has no metal token (its tokens are `humangem_exchange`, `class:*` and `role:*`, and `role:cofactor` covers zinc and pantothenate alike),
so it cannot separate a metal from an organic cofactor.
The flag is taken from the version 3 vocabulary instead: `repurposing_v3/methods/cofactors_v2/code/vocab_v2.py` (rule V2-5, the rule by which the version 3 scorer decides that a library
item is an element or a salt of a metal), which extends `vocab.py` with magnesium and calcium; the eight trace-metal families of `vocab.py` are a subset of its elements.
A library item is a metal item when its name is `<element> atom`, starts with `<element>(` or `<element> ` (sodium and potassium count only as atoms, because elsewhere they are counter-ions),
or when its ChEBI identifier is one of the ion identifiers of an element.
The elements are read from the source of `vocab_v2.py` without running it (`ELEMENT_IONS`, `ATOM_ONLY`), and `element_of` is its function, copied; a test compares the two on every library name.
An element that the vocabulary does not hold (iodine, boron, vanadium) and an anion such as selenate or iodide are not flagged; the run summary lists the flagged items.

Run from the repository root: repurposing_v5/.venv/bin/python -I repurposing_v5/methods/cofactors_v5/map_cofactors_v5.py
The same inputs give the same bytes: there is no time stamp, and the files are written by `io_v5`.
"""
from __future__ import annotations

import ast
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "flux_v5"))
sys.path.insert(0, str(HERE.parents[1] / "shared"))
import io_v5  # noqa: E402
import paths_v5  # noqa: E402
import v3_id_map_v5 as M  # noqa: E402

SOURCE_DIR = paths_v5.V3 / "methods" / "cofactors_v2" / "results"
VOCABULARY = paths_v5.V3 / "methods" / "cofactors_v2" / "code" / "vocab_v2.py"
LIBRARY = "L_nutr_clean_v4"
SOURCE_COLUMNS = ["gene", "intervention_id", "name", "score", "tier", "km", "pathway", "keyword", "product", "substrate", "pathway_product", "transported", "pathway_substrate", "notes"]
COMPONENTS = ["tier", "km", "pathway", "keyword", "product", "substrate", "pathway_product", "transported", "pathway_substrate"]
OUTPUT_COLUMNS = [*SOURCE_COLUMNS, "is_metal"]
COMMAND = "repurposing_v5/.venv/bin/python -I repurposing_v5/methods/cofactors_v5/map_cofactors_v5.py"


def load_element_vocabulary() -> tuple[dict[str, list[str]], frozenset[str]]:
    """`ELEMENT_IONS` (element -> ChEBI ion identifiers) and `ATOM_ONLY` from the source of the version 3 vocabulary, without running that file."""
    found: dict[str, object] = {}
    for node in ast.parse(VOCABULARY.read_text(encoding="utf-8")).body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name) and node.target.id == "ELEMENT_IONS":
            found["ELEMENT_IONS"] = ast.literal_eval(node.value)
        elif isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name) and node.targets[0].id == "ATOM_ONLY":
            found["ATOM_ONLY"] = ast.literal_eval(node.value)
    return dict(found["ELEMENT_IONS"]), frozenset(found["ATOM_ONLY"])


ELEMENT_IONS, ATOM_ONLY = load_element_vocabulary()


def element_of(name: str) -> str | None:
    """`element_of` of `vocab_v2.py`, copied: the element that a library item name stands for, or None."""
    n = re.sub(r"<[^>]+>", "", name).strip().lower()
    for el in ELEMENT_IONS:
        if n == el + " atom":
            return el
        if el in ATOM_ONLY:
            continue
        if n.startswith(el + "(") or n.startswith(el + " "):
            return el
    return None


def metal_element(name: str, chebi_id: str) -> str | None:
    """The element of a metal item (by its name, or by its ChEBI ion identifier), or None for any other item."""
    by_name = element_of(name)
    if by_name:
        return by_name
    for element, ion_ids in ELEMENT_IONS.items():
        if chebi_id and chebi_id in ion_ids:
            return element
    return None


def build(out_dir: str | Path | None = None) -> dict:
    out = Path(out_dir) if out_dir is not None else HERE
    source = SOURCE_DIR / "score_components.csv.gz"
    frame = M.read_table(source)
    if list(frame.columns) != SOURCE_COLUMNS:
        raise RuntimeError(f"unexpected columns in the version 3 component file: {list(frame.columns)}")
    score_value = pd.to_numeric(frame["score"])     # raises on a value that is not a number
    library = M.library_table(LIBRARY)
    projected, report = M.project(frame, set(library["therapeutic_id"]), M.v3_to_v4_map())
    projected["_score"] = pd.to_numeric(projected["score"])
    # one row per gene and identifier: where two version 3 items met on one identifier, the higher total score stays (none occurs today)
    projected = projected.sort_values(["gene", "intervention_id", "_score", "v3_intervention_id"], ascending=[True, True, False, True], kind="mergesort")
    merged = projected.drop_duplicates(["gene", "intervention_id"], keep="first")
    element_by_item = {tid: metal_element(name, chebi) for tid, name, chebi in zip(library["therapeutic_id"], library["name"], library["chebi_id"], strict=True)}
    merged = merged.assign(is_metal=[element_by_item[tid] is not None for tid in merged["intervention_id"]])
    merged = merged.sort_values(["gene", "_score", "intervention_id"], ascending=[True, False, True], kind="mergesort")
    components = merged[OUTPUT_COLUMNS].reset_index(drop=True)
    io_v5.write_csv(out / "components_long.csv.gz", components)
    genes = M.write_scope_files(
        out, SOURCE_DIR, LIBRARY,
        "Per-component cofactor and activator evidence of version 3 (cofactors_v2, score_components): one row per gene and item with any component, projected onto L_nutr_clean_v4 by the column "
        "v3_ids of L_therapeutics_v4. The component columns are the raw points of each kind of evidence and score is their weighted sum with the version 3 weights; unlisted pairs score 0. "
        "is_metal marks metal and trace-element items by the version 3 vocabulary (vocab_v2.py).")
    present = set(components["intervention_id"])
    flagged_items = sorted(tid for tid, el in element_by_item.items() if el and tid in present)
    names = dict(zip(library["therapeutic_id"], library["name"], strict=True))
    tokens = sorted({t.strip() for fam in library["families"] for t in fam.split(";") if t.strip()})
    non_empty = {c: int((components[c] != "").sum()) for c in COMPONENTS}
    summary = {
        "method": "cofactor_components_v5",
        "command": COMMAND,
        "source": M.describe_source(source, frame),
        "mapping": {"table": M.relative(M.THERAPEUTICS), "column": "v3_ids", "target_library": LIBRARY},
        **report,
        "rows_merged_where_two_v3_items_meet_on_one_v4_id": int(report["rows_after_projection"] - len(components)),
        "rows_out": int(len(components)),
        "genes_out": int(components["gene"].nunique()),
        "items_out": int(components["intervention_id"].nunique()),
        "rows_with_a_total_score_other_than_0": int((pd.to_numeric(components["score"]) != 0).sum()),
        "source_rows_with_a_total_score_other_than_0": int((score_value != 0).sum()),
        "rows_with_each_component": non_empty,
        "is_metal": {
            "source": M.relative(VOCABULARY) + " (ELEMENT_IONS, ATOM_ONLY and element_of, rule V2-5)",
            "elements": sorted(ELEMENT_IONS),
            "elements_counted_only_as_atoms": sorted(ATOM_ONLY),
            "library_families_tokens": tokens,
            "library_families_has_a_metal_token": any("metal" in t for t in tokens),
            "items_flagged_in_the_output": len(flagged_items),
            "items": [{"intervention_id": tid, "name": names[tid], "element": element_by_item[tid]} for tid in flagged_items],
            "rows_metal": int(components["is_metal"].sum()),
            "rows_not_metal": int((~components["is_metal"]).sum()),
        },
        "equivalence_groups_reporting_only": M.equivalence_report(components),
        "universe_genes": len(genes),
        "universe_genes_missing_from_gene_universe_v4": M.genes_missing_from_v4_universe(genes),
    }
    io_v5.write_json(out / "run_summary.json", summary)
    return summary


def main() -> None:
    summary = build()
    print(f"rows in {summary['rows_in']}, dropped {summary['rows_dropped_by_reason']}, rows out {summary['rows_out']}, metal rows {summary['is_metal']['rows_metal']}")


if __name__ == "__main__":
    main()
