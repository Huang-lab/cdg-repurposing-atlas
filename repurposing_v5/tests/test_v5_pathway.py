"""The Reactome tree of version 5: the pinned table reproduces the version 4 set exactly, and the Metabolism tree is the narrower set that the pathway-inhibitor rule uses.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

V5 = Path(__file__).resolve().parents[1]
REPO = V5.parent
sys.path.insert(0, str(V5 / "shared"))
sys.path.insert(0, str(V5 / "shared" / "pathway_v5"))
import io_v5  # noqa: E402
import pathway_v5 as pw  # noqa: E402

V4_TABLE = REPO / "repurposing_v4" / "shared" / "library_v4" / "reactome_uniprot_pathways.csv.gz"


def test_the_pinned_table_reproduces_the_version_4_set_exactly():
    """Version 4 stored the flag `is_metabolic_or_transport`; the same roots and exclusions on the pinned table give the same 388 pathways."""
    table = pd.read_csv(V4_TABLE, dtype=str).fillna("")
    stored = set(table.loc[table["is_metabolic_or_transport"] == "1", "pathway_id"])
    seen = set(table["pathway_id"])
    recomputed = set(pw.version_4_metabolic_or_transport_pathways()) & seen
    assert len(stored) == 388
    assert recomputed == stored, (sorted(recomputed - stored)[:5], sorted(stored - recomputed)[:5])


def test_the_metabolism_tree_is_the_narrower_set_without_trafficking_or_protein_modification():
    metabolism, wide = pw.metabolism_tree_pathways(), pw.version_4_metabolic_or_transport_pathways()
    assert metabolism < wide, "the Metabolism tree must be a proper subset of the version 4 set"
    assert "R-HSA-70326" in metabolism and "R-HSA-1655829" in metabolism       # glucose metabolism; regulation of cholesterol biosynthesis by SREBP
    for outside in (
        "R-HSA-204005",   # COPII-mediated vesicle transport (the pathway that paired GOSR2, SEC23A and STX5 with perampanel)
        "R-HSA-6807878",  # COPI-mediated anterograde transport
        "R-HSA-5694530",  # cargo concentration in the ER
        "R-HSA-446203",   # asparagine N-linked glycosylation
        "R-HSA-163125",   # synthesis of GPI-anchored proteins
        pw.SMALL_MOLECULE_TRANSPORT_ROOT, pw.PROTEIN_MODIFICATION_ROOT,
    ):
        assert outside not in metabolism, outside
        assert outside in wide, f"{outside} was in the version 4 set, which is what this change narrows"
    assert pw.METABOLISM_ROOT in metabolism


def test_the_subtree_walk_cuts_excluded_branches_and_survives_a_cycle():
    children = {"A": ["B", "C"], "B": ["D"], "C": ["D", "A"], "D": ["E"]}
    assert pw.subtree({"A"}, children=children) == {"A", "B", "C", "D", "E"}
    # as in version 4, an excluded branch is cut with everything below it, also where another route would reach it
    assert pw.subtree({"A"}, excluded={"B"}, children=children) == {"A", "C"}
    assert pw.subtree({"A"}, excluded={"D"}, children=children) == {"A", "B", "C"}
    assert pw.subtree(set(), children=children) == frozenset()


def test_the_record_matches_the_pinned_table():
    record = json.loads((V5 / "shared" / "pathway_v5" / "PATHWAY_V5_FROZEN.json").read_text(encoding="utf-8"))
    assert record["reactome_release"] == "98" and len(record["source_file_sha256"]) == 64
    assert record["table_sha256"] == io_v5.sha256_file(pw.RELATION), "the table was changed after the record was written"
    assert record["human_parent_child_rows"] == len(pd.read_csv(pw.RELATION))
    assert record["pathways_in_version_4_set"] == len(pw.version_4_metabolic_or_transport_pathways())
    assert record["pathways_in_metabolism_tree"] == len(pw.metabolism_tree_pathways())
    assert record["downloaded_utc"].endswith("Z")
