"""The curated rules of version 5: the copies of the version 3 dictionaries equal their source, and the species that are never a lead are found in the library by identifier.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import ast
import sys
from pathlib import Path

import pandas as pd

V5 = Path(__file__).resolve().parents[1]
REPO = V5.parent
sys.path.insert(0, str(V5 / "methods" / "curation_v5"))
import rules_v5  # noqa: E402

V3_LEADS = REPO / "repurposing_v3" / "atlas" / "code" / "leads.py"
RULES = V5 / "methods" / "curation_v5" / "rules_v5.py"
COPIED = ("HAZARD", "NOT_ABSORBED", "DEGRADATIVE_GENES", "GENE_ITEM_NOTES", "NOT_A_NUTRIENT", "PHOSPHATE_ESTER",
          "DEPLETED_BY_GENE", "NOT_A_SUPPLEMENT", "TOXIC_OR_WASTE", "UPTAKE_NOTES")


def _statements(path: Path) -> dict[str, str]:
    """The source text of every top-level assignment of one name, by name."""
    source = path.read_text(encoding="utf-8")
    out = {}
    for node in ast.parse(source).body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            out[node.targets[0].id] = ast.get_source_segment(source, node)
    return out


def test_the_copied_dictionaries_equal_their_version_3_source_text():
    """A change to the frozen version 3 file, or a hand edit of a copy, breaks this test."""
    v3, v5 = _statements(V3_LEADS), _statements(RULES)
    for name in COPIED:
        assert name in v3 and name in v5, name
        assert v3[name] == v5[name], f"{name} differs from repurposing_v3/atlas/code/leads.py"
    assert set(rules_v5.DEGRADATIVE_GENES) >= {"G6PC3", "MAN2B2", "PRKCSH", "NGLY1"} and len(rules_v5.DEGRADATIVE_GENES) == 17


def test_the_by_product_species_are_found_in_the_library_by_identifier_and_only_those():
    library = pd.read_csv(REPO / "repurposing_v4" / "shared" / "library_v4" / "L_drug_approved_v4.csv", dtype=str).fillna("")
    found = {name: tid for tid, name, cell in zip(library["therapeutic_id"], library["name"], library["chebi_id"]) if rules_v5.is_by_product(cell)}
    assert found == {"acetate": "T4:08935", "H2O2": "T4:06381", "urea": "T4:12548"}, found
    for real_drug in ("SODIUM PHENYLACETATE", "ABIRATERONE ACETATE", "CALCIUM ACETATE", "BENZOYL PEROXIDE"):
        row = library[library["name"].str.upper() == real_drug]
        assert len(row) == 1 and not rules_v5.is_by_product(row.iloc[0]["chebi_id"]), f"{real_drug} is a drug in its own right and must not be matched"
    assert rules_v5.chebi_ids("30089; CHEBI:16199 ;") == {"CHEBI:30089", "CHEBI:16199"} and rules_v5.chebi_ids("") == set()


def test_the_rules_that_were_written_after_seeing_cdg_answers_are_listed():
    """The convention of repurposing_v3/methods/accumulation_v2: every such rule is a row, with the curated truth rows it touches (T01 to T33) or none."""
    import csv
    import re
    path = V5 / "methods" / "MOTIVATED_BY_TRUTH.csv"
    with open(path, encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert list(rows[0].keys()) == ["item", "where", "truth_ids", "what", "why_motivated", "expected_effect"]
    assert len(rows) >= 7
    truth = pd.read_csv(REPO / "repurposing_v3" / "shared" / "truth_set.csv", dtype=str)
    known = set(truth["truth_id"])
    for row in rows:
        assert all(row.values()), row["item"]
        ids = set(re.findall(r"\bT\d{2}\b", row["truth_ids"]))
        assert ids <= known, (row["item"], ids - known)
        assert row["truth_ids"].startswith(("none", "T")), row["item"]
        assert "—" not in "".join(row.values())
        for token in re.findall(r"[\w./]+\.(?:py|csv)", row["where"]):
            assert any((base / token).exists() for base in (V5, V5 / "methods", REPO)), f"{row['item']}: {token} does not exist"
    items = " ".join(r["item"] for r in rows).lower()
    for needle in ("degradative", "by-product", "metabolism tree", "borrow", "paralog", "accumulation", "gap-fill", "donor loading"):
        assert needle in items, needle
