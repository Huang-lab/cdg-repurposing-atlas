#!/usr/bin/env python3
"""The drug side of the safety layer: classes, the liver-injury ranking and the excluded classes (rules: `SAFETY_RULES_V5.md`, sections 4 to 7).

- `load_class_table` reads `class_table_v5.csv`, and `assign_classes` gives the classes of a drug group from its ATC codes (any form of the drug), the established pharmacologic classes of its labels
  and the exact name stems of the table.
- `parse_dilirank` reads the sheet "version 2" of the DILIrank 2.0 workbook, and `match_dilirank` ties its compounds to drug groups by exact equality of normalised names at the same two levels
  as the labels (`labels_v5.NameIndex`).
- `exclusion_reasons` gives the flags of the excluded classes of a library row, from the exclusion policy of the version 4 CDG drug table (the aggregated flags of
  `build_atlas_drug_groups` in `repurposing_v4/atlas_v4/build_atlas_v4.py`) and the leaving groups and waste of `rules_v5.py`.

Nothing here reads the network or writes a file.
"""
from __future__ import annotations

import csv
import re
import sys
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from labels_v5 import LEVELS, NameIndex  # noqa: E402

CLASS_TABLE_CSV = HERE / "class_table_v5.csv"
DILI_SHEET = "version 2"
DILI_COLUMNS = ["LTKBID", "CompoundName", "SeverityClass", "LabelSection", "vDILI-Concern", "Comment"]
DILI_RANK = {"most": 3, "less": 2, "ambiguous": 1, "none": 0}


@dataclass(frozen=True)
class ClassRule:
    class_id: str
    atc_prefixes: tuple[str, ...]
    epc_phrases: tuple[str, ...]
    name_rx: re.Pattern | None
    requires: tuple[str, ...]
    reason_ids: tuple[str, ...]


def load_class_table(path: str | Path = CLASS_TABLE_CSV) -> list[ClassRule]:
    with open(path, encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    rules = []
    for row in rows:
        requires = tuple(x for x in row["requires"].split(";") if x)
        reasons = tuple(x for x in row["reason_ids"].split(";") if x)
        if requires and len(requires) != len(reasons):
            raise ValueError(f"{row['class_id']}: requires and reason_ids differ in length")
        rules.append(ClassRule(
            class_id=row["class_id"], atc_prefixes=tuple(x for x in row["atc_prefixes"].split(";") if x), epc_phrases=tuple(x for x in row["epc_phrases"].split(";") if x),
            name_rx=re.compile(r"\b(?:" + row["name_regex"] + r")\b", re.IGNORECASE) if row["name_regex"] else None, requires=requires, reason_ids=reasons))
    return rules


def _epc_text(epc: str) -> str:
    return epc.lower().replace("-", " ")


def assign_classes(rules: list[ClassRule], atc_codes: set[str], epc: set[str], names: list[str]) -> list[str]:
    """The ids of the classes that a drug group belongs to, sorted.

    A group with ATC codes belongs to the classes whose ATC prefix one of its codes starts with.
    A group with no ATC code at all belongs to the classes of its established pharmacologic classes (`pharm_class_epc` of its labels) and of the exact name stems of the table,
    because a pharmacologic class and a name do not tell a topical medicine from a systemic one."""
    codes = [c.strip().upper() for c in atc_codes if c.strip()]
    found = set()
    if codes:
        for rule in rules:
            if any(code.startswith(prefix) for code in codes for prefix in rule.atc_prefixes):
                found.add(rule.class_id)
        return sorted(found)
    epc_text = " ; ".join(_epc_text(e) for e in sorted(epc))
    for rule in rules:
        if any(phrase in epc_text for phrase in rule.epc_phrases):
            found.add(rule.class_id)
        elif rule.name_rx is not None and any(rule.name_rx.search(name) for name in names):
            found.add(rule.class_id)
    return sorted(found)


def parse_dilirank(xlsx_path: str | Path) -> pd.DataFrame:
    """The sheet "version 2" of the workbook as text: ltkb_id, compound, severity_class, label_section, concern (most, less, ambiguous or none), comment."""
    import openpyxl

    workbook = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
    try:
        sheet = workbook[DILI_SHEET]
        rows = list(sheet.iter_rows(values_only=True))
    finally:
        workbook.close()
    header_at = next(i for i, row in enumerate(rows) if row and "LTKBID" in row)
    header = [str(c) if c is not None else "" for c in rows[header_at]]
    if header[:6] != DILI_COLUMNS:
        raise ValueError(f"unexpected header in the DILIrank sheet: {header}")
    out = []
    for row in rows[header_at + 1:]:
        if not row or not row[0]:
            continue
        text = str(row[4]).lower()
        concern = "most" if "most" in text else "less" if "less" in text else "ambiguous" if "ambiguous" in text else "none" if text.startswith("vno") or "no-dili" in text else ""
        if not concern:
            raise ValueError(f"unknown DILIrank concern class: {row[4]!r}")
        out.append({"ltkb_id": str(row[0]), "compound": str(row[1]).strip(), "severity_class": str(row[2]), "label_section": str(row[3]), "concern": concern, "comment": str(row[5] or "")})
    return pd.DataFrame(out, columns=["ltkb_id", "compound", "severity_class", "label_section", "concern", "comment"]).sort_values("ltkb_id", kind="stable").reset_index(drop=True)


def match_dilirank(group_names: dict[str, list[str]], dili: pd.DataFrame) -> tuple[dict[str, dict], set[str]]:
    """(group -> {concern, ltkb_id, severity_class, level, n}, matched compound identifiers).

    The class of a group is the most severe one among the compounds that match it by exact normalised name; a group without a match has none."""
    index = NameIndex(group_names)
    found: dict[str, dict] = {}
    matched: set[str] = set()
    for row in dili.itertuples(index=False):
        candidates = index.matches(row.compound)
        for level in LEVELS:
            groups = sorted(group for found_level, group in candidates if found_level == level)
            if not groups:
                continue
            matched.add(row.ltkb_id)
            for group in groups:
                entry = {"concern": row.concern, "ltkb_id": row.ltkb_id, "severity_class": row.severity_class, "level": level, "n": 1}
                previous = found.get(group)
                if previous is None:
                    found[group] = entry
                else:
                    entry["n"] = previous["n"] + 1
                    if DILI_RANK[row.concern] > DILI_RANK[previous["concern"]]:
                        found[group] = entry
                    else:
                        previous["n"] += 1
            break
    return found, matched


def exclusion_reasons(meta: dict, by_product: bool) -> list[str]:
    """The flags of the excluded classes of one library row.

    `meta` is the entry of `build_atlas_drug_groups` for the row (keys withdrawn, cytotoxic, not_human, topical_non_sys, skeleton_only); the flags are aggregated over the forms of the drug there."""
    out = []
    if meta["withdrawn"]:
        out.append("EXCL_WITHDRAWN")
    if meta["cytotoxic"]:
        out.append("EXCL_CYTOTOXIC_OR_IMMUNOSUPPRESSANT")
    if meta["not_human"]:
        out.append("EXCL_NOT_HUMAN_MEDICINE")
    if meta["topical_non_sys"]:
        out.append("EXCL_TOPICAL_ANTISEPTIC")
    if meta["skeleton_only"]:
        out.append("EXCL_SKELETON_ONLY")
    if by_product:
        out.append("EXCL_BY_PRODUCT")
    return out
