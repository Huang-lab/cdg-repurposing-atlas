"""Step 1: controlled direction vocabulary for the 209 gene-mechanism rows."""
from __future__ import annotations

import collections
import csv
import re

import protocol as P
from common import RESULTS, log
from inputs import load_rows


def classify_row(r: dict) -> dict:
    text = r["desired_therapeutic_direction"].strip()
    rule_id, cls, qual, why = "D9", P.UNRESOLVED, "unmapped_text", "No rule matched; defaulted to UNRESOLVED_OR_BLOCKED."
    for rid, rx, c, q, w in P.DIRECTION_RULES:
        if re.search(rx, text, flags=re.I):
            rule_id, cls, qual, why = rid, c, q, w
            break
    route = r["rescue_route_assessment"].strip()
    route_rule, route_q = "R0", "unmapped_route_text"
    for rid, rx, q in P.ROUTE_RULES:
        if re.search(rx, route, flags=re.I):
            route_rule, route_q = rid, q
            break
    # Row-level flags that qualify (never override) the class.
    flags = []
    mech = r["disease_mechanism_assessment"]
    if re.search(r"identity conflict", mech, re.I):
        flags.append("identity_conflict")
    if re.search(r"dominant", mech, re.I) or "(ad)" in r["mechanism_label"]:
        flags.append("dominant_row")
    if r["assessment_outcome"] == "uncertain_or_provisional_CDG_association":
        flags.append("provisional_association")
    if "complete-null" in r.get("residual_function_caveat", ""):
        flags.append("null_alleles_not_rescuable_by_stabilisation")
    return {
        "row_id": r["row_id"],
        "gene": r["gene"],
        "mechanism_label": r["mechanism_label"],
        "uniprot_accession": r["uniprot_accession"],
        "desired_therapeutic_direction": text,
        "rescue_route_assessment": route,
        "disease_mechanism_assessment": mech,
        "assessment_outcome": r["assessment_outcome"],
        "direction_class": cls,
        "direction_rule_id": rule_id,
        "direction_qualifier": qual,
        "route_rule_id": route_rule,
        "route_qualifier": route_q,
        "row_flags": ";".join(flags),
        "mapping_rationale": why,
    }


def build_mapping() -> list[dict]:
    rows = load_rows()
    mapping = [classify_row(r) for r in rows]
    assert len(mapping) == 209, len(mapping)
    unmapped = [m["row_id"] for m in mapping if m["direction_rule_id"] == "D9" or m["route_rule_id"] == "R0"]
    assert not unmapped, f"rows not covered by a vocabulary rule: {unmapped}"
    cols = list(mapping[0].keys())
    with open(RESULTS / "direction_mapping.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(mapping)
    return mapping


def print_audit(mapping: list[dict]) -> str:
    """Return (and log) the rule table with row counts, for audit."""
    cnt = collections.Counter(m["direction_rule_id"] for m in mapping)
    rcnt = collections.Counter(m["route_rule_id"] for m in mapping)
    lines = ["DIRECTION RULES (first match wins on desired_therapeutic_direction)",
             "rule | class | qualifier | n_rows | regex"]
    for rid, rx, cls, q, _ in P.DIRECTION_RULES:
        lines.append(f"{rid} | {cls} | {q} | {cnt.get(rid, 0)} | {rx}")
    lines.append("")
    lines.append("ROUTE RULES (informational qualifier from rescue_route_assessment)")
    lines.append("rule | qualifier | n_rows | regex")
    for rid, rx, q in P.ROUTE_RULES:
        lines.append(f"{rid} | {q} | {rcnt.get(rid, 0)} | {rx}")
    cls_cnt = collections.Counter(m["direction_class"] for m in mapping)
    lines.append("")
    lines.append("ROWS PER DIRECTION CLASS: " + ", ".join(f"{k}={v}" for k, v in sorted(cls_cnt.items())))
    lines.append("")
    lines.append("NON-DEFAULT ROWS (anything other than D8 loss_of_function_default):")
    for m in mapping:
        if m["direction_rule_id"] != "D8":
            lines.append(f"  {m['row_id']} -> {m['direction_class']} [{m['direction_rule_id']}:{m['direction_qualifier']}]")
    text = "\n".join(lines)
    (RESULTS / "direction_mapping_rules.txt").write_text(text + "\n")
    return text


if __name__ == "__main__":
    m = build_mapping()
    print(print_audit(m))
