"""Stage 3: per-row scope declaration (PROTOCOL.md section 8.1).

Reads the truth set for the first time in the workflow, applies the frozen scope rule
mechanically, and writes results/scope_declaration.csv and SCOPE_DECLARATION.md.
It does not look at results/hits.csv: scope is decided from the truth row's own mechanism label,
the intervention family and whether the gene's UniProt entry has any transport reaction
(results/gene_summary.csv, column `transporter`).
The hash of the declaration is stored before the benchmark is scored.

Usage:  .venv/bin/python -I code/scope.py
"""

from __future__ import annotations

import csv
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import rules  # noqa: E402
import vocab as V  # noqa: E402
from common import RESULTS, ROOT, TRUTH_SET, sha256_file, write_csv  # noqa: E402

SPLIT = re.compile(r"\s*(?:;|\+|,|\band\b)\s*", re.I)
COFACTOR_GROUPS = {"vitamin", "trace_metal", "other_cofactor"}


def components(intervention: str, aliases: str) -> list[dict]:
    """Components of an intervention string, each mapped to a nutrient family or None."""
    out = []
    for part in [p for p in SPLIT.split(intervention) if p]:
        fam = rules.intervention_family(part)
        if fam is None:
            for a in [x for x in aliases.split(";") if x]:
                if re.search(rf"(?<![a-z0-9]){re.escape(a.lower())}(?![a-z0-9])", part.lower()):
                    fam = rules.intervention_family(a)
                    if fam:
                        break
        out.append({"text": part, "family": fam})
    return out


def declare(row: dict, transporter: bool) -> dict:
    comps = components(row["intervention"], row["aliases"])
    fam_group = {f["key"]: f["group"] for f in V.FAMILIES}
    mech = row["mechanism_class"]
    in_scope = False
    branch = ""
    reason = ""
    comp_notes = []
    nutrient_row = any(c["family"] for c in comps)
    for c in comps:
        fam = c["family"]
        if fam is None:
            comp_notes.append(f"{c['text']}: not a nutrient or cofactor family")
            continue
        grp = fam_group[fam]
        if grp in COFACTOR_GROUPS and mech.startswith("cofactor_replacement"):
            in_scope, branch = True, "a_cofactor_or_metal"
            comp_notes.append(f"{c['text']} -> {fam}: cofactor or metal; in scope (rule 8.1a)")
        elif transporter and mech.startswith("substrate_augmentation"):
            in_scope = True
            branch = branch or "b_transporter_substrate_or_precursor"
            comp_notes.append(f"{c['text']} -> {fam}: substrate augmentation for a transporter; in scope (rule 8.1b)")
        elif mech.startswith("bypass_supplementation") or mech.startswith("no_bypass"):
            comp_notes.append(
                f"{c['text']} -> {fam}: sugar, sugar alcohol or nucleoside bypass for an enzyme row "
                f"(metabolic network, Human-GEM remit); out of scope (rule 8.1)"
            )
        else:
            comp_notes.append(f"{c['text']} -> {fam}: relation not expressible as cofactor, activator or transport")
    if not in_scope:
        if not nutrient_row:
            reason = "intervention is not a nutrient or cofactor family (drug or symptomatic therapy acting through another route)"
        else:
            reason = "nutrient-family intervention but a substrate, product or salvage bypass for an enzyme row (metabolic-network remit)"
    return {
        "truth_id": row["truth_id"],
        "gene": row["gene"],
        "intervention": row["intervention"],
        "label": row["label"],
        "truth_mechanism_class": mech,
        "families": ";".join(c["family"] or "none" for c in comps),
        "gene_has_transport_reaction": "yes" if transporter else "no",
        "nutrient_family_row": "yes" if nutrient_row else "no",
        "in_scope": "true" if in_scope else "false",
        "rule_branch": branch,
        "reason": reason if not in_scope else "; ".join(n for n in comp_notes if "in scope" in n),
        "component_notes": " | ".join(comp_notes),
    }


def main() -> None:
    with open(TRUTH_SET, newline="", encoding="utf-8") as fh:
        truth = list(csv.DictReader(fh))
    with open(RESULTS / "gene_summary.csv", newline="", encoding="utf-8") as fh:
        transporter = {r["gene"]: r["transporter"] == "yes" for r in csv.DictReader(fh)}
    decl = [declare(r, transporter.get(r["gene"], False)) for r in truth]
    cols = list(decl[0].keys())
    write_csv(RESULTS / "scope_declaration.csv", decl, cols)
    lines = [
        "# Scope declaration (PROTOCOL.md section 8.1)",
        "",
        "Written after the truth set was opened and before any recovery was computed.",
        "The sha256 of `results/scope_declaration.csv` is in `results/scope_declaration.sha256`.",
        "Scope is decided from the truth row's own mechanism label, the intervention family, and whether the gene's UniProt entry has any transport reaction.",
        "It does not use `hits.csv`.",
        "",
        "| truth id | gene | intervention | label | truth mechanism | in scope | reason |",
        "|---|---|---|---|---|---|---|",
    ]
    for d in decl:
        lines.append(
            f"| {d['truth_id']} | {d['gene']} | {d['intervention']} | {d['label']} | {d['truth_mechanism_class']} | "
            f"{d['in_scope']} | {d['reason'] or d['component_notes']} |"
        )
    n_in = sum(1 for d in decl if d["in_scope"] == "true")
    n_nut = sum(1 for d in decl if d["nutrient_family_row"] == "yes")
    prelisted = ["T01", "T02", "T04", "T05", "T06", "T07", "T08", "T13"]
    by_id = {d["truth_id"]: d for d in decl}
    pre_in = [t for t in prelisted if by_id[t]["in_scope"] == "true"]
    pre_out = [t for t in prelisted if by_id[t]["in_scope"] != "true"]
    lines += [
        "",
        f"In scope (strict): {n_in} of {len(decl)} rows ({', '.join(d['truth_id'] for d in decl if d['in_scope'] == 'true')}).",
        f"Nutrient-family rows (broad count, includes out-of-scope sugar and nucleoside rows): {n_nut} "
        f"({', '.join(d['truth_id'] for d in decl if d['nutrient_family_row'] == 'yes')}).",
        f"The coordinator pre-listed {', '.join(prelisted)}.",
        f"By the frozen rule, {', '.join(pre_in) or 'none'} of them are in scope and "
        f"{', '.join(f'{t} ({by_id[t]['gene']})' for t in pre_out) or 'none'} fall outside the strict scope "
        "(sugar, sugar-alcohol or nucleoside bypass on an enzyme row).",
        "All nutrient-family rows are still scored and reported in the broad count.",
        "",
    ]
    (ROOT / "SCOPE_DECLARATION.md").write_text("\n".join(lines), encoding="utf-8")
    h = sha256_file(RESULTS / "scope_declaration.csv")
    stored = RESULTS / "scope_declaration.sha256"
    if stored.exists():
        prev = stored.read_text(encoding="utf-8").split()[0]
        if prev != h:
            raise SystemExit(f"scope declaration regenerated with a different hash ({h}) than the stored one ({prev})")
    else:
        stored.write_text(f"{h}  results/scope_declaration.csv\n", encoding="utf-8")
    print(f"in scope {n_in}, nutrient rows {n_nut}, hash {h}")
    for d in decl:
        print(d["truth_id"], d["gene"], d["in_scope"], d["families"], "|", (d["reason"] or d["component_notes"])[:110])


if __name__ == "__main__":
    main()
