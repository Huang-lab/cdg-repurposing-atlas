"""Stage 2: candidates per gene, the gene-cofactor table, and hits per gene-mechanism row.

Implements sections 4 to 6 of PROTOCOL.md through the pinned functions of rules.py.
"""

from __future__ import annotations

from collections import defaultdict

import rules
import vocab as V
from resolver import ChemResolver

HIT_COLUMNS = [
    "method",
    "gene",
    "mechanism_label",
    "intervention",
    "intervention_id",
    "intervention_class",
    "max_clinical_stage",
    "mechanism_class",
    "direction_compatible",
    "score_name",
    "score_value",
    "rank_within_gene",
    "evidence_note",
    "caveats",
    "source",
]

TABLE_COLUMNS = [
    "gene",
    "uniprot_accession",
    "mechanism_labels",
    "candidate",
    "candidate_id",
    "family",
    "class",
    "subclass",
    "chemical_forms_observed",
    "evidence_kinds",
    "best_tier",
    "evidence_strength",
    "eco_codes",
    "eco_labels",
    "n_records",
    "n_experimental",
    "pubmed_ids",
    "exclusive_in_comment",
    "roles",
    "evidence_text",
    "excluded_from_hits",
    "exclusion_reason",
    "dietary_supplement",
    "approved_drug_form",
    "safety_flag",
    "actionability_basis",
    "chebi_roles",
    "pdb_ligand_support",
    "source",
]

KIND_PRIORITY = [
    rules.KIND_COFACTOR,
    rules.KIND_TRANSPORTED,
    rules.KIND_ACTIVATOR,
    rules.KIND_BINDING,
    rules.KIND_COSUBSTRATE,
    rules.KIND_PRECURSOR,
    rules.KIND_CTD_UP,
    rules.KIND_INHIBITOR,
    rules.KIND_CTD_DOWN,
    rules.KIND_REGULATOR,
]

SOURCE_BY_KIND = {
    rules.KIND_COFACTOR: "UniProt COFACTOR",
    rules.KIND_BINDING: "UniProt binding site",
    rules.KIND_COSUBSTRATE: "UniProt catalytic activity (ChEBI participant)",
    rules.KIND_TRANSPORTED: "UniProt transport reaction",
    rules.KIND_PRECURSOR: "UniProt transport reaction + precursor table",
    rules.KIND_ACTIVATOR: "UniProt ACTIVITY REGULATION",
    rules.KIND_INHIBITOR: "UniProt ACTIVITY REGULATION or binding-site note",
    rules.KIND_REGULATOR: "UniProt ACTIVITY REGULATION",
    rules.KIND_CTD_UP: "CTD",
    rules.KIND_CTD_DOWN: "CTD",
}


def candidate_key(rec: dict, resolver: ChemResolver) -> str:
    if rec["family"]:
        return rec["family"]
    if rec["ubiquitous"] and rec["chebi"] in resolver.ubiquitous:
        return resolver.ubiquitous[rec["chebi"]]
    if rec["chebi"]:
        return rec["chebi"]
    return "name:" + rec["label"].lower()


def group_candidates(records: list[dict], resolver: ChemResolver) -> dict[str, dict[str, dict]]:
    """acc -> candidate key -> candidate (with its records)."""
    out: dict[str, dict[str, dict]] = defaultdict(dict)
    for r in records:
        key = candidate_key(r, resolver)
        c = out[r["accession"]].setdefault(key, {"key": key, "records": []})
        c["records"].append(r)
    for cs in out.values():
        for key, c in cs.items():
            finalize_candidate(key, c, resolver)
    return out


def finalize_candidate(key: str, c: dict, resolver: ChemResolver) -> None:
    recs = c["records"]
    first = sorted(recs, key=lambda r: (rules.evidence_tier(r["kind"], r["strength"]), KIND_PRIORITY.index(r["kind"])))[
        0
    ]
    fam = first["family"]
    if fam:
        f = resolver.fam_by_key[fam]
        c.update(
            family=fam,
            label=f["label"],
            rep=f["rep"],
            klass=f["klass"],
            subclass=f.get("subclass", ""),
            group=f["group"],
        )
    else:
        c.update(
            family=None,
            label=first["label"] or first["chemical_name"],
            rep=first["chebi"],
            klass=first["klass"],
            subclass=first["subclass"],
            group="",
        )
    # allosteric activator: endogenous metabolite or lipid named as an activator
    if not fam and first["klass"] == V.CLASS_ALLOSTERIC:
        c["klass"] = V.CLASS_ALLOSTERIC
    # stabilising ligand: only structural binding records, no cofactor comment
    kinds = {r["kind"] for r in recs}
    if (
        c["klass"] in (V.CLASS_VITAMIN, V.CLASS_TRACE_METAL, V.CLASS_OTHER)
        and rules.KIND_COFACTOR not in kinds
        and any(r["role"] == "structural" for r in recs)
        and c["subclass"] not in (V.SUB_NON_NUTRIENT_METAL, V.SUB_GENERIC_METAL, V.SUB_UNCLASSIFIED)
    ):
        c["klass_relation"] = V.CLASS_STABILISING
    else:
        c["klass_relation"] = c["klass"]
    c["ubiquitous"] = first["ubiquitous"] and not fam
    c["ion"] = first["ion"]
    # tiers and counts
    c["tier"] = min(rules.evidence_tier(r["kind"], r["strength"]) for r in recs)
    n_exp = 0
    for r in recs:
        if r["kind"] in (rules.KIND_CTD_UP, rules.KIND_CTD_DOWN):
            n_exp += len(r["pubmed"])
        elif r["strength"] == "experimental":
            n_exp += 1
    c["n_experimental"] = n_exp
    c["kinds"] = sorted(kinds, key=KIND_PRIORITY.index)
    best = [r for r in recs if rules.evidence_tier(r["kind"], r["strength"]) == c["tier"]]
    c["exclusive"] = any(r["exclusive"] for r in best)
    c["best_kind"] = sorted({r["kind"] for r in best}, key=KIND_PRIORITY.index)[0]
    c["best_records"] = best


def exclusion_reason(c: dict) -> str:
    """Why a candidate is excluded from hits (rule 6.1); empty string if eligible before direction."""
    if c["ubiquitous"]:
        if c["ion"] and any(r["kind"] == rules.KIND_TRANSPORTED for r in c["records"]):
            return ""  # ion exception, still subject to direction
        return "ubiquitous chemical"
    sub = c["subclass"]
    if sub == V.SUB_NON_NUTRIENT_METAL:
        return "non-nutrient metal"
    if sub == V.SUB_GENERIC_METAL:
        return "generic metal descriptor without a named metal"
    if sub == V.SUB_CHELATOR:
        return "chelator (signals metal dependence, not a candidate)"
    if sub == V.SUB_UNCLASSIFIED:
        return "unclassified chemical"
    kinds = set(c["kinds"])
    if c["family"] is None:
        if c["klass"] == V.CLASS_ALLOSTERIC:
            return ""
        if kinds <= {rules.KIND_INHIBITOR}:
            return "inhibitor that is not a nutrient family (listed in hits only for reduce rows)"
        return "not a nutrient family"
    return ""


def actionability(c: dict, resolver: ChemResolver) -> dict:
    if c["family"]:
        f = resolver.fam_by_key[c["family"]]
        return {
            "dietary_supplement": f["supplement"],
            "approved_drug_form": f["approved_form"],
            "safety_flag": f["safety"],
            "supplement_forms": f["forms"],
            "basis": "curated_unverified",
        }
    if c["ubiquitous"]:
        return {
            "dietary_supplement": "not assessed",
            "approved_drug_form": "not assessed",
            "safety_flag": "ubiquitous; not limiting",
            "supplement_forms": "",
            "basis": "curated_unverified",
        }
    return {
        "dietary_supplement": "not assessed",
        "approved_drug_form": "not assessed",
        "safety_flag": "not assessed",
        "supplement_forms": "",
        "basis": "not assessed",
    }


def _eco_summary(recs: list[dict]) -> tuple[str, str]:
    codes = sorted({e for r in recs for e in r["eco"]})
    labels = sorted({r["eco_label"] for r in recs if r["eco_label"] != "none"})
    return ";".join(codes), ";".join(labels)


def table_rows(cands_by_acc, gene_rows, resolver, pdb_support=None, source_note="") -> list[dict]:
    """One row per CDG gene and candidate (rule: gene_cofactor_table.csv)."""
    rows_by_acc: dict[str, list[dict]] = defaultdict(list)
    for r in gene_rows:
        rows_by_acc[r["uniprot_accession"]].append(r)
    out = []
    for r0 in gene_rows:
        acc = r0["uniprot_accession"]
        if r0 is not rows_by_acc[acc][0]:
            continue  # one table row per gene, not per mechanism row
        labels = "|".join(x["mechanism_label"] for x in rows_by_acc[acc])
        for key, c in sorted(cands_by_acc.get(acc, {}).items(), key=lambda kv: (kv[1]["tier"], kv[0])):
            recs = c["records"]
            eco, ecol = _eco_summary(recs)
            pm = sorted({p for r in recs for p in r["pubmed"]})
            act = actionability(c, resolver)
            reason = exclusion_reason(c)
            forms = sorted({r["chemical_name"] for r in recs if r["chemical_name"]})
            text = " || ".join(
                sorted({(r["text"] or r["source_detail"]).strip() for r in recs if (r["text"] or r["source_detail"])})
            )[:600]
            roles = sorted({r["role"] for r in recs if r["role"]})
            rep = c["rep"] or ""
            chebi_roles = ";".join(resolver.roles(rep)) if rep.startswith("CHEBI:") else ""
            out.append(
                {
                    "gene": r0["gene"],
                    "uniprot_accession": acc,
                    "mechanism_labels": labels,
                    "candidate": c["label"],
                    "candidate_id": rep,
                    "family": c["family"] or "",
                    "class": c["klass_relation"],
                    "subclass": c["subclass"],
                    "chemical_forms_observed": "; ".join(forms),
                    "evidence_kinds": ";".join(c["kinds"]),
                    "best_tier": c["tier"],
                    "evidence_strength": "experimental"
                    if any(r["strength"] == "experimental" for r in recs)
                    else "non_experimental",
                    "eco_codes": eco,
                    "eco_labels": ecol,
                    "n_records": len(recs),
                    "n_experimental": c["n_experimental"],
                    "pubmed_ids": ";".join(pm[:12]),
                    "exclusive_in_comment": "yes" if c["exclusive"] else "no",
                    "roles": ";".join(roles),
                    "evidence_text": text,
                    "excluded_from_hits": "yes" if reason else "no",
                    "exclusion_reason": reason,
                    "dietary_supplement": act["dietary_supplement"],
                    "approved_drug_form": act["approved_drug_form"],
                    "safety_flag": act["safety_flag"],
                    "actionability_basis": act["basis"],
                    "chebi_roles": chebi_roles,
                    "pdb_ligand_support": (pdb_support or {}).get((acc, key), ""),
                    "source": source_note,
                }
            )
    return out


def _record_sign(r: dict, membrane: str) -> int:
    if r["kind"] in (rules.KIND_TRANSPORTED, rules.KIND_PRECURSOR):
        return rules.transport_sign(r["orientation"], membrane)
    return rules.KIND_SIGN[r["kind"]]


def _mechanism_class(c: dict) -> str:
    k = c["best_kind"]
    if k in (rules.KIND_COFACTOR, rules.KIND_BINDING, rules.KIND_COSUBSTRATE, rules.KIND_TRANSPORTED):
        return "cofactor_replacement"
    if k == rules.KIND_ACTIVATOR:
        return "activator_or_chaperone"
    if k == rules.KIND_PRECURSOR:
        return "bypass_supplementation"
    if k == rules.KIND_CTD_UP:
        obj = {r["role"] for r in c["best_records"]}
        return "activator_or_chaperone" if "ctd_activity" in obj else "transcriptional_upregulation"
    return "other"


def _intervention_class(c: dict) -> str:
    if c["klass"] in (V.CLASS_VITAMIN,) or c["subclass"] == V.SUB_OTHER_COFACTOR:
        return "cofactor"
    if c["klass"] == V.CLASS_TRACE_METAL or c["subclass"] in (V.SUB_MINERAL_ANION, V.SUB_SUGAR, "vitamin") or c["ion"]:
        return "nutrient"
    return "other"


def _evidence_note(c: dict) -> str:
    parts = []
    for kind in c["kinds"]:
        rs = [r for r in c["records"] if r["kind"] == kind]
        ecos = sorted({e for r in rs for e in r["eco"]})
        pm = sorted({p for r in rs for p in r["pubmed"]})
        strength = "experimental" if any(r["strength"] == "experimental" for r in rs) else "non-experimental"
        s = f"{kind} x{len(rs)} ({strength}"
        if ecos:
            s += "; " + ",".join(ecos)
        if pm:
            s += "; PMID " + ",".join(pm[:3])
        s += ")"
        parts.append(s)
    forms = sorted({r["chemical_name"] for r in c["records"] if r["chemical_name"]})
    return f"tier {c['tier']}: " + "; ".join(parts) + (f". Forms seen: {', '.join(forms[:4])}" if forms else "")


STANDARD_CAVEAT = (
    "Sign judgement from annotation, not evidence of rescue; helps only a protein with residual activity "
    "and a defect the supply can reach."
)


def hits_for_row(row: dict, cands: dict[str, dict], resolver: ChemResolver, source_note: str) -> list[dict]:
    row_class, quals = rules.row_direction_class(row["desired_therapeutic_direction"])
    membrane = rules.membrane_class(row["compartment"])
    items = []
    for key, c in cands.items():
        reason = exclusion_reason(c)
        if reason and not (reason.startswith("inhibitor that is not a nutrient family") and row_class == "reduce"):
            continue  # rule 6.1; on reduce rows such inhibitors are listed (rule 4.5)
        sigs = [
            {"tier": rules.evidence_tier(r["kind"], r["strength"]), "sign": _record_sign(r, membrane)}
            for r in c["records"]
        ]
        sign = rules.combine_signs(sigs)
        direction = rules.direction_compatible(sign, row_class)
        kinds = set(c["kinds"])
        if c["ubiquitous"]:
            if direction == "no":
                continue  # ubiquitous ions are listed only when supply is compatible or unresolved
        if c["family"] is None and not c["ubiquitous"]:
            if c["klass"] == V.CLASS_ALLOSTERIC:
                if rules.KIND_ACTIVATOR not in kinds:
                    continue
            elif kinds <= {rules.KIND_INHIBITOR}:
                if row_class != "reduce":
                    continue
            else:
                continue
        conflict = len({s["sign"] for s in sigs if s["tier"] == c["tier"]}) > 1
        order = rules.rank_key(
            direction, c["tier"], c["n_experimental"], len(c["kinds"]), c["exclusive"], c["rep"], c["family"] or key
        )
        act = actionability(c, resolver)
        caveats = [STANDARD_CAVEAT]
        caveats += [f"Row qualifier: {q}." for q in quals]
        if row_class == "unresolved":
            caveats.append("Row direction is unresolved in the gene map, so every hit on this row is unresolved.")
        if any(r["kind"] in (rules.KIND_TRANSPORTED, rules.KIND_PRECURSOR) for r in c["records"]):
            orient = sorted(
                {
                    str(r["orientation"])
                    for r in c["records"]
                    if r["kind"] in (rules.KIND_TRANSPORTED, rules.KIND_PRECURSOR)
                }
            )
            article = "an" if membrane[0] in "aeiou" else "a"
            caveats.append(
                f"Transporter logic: orientation {','.join(orient)} at {article} {membrane} membrane (sign {sign:+d})."
            )
        if c["best_kind"] == rules.KIND_PRECURSOR:
            caveats.append(
                "Salvage precursor of the transported nucleotide sugar; helps only if the transporter keeps residual activity."
            )
        if {rules.KIND_CTD_UP, rules.KIND_CTD_DOWN} & kinds:
            caveats.append("CTD evidence is hypothesis-level, toxicology-weighted and expression-level.")
        if conflict:
            caveats.append("Conflicting signs among the best-tier records; direction set to unresolved.")
        if c["family"]:
            caveats.append(f"Safety flag (curated, unverified): {act['safety_flag']}.")
        if c["ubiquitous"]:
            caveats.append(
                "Ubiquitous ion listed only because the protein transports it (rule 6.1); not limiting in humans, "
                "so supplementation is not expected to change the compartment concentration."
            )
        if c["klass"] == V.CLASS_ALLOSTERIC:
            caveats.append("Endogenous metabolite or lipid named as an activator; not a supplement.")
        if c["klass_relation"] == V.CLASS_STABILISING:
            caveats.append("Annotated as a structural ligand.")
        max_stage = "nutrient_supplement" if act["dietary_supplement"] == "yes" else "unknown"
        items.append(
            (
                order,
                {
                    "method": "cofactor_sweep",
                    "gene": row["gene"],
                    "mechanism_label": row["mechanism_label"],
                    "intervention": c["label"],
                    "intervention_id": c["rep"] or "",
                    "intervention_class": _intervention_class(c),
                    "max_clinical_stage": max_stage,
                    "mechanism_class": _mechanism_class(c),
                    "direction_compatible": direction,
                    "score_name": "tier_score",
                    "score_value": rules.score_value(direction, c["tier"], c["n_experimental"]),
                    "evidence_note": _evidence_note(c),
                    "caveats": " ".join(caveats),
                    "source": source_note,
                },
            )
        )
    items.sort(key=lambda t: t[0])
    out = []
    for rank, (_, h) in enumerate(items, start=1):
        h = dict(h)
        h["rank_within_gene"] = rank
        out.append(h)
    return out
