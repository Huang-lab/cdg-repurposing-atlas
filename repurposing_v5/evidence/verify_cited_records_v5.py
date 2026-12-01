#!/usr/bin/env python3
"""Check by script every PubMed record and trial that the evidence of earlier rounds cites, so that no citation reaches a table unchecked.

Version 4 printed five wrong PubMed identifiers that were never looked up (known defect 40 of version 4). For each identifier cited by the consolidated records of
version 3, by the curated additions and by the graded harvest (when `merge_graded_v5.py` has written it), this script asks the record itself and stores what it says:
- `not found`: PubMed or the trial registry has no such record;
- `retracted`: the record is a retraction or is itself retracted;
- `title mismatch`: the record exists but its title and abstract name neither the gene of the pair nor any name of its disorder (the failure mode of version 4);
- `checked`: the identifier resolves, the record is not retracted, and its title or abstract names the gene or its disorder.
The check looks at the identifier and the text of the record only. It does not show that the record says what a row claims, and the table says so.
For every citing pair it also notes whether the title or abstract names the intervention (`names_intervention`), as extra information.
Only identifiers go out, with the generic client name, through the polite cached client of the harvest (a separate cache folder in the work folder).

Two outputs next to this script. `cited_records_v5.csv.gz` has one row per record (title, year, journal, publication types, whether it resolves and is retracted, and a
record-level result: `checked` when the record passes for at least one row that cites it). `cited_rows_check_v5.csv.gz` has one row per citing row and record: the table
builder keeps a record in a row only when the record passes for that row, so a record cited by an earlier round for a gene that it does not name is left out of that row.
Identifiers that are neither a PMID nor an NCT number are listed with `not yet checked`.

The second reading of 1 Dec 2026 added three inputs. The records that the audit notes (`audit_notes_v5.csv`) cite are read like every other citation, under the row identifier `audit:<n>`
(n is the position of the note among the data rows), so that each of them has its title and year and is covered by the check. The record of each audit exclusion (`audit_exclusions_v5.csv`)
is read the same way under the row identifier `exclusion:<n>`. And a quote of a curated addition, of an audit note or of an audit exclusion
is looked for in the text of the record that is cited with it: `quote_in_record` of `cited_rows_check_v5.csv.gz` is `exact` (found after blanks and case are normalised), `folded`
(found after the dash and quote variants are folded too), `no` (the record was found and does not hold the quote) or empty (no quote, or no record). The quote is searched in one field
of the record (the title, the abstract, and for a trial the official title, the reason it stopped, the conditions and the names of its interventions), as in the grading step.
The script stops with an error when a quote of a curated addition, an audit note or an audit exclusion is found in none of the records that its row cites.
usage (repository root): repurposing_v5/.venv/bin/python -I repurposing_v5/evidence/verify_cited_records_v5.py [--offline]
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
V5 = HERE.parent
sys.path.insert(0, str(V5 / "shared"))
sys.path.insert(0, str(HERE / "litcheck" / "code"))
sys.path.insert(0, str(HERE / "grading"))
import common_v5 as common  # noqa: E402
import httpcache_v5 as httpcache  # noqa: E402
import parse_v5 as parse  # noqa: E402
import paths_v5  # noqa: E402
import qbuild_v5 as qbuild  # noqa: E402
import schema_v5 as schema  # noqa: E402  (the text normalisations of the grading step; it uses the standard library only)
from io_v5 import write_csv  # noqa: E402

CONSOLIDATED = HERE / "evidence_v3_consolidated_v5.csv.gz"
CURATED = HERE / "curated_additions_v5.csv"
AUDIT_NOTES = HERE / "audit_notes_v5.csv"      # the notes of the second reading: each cites records that this script checks like any other
AUDIT_EXCLUSIONS = HERE / "audit_exclusions_v5.csv"      # the evidence rows that the second reading set aside: each names a record and a quote of it that this script looks for
GRADED = HERE / "evidence_graded_v5.csv.gz"      # the graded harvest, when the merge of the blind grading passes has written it
TERM_TABLES = HERE / "harvest" / "term_tables_v5.csv"
AMBIGUOUS_SYMBOLS = HERE / "harvest" / "ambiguous_symbols_v5.csv"
OUT_RECORDS = HERE / "cited_records_v5.csv.gz"
OUT_ROWS = HERE / "cited_rows_check_v5.csv.gz"
SYNONYMS = HERE / "disorder_synonyms_v5.csv"
TRIAL_URL = "https://clinicaltrials.gov/api/v2/studies/{nct}"
GENERIC_WORDS = {"protein", "subunit", "family", "member", "factor", "type", "domain", "alpha", "beta", "gamma", "isoform", "homolog", "complex", "binding", "receptor",
                 "transporter", "synthase", "enzyme"}
RETRACTION_TYPES = ("Retracted Publication", "Retraction of Publication")
RECORD_COLUMNS = ["record_id", "record_type", "title", "year", "journal", "publication_types", "resolved", "retracted", "check_result", "rows_citing", "rows_passing", "note"]
ROW_COLUMNS = ["row_id", "gene", "record_id", "check_result", "names_gene_or_disorder", "names_intervention", "quote_in_record"]
QUOTE_FOUND = ("exact", "folded")
PMID = re.compile(r"^(?:PMID:)?(\d{1,9})(?:\.0)?$")
NCT = re.compile(r"^(?:NCT:)?(NCT\d{8})$")


def read_cited_pairs() -> list[dict]:
    """Every (gene, intervention names, record identifier) that the consolidated records, the curated additions, the graded harvest, the audit notes and the audit exclusions cite.

    A pair has a `quote` only where the quote is the business of this script: a curated addition, an audit note and an audit exclusion (the quotes of the graded rows were checked by the grading step)."""
    frames = [pd.read_csv(CONSOLIDATED, dtype=str).fillna("")]
    labels = ["consolidated"]
    if CURATED.exists():
        frames.append(pd.read_csv(CURATED, dtype=str).fillna(""))
        labels.append("curated")
    if GRADED.exists():
        frames.append(pd.read_csv(GRADED, dtype=str).fillna(""))
        labels.append("graded")
    out = []
    for number, frame in enumerate(frames):
        for position, row in enumerate(frame.to_dict("records")):
            names = [row.get("intervention_as_written", ""), row.get("library_name", "")] + str(row.get("combination_components", "")).split(";")
            row_id = row.get("consolidated_row_id") or f"{labels[number]}:{position + 1}"
            for ident in str(row.get("record_ids", "")).split(";"):
                ident = ident.strip()
                if ident:
                    out.append({"row_id": row_id, "gene": row["gene"], "names": [n for n in names if n], "ident": ident, "quote": row.get("quote", "") if labels[number] == "curated" else ""})
    if AUDIT_NOTES.exists():
        for position, note in enumerate(pd.read_csv(AUDIT_NOTES, dtype=str).fillna("").to_dict("records"), start=1):
            for ident in note["records"].split(";"):
                if ident.strip():
                    out.append({"row_id": f"audit:{position}", "gene": note["gene"], "names": [note["intervention"]], "ident": ident.strip(), "quote": note["quote"]})
    if AUDIT_EXCLUSIONS.exists():
        for position, exclusion in enumerate(pd.read_csv(AUDIT_EXCLUSIONS, dtype=str).fillna("").to_dict("records"), start=1):
            if exclusion["record_id"].strip():
                out.append({"row_id": f"exclusion:{position}", "gene": exclusion["gene"], "names": [exclusion["intervention"]], "ident": exclusion["record_id"].strip(), "quote": exclusion["quote"]})
    return out


def split_identifier(ident: str) -> tuple[str, str]:
    """(type, bare identifier) of a cited identifier, or ('other', text) when it is neither a PMID nor an NCT number."""
    match = PMID.match(ident)
    if match:
        return "PMID", match.group(1)
    match = NCT.match(ident)
    if match:
        return "NCT", match.group(1)
    return "other", ident


class GeneTerms:
    """The names that count for a gene: the used terms of its forms, the names of its disorder that the catalog lacks, and the bare symbol when it is ambiguous (counted only
    together with a significant word of the protein name, because an ambiguous symbol alone proves nothing)."""

    def __init__(self, terms: list[str], ambiguous_symbol: str = "", context_words: list[str] | None = None):
        self.terms = terms
        self.ambiguous_symbol = ambiguous_symbol
        self.context_words = context_words or []

    def named_in(self, text: str) -> bool:
        norm = common.text_norm(text)
        if any(common.contains_term(norm, t) for t in self.terms if t):
            return True
        return bool(self.ambiguous_symbol) and common.contains_term(norm, self.ambiguous_symbol) and any(common.contains_term(norm, w) for w in self.context_words)


def gene_terms() -> dict[str, GeneTerms]:
    """For each gene, its names (the term tables of the harvest and the synonyms of the disorders that the catalog lacks)."""
    table = pd.read_csv(TERM_TABLES, dtype=str).fillna("")
    out: dict[str, set[str]] = defaultdict(set)
    bare: dict[str, str] = {}
    words: dict[str, set[str]] = defaultdict(set)
    for gene, role, origin, term, used in zip(table["gene"], table["role"], table["origin"], table["term"], table["used"]):
        if used == "True":
            out[gene].add(term)
            if origin == "official_name":
                words[gene] |= {w for w in common.text_norm(term).split() if len(w) >= 6 and w not in GENERIC_WORDS}
    if AMBIGUOUS_SYMBOLS.exists():   # the symbols that the harvest measured as ambiguous: the bare symbol counts only together with a word of the protein name
        flagged = pd.read_csv(AMBIGUOUS_SYMBOLS, dtype=str).fillna("")
        for gene, kind, token in zip(flagged["gene"], flagged["kind"], flagged["token"]):
            if kind == "symbol" and token == gene:
                bare[gene] = token
    if SYNONYMS.exists():
        for row in pd.read_csv(SYNONYMS, dtype=str).fillna("").to_dict("records"):
            out[row["gene"]].add(row["synonym"])
    return {g: GeneTerms(sorted(t), bare.get(g, ""), sorted(words.get(g, set()))) for g, t in out.items()}


def names_any(text: str, terms: list[str]) -> bool:
    norm = common.text_norm(text)
    return any(common.contains_term(norm, t) for t in terms if t)


def intervention_forms(names: list[str]) -> list[str]:
    """The intervention names to look for: each name, the parts of 'A plus B' and 'A; B', and the name without a trailing salt or hydrate word."""
    forms = set()
    for name in names:
        for part in re.split(r";|\bplus\b|\+", name):
            part = part.strip()
            if len(part) >= 3:
                forms.add(part)
                forms.add(re.sub(r"\s+(atom|hydrochloride|sulfate|sulphate|chloride|citrate|sodium|potassium|calcium|monohydrate|dihydrate|anhydrous)\b", "", part, flags=re.I).strip())
    return sorted(f for f in forms if len(f) >= 3)


def record_text(record: dict) -> str:
    parts = [record.get("title", ""), record.get("official_title", ""), record.get("abstract", ""), " ".join(record.get("conditions", []) or []),
             " ".join(i.get("name", "") for i in record.get("interventions", []) or [])]
    return " ".join(p for p in parts if p)


def fetch_pubmed(pmids: list[str]) -> dict[str, dict]:
    """The records of PubMed for a list of identifiers; an identifier that PubMed does not return is simply absent."""
    found: dict[str, dict] = {}
    for start in range(0, len(pmids), 50):
        chunk = pmids[start:start + 50]
        r = httpcache.get(qbuild.EFETCH_URL, qbuild.pubmed_fetch_params(chunk), phase="verify", unit_id="cited", label="pubmed:" + chunk[0],
                          validate=parse.is_valid_pubmed_xml, accept="application/xml")
        if r.status == 200:
            for rec in parse.parse_pubmed_xml(r.text):
                found[str(rec["pmid"])] = rec
    return found


def fetch_trial(nct: str) -> dict | None:
    r = httpcache.get(TRIAL_URL.format(nct=nct), None, phase="verify", unit_id="cited", label="trial:" + nct, validate=lambda text: '"protocolSection"' in text,
                      accept="application/json")
    if r.status != 200:
        return None
    return parse.normalize_study(json.loads(r.text))


def quote_fields(record: dict) -> list[str]:
    """The fields of a record in which a quote is looked for: a quote never spans two fields."""
    fields = [record.get("title", ""), record.get("official_title", ""), record.get("why_stopped", ""), record.get("abstract", "")]
    fields += list(record.get("conditions", []) or []) + [i.get("name", "") for i in record.get("interventions", []) or []]
    return [f for f in fields if f]


def quote_match(quote: str, record: dict) -> str:
    """`exact` when the quote is in one field of the record after blanks and case are normalised, `folded` when it is found only after the dash and quote variants are folded, else `no`."""
    exact = schema.exact_norm(quote)
    if not exact:
        return ""
    fields = quote_fields(record)
    if any(exact in schema.exact_norm(field) for field in fields):
        return "exact"
    folded = schema.fold_text(quote)
    return "folded" if folded and any(folded in schema.fold_text(field) for field in fields) else "no"


def unfound_quotes(pairs: list[dict], rows: pd.DataFrame) -> list[str]:
    """The rows (a curated addition, an audit note or an audit exclusion) whose quote is in none of the records that the row cites; a row whose records were not found is left to the check of the record itself."""
    found: dict[str, list[str]] = defaultdict(list)
    for r in rows.itertuples(index=False):
        found[r.row_id].append(r.quote_in_record)
    problems = []
    for row_id in sorted({p["row_id"] for p in pairs if p.get("quote")}):
        marks = found.get(row_id, [])
        if marks and not any(m in QUOTE_FOUND for m in marks) and any(m == "no" for m in marks):
            quote = next(p["quote"] for p in pairs if p["row_id"] == row_id and p.get("quote"))
            problems.append(f"{row_id}: the quote is in none of its records: {quote!r}")
    return problems


def judge(record: dict | None, terms: "GeneTerms | list[str]") -> tuple[str, bool, bool]:
    """(check result, retracted, names the gene or the disorder) for one record and the names of the gene that cites it."""
    terms = terms if isinstance(terms, GeneTerms) else GeneTerms(list(terms))
    if record is None:
        return "not found", False, False
    types = record.get("pub_types", []) or []
    title = record.get("title", "")
    retracted = any(t in RETRACTION_TYPES for t in types) or bool(re.match(r"^\s*retraction( of| note)?\b", title, flags=re.I))
    named = terms.named_in(record_text(record))
    if retracted:
        return "retracted", True, named
    return ("checked" if named else "title mismatch"), False, named


def check(pairs: list[dict], terms_of_gene: dict[str, GeneTerms], pubmed: dict[str, dict], trials: dict[str, dict | None]) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(records, rows): the table of records and the table of citing rows with the result for each row and record."""
    cited: dict[str, list[dict]] = defaultdict(list)
    for pair in pairs:
        cited[pair["ident"]].append(pair)
    record_rows, row_rows = [], []
    for ident in sorted(cited):
        kind, bare = split_identifier(ident)
        citing = cited[ident]
        if kind == "other":
            record_rows.append({"record_id": ident, "record_type": "other", "title": "", "year": "", "journal": "", "publication_types": "", "resolved": "", "retracted": "",
                                "check_result": "not yet checked", "rows_citing": len(citing), "rows_passing": 0,
                                "note": "neither a PubMed identifier nor a trial number; no script can check it"})
            for p in citing:
                row_rows.append({"row_id": p["row_id"], "gene": p["gene"], "record_id": ident, "check_result": "not yet checked", "names_gene_or_disorder": "", "names_intervention": "",
                                 "quote_in_record": ""})
            continue
        record = pubmed.get(bare) if kind == "PMID" else trials.get(bare)
        text = record_text(record) if record else ""
        results = []
        for p in citing:
            result, retracted, named = judge(record, terms_of_gene.get(p["gene"], GeneTerms([p["gene"]])))
            results.append((result, retracted))
            row_rows.append({"row_id": p["row_id"], "gene": p["gene"], "record_id": f"{kind}:{bare}", "check_result": result, "names_gene_or_disorder": named,
                             "names_intervention": bool(record) and names_any(text, intervention_forms(p["names"])),
                             "quote_in_record": quote_match(p["quote"], record) if p.get("quote") and record else ""})
        passing = sum(1 for r, _ in results if r == "checked")
        overall = "checked" if passing else sorted({r for r, _ in results}, key=["retracted", "not found", "title mismatch", "checked"].index)[0]
        record_rows.append({
            "record_id": f"{kind}:{bare}", "record_type": kind, "title": (record or {}).get("title", ""), "year": (record or {}).get("year", ""),
            "journal": (record or {}).get("journal", "") if kind == "PMID" else "ClinicalTrials.gov", "publication_types": "|".join((record or {}).get("pub_types", []) or []),
            "resolved": record is not None, "retracted": any(r for _, r in results), "check_result": overall, "rows_citing": len(citing), "rows_passing": passing,
            "note": "" if overall == "checked" and passing == len(citing) else
                    "the title and abstract name neither the gene nor a name of its disorder for some citing rows" if overall in ("checked", "title mismatch") else
                    {"not found": "no such record", "retracted": "the record is or announces a retraction"}[overall]})
    return pd.DataFrame(record_rows, columns=RECORD_COLUMNS), pd.DataFrame(row_rows, columns=ROW_COLUMNS)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--offline", action="store_true", help="read the cache only; stop when a request is missing")
    args = parser.parse_args()
    work = paths_v5.work_dir() / "verify_cited"
    httpcache.configure(cache_dir=work / "cache", log_path=work / "log.csv", offline=args.offline)
    pairs = read_cited_pairs()
    kinds = {p["ident"]: split_identifier(p["ident"]) for p in pairs}
    pmids = sorted({bare for kind, bare in kinds.values() if kind == "PMID"})
    ncts = sorted({bare for kind, bare in kinds.values() if kind == "NCT"})
    pubmed = fetch_pubmed(pmids) if pmids else {}
    trials = {n: fetch_trial(n) for n in ncts}
    records, rows = check(pairs, gene_terms(), pubmed, trials)
    write_csv(OUT_RECORDS, records)
    write_csv(OUT_ROWS, rows)
    print("records:", records["check_result"].value_counts().to_dict(), "| rows and records:", rows["check_result"].value_counts().to_dict())
    quotes = rows[rows["quote_in_record"] != ""]["quote_in_record"].value_counts().to_dict()
    problems = unfound_quotes(pairs, rows)
    print("quotes of the curated additions, the audit notes and the audit exclusions:", quotes or "none", "|", "all found" if not problems else f"{len(problems)} not found")
    if problems:
        raise SystemExit("\n".join(problems))


if __name__ == "__main__":
    main()
