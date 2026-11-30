"""Vocabulary, level rule, text checks and packet format of the blind grading step (protocol sections 8.1 and 8.2).

A grader reads a packet of records of one gene and disease form and writes one row for each intervention that a record links to that gene or disorder.
This module holds what every other module of the step shares: the allowed values of the row fields, the rule that gives the evidence level from the
study design, the direction and the kind of outcome (`e_level_from`), the text normalisations behind the hard checks, and the reading and rendering of a packet.
It uses the standard library only, so that this file and `validate_grades_v5.py` can be copied alone into the folder of a grader for a self-check.
It names no gene, no treatment and no lead.
"""
from __future__ import annotations

import gzip
import html
import json
import math
import re
import unicodedata
from pathlib import Path

SCHEMA_VERSION = 1

# ---------------------------------------------------------------------------------------------
# allowed values of the row fields (the design words, strongest first, are those of `atlas_v5/ordering_v5.py`; a test compares them)
# ---------------------------------------------------------------------------------------------
KINDS = ("approved drug", "investigational", "nutrient", "diet", "biologic", "gene or cell therapy", "combination")
SCOPES = ("cause", "symptom", "general care")
DESIGNS = (
    "guideline or consensus", "trial with results", "cohort of 5 or more", "case report or small series", "trial without results", "patient cells or disease model",
    "mechanism only", "review or hypothesis", "none",
)
DIRECTIONS = ("benefit", "no benefit", "harm", "mixed", "not stated")
OUTCOME_KINDS = ("clinical", "biochemical", "cellular", "none")
NEGATIVE_TYPES = ("harm", "futility in a controlled trial", "documented mechanistic reason", "non-response in some patients", "no effect on one organ", "none", "conflicting")
E_LEVELS = ("E0", "E1", "E2", "E3", "E4", "E5")
CONTRA_VALUES = ("strong", "weak", "none")

ENUMS = {
    "kind": KINDS, "scope": SCOPES, "design": DESIGNS, "direction": DIRECTIONS, "outcome_kind": OUTCOME_KINDS,
    "negative_evidence_type": NEGATIVE_TYPES, "e_level": E_LEVELS, "contra_evidence": CONTRA_VALUES,
}
ROW_FIELDS = (
    "gene", "form", "record_id", "intervention", "kind", "scope", "design", "direction", "outcome_kind", "n_treated", "variants_concerned",
    "negative_evidence_type", "e_level", "contra_evidence", "quote",
)
RECORD_LINE_FIELDS = ("gene", "form", "record_id", "no_intervention")
# the fields of a row that the third grader sees for the rows of the two earlier graders (the place is given by the packet)
REVIEW_FIELDS = tuple(f for f in ROW_FIELDS if f not in ("gene", "form", "record_id"))

TYPED_NEGATIVES = ("harm", "futility in a controlled trial", "documented mechanistic reason")   # these move a pair to the tried-or-avoid table (protocol section 10)
NEGATIVE_DIRECTIONS = ("harm", "no benefit", "mixed")
MAX_QUOTE_WORDS = 25
MAX_INTERVENTION_CHARS = 200
COHORT_MIN_TREATED = 5
MENTION_LEVEL = "E1"                 # a row that fails a hard check is a mention at most
TOKEN_CHARS = 3.5                    # characters per token used for the size of a batch; the English and biomedical text of a record is about 3.5 to 4.5, so this over-counts a little


def level_number(e_level: str) -> int:
    return E_LEVELS.index(e_level)


def e_level_from(design: str, direction: str, outcome_kind: str) -> str:
    """The evidence level that the rubric gives to a row, from its design, direction and kind of outcome.

    The rubric (`repurposing_v3/litcheck/RUBRIC.md`) in the words of the design vocabulary:
    E5 is a guideline or consensus recommendation, an interventional trial with reported results, or a cohort of at least 5 treated patients with outcome reporting,
    each reporting benefit, and benefit means a clinical or biochemical improvement, even partial (so the direction `mixed` counts);
    E4 is a case report or small series with any outcome, and a registered trial without reported results (design `trial without results`, E4 whatever the direction, because
    no outcome is reported; the direction stays `not stated` and the outcome `none`);
    a trial or a cohort that reports no benefit or harm is evidence in patients but not benefit, so it is E4;
    E3 is patient cells or a disease model tested with the intervention; E2 is mechanism only; E1 is a review or hypothesis; E0 is nothing.
    A guideline that does not state a direction cannot establish anything and is E1.
    """
    for name, value, allowed in (("design", design, DESIGNS), ("direction", direction, DIRECTIONS), ("outcome_kind", outcome_kind, OUTCOME_KINDS)):
        if value not in allowed:
            raise ValueError(f"{name} {value!r} is not one of {allowed}")
    if design == "none":
        return "E0"
    if design == "review or hypothesis":
        return "E1"
    if design == "mechanism only":
        return "E2"
    if design == "patient cells or disease model":
        return "E3"
    if design in ("case report or small series", "trial without results"):
        return "E4"
    benefit = direction in ("benefit", "mixed")
    if design == "guideline or consensus":
        if benefit:
            return "E5"
        return "E1" if direction == "not stated" else "E4"
    # a trial with results or a cohort of 5 or more
    if benefit and outcome_kind in ("clinical", "biochemical"):
        return "E5"
    return "E4"


def is_negative_row(row: dict) -> bool:
    """A negative row: a direction of harm, no benefit or mixed, or any typed negative evidence."""
    return row.get("direction") in NEGATIVE_DIRECTIONS or row.get("negative_evidence_type") not in (None, "none")


# ---------------------------------------------------------------------------------------------
# text normalisation
# ---------------------------------------------------------------------------------------------
_BLANKS_RE = re.compile(r"\s+")
_NON_ALNUM_RE = re.compile(r"[^a-z0-9]+")
_DASH_CHARS = "\u2010\u2011\u2012\u2013\u2014\u2015\u2212\ufe58\ufe63\uff0d"
_FOLD = {ord(c): "-" for c in _DASH_CHARS}
_FOLD.update({
    ord("\u2018"): "'", ord("\u2019"): "'", ord("\u201a"): "'", ord("\u201b"): "'", ord("\u2032"): "'",
    ord("\u201c"): '"', ord("\u201d"): '"', ord("\u201e"): '"', ord("\u201f"): '"', ord("\u00ab"): '"', ord("\u00bb"): '"',
    ord("\u00ad"): None, ord("\u200b"): None,
})


_GREEK = {
    "\u03b1": "alpha", "\u03b2": "beta", "\u03b3": "gamma", "\u03b4": "delta", "\u03b5": "epsilon", "\u03b6": "zeta", "\u03b7": "eta", "\u03b8": "theta",
    "\u03ba": "kappa", "\u03bb": "lambda", "\u03bc": "mu", "\u03bd": "nu", "\u03be": "xi", "\u03c0": "pi", "\u03c1": "rho", "\u03c3": "sigma", "\u03c2": "sigma",
    "\u03c4": "tau", "\u03c6": "phi", "\u03c7": "chi", "\u03c8": "psi", "\u03c9": "omega",
}
_GREEK_TABLE = {ord(letter): name for letter, name in _GREEK.items()} | {ord(letter.upper()): name for letter, name in _GREEK.items()}


def text_norm(text: str | None) -> str:
    """Lower case, accents removed, every run of other characters one blank, one blank at each end (as in `litcheck/code/common_v5.py`).

    Hyphens, commas, slashes and brackets become blanks, so 'PMM2-CDG' and 'PMM2 CDG' are equal and a whole-word test is a plain substring test.
    One difference from `common_v5.text_norm`: a Greek letter is spelled out (alpha, beta ...) instead of being dropped, as PubMed does, so that the
    alpha-1,4-galactosyltransferase of a term table is found in a text that writes the letter.
    """
    if not text:
        return " "
    plain = unicodedata.normalize("NFKD", html.unescape(text)).translate(_GREEK_TABLE).encode("ascii", "ignore").decode("ascii").lower()
    return " " + _NON_ALNUM_RE.sub(" ", plain).strip() + " "


def contains_term(norm_text: str, term: str) -> bool:
    """True when the term occurs in the normalised text as whole words."""
    norm_term = text_norm(term).strip()
    return bool(norm_term) and f" {norm_term} " in norm_text


def exact_norm(text: str | None) -> str:
    """The comparison of the registered check: blanks collapsed and case folded, nothing else."""
    return _BLANKS_RE.sub(" ", text or "").strip().casefold()


def fold_text(text: str | None) -> str:
    """`exact_norm` after Unicode compatibility forms (non-breaking space, superscripts, ligatures), dash and quote variants and invisible characters are folded.

    A model that copies a passage often writes a plain hyphen for a dash or a straight quote for a typographic one; the words stay the same.
    """
    folded = unicodedata.normalize("NFKC", text or "").translate(_FOLD)
    return exact_norm(folded)


def word_count(text: str) -> int:
    return len(text.split())


def approx_tokens(text: str) -> int:
    return math.ceil(len(text) / TOKEN_CHARS)


# ---------------------------------------------------------------------------------------------
# records and packets
# ---------------------------------------------------------------------------------------------
def record_fields(record: dict) -> list[tuple[str, str]]:
    """The (label, text) fields of a packet record, as shown to the grader and as searched for a quote."""
    return [(str(label), str(text)) for label, text in record.get("fields", []) if text]


def record_text(record: dict) -> str:
    return " . ".join(text for _, text in record_fields(record))


def quote_match(quote: str, record: dict) -> str:
    """'exact' when the quote is found in one field of the record after whitespace and case normalisation, 'folded' when it is found only after
    `fold_text`, and '' when it is not found.  A quote never spans two fields."""
    exact_quote = exact_norm(quote)
    if not exact_quote:
        return ""
    fields = record_fields(record)
    if any(exact_quote in exact_norm(text) for _, text in fields):
        return "exact"
    folded_quote = fold_text(quote)
    if folded_quote and any(folded_quote in fold_text(text) for _, text in fields):
        return "folded"
    return ""


def record_names_unit(record: dict, unit: dict) -> bool:
    """The record names the gene or its disorder: one of the names of the unit (the used terms of the term table) occurs as whole words."""
    norm = text_norm(record_text(record))
    return any(contains_term(norm, name) for name in list(unit.get("gene_names", [])) + list(unit.get("disease_names", [])))


# a name that a grader lists for an intervention: the whole text, its parts and the words in brackets; the forms without a salt, without a leading L-, D- or DL- and without a charge
SALT_WORDS = frozenset({
    "hydrochloride", "dihydrochloride", "trihydrochloride", "hydrobromide", "hydroiodide", "hydrofluoride", "sulfate", "sulphate", "bisulfate", "disulfate",
    "phosphate", "diphosphate", "monophosphate", "sodium", "disodium", "trisodium", "potassium", "dipotassium", "calcium", "magnesium", "lithium", "zinc",
    "acetate", "diacetate", "citrate", "tartrate", "bitartrate", "maleate", "mesylate", "besylate", "tosylate", "fumarate", "succinate", "lactate",
    "gluconate", "nitrate", "bromide", "chloride", "dichloride", "trichloride", "iodide", "oxalate", "benzoate", "palmitate", "stearate", "pamoate",
    "napsylate", "edisylate", "esylate", "isethionate", "hydrate", "monohydrate", "dihydrate", "trihydrate", "tetrahydrate", "pentahydrate",
    "hexahydrate", "heptahydrate", "hemihydrate", "sesquihydrate", "anhydrous", "hydroxide", "carbonate", "bicarbonate", "oxide", "propionate", "valerate",
    "decanoate", "enanthate", "cypionate", "hemifumarate", "hemitartrate", "hemisulfate",
})
LEADING_STEREO = frozenset({"l", "d", "dl"})
GENERIC_WORDS = frozenset({
    "therapy", "treatment", "supplement", "supplements", "supplementation", "diet", "drug", "drugs", "patients", "patient", "cells", "cell", "oral", "dose",
    "the", "and", "with", "of", "for", "in", "or", "a", "an", "to", "no", "not",
})
MIN_LISTED_LETTERS = 2        # a name that the grader lists may be an abbreviation of two letters
MIN_DERIVED_LETTERS = 4       # a form that is derived from a name (without salt, stereo prefix or charge) must keep four letters, as in the harvest
_CHARGE_RE = re.compile(r"\(\s*\d*\s*[+\-\u2212\u2013]\s*\)")
_SYNONYM_SPLIT_RE = re.compile(r"\s*(?:;|\||\s/\s)\s*")                       # names of one intervention
_COMBINATION_SPLIT_RE = re.compile(r"\s*(?:\+|&|\sand\s|\splus\s)\s*", re.IGNORECASE)   # the parts of a combination
_BRACKET_RE = re.compile(r"[(\[]([^()\[\]]*)[)\]]")


def _letters(text: str) -> int:
    return sum(c.isalpha() for c in text)


def _derived_forms(name: str) -> list[str]:
    tokens = text_norm(_CHARGE_RE.sub("", name)).split()
    forms = [tokens]
    stripped = list(tokens)
    while len(stripped) > 1 and stripped[-1] in SALT_WORDS:
        stripped = stripped[:-1]
    if stripped != tokens:
        forms.append(stripped)
    out: list[str] = []
    for form in forms:
        if len(form) > 1 and form[0] in LEADING_STEREO:
            form = form[1:]
        if form and _letters("".join(form)) >= MIN_DERIVED_LETTERS and " ".join(form) not in out:
            out.append(" ".join(form))
    return out


def _names_of_text(text: str) -> list[str]:
    """The names of one intervention: the whole text, the pieces between semicolons, bars and spaced slashes, the words in brackets and the text outside them,
    and from each name the forms without a salt word, without a leading L-, D- or DL- and without a charge (when they keep four letters)."""
    parts = [text]
    for piece in _SYNONYM_SPLIT_RE.split(text):
        parts.append(piece)
    for piece in list(parts):
        parts += _BRACKET_RE.findall(piece)
        outside = _BRACKET_RE.sub(" ", piece)
        if outside.strip() and outside != piece:
            parts.append(outside)
    names: list[str] = []
    for part in parts:
        norm = text_norm(part).strip()
        if not norm or _letters(norm) < MIN_LISTED_LETTERS or norm in GENERIC_WORDS:
            continue
        for form in [norm] + _derived_forms(part):
            if form not in names:
                names.append(form)
    return names


def entity_names(intervention: str) -> list[str]:
    """The names that make two rows one intervention.

    A combination ('A plus B') is its own intervention and is not the same as A or B: besides the names of its text it has one name made from its parts
    (the shortest name of each part, in alphabetical order, joined by plus signs), so 'A plus B' and 'B and A' are one intervention.
    """
    names = _names_of_text(intervention)
    parts = [part for part in _COMBINATION_SPLIT_RE.split(intervention) if text_norm(part).strip()]
    if len(parts) >= 2:
        keys = []
        for part in parts:
            part_names = _names_of_text(part)
            if not part_names:
                return names
            keys.append(min(part_names, key=lambda n: (len(n), n)))
        names.append("+" + "+".join(sorted(keys)))
    return names


def candidate_names(intervention: str) -> list[str]:
    """The normalised names under which the quote of a row may name its intervention (the 'listed synonyms').

    A grader writes the intervention as it is written in the record and may list more than one name: separated by a semicolon, a bar or a spaced slash,
    or in brackets, for example 'D-xylose (D-Xyl)'.  For a combination ('A plus B', 'A and B', 'A + B') the names of every part count as well, so that a quote
    that names one part of the combination names the intervention.
    """
    names = list(entity_names(intervention))
    for part in _COMBINATION_SPLIT_RE.split(intervention):
        for name in _names_of_text(part):
            if name not in names:
                names.append(name)
    return names


def quote_names_intervention(quote: str, intervention: str) -> bool:
    norm = text_norm(quote)
    return any(f" {name} " in norm for name in candidate_names(intervention))


def intervention_key(intervention: str) -> str:
    """The normalised whole text of an intervention name."""
    return text_norm(intervention).strip()


def same_intervention(a: str, b: str) -> bool:
    """Two intervention texts are the same intervention when they share a name (see `entity_names`)."""
    return bool(set(entity_names(a)) & set(entity_names(b)))


def canonical_record_id(raw) -> str:
    """'PMID:123' for a PubMed identifier (a bare number is read as a PMID), 'NCT01234567' for a trial; an empty text when it is neither."""
    text = str(raw or "").strip().upper().replace(" ", "")
    match = re.fullmatch(r"(?:PMID:?)?(\d{1,9})", text)
    if match:
        return f"PMID:{int(match.group(1))}"
    match = re.fullmatch(r"NCT\d{8}", text)
    return match.group(0) if match else ""


def unit_key(gene: str, form: str) -> tuple[str, str]:
    """The key under which a gene and form is looked up: blanks collapsed and case folded."""
    return exact_norm(gene), exact_norm(form)


# ---------------------------------------------------------------------------------------------
# reading and rendering a packet (a batch file is gzip-compressed JSON lines: one batch line, then one line per unit)
# ---------------------------------------------------------------------------------------------
def read_batch(path: str | Path) -> tuple[dict, list[dict]]:
    """(batch header, units) of a batch file (`.jsonl.gz` or plain `.jsonl`)."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as handle:
        lines = [json.loads(line) for line in handle if line.strip()]
    if not lines or lines[0].get("type") != "batch":
        raise ValueError(f"{path.name}: the first line is not a batch header")
    header, units = lines[0], lines[1:]
    for unit in units:
        if unit.get("type") != "unit":
            raise ValueError(f"{path.name}: a line that is not a unit")
    return header, units


def unit_index(units: list[dict]) -> dict[tuple[str, str], dict]:
    index: dict[tuple[str, str], dict] = {}
    for unit in units:
        key = unit_key(unit["gene"], unit["form"])
        if key in index:
            raise ValueError(f"the unit {unit['gene']} {unit['form']} is twice in one batch")
        index[key] = unit
    return index


def record_index(unit: dict) -> dict[str, dict]:
    return {rec["id"]: rec for rec in unit["records"]}


def render_record(record: dict) -> str:
    types = "; ".join(record.get("types", []))
    head = f"[RECORD {record['id']} | {record.get('year') or 'no year'} | {record.get('journal') or 'no journal'}" + (f" | {types}" if types else "") + "]"
    lines = [head]
    fields = record_fields(record)
    for label, text in fields:
        lines.append(f"{label}: {text}")
    if not any(label in ("ABSTRACT", "SUMMARY") for label, _ in fields):
        lines.append("ABSTRACT: (the record has no abstract)")
    review = record.get("review")
    if review:
        lines.append("ROWS WRITTEN EARLIER BY TWO OTHER GRADERS (read the record yourself and write your own rows):")
        for label in ("A", "B"):
            lines.append(f"SET {label}:" + ("" if review.get(label) else " no rows"))
            for row in review.get(label, []):
                lines.append(json.dumps({k: row.get(k) for k in REVIEW_FIELDS}, ensure_ascii=False))
    return "\n".join(lines)


def render_unit(unit: dict, number: int, of: int) -> str:
    lines = [f"UNIT {number} OF {of}", f"GENE: {unit['gene']}", "NAMES OF THE GENE: " + "; ".join(unit.get("gene_names", [])), f"DISEASE FORM: {unit['form']}",
             "NAMES OF THE DISORDER: " + "; ".join(unit.get("disease_names", []))]
    if unit.get("inheritance"):
        lines.append(f"INHERITANCE OF THIS FORM: {unit['inheritance']}")
    if unit.get("symbol_note"):
        lines.append(f"NOTE: {unit['symbol_note']}")
    lines += [f"RECORDS IN THIS UNIT: {len(unit['records'])}", ""]
    for record in unit["records"]:
        lines += [render_record(record), ""]
    lines.append(f"END OF UNIT {number}")
    return "\n".join(lines)


def render_batch(header: dict, units: list[dict]) -> str:
    """The text that a grader reads: the same content as the batch file, one record after the other."""
    parts = [f"BATCH {header['batch_id']}", f"UNITS: {len(units)}; RECORDS: {sum(len(u['records']) for u in units)}", ""]
    for number, unit in enumerate(units, 1):
        parts += [render_unit(unit, number, len(units)), ""]
    parts.append(f"END OF BATCH {header['batch_id']}")
    return "\n".join(parts) + "\n"


def batch_tokens(units: list[dict]) -> int:
    return approx_tokens(render_batch({"batch_id": "P1-0000"}, units))
