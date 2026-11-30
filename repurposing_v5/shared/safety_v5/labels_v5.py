#!/usr/bin/env python3
"""Reading the US drug labels of the openFDA export (rules: `SAFETY_RULES_V5.md`, section 8).

What this module does, in order.
1. `iter_label_records(zip_path)` streams the label records of one export file without holding the file in memory.
2. `label_identity(record)` gives the substances of a label (distinct names and distinct UNII codes) and its names, so that a label with more than one substance is never used.
3. `LabelIndex` receives every record of every file once, matches a single-substance label to the drug groups of the library by exact equality of normalised names at two
   levels (`NameIndex`), keeps for each group and level the most recent label (a prescription label first), and counts the single-substance labels and those with a boxed warning.
4. `extract_flags(record, lexicon)` reads the flags of one label with the fixed lexicons of `lexicon_v5.csv` and keeps a short quote (at most 25 words) for each flag.

Nothing here reads the network or writes a file.
The matching is exact equality at each level; there is no fuzzy matching, and the first level at which a single-substance label exists is the level that a group uses.
"""
from __future__ import annotations

import codecs
import csv
import json
import re
import sys
import zipfile
from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
MAX_QUOTE_WORDS = 25
LEXICON_CSV = HERE / "lexicon_v5.csv"

ORGANS = ("LIVER", "KIDNEY", "HEART", "BLOOD", "BRAIN", "MUSCLE", "EYE", "BONE", "SKIN")
LEVELS = ("exact", "salt_free")



# ---------------------------------------------------------------------------------------------
# names
# ---------------------------------------------------------------------------------------------
def _v4_names():
    """The normalisation functions of the frozen version 4 module (imported without writing bytecode into version 4)."""
    previous = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    shared = str(HERE.parents[2] / "repurposing_v4" / "shared")
    sys.path.insert(0, shared)
    try:
        import drug_safety_v4 as ds
    finally:
        sys.path.remove(shared)
        sys.dont_write_bytecode = previous
    return ds


_DS = None


def ds_module():
    global _DS
    if _DS is None:
        _DS = _v4_names()
    return _DS


def name_levels(name: str) -> tuple[str, str]:
    """(exact, salt_free) normalised forms of a drug name.

    exact: lower case, no markup, hyphens as blanks, no punctuation (`norm_drug_name` of version 4).
    salt_free: the exact form without salt and hydrate words (`strip_salts` of version 4); the exact form when nothing is left, or when only "atom" is left.
    No stereo descriptor is dropped: enantiomers and epimers are different drugs, and the version 4 grouping keeps them apart."""
    ds = ds_module()
    exact = ds.norm_drug_name(name)
    salt_free = ds.strip_salts(name)
    if not salt_free or salt_free == "atom":
        salt_free = exact
    return exact, salt_free


class NameIndex:
    """The names of the forms of every drug group, for exact matching at two levels.

    A name matches a group at the level `exact` when it equals a name of a form of the group.
    It matches at the level `salt_free` when its form without salt words equals that of a name of the group and exactly one of the two names has salt words:
    a bare drug name matches a salt form of the same drug, and two salts (sodium phosphate and potassium phosphate) are never taken for each other."""

    def __init__(self, group_names: dict[str, list[str]]):
        self.exact: dict[str, set[str]] = {}
        self.salt_free: dict[str, set[tuple[str, bool]]] = {}
        for group, names in group_names.items():
            for name in names:
                exact, free = name_levels(name)
                if exact:
                    self.exact.setdefault(exact, set()).add(group)
                if free:
                    self.salt_free.setdefault(free, set()).add((group, exact != free))

    def matches(self, name: str) -> list[tuple[str, str]]:
        """(level, group) pairs that a name matches, the exact level first, each level in the order of the group keys."""
        exact, free = name_levels(name)
        found = [("exact", group) for group in sorted(self.exact.get(exact, ()))]
        has_salt = exact != free
        found += [("salt_free", group) for group in sorted({g for g, row_has_salt in self.salt_free.get(free, ()) if row_has_salt != has_salt})]
        return found


# ---------------------------------------------------------------------------------------------
# streaming the export
# ---------------------------------------------------------------------------------------------
def iter_label_records(zip_path: str | Path, chunk_size: int = 1 << 23) -> Iterator[dict]:
    """The label records of one export file (a zip with one JSON file that holds `{"meta": ..., "results": [...]}`), one at a time.

    The JSON text is read in chunks and each record is decoded where it starts, so that a file of a gigabyte is never held as a whole."""
    decoder = json.JSONDecoder()
    start_rx = re.compile(r'"results"\s*:\s*\[')
    with zipfile.ZipFile(zip_path) as archive:
        members = [m for m in archive.namelist() if m.endswith(".json")]
        if len(members) != 1:
            raise ValueError(f"{zip_path}: expected one JSON file, found {members}")
        with archive.open(members[0]) as handle:
            incremental = codecs.getincrementaldecoder("utf-8")(errors="replace")
            buffer = ""

            def fill() -> bool:
                nonlocal buffer
                data = handle.read(chunk_size)
                if not data:
                    buffer += incremental.decode(b"", final=True)
                    return False
                buffer += incremental.decode(data)
                return True

            while True:
                found = start_rx.search(buffer)
                if found:
                    position = found.end()
                    break
                if not fill():
                    raise ValueError(f"{zip_path}: no results array")
            while True:
                while True:
                    while position < len(buffer) and buffer[position] in " \r\n\t,":
                        position += 1
                    if position < len(buffer):
                        break
                    if not fill():
                        raise ValueError(f"{zip_path}: the JSON ended before the results array was closed")
                if buffer[position] == "]":
                    return
                try:
                    record, end = decoder.raw_decode(buffer, position)
                except json.JSONDecodeError:
                    if not fill():
                        raise ValueError(f"{zip_path}: the JSON ended inside a record") from None
                    continue
                yield record
                position = end
                if position > chunk_size:
                    buffer = buffer[position:]
                    position = 0


# ---------------------------------------------------------------------------------------------
# one label
# ---------------------------------------------------------------------------------------------
def _first(openfda: dict, key: str) -> list[str]:
    value = openfda.get(key) or []
    return [str(v) for v in value] if isinstance(value, list) else [str(value)]


@dataclass(frozen=True)
class LabelIdentity:
    set_id: str
    version: int
    effective_time: str
    product_types: tuple[str, ...]
    substances: tuple[str, ...]        # distinct substance names (exact normalised form)
    n_substances: int                  # the larger of the numbers of distinct names and distinct UNII codes
    generic_names: tuple[str, ...]
    brand_names: tuple[str, ...]
    epc: tuple[str, ...]

    @property
    def is_single_substance(self) -> bool:
        return self.n_substances == 1

    @property
    def is_prescription(self) -> bool:
        return any("PRESCRIPTION" in p.upper() for p in self.product_types)


def label_identity(record: dict) -> LabelIdentity | None:
    """The identity of a label, or None when the record has no `openfda` block or no substance name (it cannot be matched to a drug)."""
    openfda = record.get("openfda")
    if not isinstance(openfda, dict):
        return None
    substance_names = _first(openfda, "substance_name")
    if not substance_names:
        return None
    ds = ds_module()
    names = sorted({ds.norm_drug_name(n) for n in substance_names if ds.norm_drug_name(n)})
    unii = {u.strip().upper() for u in _first(openfda, "unii") if u.strip()}
    try:
        version = int(str(record.get("version", "0")).strip() or 0)
    except ValueError:
        version = 0
    return LabelIdentity(
        set_id=str(record.get("set_id", "")), version=version, effective_time=str(record.get("effective_time", "")),
        product_types=tuple(_first(openfda, "product_type")), substances=tuple(names), n_substances=max(len(names), len(unii)),
        generic_names=tuple(_first(openfda, "generic_name")), brand_names=tuple(_first(openfda, "brand_name")),
        epc=tuple(sorted({e.strip() for e in _first(openfda, "pharm_class_epc") if e.strip()})),
    )


_COMBINATION_RX = re.compile(r"\b(?:and|with|plus)\b|[/+&]", re.IGNORECASE)
_NOT_A_MOIETY = frozenset({"acid", "atom"})


def moiety_tokens(substance: str) -> set[str]:
    """The words of a normalised substance name that name the drug: without salt and hydrate words and without "acid"; every word when nothing else is left."""
    ds = ds_module()
    words = substance.split()
    salt_words = {w for w in words if ds.SALT_WORDS_RX.fullmatch(w)}
    kept = {w for w in words if w not in salt_words and w not in _NOT_A_MOIETY}
    return kept or set(words)


def names_agree(identity: LabelIdentity) -> bool:
    """The brand and generic check of the rules: a generic or brand name of the label contains a word that names the substance, and no generic name lists several substances.

    A label whose names say nothing about its one substance (a sunscreen, a hand sanitiser) is not used, and neither is a label whose generic name is a combination ("A and B")."""
    if not identity.is_single_substance:
        return False
    ds = ds_module()
    if any(_COMBINATION_RX.search(g) for g in identity.generic_names):
        return False
    name_words = {w for n in (*identity.generic_names, *identity.brand_names) for w in ds.norm_drug_name(n).split()}
    return bool(moiety_tokens(identity.substances[0]) & name_words)


def sort_key(identity: LabelIdentity) -> tuple:
    """Larger is better: a prescription label, then the latest effective date, then the highest version, then the set identifier."""
    return (1 if identity.is_prescription else 0, identity.effective_time, identity.version, identity.set_id)


# ---------------------------------------------------------------------------------------------
# the lexicons
# ---------------------------------------------------------------------------------------------
@dataclass
class Lexicon:
    organ: dict[str, re.Pattern]
    pediatric: list[re.Pattern]
    narrow: list[re.Pattern]
    narrow_negation: re.Pattern
    pregnancy: list[re.Pattern]
    pregnancy_negation: re.Pattern
    pediatric_not_established: re.Pattern
    hepatic_context: re.Pattern
    hepatic_restriction: re.Pattern
    hepatic_dose_context: re.Pattern
    sections: dict[str, tuple[str, ...]]
    terms: dict[str, list[str]] = field(default_factory=dict)


def term_pattern(terms: list[str]) -> re.Pattern:
    """A pattern for a list of terms: whole words, a trailing `*` makes a word stem, case-insensitive."""
    parts = []
    for term in sorted(set(terms), key=lambda t: (-len(t), t)):
        stem = term.endswith("*")
        body = re.escape(term.rstrip("*")).replace(r"\ ", r"\s+")
        parts.append(body + (r"\w*" if stem else r"\b"))
    return re.compile(r"\b(?:" + "|".join(parts) + ")", re.IGNORECASE)


def load_lexicon(path: str | Path = LEXICON_CSV) -> Lexicon:
    with open(path, encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    by_id: dict[str, list[tuple[str, str]]] = {}
    for row in rows:
        by_id.setdefault(row["lexicon_id"], []).append((row["kind"], row["value"]))
    terms = {lid: [v for k, v in items if k == "term"] for lid, items in by_id.items() if any(k == "term" for k, _ in items)}
    def regexes(lid: str) -> list[re.Pattern]:
        return [re.compile(v, re.IGNORECASE) for k, v in by_id[lid] if k == "regex"]
    return Lexicon(
        organ={lid.removeprefix("ORGAN_"): term_pattern(t) for lid, t in terms.items() if lid.startswith("ORGAN_")},
        pediatric=regexes("PEDIATRIC_WARNING"), narrow=regexes("NARROW_MARGIN"), narrow_negation=regexes("NARROW_MARGIN_NEGATION")[0],
        pregnancy=regexes("PREGNANCY_NOTE"), pregnancy_negation=regexes("PREGNANCY_NOTE_NEGATION")[0], pediatric_not_established=regexes("PEDIATRIC_NOT_ESTABLISHED")[0],
        hepatic_context=regexes("HEPATIC_IMPAIRMENT_CONTEXT")[0], hepatic_restriction=regexes("HEPATIC_IMPAIRMENT_RESTRICTION")[0],
        hepatic_dose_context=regexes("HEPATIC_IMPAIRMENT_DOSE_CONTEXT")[0],
        sections={lid: tuple(v.split(";")) for lid, items in by_id.items() if lid.startswith("SECTIONS_") for k, v in items if k == "sections"},
        terms=terms,
    )


# ---------------------------------------------------------------------------------------------
# quotes and flags
# ---------------------------------------------------------------------------------------------
def word_count(text: str) -> int:
    return len(text.split())


def cut_quote(text: str, start: int, end: int, max_words: int = MAX_QUOTE_WORDS) -> str:
    """The words of `text` around the span [start, end), at most `max_words` words, starting a little before the span; the span itself is cut when it is longer."""
    tokens = [(m.start(), m.end()) for m in re.finditer(r"\S+", text)]
    if not tokens:
        return ""
    first = next((i for i, (_, e) in enumerate(tokens) if e > start), len(tokens) - 1)
    last = next((i for i in range(len(tokens) - 1, -1, -1) if tokens[i][0] < end), first)
    last = max(last, first)
    span = last - first + 1
    if span >= max_words:
        a, b = first, first + max_words - 1
    else:
        spare = max_words - span
        before = min(first, max(spare // 3, 0) if spare > 2 else spare)
        a = first - before
        b = min(len(tokens) - 1, last + (spare - before))
        a = max(0, a - max(0, (spare - before) - (b - last)))      # when the text ends early, take more words from before the span
    return text[tokens[a][0]:tokens[b][1]]


_SENTENCE_BOUNDARY_RX = re.compile(r"(?<=[.;])\s+(?=[A-Z0-9(])|\(\s*\d+(?:\.\d+)?(?:\s*[,;]\s*\d+(?:\.\d+)?)*\s*\)")


def sentences_of(text: str) -> list[str]:
    """The sentences of a one-line label text, as exact pieces of it: a sentence ends after a full stop or a semicolon that a capital letter, a digit or a bracket follows, and at a
    section reference such as ( 8.7 ), which the highlights of a label put between their items."""
    pieces, start = [], 0
    for match in _SENTENCE_BOUNDARY_RX.finditer(text):
        pieces.append(text[start:match.start()])
        start = match.end()
    pieces.append(text[start:])
    return [piece for piece in pieces if piece.strip()]


def squash(text: str) -> str:
    return " ".join(text.split())


def section_text(record: dict, field_name: str) -> str:
    """The text of a label field as one line (the field is a list of strings), or an empty string."""
    value = record.get(field_name)
    if value is None:
        return ""
    if isinstance(value, list):
        return squash(" ".join(str(v) for v in value))
    return squash(str(value))


@dataclass(frozen=True)
class Flag:
    flag_id: str
    section: str
    quote: str


def _first_match(patterns: list[re.Pattern], text: str, negation: re.Pattern | None = None, window: int = 40):
    """The first match of any pattern that is not negated: a match is ignored when the negation pattern is found in the `window` characters before it."""
    for pattern in patterns:
        for match in pattern.finditer(text):
            if negation is not None and negation.search(text[max(0, match.start() - window):match.start()]):
                continue
            return match
    return None


def extract_flags(record: dict, lexicon: Lexicon) -> dict[str, Flag]:
    """The label flags of one record by the fixed lexicons: a flag id and the first place where it was found, with a quote of at most 25 words."""
    flags: dict[str, Flag] = {}
    texts = {name: section_text(record, name) for name in sorted({f for fields in lexicon.sections.values() for f in fields} | {"use_in_specific_populations"})}

    boxed = texts.get("boxed_warning", "")
    if boxed:
        flags["BOXED_WARNING_LABEL"] = Flag("BOXED_WARNING_LABEL", "boxed_warning", cut_quote(boxed, 0, 1))

    for organ in ORGANS:
        pattern = lexicon.organ[organ]
        for name in lexicon.sections["SECTIONS_ORGAN"]:
            text = texts.get(name, "")
            match = pattern.search(text) if text else None
            if match:
                flags[f"LABEL_ORGAN_{organ}"] = Flag(f"LABEL_ORGAN_{organ}", name, cut_quote(text, match.start(), match.end()))
                break

    if "LABEL_ORGAN_LIVER" not in flags:
        for name in lexicon.sections["SECTIONS_HEPATIC_IMPAIRMENT"]:
            text = texts.get(name, "")
            if not text:
                continue
            hit = None
            for sentence in sentences_of(text):
                context = lexicon.hepatic_context.search(sentence)
                if not context:
                    continue
                restricted = [m for m in lexicon.hepatic_restriction.finditer(sentence) if not lexicon.hepatic_dose_context.search(sentence[max(0, m.start() - 40):m.start()])]
                if restricted:
                    hit = (sentence, context)
                    break
            if hit:
                flags["LABEL_ORGAN_LIVER"] = Flag("LABEL_ORGAN_LIVER", name, cut_quote(hit[0], hit[1].start(), hit[1].end()))
                break

    for name in lexicon.sections["SECTIONS_PEDIATRIC"]:
        text = texts.get(name, "")
        match = _first_match(lexicon.pediatric, text) if text else None
        if match:
            flags["PEDIATRIC_WARNING"] = Flag("PEDIATRIC_WARNING", name, cut_quote(text, match.start(), match.end()))
            break

    for name in lexicon.sections["SECTIONS_NARROW_MARGIN"]:
        text = texts.get(name, "")
        match = _first_match(lexicon.narrow, text, lexicon.narrow_negation) if text else None
        if match:
            flags["NARROW_MARGIN_LABEL"] = Flag("NARROW_MARGIN_LABEL", name, cut_quote(text, match.start(), match.end()))
            break

    for name in lexicon.sections["SECTIONS_PREGNANCY"]:
        text = texts.get(name, "")
        match = _first_match(lexicon.pregnancy, text, lexicon.pregnancy_negation, 80) if text else None
        if match:
            flags["NOTE_PREGNANCY"] = Flag("NOTE_PREGNANCY", name, cut_quote(text, match.start(), match.end()))
            break

    for name in lexicon.sections["SECTIONS_PEDIATRIC_NOT_ESTABLISHED"]:
        text = texts.get(name, "")
        match = lexicon.pediatric_not_established.search(text) if text else None
        if match:
            flags["NOTE_PEDIATRIC_NOT_ESTABLISHED"] = Flag("NOTE_PEDIATRIC_NOT_ESTABLISHED", name, cut_quote(text, match.start(), match.end()))
            break
    return flags


# ---------------------------------------------------------------------------------------------
# the index of a library against the export
# ---------------------------------------------------------------------------------------------
@dataclass
class Chosen:
    """The most recent single-substance label of a group at one level, with its flags."""
    identity: LabelIdentity
    flags: dict[str, Flag]


@dataclass
class GroupLevel:
    n_labels: int = 0
    n_boxed: int = 0
    chosen: Chosen | None = None
    chosen_key: tuple | None = None
    boxed: tuple | None = None           # (sort key, set id, quote) of the most recent label with a boxed warning
    epc: set = field(default_factory=set)


@dataclass
class ScanCounts:
    records: int = 0
    with_substance: int = 0
    single_substance: int = 0
    single_names_agree: int = 0
    matched: int = 0
    rejected_generic_mismatch: int = 0


class LabelIndex:
    """Matches the single-substance labels of the export to the drug groups of a library.

    `group_names` maps a group key to the names of all its forms.
    A label is matched to a group at each level of `NameIndex` where the name of its one substance matches a name of the group;
    every level is kept, and `result(group)` gives the first level with a label."""

    def __init__(self, group_names: dict[str, list[str]], lexicon: Lexicon):
        self.lexicon = lexicon
        self.names = NameIndex(group_names)
        self.state: dict[tuple[str, str], GroupLevel] = {}
        self.counts = ScanCounts()

    def add(self, record: dict) -> None:
        self.counts.records += 1
        identity = label_identity(record)
        if identity is None:
            return
        self.counts.with_substance += 1
        if not identity.is_single_substance:
            return
        self.counts.single_substance += 1
        if not names_agree(identity):
            self.counts.rejected_generic_mismatch += 1
            return
        self.counts.single_names_agree += 1
        targets = self.names.matches(identity.substances[0])
        if not targets:
            return
        self.counts.matched += 1
        key = sort_key(identity)
        has_boxed = bool(section_text(record, "boxed_warning"))
        flags_cache: dict[str, Flag] | None = None
        for level, group in targets:
            slot = self.state.setdefault((group, level), GroupLevel())
            slot.n_labels += 1
            slot.epc.update(identity.epc)
            if has_boxed:
                slot.n_boxed += 1
                if slot.boxed is None or key > slot.boxed[0]:
                    boxed_text = section_text(record, "boxed_warning")
                    slot.boxed = (key, identity.set_id, cut_quote(boxed_text, 0, 1))
            if slot.chosen_key is None or key > slot.chosen_key:
                if flags_cache is None:
                    flags_cache = extract_flags(record, self.lexicon)
                slot.chosen = Chosen(identity, flags_cache)
                slot.chosen_key = key

    def result(self, group: str) -> tuple[str, GroupLevel] | None:
        """(level, state) of the first level at which the group has a single-substance label, or None."""
        for level in LEVELS:
            slot = self.state.get((group, level))
            if slot is not None and slot.n_labels:
                return level, slot
        return None
