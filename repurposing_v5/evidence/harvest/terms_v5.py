"""Term tables per gene and disease form for the blind harvest (protocol section 8.1).

Inputs, and nothing else:
  `repurposing_v3/shared/cdg_gene_universe_v2.csv`   columns gene, gene_name, aliases, previous_symbols, phenotypes, nosology_2024, categories, inheritance
  `repurposing_v3/shared/cdg_gene_rescue_map.csv`    columns gene, mechanism_label, inheritance (the other columns are never read: `usecols` skips them)
A term is a gene symbol, a protein or gene name, a disease name, or a phrase made from the symbol ("<symbol> gene", "<symbol> deficiency").
No treatment, drug or nutrient word is read or written here.

Gene terms: the symbol, the official name, the previous symbols and the aliases.
  A bare token (symbol, previous symbol, alias) is measured on PubMed (see `synonyms_v5.ambiguity_call`).
  An ambiguous symbol is replaced by "<symbol> gene" (a gene term) and "<symbol> deficiency" (a disease term); an ambiguous alias or previous symbol is dropped,
  because the protein name and the disease names are already searched; a token with no PubMed record is dropped (the symbol itself is kept).
Disease terms: the form label ("PMM2-CDG", with a suffix such as "(ar)" removed), the letter-coded legacy name of a CDG type ("CDG-Ia" from
  "Congenital disorder of glycosylation, type Ia"), the cleaned phenotype names of the gene, and the head of a coded name ("Spastic paraplegia 26"
  from "Spastic paraplegia 26, autosomal recessive").
  Identifiers (OMIM, MONDO), class annotations "(Disorders of ...)" and brackets are removed.
  The generic CDG family names are never searched, and a name found in more than 2,000 PubMed records is too general to search alone.
  For a form with an "(ad)" or "(ar)" suffix, a name that says "recessive" or "AR" is left out of the dominant form, and the reverse.
"""
from __future__ import annotations

import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

CODE_DIR = Path(__file__).resolve().parents[1] / "litcheck" / "code"
if str(CODE_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_DIR))

from common_v5 import RESCUE_MAP_CSV, UNIVERSE_CSV, contains_term, text_norm  # noqa: E402
from synonyms_v5 import (  # noqa: E402
    MAX_DISEASE_TERM_HITS,
    MAX_DISEASE_TERMS,
    MAX_GENE_TERMS,
    MIN_ALIAS_LEN,
    AmbiguityCall,
    clean_term,
    symbol_phrases,
)

UNIVERSE_COLUMNS = ("gene", "gene_name", "aliases", "previous_symbols", "phenotypes", "nosology_2024", "categories", "inheritance")
RESCUE_COLUMNS = ("gene", "mechanism_label", "inheritance")

_ID_RE = re.compile(r"\(?\s*O?MIM\s*#?\s*:?\s*#?\s*\d{5,6}\s*\)?|MONDO\s*[:#]\s*\d+", re.IGNORECASE)
_ANNOTATION_RE = re.compile(r"\(\s*Disorders?\b(?:[^()]|\([^()]*\))*\)", re.IGNORECASE)      # a class note such as (Disorders of ...), with one level of brackets inside
_TRAILING_NUMBER_RE = re.compile(r"\s\d{5,6}\s*$")
_SPLIT_AFTER_ID_RE = re.compile(r"(?<=\d{5}\))\s*,\s*(?=[A-Z])")
_CDG_TYPE_RE = re.compile(r"^congenital disorders? of (?:de)?glycosylation,?\s*,?\s*type\s+([A-Za-z0-9]+)", re.IGNORECASE)
_GENERIC_CLASS_RE = re.compile(r"^(?:congenital )?(?:disorders?|defects?) of (?:(?:n|o|multiple) )?glycosylation$")
_ABBREVIATION_RE = re.compile(r"\(\s*[A-Z][A-Z0-9\-]{1,9}\s*\)")
_LABEL_RE = re.compile(r"^[A-Za-z0-9]+-[A-Z]{3,5}$")
_FORM_SUFFIX_RE = re.compile(r"\s*\((ar|ad|provisional)\)\s*$", re.IGNORECASE)


# ---------------------------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------------------------
def load_universe(path: Path | str = UNIVERSE_CSV) -> pd.DataFrame:
    """The gene universe, with the allowed columns only, as text."""
    frame = pd.read_csv(path, usecols=lambda c: c in UNIVERSE_COLUMNS, dtype=str, keep_default_na=False)
    missing = set(UNIVERSE_COLUMNS) - set(frame.columns)
    if missing:
        raise ValueError(f"columns missing from the gene universe: {sorted(missing)}")
    return frame[list(UNIVERSE_COLUMNS)].sort_values("gene", kind="stable").reset_index(drop=True)


def load_forms(path: Path | str = RESCUE_MAP_CSV) -> pd.DataFrame:
    """One row per gene and disease form: gene, form (the mechanism label) and the inheritance of the form."""
    frame = pd.read_csv(path, usecols=lambda c: c in RESCUE_COLUMNS, dtype=str, keep_default_na=False)
    if set(frame.columns) != set(RESCUE_COLUMNS):
        raise ValueError(f"unexpected columns in the form table: {sorted(frame.columns)}")
    frame = frame.rename(columns={"mechanism_label": "form", "inheritance": "form_inheritance"})
    frame = frame.drop_duplicates().sort_values(["gene", "form"], kind="stable").reset_index(drop=True)
    if not frame["form"].is_unique:
        raise ValueError("a form label is used twice")
    return frame[["gene", "form", "form_inheritance"]]


# ---------------------------------------------------------------------------------------------
# names
# ---------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class DiseaseName:
    full: str          # the cleaned name without commas and brackets, as one phrase
    head: str          # the part before the first comma or bracket of a coded name; empty when it is not usable
    shorthand: str     # "CDG-<type>" for a letter-coded CDG name, else empty
    mode: str          # "ad", "ar" or empty
    coded: bool        # the raw entry carried an identifier or a trailing disease number


def phrase_clean(text: str) -> str:
    """A name as one phrase: bracket contents of a parenthetical kept, commas and brackets replaced by blanks."""
    out = re.sub(r"[()\[\]{}?]", " ", text.replace("(+)", ""))
    out = out.replace(",", " ").replace(";", " ").replace('"', " ")
    return " ".join(out.split())


def is_generic_name(name: str) -> bool:
    """The CDG family names that name no gene: 'Congenital disorder of glycosylation', 'Disorder of N-glycosylation', 'CDG'."""
    norm = text_norm(name).strip()
    return norm == "cdg" or bool(_GENERIC_CLASS_RE.match(norm))


def _entries(raw: str) -> list[str]:
    out: list[str] = []
    for part in raw.split("|"):
        out += [piece for piece in _SPLIT_AFTER_ID_RE.split(part.strip()) if piece.strip()]
    return out


def parse_phenotypes(raw: str) -> list[DiseaseName]:
    """The disease names of the phenotypes column, cleaned, in order of appearance and without repeats."""
    names: list[DiseaseName] = []
    seen: set[str] = set()
    for entry in _entries(raw):
        coded = bool(_ID_RE.search(entry)) or bool(_TRAILING_NUMBER_RE.search(entry.strip()))
        s = _ID_RE.sub(" ", entry)
        s = _ANNOTATION_RE.sub(" ", s).replace("\t", " ")
        s = _TRAILING_NUMBER_RE.sub("", s.strip())
        s = re.sub(r"^[?{\[\s]+", "", s)
        s = re.sub(r"[}\]\s,;]+$", "", s)
        s = " ".join(re.sub(r"(\s*,)+", ",", s).replace(",", ", ").split()).replace(" ,", ",")
        if not s:
            continue
        dominant = bool(re.search(r"\bdominant\b|\bAD\b", s))
        recessive = bool(re.search(r"\brecessive\b|\bAR\b", s))
        mode = "ad" if dominant and not recessive else "ar" if recessive and not dominant else ""
        s = " ".join(_ABBREVIATION_RE.sub(" ", s).split())      # an abbreviation in brackets, such as (IDDEBF), is not part of the name
        full = phrase_clean(s)
        key = full.lower()
        if not full or key in seen:
            continue
        seen.add(key)
        head = ""
        if coded:
            first = phrase_clean(re.split(r"[,(]", s, maxsplit=1)[0])
            if first.lower() != key and (len(first.split()) >= 2 or "-" in first) and len(first) >= 8 and not is_generic_name(first) \
                    and not text_norm(first).strip().startswith("congenital disorder"):
                head = first
        match = _CDG_TYPE_RE.match(s.lstrip("? "))
        shorthand = f"CDG-{match.group(1)}" if match else ""
        names.append(DiseaseName(full=full, head=head, shorthand=shorthand, mode=mode, coded=coded))
    return names


def split_tokens(raw: str) -> list[str]:
    return [t for t in (clean_term(x) for x in raw.split("|")) if t]


def form_mode(form: str) -> str:
    match = re.search(r"\((ar|ad)\)\s*$", form, re.IGNORECASE)
    return match.group(1).lower() if match else ""


def label_term(form: str) -> str:
    """The form label as a disease term ('PMM2-CDG'); empty for a label that is only a symbol with a note, such as 'CHST8 (panel-only phenotype)'."""
    base = _FORM_SUFFIX_RE.sub("", form).strip()
    return base if _LABEL_RE.match(base) else ""


def official_name(raw: str) -> str:
    """The official gene name as a phrase: a trailing note in brackets is dropped."""
    name = clean_term(raw)
    name = re.sub(r"\s*\([^()]*\)\s*$", "", name)
    return phrase_clean(name)


# ---------------------------------------------------------------------------------------------
# tokens and context
# ---------------------------------------------------------------------------------------------
def bare_tokens(row: pd.Series) -> list[tuple[str, str]]:
    """The tokens of a gene that are measured: (token, kind) with kind symbol, previous_symbol or alias; one-word tokens of at least MIN_ALIAS_LEN letters."""
    symbol = row["gene"]
    out = [(symbol, "symbol")]
    seen = {symbol.lower()}
    for kind, column in (("previous_symbol", "previous_symbols"), ("alias", "aliases")):
        for token in split_tokens(row[column]):
            if len(token) >= MIN_ALIAS_LEN and " " not in token and token.lower() not in seen:
                seen.add(token.lower())
                out.append((token, kind))
    return out


def gene_forms(forms: pd.DataFrame, gene: str) -> list[str]:
    return list(forms.loc[forms["gene"] == gene, "form"])


def disease_names_of(row: pd.Series) -> list[DiseaseName]:
    return parse_phenotypes(row["phenotypes"])


GENERIC_GLYCOSYLATION_WORDS = ("congenital disorder of glycosylation", "congenital disorders of glycosylation", "disorder of glycosylation",
                               "disorders of glycosylation", "CDG")
_NAME_TAIL_WORDS = frozenset({"subunit", "complex", "protein", "member", "family", "homolog", "isoform", "class", "domain", "containing", "component", "like",
                              "polypeptide", "chain", "alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta", "kappa", "lambda", "sigma", "omega"})
_DESIGNATION_RE = re.compile(r"^(?:type|[0-9]+[a-z]{0,2}|[a-z]|[ivx]+[a-z]{0,2}|ar|ad|autosomal|recessive|dominant|x-linked|xlr|xld)$", re.IGNORECASE)
MIN_CORE_LEN = 8
MIN_NAME_WORD_LEN = 7


def name_core(name: str, symbol: str) -> str:
    """The official name without a leading symbol and without its generic tail (subunit, class A, member 3, alpha ...); empty when little is left."""
    words = name.split()
    if words and words[0].lower() == symbol.lower():
        words = words[1:]
    while len(words) > 1 and (words[-1].lower() in _NAME_TAIL_WORDS or len(words[-1]) <= 3):
        words.pop()
    core = " ".join(words)
    return core if len(core) >= MIN_CORE_LEN else ""


def name_words(name: str, symbol: str) -> list[str]:
    """The distinctive words of the official name: at least 7 letters, no generic descriptor (subunit, complex, family ...), not the symbol itself."""
    words = [w for w in re.split(r"[^A-Za-z0-9]+", name) if len(w) >= MIN_NAME_WORD_LEN and w.lower() not in _NAME_TAIL_WORDS and w.lower() != symbol.lower()]
    return list(dict.fromkeys(words))


def strip_designation(name: str) -> str:
    """A disease name without its number, type or mode designation: 'Retinitis pigmentosa 59' gives 'Retinitis pigmentosa', 'CDG type Ia' loses 'type Ia'."""
    words = name.split()
    while len(words) > 2 and _DESIGNATION_RE.match(words[-1]):
        words.pop()
    return " ".join(words)


def context_terms(row: pd.Series, forms_of_gene: list[str]) -> list[str]:
    """What a record must contain, besides the symbol, to count as being about the gene: a protein name or a disease term.

    The lexicon is deliberately generous, because the names of the catalog are the only words available:
    the official name, its core and its distinctive words, the disease names of the gene (label, letter-coded name, cleaned phenotype names, their heads,
    and the names without their number, type or mode designation), the three phrases that a symbol makes with a disease word ("<symbol>-related",
    "<symbol> deficiency", "<symbol>-CDG"), and the generic glycosylation-disorder words.
    The first version of this rule had no name words and called 99 of 198 symbols ambiguous, among them symbols that no other gene or word uses;
    with the name words the number is 32 (see HARVEST_NOTES_V5.md).
    """
    symbol = row["gene"]
    out: list[str] = []
    name = official_name(row["gene_name"])
    if name:
        out += [name, name_core(name, symbol)] + name_words(name, symbol)
        if name.lower().startswith(symbol.lower() + " "):
            out.append(name[len(symbol) + 1:])
    for form in forms_of_gene:
        label = label_term(form)
        if label:
            out.append(label)
    for dn in disease_names_of(row):
        out += [dn.shorthand, dn.full, dn.head, strip_designation(dn.full)]
    out += [f"{symbol}-related", f"{symbol} deficiency", f"{symbol}-CDG"]
    out += list(GENERIC_GLYCOSYLATION_WORDS)
    seen: set[str] = set()
    unique = []
    for term in out:
        if len(term) >= 3 and term.lower() not in seen:
            seen.add(term.lower())
            unique.append(term)
    return unique


# ---------------------------------------------------------------------------------------------
# the term table of one gene and form
# ---------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Term:
    text: str
    role: str              # gene or disease
    origin: str            # symbol, symbol_phrase, official_name, previous_symbol, alias, label, cdg_shorthand, phenotype, phenotype_head
    used: bool = True
    reason: str = ""       # why a term is not used
    hits: int | None = None  # PubMed records for a disease name, when measured


@dataclass
class UnitTerms:
    gene: str
    form: str
    inheritance: str
    symbol: str
    symbol_ambiguous: bool
    symbol_status: str
    terms: list[Term] = field(default_factory=list)

    @property
    def gene_terms(self) -> list[str]:
        return [t.text for t in self.terms if t.used and t.role == "gene"]

    @property
    def disease_terms(self) -> list[str]:
        return [t.text for t in self.terms if t.used and t.role == "disease"]

    @property
    def condition_terms(self) -> list[str]:
        """ClinicalTrials.gov conditions: the disease terms, and the symbol itself when it is unambiguous."""
        bare = [t.text for t in self.terms if t.used and t.origin == "symbol"]
        return self.disease_terms + bare


def _token_status(token: str, calls: dict[str, AmbiguityCall] | None) -> tuple[bool, str]:
    """(ambiguous, status) of a bare token.  With no measurement at all (calls is None) every token is taken as unambiguous: the unmeasured table of the tests."""
    if calls is None:
        return False, "unmeasured"
    call = calls.get(token)
    if call is None or call.status == "not_measured":
        return True, "not_measured"
    return call.ambiguous, call.status


def build_unit_terms(row: pd.Series, form_row: pd.Series, calls: dict[str, AmbiguityCall] | None = None,
                     counts: dict[str, int] | None = None) -> UnitTerms:
    """The term table of one gene and form.

    calls:  AmbiguityCall per bare token of the gene (None: no measurement, every token kept bare).
    counts: PubMed record count per disease name in lower case (None: no specificity filter).
    """
    gene, form = row["gene"], form_row["form"]
    ambiguous, symbol_status = _token_status(gene, calls)
    unit = UnitTerms(gene=gene, form=form, inheritance=form_row["form_inheritance"], symbol=gene, symbol_ambiguous=ambiguous, symbol_status=symbol_status)
    terms = unit.terms

    # gene terms
    if ambiguous:
        gene_phrase, deficiency_phrase = symbol_phrases(gene)
        terms.append(Term(gene_phrase, "gene", "symbol_phrase"))
    else:
        terms.append(Term(gene, "gene", "symbol"))
    name = official_name(row["gene_name"])
    seen_gene = {gene.lower()}
    if name and name.lower() not in seen_gene:
        seen_gene.add(name.lower())
        terms.append(Term(name, "gene", "official_name"))
    for kind, column in (("previous_symbol", "previous_symbols"), ("alias", "aliases")):
        for token in split_tokens(row[column]):
            if token.lower() in seen_gene:        # the same name under two kinds, or in two spellings of case, is one term
                continue
            seen_gene.add(token.lower())
            if len(token) < MIN_ALIAS_LEN:
                terms.append(Term(token, "gene", kind, False, f"shorter than {MIN_ALIAS_LEN} characters"))
            elif " " in token:
                terms.append(Term(token, "gene", kind))
            else:
                amb, status = _token_status(token, calls)
                call = calls.get(token) if calls is not None else None
                if status == "no_records":
                    terms.append(Term(token, "gene", kind, False, "no PubMed record"))
                elif amb:
                    terms.append(Term(token, "gene", kind, False, "ambiguous token" if status == "measured" else "not measured"))
                else:
                    terms.append(Term(token, "gene", kind, True, "", call.total_hits if call is not None else None))

    # disease terms
    label = label_term(form)
    if label:
        terms.append(Term(label, "disease", "label"))
    if ambiguous:
        terms.append(Term(deficiency_phrase, "disease", "symbol_phrase"))
    mode = form_mode(form)
    names = [dn for dn in disease_names_of(row) if not (mode and dn.mode and dn.mode != mode)]
    candidates: list[tuple[str, str]] = []
    candidates += [(dn.shorthand, "cdg_shorthand") for dn in names if dn.shorthand]
    candidates += [(dn.full, "phenotype") for dn in names]
    candidates += [(dn.head, "phenotype_head") for dn in names if dn.head]
    seen = {t.text.lower() for t in terms if t.role == "disease"}
    for text, origin in candidates:
        key = text.lower()
        if key in seen:
            continue
        seen.add(key)
        if len(text) < 4:
            terms.append(Term(text, "disease", origin, False, "shorter than 4 characters"))
        elif is_generic_name(text):
            terms.append(Term(text, "disease", origin, False, "generic CDG family name"))
        elif counts is not None and key not in counts:
            terms.append(Term(text, "disease", origin, False, "not measured"))
        elif counts is not None and counts[key] > MAX_DISEASE_TERM_HITS:
            terms.append(Term(text, "disease", origin, False, f"too general ({counts[key]} PubMed records)", counts[key]))
        else:
            terms.append(Term(text, "disease", origin, True, "", counts[key] if counts is not None else None))

    # caps, in the order the terms were added
    for role, cap in (("gene", MAX_GENE_TERMS), ("disease", MAX_DISEASE_TERMS)):
        used = 0
        for i, t in enumerate(terms):
            if t.role == role and t.used:
                used += 1
                if used > cap:
                    terms[i] = Term(t.text, t.role, t.origin, False, f"over the cap of {cap} {role} terms", t.hits)
    return unit


def build_all_units(universe: pd.DataFrame, forms: pd.DataFrame, calls_by_gene: dict[str, dict[str, AmbiguityCall]] | None = None,
                    counts: dict[str, int] | None = None) -> list[UnitTerms]:
    """The term tables of every gene and form, in the order of the form table."""
    by_gene = universe.set_index("gene", drop=False)
    units = []
    for _, form_row in forms.iterrows():
        gene = form_row["gene"]
        if gene not in by_gene.index:
            raise KeyError(f"the form {form_row['form']} names {gene}, which is not in the gene universe")
        calls = None if calls_by_gene is None else calls_by_gene.get(gene, {})
        units.append(build_unit_terms(by_gene.loc[gene], form_row, calls, counts))
    return units


def count_candidates(universe: pd.DataFrame, forms: pd.DataFrame) -> list[str]:
    """Every disease name whose PubMed record count decides whether it is searched (sorted, without repeats)."""
    out: set[str] = set()
    for unit in build_all_units(universe, forms):
        out |= {t.text for t in unit.terms if t.role == "disease" and t.origin in ("cdg_shorthand", "phenotype", "phenotype_head") and t.used}
    return sorted(out, key=str.lower)


def contains_any(text: str, terms: list[str]) -> bool:
    norm = text_norm(text)
    return any(contains_term(norm, t) for t in terms)
