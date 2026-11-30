#!/usr/bin/env python3
"""Organ involvement of a gene and disease form from the Human Phenotype Ontology (rules: `SAFETY_RULES_V5.md`, section 7).

Inputs: `genes_to_phenotype.txt` and `hp.obo` of one HPO release, the form table `repurposing_v3/shared/cdg_gene_rescue_map.csv` (columns gene, mechanism_label,
inheritance) and the gene universe `repurposing_v3/shared/cdg_gene_universe_v2.csv` (columns gene, entrez_id, aliases, previous_symbols), each read with `usecols`.

For a form, the annotated terms of the diseases of its gene are taken, an organ is involved when a term is the root of the organ or one of its descendants (the is-a closure),
and low blood sugar is a flag of its own.
The roots are `ORGAN_ROOTS`; a test compares them with the table of section 7 of the rules.
Annotations with an excluded frequency (HP:0040285, or a count of zero patients) are not read.
The somatic form of a gene is dropped for a germline form, and a recessive or dominant form uses the diseases of its own mode of inheritance (section 7 of the rules).
No gene symbol is written in this module.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

ORGAN_ROOTS: dict[str, tuple[str, ...]] = {
    "liver": ("HP:0001392",),
    "kidney": ("HP:0000077",),
    "heart": ("HP:0001627", "HP:0011675", "HP:0001635"),
    "blood_clotting": ("HP:0001871", "HP:0001410"),
    "brain": ("HP:0002011", "HP:0001250", "HP:0001298", "HP:0012758"),
    "muscle": ("HP:0003011",),
    "eye": ("HP:0000478",),
    "bone": ("HP:0000924",),
    "skin": ("HP:0000951",),
    "hypoglycemia": ("HP:0001943",),
}
FLAGS = tuple(ORGAN_ROOTS)
INHERITANCE_ROOT = "HP:0000005"
MENDELIAN_ROOT = "HP:0034345"
NON_MENDELIAN_ROOT = "HP:0001426"
SPORADIC = "HP:0003745"
SOMATIC_MOSAICISM = "HP:0001442"        # replaced the obsolete somatic mutation HP:0001428
AUTOSOMAL_RECESSIVE = "HP:0000007"
AUTOSOMAL_DOMINANT = "HP:0000006"
EXCLUDED_FREQUENCY = "HP:0040285"
ANNOTATION_COLUMNS = ["ncbi_gene_id", "gene_symbol", "hpo_id", "hpo_name", "frequency", "disease_id"]
_ZERO_COUNT_RX = re.compile(r"^0/\d+$")
_GERMLINE_FORM_RX = re.compile(r"biallelic|monoallelic|x-linked|^ar$|^ad$", re.IGNORECASE)


@dataclass
class Ontology:
    names: dict[str, str] = field(default_factory=dict)
    parents: dict[str, tuple[str, ...]] = field(default_factory=dict)
    alt: dict[str, str] = field(default_factory=dict)
    release: str = ""
    _closure: dict[str, frozenset] = field(default_factory=dict, repr=False)

    def canonical(self, term_id: str) -> str:
        return self.alt.get(term_id, term_id)

    def ancestors(self, term_id: str) -> frozenset:
        """The term and all its ancestors (the is-a closure), for an identifier, an alternative identifier or an obsolete term with a replacement."""
        term_id = self.canonical(term_id)
        found = self._closure.get(term_id)
        if found is None:
            out = {term_id}
            for parent in self.parents.get(term_id, ()):
                out |= self.ancestors(parent)
            found = frozenset(out)
            self._closure[term_id] = found
        return found


def parse_obo(text: str) -> Ontology:
    """The terms of an `hp.obo` text: names, is-a parents, alternative identifiers, and the replacement of an obsolete term."""
    onto = Ontology()
    stanza: dict | None = None
    replaced: dict[str, str] = {}
    for line in text.splitlines():
        if line.startswith("data-version:"):
            onto.release = line.split(":", 1)[1].strip()
        if line == "[Term]":
            stanza = {"parents": [], "alt": [], "obsolete": False}
            continue
        if line.startswith("["):
            stanza = None
            continue
        if stanza is None:
            continue
        if line.startswith("id: "):
            stanza["id"] = line[4:].strip()
            onto.parents[stanza["id"]] = ()
        elif line.startswith("name: "):
            onto.names[stanza["id"]] = line[6:].strip()
        elif line.startswith("is_a: "):
            onto.parents[stanza["id"]] = (*onto.parents[stanza["id"]], line[6:].split("!")[0].strip())
        elif line.startswith("alt_id: "):
            onto.alt[line[8:].strip()] = stanza["id"]
        elif line.startswith("replaced_by: "):
            replaced[stanza["id"]] = line[13:].strip()
    for old, new in replaced.items():
        onto.alt.setdefault(old, new)
    return onto


def read_annotations(path: str | Path) -> pd.DataFrame:
    """The gene annotations of `genes_to_phenotype.txt` as text, without the rows whose frequency marks the feature as excluded."""
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if list(frame.columns) != ANNOTATION_COLUMNS:
        raise ValueError(f"unexpected columns in the gene annotation file: {list(frame.columns)}")
    excluded = (frame["frequency"] == EXCLUDED_FREQUENCY) | frame["frequency"].map(lambda f: bool(_ZERO_COUNT_RX.match(f)))
    return frame[~excluded].reset_index(drop=True)


def is_germline_form(inheritance: str) -> bool:
    """True when the inheritance column of the form table names a germline mode (biallelic, monoallelic, X-linked, recessive or dominant)."""
    return bool(_GERMLINE_FORM_RX.search((inheritance or "").strip()))


def is_somatic_only(inheritance_terms: set[str]) -> bool:
    """True when the inheritance rows of a disease (terms and their ancestors) carry somatic mosaicism and no germline mode, Mendelian or not."""
    return SOMATIC_MOSAICISM in inheritance_terms and not (inheritance_terms & {MENDELIAN_ROOT, NON_MENDELIAN_ROOT})


@dataclass
class FormResult:
    gene: str
    form: str
    found: bool
    match_method: str
    hpo_symbol: str
    form_inheritance: str
    germline_form: bool
    n_diseases: int
    n_somatic_dropped: int
    inheritance_filter: str
    n_terms: int
    flags: dict[str, bool]
    terms: dict[str, dict[str, tuple[str, set]]]       # flag -> hpo id -> (name, diseases)


def _match_gene(gene: str, entrez: str, previous: str, aliases: str, by_id: dict[str, str], symbols: set[str]) -> tuple[str, str]:
    """(HPO gene identifier, method) of a gene of the form table, or ("", "not_found"): by NCBI gene identifier, then symbol, then a unique previous symbol or alias."""
    if entrez and entrez in by_id:
        return entrez, "ncbi_gene_id"
    if gene in symbols:
        return next(i for i, s in by_id.items() if s == gene), "symbol"
    for method, cell in (("previous_symbol", previous), ("alias", aliases)):
        hits = {s for s in (c.strip() for c in cell.split("|")) if s in symbols}
        if len(hits) == 1:
            symbol = next(iter(hits))
            return next(i for i, s in by_id.items() if s == symbol), method
    return "", "not_found"


def organ_table(forms: pd.DataFrame, universe: pd.DataFrame, annotations: pd.DataFrame, onto: Ontology) -> list[FormResult]:
    """One result per row of the form table (gene, mechanism_label, inheritance)."""
    by_id = dict(zip(annotations["ncbi_gene_id"], annotations["gene_symbol"], strict=True))
    symbols = set(by_id.values())
    extra = universe.set_index("gene")[["entrez_id", "aliases", "previous_symbols"]].to_dict("index")
    rows_of: dict[str, pd.DataFrame] = {i: sub for i, sub in annotations.groupby("ncbi_gene_id", sort=False)}
    flag_of: dict[str, set[str]] = {}
    for flag, roots in ORGAN_ROOTS.items():
        for root in roots:
            flag_of.setdefault(root, set()).add(flag)
    results = []
    for row in forms.itertuples(index=False):
        info = extra.get(row.gene, {"entrez_id": "", "aliases": "", "previous_symbols": ""})
        hpo_id, method = _match_gene(row.gene, info["entrez_id"], info["previous_symbols"], info["aliases"], by_id, symbols)
        germline = is_germline_form(row.inheritance)
        if not hpo_id:
            results.append(FormResult(row.gene, row.mechanism_label, False, method, "", row.inheritance, germline, 0, 0, "none", 0, dict.fromkeys(FLAGS, False), {}))
            continue
        rows = rows_of[hpo_id]
        # the inheritance of each disease, from its inheritance rows
        inheritance: dict[str, set[str]] = {}
        for term, disease in zip(rows["hpo_id"], rows["disease_id"], strict=True):
            ancestors = onto.ancestors(term)
            if INHERITANCE_ROOT in ancestors:
                inheritance.setdefault(disease, set()).update(ancestors)
        diseases = sorted(set(rows["disease_id"]))
        dropped = 0
        if germline:
            somatic = [d for d in diseases if is_somatic_only(inheritance.get(d, set()))]
            if somatic and len(somatic) < len(diseases):
                diseases = [d for d in diseases if d not in somatic]
                dropped = len(somatic)
        mode = row.inheritance.strip().lower()
        inheritance_filter = "none"
        if mode in ("ar", "ad"):
            wanted = AUTOSOMAL_RECESSIVE if mode == "ar" else AUTOSOMAL_DOMINANT
            matching = [d for d in diseases if wanted in inheritance.get(d, set())]
            if matching:
                diseases, inheritance_filter = matching, mode
            else:
                inheritance_filter = "fallback_all"
        used = rows[rows["disease_id"].isin(set(diseases))]
        flags = dict.fromkeys(FLAGS, False)
        terms: dict[str, dict[str, tuple[str, set]]] = {}
        phenotype_terms = set()
        for term, name, disease in zip(used["hpo_id"], used["hpo_name"], used["disease_id"], strict=True):
            ancestors = onto.ancestors(term)
            if INHERITANCE_ROOT in ancestors:
                continue
            phenotype_terms.add(onto.canonical(term))
            for root in ancestors & flag_of.keys():
                for flag in flag_of[root]:
                    flags[flag] = True
                    slot = terms.setdefault(flag, {}).setdefault(onto.canonical(term), (onto.names.get(onto.canonical(term), name), set()))
                    slot[1].add(disease)
        results.append(FormResult(row.gene, row.mechanism_label, True, method, by_id[hpo_id], row.inheritance, germline, len(diseases), dropped, inheritance_filter,
                                  len(phenotype_terms), flags, terms))
    return results


def flags_frame(results: list[FormResult]) -> pd.DataFrame:
    """The table `organ_flags_v5.csv`: one row per gene and form."""
    records = []
    for r in results:
        records.append({
            "gene": r.gene, "form": r.form, "found": "yes" if r.found else "no", "match_method": r.match_method, "hpo_symbol": r.hpo_symbol,
            "form_inheritance": r.form_inheritance, "germline_form": "yes" if r.germline_form else "no", "n_diseases": r.n_diseases,
            "n_somatic_dropped": r.n_somatic_dropped, "inheritance_filter": r.inheritance_filter, "n_terms": r.n_terms,
            **{flag: int(r.flags[flag]) for flag in FLAGS},
        })
    return pd.DataFrame(records).sort_values(["gene", "form"], kind="stable").reset_index(drop=True)


def terms_frame(results: list[FormResult]) -> pd.DataFrame:
    """The table `organ_terms_v5.csv.gz`: the annotated terms behind every flag of every form, with the diseases that carry them."""
    records = []
    for r in results:
        for flag in FLAGS:
            for term_id, (name, diseases) in sorted(r.terms.get(flag, {}).items()):
                records.append({"gene": r.gene, "form": r.form, "flag": flag, "hpo_id": term_id, "hpo_name": name, "diseases": ";".join(sorted(diseases))})
    return pd.DataFrame(records, columns=["gene", "form", "flag", "hpo_id", "hpo_name", "diseases"]).sort_values(["gene", "form", "flag", "hpo_id"], kind="stable").reset_index(drop=True)
