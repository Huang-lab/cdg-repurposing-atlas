#!/usr/bin/env python3
"""The answer list that no earlier version opened, built after the methods were frozen, by rules the freeze had already fixed.

**Why it exists.** Every list of known treatments that exists was made by looking for what had been tried for the diseases people had already studied, and the methods were built, tuned and judged on those lists,
so none of them can say whether a method finds anything it was not shown. This list is made after the freeze, from sources that were chosen and recorded before the methods were frozen, by the rules below,
for genes that no earlier list and no catalogue of CDG genes names, so that nothing that was frozen could have been chosen knowing what is in it. Nothing here is judged by what a method says.

**What it is made of.** Two sources that record, for a drug, the diseases it is approved for: DrugCentral (what its curators read from drug labels, in the database dump of September 2026) and MeDIC (what a model
extracted from the labels of four regulators, release 2.0.0 of November 2026). Their tables, and the tables of the two resources that say which gene causes which disease (Orphanet and MONDO) and of the one that names
the genes (HGNC), were copied into `inputs/block_e_sources/` and are held to the manifest of the inputs, which the freeze names. A disease is joined to the genes that cause it by the identifiers that the sources and the two
resources give it and never by its name, and a drug is joined to an entry of the catalogues by an identifier that the two share (ChEMBL, PubChem, ChEBI, InChIKey) and never by its name.

**The rules**, each of them a constant of this module, and each of them said in `PROTOCOL.md`, which says the same thing in words:

1. *A treatment* is, in DrugCentral, a row that says `indication`, of a drug with an approval of the FDA, the EMA or the PMDA, and with no ATC class among those that treat a symptom and not a disease; in MeDIC, an edge that says
   `treats` of a disease that is coded in MONDO or UMLS, with the reliability of the pair HIGH and no flag on the assertion. A drug treats a symptom when DrugCentral gives it, or the structure it is a salt of, such a class,
   and a drug of MeDIC, which has no classes of its own, is held to the classes of DrugCentral by the ChEMBL, PubChem and ChEBI identifiers that the two share. These are the sources' own fields, and they were chosen without looking at any pair of a gene and a drug.
2. *A disease record* is the concept of DrugCentral, or the disease of MeDIC, with the treatments recorded for it. It is joined to its causal genes by Orphanet (the associations that say a germline mutation causes the disease,
   through the identifiers that Orphanet and MONDO map to each other exactly) and by MONDO (the genes its terms name as the material basis of the disease).
3. *A disease with more genes than `MOST_GENES_IN_A_DISEASE` is left out*, whatever those genes are, counted before anything else is taken away: a disease with fifty causal genes is a family of diseases, and a treatment recorded
   for the family says nothing of any one gene.
4. *A gene is left out* when a catalogue of CDG genes or an earlier answer list names it, when it sits in a complex with a gene they name, or when it is in the same disease group as one of them in an older list.
   Genes are matched by their HGNC identifier, so a gene that was renamed is still the gene.
5. *A disease record is left out* when it holds any gene that is left out: the same disease is already in a list, so what is recorded for it is not independent of that list.
6. *A drug is an entry of the catalogues* when it shares an exact identifier with it. A drug that no entry shares one with is counted and left out, because a method could not have proposed it.
   A drug that entries of two different items share one with is an answer for each of them.
7. *A disease group* is a set of genes that share a disease record or a complex. Its name is `block_e:` and the first of its symbols, so that the same genes are always the same group.

**What it writes.** `block_e_answers.csv`, in the shape of the other lists (`truth.build` reads it with `own_groups`, so the groups it records are the ones that are used), and `block_e_report.json`, which has the count at every step,
which genes were left out and why, and the hash of every source. It prints no pair of a gene and a drug, and nothing about any one of them: the list is first looked at by the scorer.

It is built once, by a person, after the freeze, and refuses before the freeze, a second time, under a test, and when anything that was frozen has changed.
"""
from __future__ import annotations

import csv
import gzip
import os
from collections import defaultdict
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from .. import inputs, io, known, library, paths, relations, resources
from . import freeze, score

# DrugCentral: the relationship that is a treatment, the authorities whose approval makes a drug one, and the ATC classes that treat a symptom: anaesthetics, analgesics, antiepileptics, drugs for Parkinson's disease,
# psycholeptics, psychoanaleptics, anti-inflammatory and antirheumatic drugs, muscle relaxants, cough and cold drugs, antihistamines, drugs for acid-related disorders, for functional gut disorders, antiemetics, laxatives and antidiarrhoeals.
INDICATION = "indication"
APPROVED_BY = ("FDA", "EMA", "PMDA")
SYMPTOMATIC_ATC = ("N01", "N02", "N03", "N04", "N05", "N06", "M01", "M03", "R05", "R06", "A02", "A03", "A04", "A06", "A07")
# MeDIC: the predicate that is a treatment, the kinds of identifier that name a disease, the reliability of the pair that is kept, and that no flag is on the assertion.
TREATS = "biolink:treats"
DISEASE_PREFIXES = ("MONDO:", "UMLS:")
RELIABLE = "HIGH"
# Orphanet: the associations that say that a germline mutation causes the disease, by the words Orphanet uses for them.
CAUSAL_ASSOCIATIONS = (
    "Disease-causing germline mutation(s) in",
    "Disease-causing germline mutation(s) (loss of function) in",
    "Disease-causing germline mutation(s) (gain of function) in",
)
# A disease with more causal genes than this is a family of diseases, and is left out, counted before any gene is taken away.
MOST_GENES_IN_A_DISEASE = 5
LABEL = "positive_strict"
GROUP_PREFIX = "block_e:"
REPORT_NAME = "block_e_report.json"

# The tables, by the name this module gives them and the file of `inputs/block_e_sources/` they are read from. A test holds the two together, and the manifest of the inputs.
FILES = {
    "dc_indications": "drugcentral_indications.csv.gz",
    "dc_drugs": "drugcentral_drugs.csv.gz",
    "medic_edges": "medic_edges.csv.gz",
    "medic_drugs": "medic_drugs.csv.gz",
    "orphanet_genes": "orphanet_genes.csv.gz",
    "orphanet_matches": "orphanet_matches.csv.gz",
    "orphanet_metabolic": "orphanet_metabolic.csv.gz",
    "mondo": "mondo_terms.csv.gz",
    "hgnc": "hgnc.csv.gz",
}
# The columns of each table, in the order its file writes them (lists are joined by `;`). The script that fetches the sources writes exactly these, and a test holds the two together.
TABLE_COLUMNS = {
    "dc_indications": ("struct_id", "concept_id", "relationship", "concept", "umls_cui", "snomed_id"),
    "dc_drugs": ("struct_id", "name", "inchikey", "parent_ids", "approvals", "atc_codes", "chembl_ids", "pubchem_cids", "chebi_ids"),
    "medic_edges": ("drug", "predicate", "disease", "disease_name", "reliability", "flags"),
    "medic_drugs": ("drug", "name", "chembl_ids", "pubchem_cids", "chebi_ids"),
    "orphanet_genes": ("orpha", "association", "hgnc_id", "symbol"),
    "orphanet_matches": ("orpha", "source", "reference"),
    "orphanet_metabolic": ("orpha",),
    "mondo": ("mondo_id", "kind", "value"),
    "hgnc": ("hgnc_id", "symbol", "previous", "alias"),
}
COLUMNS = ("truth_id", "cluster_id", "gene", "disorder", "intervention", "therapeutic_id", "intervention_id", "label", "source", "resource", "disease_ids", "genes_in_the_disease")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What is read
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Tables:
    """The nine tables of `inputs/block_e_sources/`, as rows, each a dict of the columns `TABLE_COLUMNS` names. A test makes them by hand, small enough to work out on paper."""

    dc_indications: tuple[dict, ...] = ()      # what DrugCentral says a drug is indicated for, contraindicated in or used for off the label, by the identifiers of the disease
    dc_drugs: tuple[dict, ...] = ()            # each structure of DrugCentral: its InChIKey, the structures it is a form of, its approvals, its ATC classes and its identifiers
    medic_edges: tuple[dict, ...] = ()         # each distinct drug, relation, disease, reliability and flags that MeDIC holds
    medic_drugs: tuple[dict, ...] = ()         # each drug of MeDIC with its identifiers
    orphanet_genes: tuple[dict, ...] = ()      # each gene that Orphanet says is involved in a disorder, and in what way (an HGNC identifier, empty where Orphanet gives none)
    orphanet_matches: tuple[dict, ...] = ()    # the exact matches of Orphanet to MONDO and UMLS
    orphanet_metabolic: tuple[dict, ...] = ()  # the disorders of the classification of rare inborn errors of metabolism
    mondo: tuple[dict, ...] = ()               # the terms that are not obsolete, with the identifiers they cite (kind: umls, sctid, orphanet), the genes they name (germline_gene) and whether they are metabolic
    hgnc: tuple[dict, ...] = ()                # the genes HGNC approves, with the symbols each has had and its other names


def read_tables(folder: Path | None = None) -> Tables:
    """The nine tables. A file with other columns than `TABLE_COLUMNS` says, or the same in another order, is not read: a column is read by its name, and a table that another version of the script wrote would read as empty cells."""
    folder = paths.BLOCK_E_SOURCES if folder is None else folder
    found = {}
    for name, file in FILES.items():
        with gzip.open(folder / file, "rt", encoding="utf-8", newline="") as handle:
            reader = csv.DictReader(handle)
            if tuple(reader.fieldnames or ()) != TABLE_COLUMNS[name]:
                raise ValueError(f"{file} has the columns {', '.join(reader.fieldnames or ()) or 'none'}, and the builder reads {', '.join(TABLE_COLUMNS[name])}")
            found[name] = tuple(reader)
    return Tables(**found)


def _split(text: str) -> tuple[str, ...]:
    return tuple(part for part in (text or "").split(";") if part)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the package knows that the builder needs, in one place so that a test can say it by hand
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Entry:
    """One row of one of the two catalogues, with the identifiers it can be matched on, and the item it belongs to."""

    track: str
    entry_id: str
    item: str
    name: str
    chembl_id: str = ""
    pubchem_cid: str = ""
    chebi_id: str = ""
    inchikey: str = ""
    borrows: bool = False      # it carries another approved drug's ChEMBL identifier, so that identifier is not its own


@dataclass(frozen=True)
class World:
    """Everything the rules need that is not in the nine tables: the catalogues, the genes already named, and what the package says about groups, complexes and tracks."""

    entries: tuple[Entry, ...]
    named: dict[str, tuple[str, ...]]
    group_of: Callable[[str], str]
    partners_of: Callable[[str], frozenset[str]]
    one_track: Callable[[str, str], tuple[str, str]]


def catalogue_entries() -> tuple[Entry, ...]:
    """Every row of the two catalogues of this package, as the package reads it: the item it belongs to, and the identifiers it can be matched on."""
    borrowing = library.entries_that_borrow()
    out: list[Entry] = []
    for track, name in ((library.DRUG, "drug_library.csv"), (library.NUTRIENT, "nutrient_library.csv")):
        key_of = library.key_of_entry(track)
        names = {key: item.name for key, item in library.items(track).items()}
        frame = pd.read_csv(paths.LIBRARY / name, dtype=str, keep_default_na=False)
        for row in frame.itertuples(index=False):
            item = key_of.get(row.therapeutic_id)
            if item is not None:
                out.append(Entry(track, row.therapeutic_id, item, names[item], row.chembl_id, row.pubchem_cid, row.chebi_id, row.inchikey,
                                 borrows=track == library.DRUG and row.therapeutic_id in borrowing))
    return tuple(sorted(out, key=lambda e: (e.track, e.entry_id)))


def real_world() -> World:
    """The package as it is, which is asked once, after the freeze, because the older lists may not be read before it."""
    return World(entries=catalogue_entries(), named=score.genes_already_named(), group_of=known.group, partners_of=relations.complex_partners_of, one_track=library.one_track)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Genes, by HGNC identifier
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Genes:
    """The genes of HGNC: the approved symbol of each identifier, and the identifiers of each symbol, whether it is approved or an old or alternative name."""

    symbol_of: dict[str, str]
    by_approved: dict[str, str]
    by_other: dict[str, tuple[str, ...]]

    def ids_for(self, symbol: str) -> tuple[str, ...]:
        """The identifiers a symbol stands for: the one it is the approved symbol of, or else every gene that has had it as a previous or alternative symbol. Taking every one leaves out more than
        it has to where a name was shared, and never lets a gene through that was named by an old symbol."""
        if symbol in self.by_approved:
            return (self.by_approved[symbol],)
        return self.by_other.get(symbol, ())


def read_genes(hgnc: Iterable[dict], orphanet: Iterable[dict] = ()) -> Genes:
    """The genes of HGNC. A gene that only Orphanet names (an identifier HGNC no longer lists) keeps the symbol Orphanet gives it, which is only used to name it.
    An association of Orphanet that gives no identifier names no gene, whatever symbol it gives: nothing can be left out by it, so a disease that holds one is left out."""
    symbol_of: dict[str, str] = {}
    by_approved: dict[str, str] = {}
    other: dict[str, set[str]] = defaultdict(set)
    for row in hgnc:
        symbol_of[row["hgnc_id"]] = row["symbol"]
        by_approved[row["symbol"]] = row["hgnc_id"]
        for name in (*_split(row["previous"]), *_split(row["alias"])):
            other[name].add(row["hgnc_id"])
    for row in orphanet:
        if row["symbol"] and row["hgnc_id"]:
            symbol_of.setdefault(row["hgnc_id"], row["symbol"])
    return Genes(symbol_of, by_approved, {name: tuple(sorted(ids)) for name, ids in other.items()})


@dataclass(frozen=True)
class LeftOut:
    ids: frozenset[str]
    groups: frozenset[str]
    not_in_hgnc: tuple[tuple[str, str], ...]     # (list, symbol) for every symbol of a list that HGNC does not know, which nothing can be left out by

    def holds(self, hgnc_id: str, symbol: str, group_of: Callable[[str], str]) -> bool:
        return hgnc_id in self.ids or group_of(symbol) in self.groups


def leave_out(world: World, genes: Genes) -> LeftOut:
    """The genes this list may not hold: every gene named by a catalogue of CDG genes or an earlier list, by identifier, with the genes of the complexes they sit in, and the groups the older lists put them in."""
    ids: set[str] = set()
    groups: set[str] = set()
    not_in_hgnc = []
    for list_name, symbols in sorted(world.named.items()):
        for symbol in symbols:
            found = genes.ids_for(symbol)
            if not found:
                not_in_hgnc.append((list_name, symbol))
            ids |= set(found)
            groups.add(world.group_of(symbol))
            for partner in world.partners_of(symbol):
                ids |= set(genes.ids_for(partner))
    return LeftOut(frozenset(ids), frozenset(groups), tuple(not_in_hgnc))


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A disease to the genes that cause it
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class Found:
    genes: frozenset[str]
    metabolic: bool


class Joins:
    """The identifiers that join a disease of a source to the disorders of Orphanet and the terms of MONDO, and from them to genes.

    A UMLS concept or a SNOMED CT concept reaches the MONDO terms that cite it; a UMLS concept also reaches the disorders that Orphanet matches to it exactly. A MONDO term reaches the disorders that Orphanet matches to it
    exactly and the disorders it cites itself, and the genes its own relation names. Every gene of every disorder reached, by the associations that say a germline mutation causes it, is a causal gene of the disease.
    Nothing is read by name, and nothing is read from the terms above or below one: a disease is the concept it is.
    """

    def __init__(self, tables: Tables):
        self.mondo_of: dict[str, dict[str, set[str]]] = {"umls": defaultdict(set), "sctid": defaultdict(set)}
        self.orpha_cited_by_mondo: dict[str, set[str]] = defaultdict(set)
        self.genes_of_mondo: dict[str, set[str]] = defaultdict(set)
        self.metabolic_mondo: set[str] = set()
        for row in tables.mondo:
            kind, mondo = row["kind"], row["mondo_id"]
            if kind in self.mondo_of:
                self.mondo_of[kind][row["value"]].add(mondo)
            elif kind == "orphanet":
                self.orpha_cited_by_mondo[mondo].add(row["value"])
            elif kind == "germline_gene":
                self.genes_of_mondo[mondo].add(row["value"])
            elif kind == "metabolic":
                self.metabolic_mondo.add(mondo)
        self.orpha_of_mondo: dict[str, set[str]] = defaultdict(set)
        self.orpha_of_umls: dict[str, set[str]] = defaultdict(set)
        for row in tables.orphanet_matches:
            if row["source"] == "MONDO":
                self.orpha_of_mondo[row["reference"]].add(row["orpha"])
            elif row["source"] == "UMLS":
                self.orpha_of_umls[row["reference"]].add(row["orpha"])
        self.genes_of_orpha: dict[str, set[str]] = defaultdict(set)
        for row in tables.orphanet_genes:
            if row["association"] in CAUSAL_ASSOCIATIONS:
                self.genes_of_orpha[row["orpha"]].add(row["hgnc_id"])
        self.metabolic_orpha = {row["orpha"] for row in tables.orphanet_metabolic}

    def of(self, keys: Iterable[str]) -> Found:
        mondo: set[str] = set()
        orpha: set[str] = set()
        for key in keys:
            kind, _, rest = key.partition(":")
            if kind == "MONDO":
                mondo.add(key)
            elif kind == "UMLS":
                mondo |= self.mondo_of["umls"].get(rest, set())
                orpha |= self.orpha_of_umls.get(rest, set())
            elif kind == "SCTID":
                mondo |= self.mondo_of["sctid"].get(rest, set())
        genes: set[str] = set()
        for term in mondo:
            orpha |= self.orpha_of_mondo.get(term, set()) | self.orpha_cited_by_mondo.get(term, set())
            genes |= self.genes_of_mondo.get(term, set())
        for code in orpha:
            genes |= self.genes_of_orpha.get(code, set())
        return Found(frozenset(genes), bool(orpha & self.metabolic_orpha) or bool(mondo & self.metabolic_mondo))


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A drug to the entries of the catalogues
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

class Index:
    """The entries of the catalogues by each identifier that is exact. A drug reaches an entry when it shares any one of them; nothing is matched by name, and an entry that borrows another drug's ChEMBL identifier is not reached by it."""

    def __init__(self, entries: Iterable[Entry]):
        self.by: dict[str, dict[str, list[Entry]]] = {name: defaultdict(list) for name in ("chembl", "pubchem", "chebi", "inchikey")}
        for entry in entries:
            if entry.chembl_id and not entry.borrows:
                self.by["chembl"][entry.chembl_id].append(entry)
            if entry.pubchem_cid:
                self.by["pubchem"][entry.pubchem_cid].append(entry)
            if entry.chebi_id:
                self.by["chebi"][entry.chebi_id].append(entry)
            if entry.inchikey:
                self.by["inchikey"][entry.inchikey].append(entry)

    def reach(self, chembl: Iterable[str] = (), pubchem: Iterable[str] = (), chebi: Iterable[str] = (), inchikey: Iterable[str] = ()) -> set[Entry]:
        found: set[Entry] = set()
        for name, identifiers in (("chembl", chembl), ("pubchem", pubchem), ("chebi", chebi), ("inchikey", inchikey)):
            for identifier in identifiers:
                found.update(self.by[name].get(identifier, ()))
        return found


class Symptomatic:
    """The drugs that treat a symptom and not a disease, as the ATC classes of DrugCentral say.
    A structure does when it has a class that treats a symptom, or is a salt of a structure that has one, because what a salt is used for is what its parent is used for.
    It is not the other way round: an ion is the parent of salts that are used for different things, and the use of one of them says nothing of the others.
    A drug of another source does when it shares a ChEMBL, a PubChem or a ChEBI identifier with such a structure, so that a source with no classes of its own is held to the classes of DrugCentral and is not a way round them.
    A drug that DrugCentral has no class for is not left out, because nothing says that it treats a symptom."""

    def __init__(self, drugs: Iterable[dict]):
        rows = {row["struct_id"]: row for row in drugs}
        own = {struct_id for struct_id, row in rows.items() if any(code.startswith(SYMPTOMATIC_ATC) for code in _split(row["atc_codes"]))}
        self.structures = frozenset(struct_id for struct_id, row in rows.items() if struct_id in own or any(parent in own for parent in _split(row["parent_ids"])))
        self.identifiers = {kind: frozenset(ident for struct_id in self.structures for ident in _split(rows[struct_id][column])) for kind, column in (("chembl", "chembl_ids"), ("pubchem", "pubchem_cids"), ("chebi", "chebi_ids"))}

    def structure(self, struct_id: str) -> bool:
        return struct_id in self.structures

    def drug(self, chembl: Iterable[str] = (), pubchem: Iterable[str] = (), chebi: Iterable[str] = ()) -> bool:
        return any(ident in self.identifiers[kind] for kind, idents in (("chembl", chembl), ("pubchem", pubchem), ("chebi", chebi)) for ident in idents)


@dataclass
class Record:
    """A disease of a source, with the entries of the catalogues that the source says treat it."""

    source: str
    ident: str
    name: str
    keys: set[str] = field(default_factory=set)
    entries: set[Entry] = field(default_factory=set)
    drugs: set[str] = field(default_factory=set)       # the source's own identifier of every drug that was kept, whether or not it is an entry of the catalogues

    def items(self) -> dict[tuple[str, str], Entry]:
        """One entry for each item of each track, the first by identifier, which is how an answer names the item."""
        out: dict[tuple[str, str], Entry] = {}
        for entry in sorted(self.entries, key=lambda e: (e.track, e.item, e.entry_id)):
            out.setdefault((entry.track, entry.item), entry)
        return out


def drugcentral_records(tables: Tables, index: Index, steps: dict[str, int]) -> dict[str, Record]:
    """The treatments of DrugCentral that rule 1 keeps, by the concept they treat."""
    drugs = {row["struct_id"]: row for row in tables.dc_drugs}
    symptomatic = Symptomatic(tables.dc_drugs)

    def reached(struct_id: str) -> set[Entry]:
        found: set[Entry] = set()
        for ident in (struct_id, *_split((drugs.get(struct_id) or {}).get("parent_ids", ""))):
            row = drugs.get(ident)
            if row:
                found |= index.reach(_split(row["chembl_ids"]), _split(row["pubchem_cids"]), _split(row["chebi_ids"]), (row["inchikey"],) if row["inchikey"] else ())
        return found

    records: dict[str, Record] = {}
    for row in tables.dc_indications:
        if row["relationship"] != INDICATION:
            continue
        steps["indication rows"] += 1
        drug = drugs.get(row["struct_id"])
        if drug is None or not set(_split(drug["approvals"])) & set(APPROVED_BY):
            continue
        steps["of a drug approved by the FDA, the EMA or the PMDA"] += 1
        if symptomatic.structure(row["struct_id"]):
            continue
        steps["of a drug with no ATC class that treats a symptom, and that is not a salt of one that has"] += 1
        record = records.setdefault(row["concept_id"], Record(resources.DRUGCENTRAL, row["concept_id"], row["concept"]))
        if row["umls_cui"]:
            record.keys.add(f"UMLS:{row['umls_cui']}")
        if row["snomed_id"]:
            record.keys.add(f"SCTID:{row['snomed_id']}")
        record.drugs.add(row["struct_id"])
        record.entries |= reached(row["struct_id"])
    return records


def medic_records(tables: Tables, index: Index, steps: dict[str, int]) -> dict[str, Record]:
    """The treatments of MeDIC that rule 1 keeps, by the disease they treat."""
    drugs = {row["drug"]: row for row in tables.medic_drugs}
    symptomatic = Symptomatic(tables.dc_drugs)
    records: dict[str, Record] = {}
    for row in tables.medic_edges:
        if row["predicate"] != TREATS:
            continue
        steps["treats edges"] += 1
        if not row["disease"].startswith(DISEASE_PREFIXES):
            continue
        steps["of a disease coded in MONDO or UMLS"] += 1
        if row["reliability"] != RELIABLE or row["flags"]:
            continue
        steps["with the reliability of the pair HIGH and no flag"] += 1
        drug = drugs.get(row["drug"])
        if drug and symptomatic.drug(_split(drug["chembl_ids"]), _split(drug["pubchem_cids"]), _split(drug["chebi_ids"])):
            continue
        steps["of a drug that DrugCentral does not class as one that treats a symptom"] += 1
        record = records.setdefault(row["disease"], Record(resources.MEDIC, row["disease"], row["disease_name"] or row["disease"]))
        record.keys.add(row["disease"])
        record.drugs.add(row["drug"])
        if drug:
            record.entries |= index.reach(_split(drug["chembl_ids"]), _split(drug["pubchem_cids"]), _split(drug["chebi_ids"]))
    return records


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The list
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def _groups(kept: list[tuple[Record, frozenset[str]]], symbol_of: dict[str, str], partners_of: Callable[[str], frozenset[str]]) -> dict[str, str]:
    """The disease group of each gene: genes that share a disease record or a complex are one group, named by the first of their symbols."""
    parent: dict[str, str] = {}

    def find(symbol: str) -> str:
        while parent.setdefault(symbol, symbol) != symbol:
            parent[symbol] = parent[parent[symbol]]
            symbol = parent[symbol]
        return symbol

    present = {symbol_of[gene] for _record, genes in kept for gene in genes}
    for _record, genes in kept:
        symbols = sorted(symbol_of[gene] for gene in genes)
        for symbol in symbols:
            find(symbol)
        for symbol in symbols[1:]:
            parent[find(symbol)] = find(symbols[0])
    for symbol in sorted(present):
        for partner in sorted(partners_of(symbol) & present):
            parent[find(symbol)] = find(partner)
    members: dict[str, list[str]] = defaultdict(list)
    for symbol in present:
        members[find(symbol)].append(symbol)
    return {symbol: GROUP_PREFIX + min(group) for group in members.values() for symbol in group}


def build(tables: Tables, world: World) -> tuple[list[dict], dict]:
    """The list, and the report of how it was made. A pure function of the tables and the world: the same tables give the same bytes, and it writes nothing."""
    genes = read_genes(tables.hgnc, tables.orphanet_genes)
    out = leave_out(world, genes)
    joins = Joins(tables)
    index = Index(world.entries)
    steps = {source: defaultdict(int) for source in resources.ANSWER_SOURCES}
    records = [*drugcentral_records(tables, index, steps[resources.DRUGCENTRAL]).values(), *medic_records(tables, index, steps[resources.MEDIC]).values()]
    for record in records:
        steps[record.source]["disease records"] += 1
    together: dict[str, int] = defaultdict(int)
    kept: list[tuple[Record, Found]] = []
    for record in sorted(records, key=lambda r: (r.source, r.ident)):
        if not record.entries:
            continue
        steps[record.source]["disease records with a drug that is an entry of the catalogues"] += 1
        together["disease records with a drug that is an entry of the catalogues"] += 1
        found = joins.of(record.keys)
        if not found.genes:
            continue
        together["of them that reach a causal gene"] += 1
        if len(found.genes) > MOST_GENES_IN_A_DISEASE:
            together["left out: more causal genes than the most a disease may have"] += 1
            continue
        if any(gene not in genes.symbol_of for gene in found.genes):
            together["left out: a causal gene that neither HGNC nor Orphanet names"] += 1
            continue
        if any(out.holds(gene, genes.symbol_of[gene], world.group_of) for gene in found.genes):
            together["left out: the disease holds a gene that is left out"] += 1
            continue
        together["kept"] += 1
        if found.metabolic:
            together["kept, of them an inborn error of metabolism"] += 1
        kept.append((record, found))
    group_of = _groups([(record, found.genes) for record, found in kept], genes.symbol_of, world.partners_of)

    pairs: dict[tuple[str, str, str], dict] = {}
    for record, found in kept:
        for gene in sorted(found.genes):
            symbol = genes.symbol_of[gene]
            for (track, item), entry in record.items().items():
                pair = pairs.setdefault((symbol, track, item), {"entry": entry, "resources": set(), "records": set(), "diseases": set(), "keys": set(), "genes": 0})
                pair["resources"].add(record.source)
                pair["records"].add(f"{record.source} {record.ident}")
                pair["diseases"].add(record.name)
                pair["keys"] |= record.keys
                pair["genes"] = max(pair["genes"], len(found.genes))
                if entry.entry_id < pair["entry"].entry_id:
                    pair["entry"] = entry
    rows = []
    tracks = []
    for number, ((symbol, track, item), pair) in enumerate(sorted(pairs.items()), 1):
        entry = pair["entry"]
        rows.append({
            "truth_id": f"E{number:05d}", "cluster_id": group_of[symbol], "gene": symbol, "disorder": "; ".join(sorted(pair["diseases"])), "intervention": entry.name,
            "therapeutic_id": entry.entry_id, "intervention_id": entry.entry_id, "label": LABEL, "source": "; ".join(sorted(pair["records"])),
            "resource": resources.joined(pair["resources"]), "disease_ids": "; ".join(sorted(pair["keys"])), "genes_in_the_disease": pair["genes"],
        })
        tracks.append(world.one_track(track, item))
    return rows, report_of(rows, tracks, together, steps, out, genes, tables, world.named)


def report_of(rows: list[dict], tracks: list[tuple[str, str]], together: dict[str, int], steps: dict[str, dict[str, int]], out: LeftOut, genes: Genes, tables: Tables, named: dict[str, tuple[str, ...]]) -> dict:
    """What the list is, in counts: every step, who was left out, and how large the list is on each track, against the floor below which nothing about it is called blind."""
    by_track: dict[str, dict[str, set]] = {track: {"genes": set(), "groups": set(), "answers": set()} for track in (library.DRUG, library.NUTRIENT)}
    for row, (track, item) in zip(rows, tracks, strict=True):
        by_track[track]["genes"].add(row["gene"])
        by_track[track]["groups"].add(row["cluster_id"])
        by_track[track]["answers"].add((row["gene"], item))
    floor = score.FIRST_LOOK_FLOOR
    return {
        "what_this_is": (
            "The answer list that no earlier version opened, built after the methods were frozen from DrugCentral and MeDIC, for genes that no earlier list and no catalogue of CDG genes names. "
            "This file holds counts and the hash of every source, and no pair of a gene and a drug."
        ),
        "rules": {
            "most_genes_in_a_disease": MOST_GENES_IN_A_DISEASE, "approved_by": list(APPROVED_BY), "no_atc_class_among": list(SYMPTOMATIC_ATC), "atc_classes_hold_for": [resources.DRUGCENTRAL, resources.MEDIC],
            "medic_reliability": RELIABLE, "causal_associations": list(CAUSAL_ASSOCIATIONS), "label": LABEL,
        },
        "left_out": {
            "genes_named_by_each_list": {name: len(symbols) for name, symbols in sorted(named.items())},
            "identifiers_left_out": len(out.ids), "groups_left_out": len(out.groups),
            "symbols_of_a_list_that_hgnc_does_not_know": [f"{name}: {symbol}" for name, symbol in out.not_in_hgnc],
        },
        "steps": {source: dict(counts) for source, counts in steps.items()},
        "together": dict(together),
        "answers": len(rows),
        "answers_by_source": dict(sorted(_count(row["resource"] for row in rows).items())),
        "by_track": {track: {"genes": len(found["genes"]), "groups": len(found["groups"]), "answers": len(found["answers"])} for track, found in by_track.items()},
        "floor": {"genes": floor["genes"], "groups": floor["groups"], "large_enough": {track: len(found["genes"]) >= floor["genes"] and len(found["groups"]) >= floor["groups"] for track, found in by_track.items()}},
        "tables": {name: len(getattr(tables, name)) for name in FILES},
        "genes_known_to_hgnc": len(genes.symbol_of),
    }


def _count(items: Iterable[str]) -> dict[str, int]:
    found: dict[str, int] = defaultdict(int)
    for item in items:
        found[item] += 1
    return dict(found)


def sources_of_the_inputs() -> list[dict]:
    """The hash of every file of `inputs/block_e_sources/` as the manifest of the inputs records it, with where it came from, which is what the list can be traced back to."""
    prefix = paths.BLOCK_E_SOURCES.relative_to(paths.INPUTS).as_posix() + "/"
    return [
        {"path": entry["path"], "sha256": entry["sha256"], "bytes": entry["bytes"], "source": entry["upstream"]["source"], "release": entry["upstream"]["release"]}
        for entry in inputs.manifest()["files"] if entry["path"].startswith(prefix)
    ]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Building it, once
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def refusal_reason() -> str:
    """Why the list may not be built right now, or nothing when it may. A pure function of what exists, so every guard can be checked without building it."""
    if os.environ.get("PYTEST_CURRENT_TEST"):
        return "the new answer list is built by a person, not by a test"
    if not paths.FREEZE_RECORD.is_file():
        return "nothing has been frozen yet: the new answer list is built after the freeze, so that nothing that was frozen could have been chosen knowing what is in it"
    changed = freeze.verify()["changed"]
    if changed:
        return f"something that was frozen has changed since the freeze ({freeze.named(changed, ', ')}): the list is built on exactly what was frozen, so restore it, or say so in the documents and begin a new release"
    unlike = inputs.problems()
    if unlike:
        return f"what the package reads is not what the manifest records ({freeze.named(unlike, '; ')}): the list is built on exactly what was frozen, so restore it, or say so in the documents and begin a new release"
    if paths.BLOCK_E_ANSWERS.is_file():
        return "the new answer list has been built already: a list that can be built again until it looks the way someone wants is not a list that nobody chose, so remove it only to begin a new release, and say so in the documents"
    return ""


def run() -> dict:
    """Build the new answer list, once, and say how large it is. The rows are not printed; the scorer is the first to read them."""
    reason = refusal_reason()
    if reason:
        raise PermissionError(reason)
    rows, report = build(read_tables(), real_world())
    report["sources"] = sources_of_the_inputs()
    io.write_json(paths.BENCHMARK_OUTPUTS / REPORT_NAME, report)
    io.write_csv(paths.BLOCK_E_ANSWERS, pd.DataFrame(rows, columns=list(COLUMNS)))
    return {
        "answers": report["answers"], "disease_records_kept": report["together"].get("kept", 0),
        **{f"{track}_genes": found["genes"] for track, found in report["by_track"].items()}, **{f"{track}_groups": found["groups"] for track, found in report["by_track"].items()},
        "large_enough": report["floor"]["large_enough"],
    }


__all__ = ["build", "read_tables", "real_world", "refusal_reason", "run", "Tables", "World", "Entry", "FILES", "COLUMNS", "MOST_GENES_IN_A_DISEASE"]
