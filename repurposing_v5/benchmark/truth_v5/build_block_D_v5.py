#!/usr/bin/env python3
"""Block D of version 5: the treatment labels that are built from DDIEM once, after the freeze (protocol sections 6.1 to 6.3).

This file is written and tested only on a synthetic file made from the schema `ddiem.shex` (`fixtures/ddiem_synthetic_v5.rdf`); no DDIEM data row has been read.
It runs once, after the freeze, with no hand edits and no pause.
The choices that the protocol leaves open are in `BUILDER_NOTES_V5.md`; each one takes the reading that gives fewer labels, except the two that the notes name (where the evidence class is read, and what counts as a drug identifier in the check).

The steps of section 6.2
1. `download_pinned` downloads the pinned file (commit `ab6845d2e53c229a565d9c8b31e72367cb2b5e73`, 2,219,471 bytes) and stops if its git blob hash differs.
2. `structure_check` prints counts of classes and evidence types and stops the run, before any label is written, when the file is not what the schema promises:
   fewer than 150 diseases, fewer than 200 drugs, fewer than 300 procedures that name a drug, fewer than half of the drugs with any identifier, a shape violation,
   or fewer than 50 procedures that the evidence rule classes as clinical.
   It prints no gene, drug or outcome, and it reads no outcome.
3. The unit is a procedure that names a disease, crossed with the drugs it names and the genes of the disease.
4. `exclusion_reasons` leaves out every disease that has a gene of dev_v4, v3_B_regression, block C (gene and cluster columns only) or the 198 CDG genes,
   and every disease whose identifiers or label contain one of the ten OMIM numbers of the ontology comments.
5. `assign_clusters` makes the clusters: connected components of the graph of diseases and genes, merged where genes share a ComplexPortal complex.
6. `evidence_of` applies the clinical rule: ECO:0007121 and ECO:0006017 are clinical, every other class (listed or not) is not, and unlisted classes are counted.
7. and 8. `label_procedure` gives positive_strict, positive_weak and no_benefit; a pair with both an effect and a failure is dropped and counted; symptomatic procedures are not counted;
   dietary exclusions go to an exploratory avoid file that is not scored; no contraindicated label is built.
9. `map_drug` maps a drug to a library item by identifier first (ChEBI, PubChem compound, DrugBank through the hashed bridge table), then by exact equality of the
   lower-cased, salt-stripped name to a library name; there is no fuzzy matching, and rows that do not map are dropped and counted by reason.
10. `write_outputs` writes `truth_v5_sealed_D.csv` in the columns of `truth_v4_dev.csv`, its sha256 to `shared/SEALED_D_HASHES.txt`, and a report of counts.

Block C is opened only by `read_block_c_gene_and_cluster`, which loads two columns, `gene` and `cluster_id`, and nothing else; the bridge builder next to this file does not name it.
The builder refuses to run when the freeze record is absent or when a block D output exists, and it never prints a gene, a drug or an outcome.

Run once, from the repository root, by the runner of the freeze (`benchmark/freeze_and_score_sealed_D.py --run` calls it):  repurposing_v5/.venv/bin/python -I repurposing_v5/benchmark/truth_v5/build_block_D_v5.py --run
Without `--run` nothing is built.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import logging
import re
import sys
import time
import traceback
import unicodedata
import warnings
from collections import Counter, defaultdict
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path
from urllib.parse import urlparse

import pandas as pd
from rdflib import Graph, Literal, URIRef
from rdflib.namespace import OWL, RDF, RDFS

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
import io_v5  # noqa: E402
import paths_v5  # noqa: E402

# ---------------------------------------------------------------------------------------------
# step 1: the pinned file
# ---------------------------------------------------------------------------------------------
PIN_COMMIT = "ab6845d2e53c229a565d9c8b31e72367cb2b5e73"
PIN_PATH = "data/ddiem-data.2021-07-04.rdf"
USER_AGENT = "generic-client"


@dataclass(frozen=True)
class Pin:
    """The file that block D is built from; the real pin is `PINNED`, and a test uses a pin of its own with a mock transport."""

    url: str
    size: int
    blob_sha1: str
    filename: str = "ddiem-data.2021-07-04.rdf"
    host: str = "raw.githubusercontent.com"


PINNED = Pin(url=f"https://raw.githubusercontent.com/bio-ontology-research-group/DDIEM/{PIN_COMMIT}/{PIN_PATH}", size=2_219_471, blob_sha1="bf71d119fc2cd7eaf66f8c5ef386a9076dccf883")
Transport = Callable[[str], bytes]


class BuildStopped(RuntimeError):
    """The run stops; the message holds counts and names of schema terms only, never a gene, a drug or an outcome."""


class BuildRefused(BuildStopped):
    """The run does not start: the freeze record is absent, or a block D output exists."""


class HashMismatch(BuildStopped):
    """The downloaded file is not the pinned file."""


class StructureCheckFailed(BuildStopped):
    """The file is not what the schema promises; `report` holds the counts."""

    def __init__(self, message: str, report: StructureReport):
        super().__init__(message)
        self.report = report


def git_blob_sha1(data: bytes) -> str:
    """The hash that `git hash-object` gives: sha1 of "blob <size>" and a NUL byte, then the bytes."""
    return hashlib.sha1(b"blob %d\0" % len(data) + data).hexdigest()


def check_pin(data: bytes, pin: Pin | None = None) -> None:
    pin = pin or PINNED
    if len(data) != pin.size:
        raise HashMismatch(f"the file has {len(data):,} bytes and the pin says {pin.size:,}; the run stops")
    digest = git_blob_sha1(data)
    if digest != pin.blob_sha1:
        raise HashMismatch(f"the git blob hash of the file is {digest} and the pin says {pin.blob_sha1}; the run stops")


def http_transport(url: str) -> bytes:
    """One polite GET of the pinned file: the generic client name, no redirect, three tries, and only the host of the pin."""
    import requests

    if urlparse(url).hostname != PINNED.host:
        raise BuildStopped(f"only {PINNED.host} may be called, not {urlparse(url).hostname}")
    last = "no answer"
    for attempt in range(3):
        try:
            response = requests.get(url, headers={"User-Agent": USER_AGENT}, timeout=(10, 120), allow_redirects=False)
        except requests.RequestException as error:
            last = type(error).__name__
        else:
            if response.status_code == 200:
                return response.content
            last = f"HTTP {response.status_code}"
            if response.status_code not in (429, 500, 502, 503, 504):
                break
        if attempt < 2:
            time.sleep((5.0, 15.0)[attempt])
    raise BuildStopped(f"the pinned file could not be downloaded ({last}); the run stops")


def download_pinned(pin: Pin | None = None, transport: Transport | None = None, folder: Path | None = None) -> Path:
    """The pinned file in the work folder, checked by size and git blob hash; a file that is already there is checked the same way and never replaced."""
    pin = pin or PINNED
    target = paths_v5.check_writable((folder or paths_v5.work_dir() / "downloads" / "ddiem") / pin.filename)
    if target.exists():
        check_pin(target.read_bytes(), pin)
        return target
    data = (transport or http_transport)(pin.url)
    check_pin(data, pin)
    target.parent.mkdir(parents=True, exist_ok=True)
    partial = target.with_suffix(target.suffix + ".part")
    partial.write_bytes(data)
    partial.replace(target)
    return target


# ---------------------------------------------------------------------------------------------
# the schema (ddiem.shex and ddiem.owl at the pinned commit)
# ---------------------------------------------------------------------------------------------
DDIEM = "http://ddiem.phenomebrowser.net/"
OBO = "http://purl.obolibrary.org/obo/"
DC = "http://purl.org/dc/elements/1.1/"


def _d(name: str) -> URIRef:
    return URIRef(DDIEM + name)


def _o(name: str) -> URIRef:
    return URIRef(OBO + name)


T_DISEASE, T_DRUG, T_PHENOTYPE, T_GENE, T_PROTEIN, T_EVIDENCE = (_d(n) for n in ("Disease", "Drug", "Phenotype", "Gene", "ProtienOrEnzyme", "Evidence"))  # the schema spells it "Protien"
T_PROCEDURE, T_COMBINATION = _o("OGMS_0000112"), _o("DDIEM_0000023")
P_GENE_OF_DISEASE, P_HAS_PARTICIPANT, P_HAS_EVIDENCE, P_ABOUT_DISEASE, P_EFFECT_ON_PHENOTYPE, P_CONTRIBUTES, P_PART_OF, P_GENE_OF_PROTEIN = (
    _o(n) for n in ("RO_0004020", "RO_0000057", "RO_0002558", "RO_0002599", "RO_0002212", "RO_0003304", "BFO_0000050", "RO_0002204"))
P_FAILED, P_URL, P_IEMBASE_ACCESSION, P_IEMBASE_URL, P_PARTICIPATES_IN, P_EC, P_UNIPROT, P_KEGG = (
    _d(n) for n in ("failedToContributeToCondition", "url", "iembaseAccessionNumber", "iembaseUrl", "RO_0000056", "ecNumber", "uniprotId", "keggEntryId"))
DC_IDENTIFIER, DC_PROVENANCE = URIRef(DC + "identifier"), URIRef(DC + "provenance")

ONE, OPT, PLUS, ZERO_OR_ONE = (1, 1), (0, None), (1, None), (0, 1)
# Each shape of ddiem.shex without its rdf:type lines (those are checked by `type_problem`): predicate, kind of value ("literal", "iri", "@Shape" for a node of that shape), cardinality.
SHAPES: dict[str, tuple[tuple[URIRef, str, tuple[int, int | None]], ...]] = {
    "Disease": ((RDFS.label, "literal", ONE), (DC_IDENTIFIER, "literal", ONE), (RDFS.comment, "literal", OPT), (P_IEMBASE_ACCESSION, "literal", OPT), (P_IEMBASE_URL, "literal", OPT), (P_GENE_OF_DISEASE, "@Gene", OPT)),
    "Drug": ((RDFS.label, "literal", PLUS), (DC_IDENTIFIER, "literal", OPT), (P_URL, "literal", OPT), (P_PARTICIPATES_IN, "iri", OPT)),
    "Phenotype": ((RDFS.label, "literal", ONE), (P_URL, "literal", OPT), (DC_IDENTIFIER, "literal", OPT), (RDFS.comment, "literal", OPT)),
    "Gene": ((DC_IDENTIFIER, "literal", OPT), (RDFS.label, "literal", ONE)),
    "ProtienOrEnzyme": ((RDFS.label, "literal", ONE), (P_EC, "literal", OPT), (P_UNIPROT, "literal", OPT), (P_KEGG, "literal", OPT), (P_GENE_OF_PROTEIN, "@Gene", OPT)),
    "Procedure": ((P_HAS_PARTICIPANT, "@Drug", PLUS), (P_HAS_EVIDENCE, "@Evidence", OPT), (P_ABOUT_DISEASE, "@Disease", ZERO_OR_ONE), (P_EFFECT_ON_PHENOTYPE, "@Phenotype", OPT),
                  (RDFS.comment, "literal", OPT), (P_FAILED, "literal", OPT), (P_CONTRIBUTES, "literal", OPT)),
    "Combination_Procedure": ((DC_PROVENANCE, "literal", PLUS), (P_HAS_EVIDENCE, "@Evidence", PLUS), (P_PART_OF, "@Procedure", PLUS), (P_ABOUT_DISEASE, "@Disease", ONE),
                              (P_EFFECT_ON_PHENOTYPE, "@Phenotype", OPT), (RDFS.comment, "literal", OPT), (P_FAILED, "literal", OPT), (P_CONTRIBUTES, "literal", OPT)),
    "Evidence": ((DC_IDENTIFIER, "literal", OPT), (P_URL, "literal", OPT)),
}
SINGLE_TYPE = {"Disease": T_DISEASE, "Drug": T_DRUG, "Phenotype": T_PHENOTYPE, "Gene": T_GENE, "ProtienOrEnzyme": T_PROTEIN, "Evidence": T_EVIDENCE}

# The procedure classes of ddiem.owl: id -> (label, parent). OGMS_0000112 is the root.
CLASSES: dict[str, tuple[str, str]] = {
    "DDIEM_0000001": ("metabolic disease therapeutic procedure", "OGMS_0000112"),
    "DDIEM_0000002": ("complementation therapy", "DDIEM_0000005"),
    "DDIEM_0000004": ("direct complementation of a genetically defective protein", "DDIEM_0000002"),
    "DDIEM_0000005": ("mechanistically predicated therapeutic procedure", "DDIEM_0000001"),
    "DDIEM_0000006": ("compensatory complementation of a genetically defective protein", "DDIEM_0000002"),
    "DDIEM_0000008": ("dietary regime modification", "DDIEM_0000005"),
    "DDIEM_0000009": ("dietary exclusion", "DDIEM_0000008"),
    "DDIEM_0000010": ("dietary supplementation", "DDIEM_0000008"),
    "DDIEM_0000011": ("metabolite replacement", "DDIEM_0000006"),
    "DDIEM_0000012": ("activity modification of a genetically defective protein", "DDIEM_0000006"),
    "DDIEM_0000013": ("symptomatic therapeutic procedure", "DDIEM_0000001"),
    "DDIEM_0000014": ("surgical or physical therapeutic procedure", "DDIEM_0000001"),
    "DDIEM_0000015": ("functional complementation of a genetically defective protein by inhibition", "DDIEM_0000021"),
    "DDIEM_0000016": ("functional complementation of a genetically defective protein by stimulation", "DDIEM_0000021"),
    "DDIEM_0000017": ("activity modification of a genetically defective protein by epigenetic manipulation", "DDIEM_0000012"),
    "DDIEM_0000018": ("activity modification of a genetically defective protein by genome editing", "DDIEM_0000012"),
    "DDIEM_0000019": ("activity modification of a genetically defective protein by transcriptional or translational modification", "DDIEM_0000012"),
    "DDIEM_0000020": ("direct complementation of a genetically defective protein by gene therapy", "DDIEM_0000004"),
    "DDIEM_0000021": ("functional complementation of a genetically defective protein", "DDIEM_0000002"),
    "DDIEM_0000022": ("procedure to mitigate dominant effects of a genetically abnormal protein", "DDIEM_0000005"),
    "DDIEM_0000023": ("combination therapeutic procedure", "OGMS_0000112"),
}
PROCEDURE_TYPE_IRIS = frozenset({T_PROCEDURE, *(_o(c) for c in CLASSES)})
# Step 7: a procedure of one of these classes (or of a child class) may be a positive.
ELIGIBLE_GROUPS = {"metabolite_replacement": "DDIEM_0000011", "dietary_supplementation": "DDIEM_0000010", "activity_modification": "DDIEM_0000012", "functional_complementation": "DDIEM_0000021"}
SYMPTOMATIC_CLASS, DIETARY_EXCLUSION_CLASS = "DDIEM_0000013", "DDIEM_0000009"

# Step 6: the evidence classes. Anything else, listed as not clinical or not listed at all, is not clinical; the unlisted ones are counted.
CLINICAL_ECO = frozenset({"ECO:0007121", "ECO:0006017"})
NOT_CLINICAL_ECO = {"ECO:0000179": "animal", "ECO:0001565": "cell-based", "ECO:0000305": "curator inference"}
ECO_TEXT = re.compile(r"(?<![A-Za-z0-9])ECO[:_](\d{7})(?!\d)")

# Step 4
OMIM_EXCLUDED = ("162300", "227810", "232400", "234500", "248360", "261600", "602522", "606785", "608643", "611283")
BLOCKS = ("dev_v4", "v3_B_regression", "sealed_C", "cdg198")
BLOCK_C_COLUMNS = ("gene", "cluster_id")

# Step 10
OUTPUT_COLUMNS = ["truth_id", "v3_truth_id", "origin_split", "cluster_id", "gene", "disorder", "intervention", "therapeutic_id", "v3_intervention_id", "is_approved_drug", "is_supplement_nutrient",
                  "mechanism_class", "label", "evidence_level", "direction_of_disease_mechanism", "source", "quote", "v4_split", "intervention_id"]
TRUTH_NAME, AVOID_NAME, REPORT_NAME = "truth_v5_sealed_D.csv", "truth_v5_sealed_D_avoid_exploratory.csv", "block_D_report_v5.json"
ORIGIN_SPLIT, SPLIT_NAME = "ddiem_2021_07_04", "sealed_D"
LIBRARY_FILES = ("L_drug_approved_v4.csv", "L_nutr_clean_v4.csv")


# ---------------------------------------------------------------------------------------------
# reading the graph
# ---------------------------------------------------------------------------------------------
_PREFIXES = ((DDIEM, "ddiem:"), (OBO, "obo:"), (DC, "dc:"), (str(RDF), "rdf:"), (str(RDFS), "rdfs:"))


def short(iri: URIRef | str) -> str:
    text = str(iri)
    for namespace, prefix in _PREFIXES:
        if text.startswith(namespace):
            return prefix + text[len(namespace):]
    return text


def clean(text: object) -> str:
    return " ".join(str(text).split())


def values(graph: Graph, node, predicate: URIRef) -> list:
    """The distinct objects of a node and a predicate, in a fixed order."""
    return sorted(set(graph.objects(node, predicate)), key=lambda o: (type(o).__name__, str(o)))


def literals(graph: Graph, node, predicate: URIRef) -> list[str]:
    return sorted({clean(o) for o in graph.objects(node, predicate) if isinstance(o, Literal) and clean(o)})


@dataclass
class Index:
    types: dict
    non_iri_types: Counter
    shapes: dict


def shapes_of(types: set) -> set[str]:
    out = {name for name, iri in SINGLE_TYPE.items() if iri in types}
    if T_COMBINATION in types:
        out.add("Combination_Procedure")
    elif types & PROCEDURE_TYPE_IRIS:
        out.add("Procedure")
    return out


def build_index(graph: Graph) -> Index:
    types: dict = defaultdict(set)
    non_iri: Counter = Counter()
    for subject, obj in graph.subject_objects(RDF.type):
        types.setdefault(subject, set())
        if isinstance(obj, URIRef):
            types[subject].add(obj)
        else:
            non_iri[subject] += 1
    return Index(dict(types), non_iri, {node: shapes_of(t) for node, t in types.items()})


# Types that a node may carry besides the type of its shape without being a violation. It is exactly one type, owl:NamedIndividual, which an OWL API export adds to every
# individual and which carries no information about a label: ddiem.shex lists no such type, and a strict reading would stop the one run over it (amendment 7 of the protocol,
# decided before the freeze and before any DDIEM data row was seen; BUILDER_NOTES_V5.md, decision 18). Any other extra type is still a shape violation.
TOLERATED_EXTRA_TYPES: frozenset[URIRef] = frozenset({OWL.NamedIndividual})


def type_problem(shape: str, node, index: Index) -> str | None:
    """The rdf:type lines of the shapes, with the ShEx rule that every rdf:type triple must be matched by a line of the shape."""
    types = set(index.types[node]) - TOLERATED_EXTRA_TYPES
    if index.non_iri_types.get(node):
        return "type_not_an_iri"
    if shape == "Evidence":
        # ddiem.shex lists no evidence class at all, yet the protocol reads one (ECO) from the file; an ECO class on an evidence node is therefore not a violation, any other extra type is
        return None if T_EVIDENCE in types and all(t == T_EVIDENCE or eco_ids_in(str(t)) for t in types) else "unexpected_type"
    if shape in SINGLE_TYPE:
        return None if types == {SINGLE_TYPE[shape]} else "unexpected_type"
    if shape == "Procedure":
        if T_PROCEDURE not in types:
            return "missing_type_OGMS_0000112"
        return None if len(index.types[node]) >= 2 else "missing_a_type_besides_OGMS_0000112"
    return None if types == {T_COMBINATION, T_PROCEDURE} else "unexpected_type"


def shape_problems(graph: Graph, index: Index, node, shape: str) -> list[tuple[str, str]]:
    problems: list[tuple[str, str]] = []
    if not isinstance(node, URIRef):
        problems.append(("node", "not_an_iri"))
    issue = type_problem(shape, node, index)
    if issue:
        problems.append(("rdf:type", issue))
    for predicate, kind, (low, high) in SHAPES[shape]:
        objects = set(graph.objects(node, predicate))
        reason = None
        if len(objects) < low:
            reason = "missing"
        elif high is not None and len(objects) > high:
            reason = "too_many"
        else:
            for obj in objects:
                if kind == "literal" and not isinstance(obj, Literal):
                    reason = "not_a_literal"
                elif kind == "iri" and not isinstance(obj, URIRef):
                    reason = "not_an_iri"
                elif kind.startswith("@") and (not isinstance(obj, URIRef) or kind[1:] not in index.shapes.get(obj, ())):
                    reason = "reference_to_a_node_of_another_shape"
        if reason:
            problems.append((short(predicate), reason))
    return problems


def validate_shapes(graph: Graph, index: Index) -> Counter:
    """Counts of nodes by (shape, predicate, reason) over every node that the types select for a shape; the keys hold schema terms and never a node."""
    violations: Counter = Counter()
    for node in sorted(index.shapes, key=str):
        for shape in sorted(index.shapes[node]):
            for predicate, reason in shape_problems(graph, index, node, shape):
                violations[f"{shape}|{predicate}|{reason}"] += 1
    return violations


# ---------------------------------------------------------------------------------------------
# the records
# ---------------------------------------------------------------------------------------------
def eco_ids_in(text: str) -> set[str]:
    return {f"ECO:{m}" for m in ECO_TEXT.findall(text)}


GENE_ID_PATTERNS = (("HGNC", re.compile(r"HGNC[:_ ]?(\d+)", re.I)), ("NCBIGENE", re.compile(r"(?:NCBIGene|GeneID|Entrez(?:Gene)?)[:_ ]?(\d+)", re.I)))
ENSEMBL_GENE = re.compile(r"(ENSG\d{11})", re.I)
CHEBI_ID = re.compile(r"CHEBI[:_]\s*(\d+)", re.I)
DRUGBANK_ID = re.compile(r"(?<![A-Za-z0-9])DB(\d{5})(?!\d)", re.I)
PUBCHEM_CID = (
    re.compile(r"pubchem\.ncbi\.nlm\.nih\.gov/(?:rest/pug/)?compound/(?:cid/)?(\d+)", re.I),
    re.compile(r"pubchem\.ncbi\.nlm\.nih\.gov/\S*?[?&]cid=(\d+)", re.I),
    re.compile(r"identifiers\.org/pubchem\.compound[:/](\d+)", re.I),
    re.compile(r"(?<![A-Za-z0-9])PubChem[ _.-]?(?:Compound[ _.-]?)?CID[:#=\s]*(\d+)", re.I),
    re.compile(r"(?<![A-Za-z0-9])PubChem[ _.-]?Compound[:#=\s/]*(\d+)", re.I),
    re.compile(r"(?<![A-Za-z0-9])CID[:#]\s*(\d+)", re.I),
)


@dataclass(frozen=True)
class GeneRec:
    symbol: str
    key: str
    tokens: frozenset[str]


@dataclass(frozen=True)
class DiseaseRec:
    iri: str
    label: str
    text: str
    genes: tuple[GeneRec, ...]


@dataclass(frozen=True)
class IdSet:
    chebi: frozenset[str] = frozenset()
    pubchem: frozenset[str] = frozenset()
    drugbank: frozenset[str] = frozenset()

    @property
    def any(self) -> bool:
        return bool(self.chebi or self.pubchem or self.drugbank)


@dataclass(frozen=True)
class DrugRec:
    iri: str
    labels: tuple[str, ...]
    ids: IdSet
    has_dc_identifier: bool


@dataclass(frozen=True)
class EvidenceRec:
    iri: str
    key: str
    eco: frozenset[str]


@dataclass(frozen=True)
class ClassCall:
    kind: str                       # eligible, symptomatic, dietary_exclusion, mixed, other
    groups: tuple[str, ...] = ()


@dataclass(frozen=True)
class ProcRec:
    iri: str
    class_ids: tuple[str, ...]
    other_type_iris: tuple[str, ...]
    call: ClassCall
    eco_own: frozenset[str]
    evidence: tuple[EvidenceRec, ...]
    drugs: tuple[str, ...]
    disease: str | None
    effect: bool
    failed: bool
    comment: str
    failed_text: str


@dataclass
class Model:
    diseases: dict[str, DiseaseRec]
    drugs: dict[str, DrugRec]
    procedures: list[ProcRec]
    counts: dict[str, int]


def gene_tokens(label: str, id_texts: list[str]) -> frozenset[str]:
    """What a gene node can be matched on: its label (and the parts of a label with separators), and the HGNC, Ensembl and NCBI gene identifiers that it carries."""
    tokens = {label.upper(), re.sub(r"\(.*?\)", "", label).strip().upper()}
    tokens |= {part.strip().upper() for part in re.split(r"[;,/|]", label) if part.strip()}
    for text in id_texts:
        for name, pattern in GENE_ID_PATTERNS:
            tokens |= {f"{name}:{int(m)}" for m in pattern.findall(text)}
        tokens |= {m.upper() for m in ENSEMBL_GENE.findall(text)}
    tokens.discard("")
    return frozenset(tokens)


def drug_ids(texts: list[str]) -> IdSet:
    """Identifiers of the three kinds that step 9 may use; a bare number, or "PubChem:123" without compound or CID, is not read as an identifier."""
    chebi, pubchem, drugbank = set(), set(), set()
    for text in texts:
        chebi |= {f"CHEBI:{int(m)}" for m in CHEBI_ID.findall(text)}
        drugbank |= {f"DB{m}" for m in DRUGBANK_ID.findall(text)}
        for pattern in PUBCHEM_CID:
            pubchem |= {str(int(m)) for m in pattern.findall(text)}
    return IdSet(frozenset(chebi), frozenset(pubchem), frozenset(drugbank))


def class_ids_of(types: set) -> tuple[list[str], list[str]]:
    """The DDIEM class ids a procedure carries, and the other type IRIs (counted, never printed in clear)."""
    known, other = [], []
    for iri in sorted(types, key=str):
        local = str(iri)[len(OBO):] if str(iri).startswith(OBO) else ""
        if local in CLASSES and iri != T_COMBINATION:
            known.append(local)
        elif iri != T_PROCEDURE and not eco_ids_in(str(iri)):
            other.append(str(iri))
    return known, other


def closure(class_ids) -> set[str]:
    out: set[str] = set()
    for class_id in class_ids:
        while class_id in CLASSES and class_id not in out:
            out.add(class_id)
            class_id = CLASSES[class_id][1]
    return out


def classify(class_ids) -> ClassCall:
    """Which kind of procedure: eligible (a class of step 7 or a child), symptomatic, dietary exclusion, mixed (an eligible class together with one of the other two) or other."""
    closed = closure(class_ids)
    groups = tuple(sorted(name for name, root in ELIGIBLE_GROUPS.items() if root in closed))
    symptomatic, exclusion = SYMPTOMATIC_CLASS in closed, DIETARY_EXCLUSION_CLASS in closed
    if groups and (symptomatic or exclusion):
        return ClassCall("mixed", groups)
    if groups:
        return ClassCall("eligible", groups)
    if symptomatic and exclusion:
        return ClassCall("mixed")
    if symptomatic:
        return ClassCall("symptomatic")
    if exclusion:
        return ClassCall("dietary_exclusion")
    return ClassCall("other")


def evidence_record(graph: Graph, index: Index, node) -> EvidenceRec:
    identifiers = literals(graph, node, DC_IDENTIFIER)
    urls = literals(graph, node, P_URL)
    eco = set()
    for iri in index.types.get(node, ()):
        eco |= eco_ids_in(str(iri))
    for text in identifiers + urls:
        eco |= eco_ids_in(text)
    # the key that tells two records apart: the identifiers, else the urls, else the node; a class of evidence is never an identifier of a record
    plain = [t for t in identifiers if not eco_ids_in(t)] or [t for t in urls if not eco_ids_in(t)]
    return EvidenceRec(str(node), "|".join(plain) if plain else str(node), frozenset(eco))


def build_model(graph: Graph, index: Index, outcomes: bool = False) -> Model:
    """The records of the file; the effect on a phenotype, the failed-to-contribute statement and the comment are read only when `outcomes` is true (after the structure check)."""
    shapes = index.shapes

    def nodes(shape: str) -> list:
        return sorted((n for n, s in shapes.items() if shape in s), key=str)

    def is_a(node, shape: str) -> bool:
        return shape in shapes.get(node, ())

    genes: dict[str, GeneRec] = {}
    for node in nodes("Gene"):
        labels = literals(graph, node, RDFS.label)
        if labels:
            symbol = labels[0]
            genes[str(node)] = GeneRec(symbol, symbol.upper(), gene_tokens(symbol, literals(graph, node, DC_IDENTIFIER) + [str(node)]))
    diseases: dict[str, DiseaseRec] = {}
    for node in nodes("Disease"):
        labels = literals(graph, node, RDFS.label)
        identifiers = literals(graph, node, DC_IDENTIFIER) + literals(graph, node, P_IEMBASE_ACCESSION) + literals(graph, node, P_IEMBASE_URL)
        text = " | ".join([*labels, *identifiers, str(node), *literals(graph, node, RDFS.comment)])
        gene_nodes = [g for g in values(graph, node, P_GENE_OF_DISEASE) if is_a(g, "Gene") and str(g) in genes]
        diseases[str(node)] = DiseaseRec(str(node), labels[0] if labels else "", text, tuple(genes[str(g)] for g in gene_nodes))
    drugs: dict[str, DrugRec] = {}
    for node in nodes("Drug"):
        identifiers = literals(graph, node, DC_IDENTIFIER)
        texts = [*identifiers, *literals(graph, node, P_URL), str(node)]
        drugs[str(node)] = DrugRec(str(node), tuple(literals(graph, node, RDFS.label)), drug_ids(texts), bool(identifiers))
    procedures: list[ProcRec] = []
    for node in nodes("Procedure"):
        known, other = class_ids_of(index.types[node])
        eco_own: set[str] = set()
        for iri in index.types[node]:
            eco_own |= eco_ids_in(str(iri))
        disease_nodes = [d for d in values(graph, node, P_ABOUT_DISEASE) if is_a(d, "Disease")]
        phenotypes = [p for p in values(graph, node, P_EFFECT_ON_PHENOTYPE) if is_a(p, "Phenotype")] if outcomes else []
        failed = literals(graph, node, P_FAILED) if outcomes else []
        comments = literals(graph, node, RDFS.comment) if outcomes else []
        procedures.append(ProcRec(
            iri=str(node), class_ids=tuple(known), other_type_iris=tuple(other), call=classify(known), eco_own=frozenset(eco_own),
            evidence=tuple(evidence_record(graph, index, e) for e in values(graph, node, P_HAS_EVIDENCE) if is_a(e, "Evidence")),
            drugs=tuple(str(d) for d in values(graph, node, P_HAS_PARTICIPANT) if is_a(d, "Drug")),
            disease=str(disease_nodes[0]) if len(disease_nodes) == 1 else None, effect=bool(phenotypes), failed=bool(failed),
            comment=comments[0] if comments else "", failed_text=failed[0] if failed else ""))
    combos = nodes("Combination_Procedure")
    counts = {"diseases": len(diseases), "drugs": len(drugs), "phenotypes": len(nodes("Phenotype")), "genes": len(nodes("Gene")), "proteins_or_enzymes": len(nodes("ProtienOrEnzyme")),
              "evidence_nodes": len(nodes("Evidence")), "procedures": len(procedures), "combination_procedures": len(combos),
              "combination_procedures_naming_a_disease": sum(bool(list(graph.objects(c, P_ABOUT_DISEASE))) for c in combos),
              "nodes_with_no_schema_type": sum(1 for n, s in shapes.items() if not s), "triples": len(graph)}
    return Model(diseases, drugs, procedures, counts)


def evidence_of(proc: ProcRec) -> tuple[bool, frozenset[str], frozenset[str]]:
    """Step 6 and the strictness of step 7: (is clinical, the clinical ECO classes found, the keys of the distinct clinical evidence records).

    A procedure is clinical when it carries a clinical class itself or through a linked evidence record.
    A record is a clinical record when it carries a clinical class itself; a record without a class of its own takes the classes of the procedure,
    but only when every class of the procedure is clinical, so that a procedure with a clinical and a non-clinical class never counts a record it cannot place.
    """
    clinical_classes = set(proc.eco_own & CLINICAL_ECO)
    inherits = bool(proc.eco_own) and proc.eco_own <= CLINICAL_ECO
    keys = set()
    for record in proc.evidence:
        clinical_classes |= record.eco & CLINICAL_ECO
        if record.eco & CLINICAL_ECO or (not record.eco and inherits):
            keys.add(record.key)
    return bool(clinical_classes), frozenset(clinical_classes), frozenset(keys)


# ---------------------------------------------------------------------------------------------
# step 2: the structure check
# ---------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Thresholds:
    min_diseases: int = 150
    min_drugs: int = 200
    min_procedures_naming_a_drug: int = 300
    min_share_of_drugs_with_an_identifier: float = 0.5
    max_shape_violations: int = 0
    min_clinical_procedures: int = 50


THRESHOLDS = Thresholds()


@dataclass
class StructureReport:
    counts: dict[str, int] = field(default_factory=dict)
    class_counts: dict[str, int] = field(default_factory=dict)
    evidence_counts: dict[str, int] = field(default_factory=dict)
    violations: dict[str, int] = field(default_factory=dict)
    criteria: list[dict] = field(default_factory=list)
    parse_error: bool = False

    @property
    def passed(self) -> bool:
        return not self.parse_error and all(c["passed"] for c in self.criteria)

    def failed_names(self) -> list[str]:
        return ["file_is_not_readable_rdf_xml"] if self.parse_error else [c["name"] for c in self.criteria if not c["passed"]]

    def to_json(self) -> dict:
        return {"class_counts": self.class_counts, "counts": self.counts, "criteria": self.criteria, "evidence_counts": self.evidence_counts, "parse_error": self.parse_error,
                "passed": self.passed, "violations": self.violations}


def structure_check(graph: Graph, thresholds: Thresholds | None = None) -> StructureReport:
    """The counts and the criteria of step 2; no outcome property is read for the model and no label is made."""
    thresholds = thresholds or THRESHOLDS
    index = build_index(graph)
    violations = validate_shapes(graph, index)
    model = build_model(graph, index)
    named_a_drug = [p for p in model.procedures if p.drugs]
    drugs = list(model.drugs.values())
    with_identifier = sum(1 for d in drugs if d.has_dc_identifier or d.ids.any)
    clinical = sum(1 for p in named_a_drug if evidence_of(p)[0])
    class_counts: Counter = Counter()
    evidence_counts: Counter = Counter()
    other_types: Counter = Counter()
    for proc in model.procedures:
        for class_id in proc.class_ids:
            class_counts[f"{class_id} ({CLASSES[class_id][0]})"] += 1
        for iri in proc.other_type_iris:
            other_types["other_type_" + hashlib.sha256(iri.encode("utf-8")).hexdigest()[:8]] += 1
        if not proc.class_ids:
            class_counts["no DDIEM class"] += 1
        for eco in sorted(proc.eco_own):
            evidence_counts[f"{eco} on a procedure"] += 1
    for node, shapes in index.shapes.items():
        if "Evidence" in shapes:
            for eco in sorted(evidence_record(graph, index, node).eco):
                evidence_counts[f"{eco} on an evidence record"] += 1
    unlisted = sorted({k.split(" ")[0] for k in evidence_counts} - CLINICAL_ECO - set(NOT_CLINICAL_ECO))
    counts = dict(model.counts)
    counts.update({
        "procedures_naming_a_drug": len(named_a_drug),
        "procedures_naming_a_disease": sum(1 for p in model.procedures if p.disease),
        "procedures_naming_a_drug_and_a_disease": sum(1 for p in named_a_drug if p.disease),
        "drugs_with_any_identifier": with_identifier,
        "drugs_with_a_dc_identifier": sum(1 for d in drugs if d.has_dc_identifier),
        "drugs_with_a_recognised_identifier": sum(1 for d in drugs if d.ids.any),
        "drugs_with_a_chebi_identifier": sum(1 for d in drugs if d.ids.chebi),
        "drugs_with_a_pubchem_identifier": sum(1 for d in drugs if d.ids.pubchem),
        "drugs_with_a_drugbank_identifier": sum(1 for d in drugs if d.ids.drugbank),
        "procedures_classed_clinical": clinical,
        "procedures_with_an_unlisted_evidence_class": sum(1 for p in model.procedures if (p.eco_own | {e for r in p.evidence for e in r.eco}) - CLINICAL_ECO - set(NOT_CLINICAL_ECO)),
        "unlisted_evidence_classes": len(unlisted),
        "diseases_with_a_gene": sum(1 for d in model.diseases.values() if d.genes),
        "shape_violations": sum(violations.values()),
    })
    report = StructureReport(counts=counts, class_counts={**dict(sorted(class_counts.items())), **dict(sorted(other_types.items()))},
                             evidence_counts=dict(sorted(evidence_counts.items())), violations=dict(sorted(violations.items())))
    t = thresholds
    share = with_identifier / len(drugs) if drugs else 0.0
    report.criteria = [
        {"name": "diseases", "value": len(model.diseases), "threshold": f"at least {t.min_diseases}", "passed": len(model.diseases) >= t.min_diseases},
        {"name": "drugs", "value": len(drugs), "threshold": f"at least {t.min_drugs}", "passed": len(drugs) >= t.min_drugs},
        {"name": "procedures_naming_a_drug", "value": len(named_a_drug), "threshold": f"at least {t.min_procedures_naming_a_drug}", "passed": len(named_a_drug) >= t.min_procedures_naming_a_drug},
        {"name": "drugs_with_any_identifier", "value": with_identifier, "threshold": f"at least {t.min_share_of_drugs_with_an_identifier:.0%} of the drugs", "passed": bool(drugs) and share >= t.min_share_of_drugs_with_an_identifier},
        {"name": "shape_violations", "value": sum(violations.values()), "threshold": f"at most {t.max_shape_violations}", "passed": sum(violations.values()) <= t.max_shape_violations},
        {"name": "procedures_classed_clinical", "value": clinical, "threshold": f"at least {t.min_clinical_procedures}", "passed": clinical >= t.min_clinical_procedures},
    ]
    return report


def format_structure_report(report: StructureReport) -> list[str]:
    """The lines of the check: counts, names of schema terms and ids of classes only."""
    lines = ["STRUCTURE CHECK of the downloaded file (counts only; no gene, drug or outcome is printed)"]
    if report.parse_error:
        lines.append("the file could not be read as RDF/XML")
    for key, value in report.counts.items():
        lines.append(f"  {key}: {value:,}")
    lines.append("  procedure classes found (procedures that carry the class):")
    lines.extend(f"    {key}: {value:,}" for key, value in report.class_counts.items())
    lines.append("  evidence classes found (ECO:0007121 and ECO:0006017 are clinical, every other class is not and unlisted ones are counted):")
    lines.extend(f"    {key}: {value:,}" for key, value in report.evidence_counts.items())
    lines.append("  shape violations (shape | predicate | reason: nodes):")
    lines.extend(f"    {key}: {value:,}" for key, value in report.violations.items())
    lines.append("  criteria:")
    lines.extend(f"    {c['name']}: {c['value']:,} (needs {c['threshold']}): {'ok' if c['passed'] else 'FAILED'}" for c in report.criteria)
    lines.append("  result: " + ("the structure is as the schema promises" if report.passed else "STOP, the file is not what the schema promises: " + ", ".join(report.failed_names())))
    return lines


def parse_graph(path: Path) -> Graph | None:
    """The file as a graph, or None when it is not readable RDF/XML.

    rdflib writes a warning that holds the node name when an IRI or a literal looks odd, and the runner copies the console of this module into a committed record;
    the warnings are silenced here so that no gene or drug name can reach the console that way.
    """
    graph = Graph()
    logger = logging.getLogger("rdflib")
    previous = logger.level
    logger.setLevel(logging.CRITICAL + 1)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            graph.parse(str(path), format="xml")
    except Exception:
        return None
    finally:
        logger.setLevel(previous)
    return graph


# ---------------------------------------------------------------------------------------------
# step 4: what is left out
# ---------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Reference:
    """The genes that block D must not touch (symbols in upper case, and for the CDG genes also their previous symbols and identifiers) and the cluster ids already in use."""

    gene_tokens: dict[str, frozenset[str]]
    clusters: dict[str, frozenset[str]]
    omim: tuple[str, ...] = OMIM_EXCLUDED


def read_columns(path: Path, columns: list[str]) -> pd.DataFrame:
    return pd.read_csv(path, usecols=columns, dtype=str, keep_default_na=False)


def read_block_c_gene_and_cluster(path: Path) -> pd.DataFrame:
    """The gene column and the cluster column of block C, and nothing else: no label, no drug, no quote is loaded."""
    try:
        frame = pd.read_csv(path, usecols=list(BLOCK_C_COLUMNS), dtype=str, keep_default_na=False)
    except ValueError as error:
        raise BuildStopped("the gene and cluster columns of block C were not found") from error
    return frame[list(BLOCK_C_COLUMNS)]


def read_reference(dev: Path, b_regression: Path, block_c: Path, cdg_genes: Path, omim: tuple[str, ...] = OMIM_EXCLUDED) -> Reference:
    gene_sets: dict[str, frozenset[str]] = {}
    cluster_sets: dict[str, frozenset[str]] = {}
    for name, path in (("dev_v4", dev), ("v3_B_regression", b_regression)):
        frame = read_columns(path, ["gene", "cluster_id"])
        gene_sets[name], cluster_sets[name] = frozenset(frame["gene"].str.strip().str.upper()) - {""}, frozenset(frame["cluster_id"].str.strip()) - {""}
    frame = read_block_c_gene_and_cluster(block_c)
    gene_sets["sealed_C"], cluster_sets["sealed_C"] = frozenset(frame["gene"].str.strip().str.upper()) - {""}, frozenset(frame["cluster_id"].str.strip()) - {""}
    cdg = read_columns(cdg_genes, ["gene", "hgnc_id", "entrez_id", "ensembl_gene_id", "previous_symbols"])
    tokens: set[str] = set()
    for row in cdg.itertuples(index=False):
        tokens.add(row.gene.strip().upper())
        tokens |= {s.strip().upper() for s in row.previous_symbols.split("|") if s.strip()}
        if row.hgnc_id.strip():
            tokens |= {f"HGNC:{int(m)}" for m in re.findall(r"(\d+)", row.hgnc_id)}
        if row.entrez_id.strip():
            tokens |= {f"NCBIGENE:{int(m)}" for m in re.findall(r"(\d+)", row.entrez_id)}
        if row.ensembl_gene_id.strip():
            tokens.add(row.ensembl_gene_id.strip().upper())
    gene_sets["cdg198"] = frozenset(tokens) - {""}
    cluster_sets["cdg198"] = frozenset()
    return Reference(gene_sets, cluster_sets, tuple(omim))


def exclusion_reasons(disease: DiseaseRec, reference: Reference) -> list[str]:
    """Why a disease is left out: a gene in one of the four gene sets, and an OMIM number in its identifiers, label or comments (a number is matched as a whole number)."""
    reasons = []
    tokens = set().union(*(g.tokens for g in disease.genes)) if disease.genes else set()
    for block in BLOCKS:
        if tokens & reference.gene_tokens.get(block, frozenset()):
            reasons.append(f"gene_in_{block}")
    if any(re.search(rf"(?<!\d){re.escape(number)}(?!\d)", disease.text) for number in reference.omim):
        reasons.append("omim_number")
    return reasons


# ---------------------------------------------------------------------------------------------
# step 5: the clusters
# ---------------------------------------------------------------------------------------------
def read_complexes(path: Path) -> list[tuple[str, frozenset[str]]]:
    frame = read_columns(path, ["complex_id", "genes"])
    return [(row.complex_id, frozenset(g.strip().upper() for g in row.genes.split(";") if g.strip())) for row in frame.itertuples(index=False)]


def assign_clusters(diseases: list[DiseaseRec], complexes: list[tuple[str, frozenset[str]]]) -> dict[str, str]:
    """Gene key -> cluster id: the components of the graph of diseases and genes, joined where genes share a complex; numbered by the smallest gene key of each."""
    parent: dict = {}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        parent.setdefault(a, a)
        parent.setdefault(b, b)
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb, key=str)] = min(ra, rb, key=str)

    present: set[str] = set()
    for disease in diseases:
        for gene in disease.genes:
            union(("D", disease.iri), ("G", gene.key))
            present.add(gene.key)
    for _complex_id, members in complexes:
        here = sorted(members & present)
        for other in here[1:]:
            union(("G", here[0]), ("G", other))
    components: dict = defaultdict(set)
    for gene_key in present:
        components[find(("G", gene_key))].add(gene_key)
    ordered = sorted(components.values(), key=lambda keys: min(keys))
    width = max(3, len(str(len(ordered))))
    return {key: f"D5_CL{n:0{width}d}" for n, keys in enumerate(ordered, start=1) for key in keys}


# ---------------------------------------------------------------------------------------------
# step 9: the libraries and the mapping
# ---------------------------------------------------------------------------------------------
SALT_AFTER = frozenset(("hydrochloride", "dihydrochloride", "hydrobromide", "hydroiodide", "hydrate", "monohydrate", "dihydrate", "trihydrate", "tetrahydrate", "pentahydrate", "hexahydrate", "heptahydrate",
                        "anhydrous", "sulfate", "sulphate", "bisulfate", "phosphate", "diphosphate", "acetate", "citrate", "tartrate", "bitartrate", "maleate", "fumarate", "succinate", "mesylate",
                        "besylate", "tosylate", "nitrate", "bromide", "chloride", "iodide", "fluoride", "lactate", "gluconate", "oxalate", "carbonate", "bicarbonate", "hydroxide", "oxide",
                        "napsylate", "edisylate", "pamoate", "stearate", "palmitate"))
SALT_BEFORE = frozenset(("sodium", "disodium", "potassium", "dipotassium", "calcium", "magnesium", "lithium", "ammonium"))


def norm_name(text: str) -> str:
    return " ".join(unicodedata.normalize("NFKC", str(text)).lower().split())


def strip_salts(name: str) -> str:
    """The name without leading cation words and trailing anion and hydrate words; a name that would be left with nothing but such words is left as it is."""
    words = name.split()
    while len(words) > 1 and words[-1] in SALT_AFTER:
        words.pop()
    while len(words) > 1 and words[0] in SALT_BEFORE:
        words.pop(0)
    if all(w in SALT_AFTER or w in SALT_BEFORE for w in words):
        return name
    return " ".join(words)


@dataclass(frozen=True)
class Item:
    tid: str
    name: str
    chembl_id: str
    chebi_id: str
    pubchem_cid: str
    v3_ids: str
    is_approved_drug: bool
    is_supplement_nutrient: bool


@dataclass
class Library:
    items: dict[str, Item]
    by_chebi: dict[str, list[str]]
    by_pubchem: dict[str, list[str]]
    by_name: dict[str, list[str]]
    group_of: dict[str, str]
    file_sha256: dict[str, str] = field(default_factory=dict)

    def canon(self, tid: str) -> str:
        return self.group_of.get(tid, tid)


def load_library(library_dir: Path, record: Path | None = None) -> Library:
    folder = Path(library_dir)
    if record is not None:
        recorded = json.loads(Path(record).read_text(encoding="utf-8"))["sha256"]
        for name in LIBRARY_FILES:
            if recorded.get(name) != io_v5.sha256_file(folder / name):
                raise BuildStopped(f"{name} is not the file that {Path(record).name} names")
    items: dict[str, Item] = {}
    for name in LIBRARY_FILES:
        frame = pd.read_csv(folder / name, dtype=str, keep_default_na=False)
        for row in frame.itertuples(index=False):
            item = Item(row.therapeutic_id, row.name, row.chembl_id.strip(), row.chebi_id.strip(), str(row.pubchem_cid).strip(), row.v3_ids, row.is_approved_drug == "True", row.is_supplement_nutrient == "True")
            if items.setdefault(item.tid, item) != item:
                raise BuildStopped("an item of the two libraries has two different rows")
    by_chebi: dict[str, list[str]] = defaultdict(list)
    by_pubchem: dict[str, list[str]] = defaultdict(list)
    by_name: dict[str, list[str]] = defaultdict(list)
    for tid in sorted(items):
        item = items[tid]
        if item.chebi_id:
            by_chebi[f"CHEBI:{int(re.sub(r'[^0-9]', '', item.chebi_id))}"].append(tid)
        if item.pubchem_cid:
            by_pubchem[str(int(item.pubchem_cid))].append(tid)
        if norm_name(item.name):
            by_name[norm_name(item.name)].append(tid)
    equivalence = pd.read_csv(folder / "equivalence_v4.csv", dtype=str, keep_default_na=False)
    return Library(items, dict(by_chebi), dict(by_pubchem), dict(by_name), {r.therapeutic_id: r.group_id for r in equivalence.itertuples(index=False) if r.therapeutic_id in items},
                   {name: io_v5.sha256_file(folder / name) for name in LIBRARY_FILES})


BRIDGE_COLUMNS = ["drugbank_id", "therapeutic_id", "via"]


def load_bridge(table: Path, record: Path, library: Library) -> dict[str, list[tuple[str, frozenset[str]]]]:
    """The bridge from DrugBank identifiers to library items; it is read only when the sha256 of the table is the one of its record."""
    info = json.loads(Path(record).read_text(encoding="utf-8"))
    if io_v5.sha256_file(table) != info.get("table_sha256"):
        raise BuildStopped("the bridge table is not the one that its record names (sha256 differs)")
    if info.get("library_sha256") != library.file_sha256:
        raise BuildStopped("the bridge table was not built from the library files that are in use")
    frame = pd.read_csv(table, dtype=str, keep_default_na=False)
    if list(frame.columns) != BRIDGE_COLUMNS:
        raise BuildStopped("the bridge table does not have the columns drugbank_id, therapeutic_id, via")
    bridge: dict[str, list[tuple[str, frozenset[str]]]] = defaultdict(list)
    for row in frame.itertuples(index=False):
        if row.therapeutic_id not in library.items:
            raise BuildStopped("the bridge table names an item that is not in the libraries")
        bridge[row.drugbank_id].append((row.therapeutic_id, frozenset(v for v in row.via.split("|") if v)))
    return dict(bridge)


@dataclass(frozen=True)
class Mapped:
    tid: str | None
    reason: str


def _resolve(candidate_sets: dict[str, set[str]], library: Library) -> tuple[str | None, str | None, str | None]:
    """Intersect the canonical items of the identifier kinds that matched: (tid, kind, problem)."""
    canon_sets = {kind: {library.canon(t) for t in tids} for kind, tids in candidate_sets.items() if tids}
    if not canon_sets:
        return None, None, "none"
    common = set.intersection(*canon_sets.values())
    if not common:
        return None, None, "conflict"
    if len(common) > 1:
        return None, None, "ambiguous"
    chosen = next(iter(common))
    members = sorted(t for tids in candidate_sets.values() for t in tids if library.canon(t) == chosen)
    kind = next(k for k in ("chebi", "pubchem", "drugbank") if k in canon_sets and chosen in canon_sets[k])
    return members[0], kind, None


def map_drug(drug: DrugRec, library: Library, bridge: dict[str, list[tuple[str, frozenset[str]]]]) -> Mapped:
    """Identifier first (ChEBI, PubChem compound, DrugBank through the bridge), then the exact lower-cased, salt-stripped name; never a guess."""
    candidates: dict[str, set[str]] = {"chebi": set(), "pubchem": set(), "drugbank": set()}
    for chebi in sorted(drug.ids.chebi):
        candidates["chebi"] |= set(library.by_chebi.get(chebi, ()))
    for cid in sorted(drug.ids.pubchem):
        candidates["pubchem"] |= set(library.by_pubchem.get(cid, ()))
    for drugbank in sorted(drug.ids.drugbank):
        rows = bridge.get(drugbank, [])
        specific = {tid for tid, via in rows if via & {"chebi", "pubchem"}}
        candidates["drugbank"] |= specific or {tid for tid, _via in rows}
    tid, kind, problem = _resolve(candidates, library)
    if tid:
        return Mapped(tid, f"mapped_by_{kind}")
    if problem in ("conflict", "ambiguous"):
        return Mapped(None, f"unmapped_identifier_{problem}")
    names: set[str] = set()
    for label in drug.labels:
        exact = norm_name(label)
        found = library.by_name.get(exact) or (library.by_name.get(strip_salts(exact)) if strip_salts(exact) != exact else None)
        names |= set(found or ())
    if names:
        canon_ids = {library.canon(t) for t in names}
        if len(canon_ids) == 1:
            return Mapped(sorted(names)[0], "mapped_by_name")
        return Mapped(None, "unmapped_name_ambiguous")
    return Mapped(None, "unmapped_identifier_not_in_library_and_no_name_match" if drug.ids.any else "unmapped_no_identifier_and_no_name_match")


# ---------------------------------------------------------------------------------------------
# steps 3 to 9: from the model to the rows
# ---------------------------------------------------------------------------------------------
@dataclass
class Pair:
    gene_key: str
    canon: str
    tids: set[str] = field(default_factory=set)
    outcomes: set[str] = field(default_factory=set)
    clinical_keys: set[str] = field(default_factory=set)
    eco: set[str] = field(default_factory=set)
    groups: set[str] = field(default_factory=set)
    diseases: set[str] = field(default_factory=set)
    notes: list[tuple[str, str]] = field(default_factory=list)
    genes: set[str] = field(default_factory=set)


def words(text: str, limit: int = 25) -> str:
    parts = clean(text).split()
    return " ".join(parts[:limit]) + (" [...]" if len(parts) > limit else "")


def label_procedure(proc: ProcRec, disease_ok: bool) -> tuple[str, str]:
    """(outcome, reason) of a procedure that names a drug: positive, no_benefit or avoid, or ("dropped", the step at which it leaves)."""
    if proc.disease is None:
        return "dropped", "names_no_disease"
    if not disease_ok:
        return "dropped", "disease_left_out_or_without_a_gene"
    if proc.call.kind == "symptomatic":
        return "dropped", "symptomatic_not_counted"
    if proc.call.kind == "mixed":
        return "dropped", "mixed_class"
    if proc.call.kind == "other":
        return "dropped", "class_not_eligible"
    clinical, _classes, _keys = evidence_of(proc)
    if not clinical:
        return "dropped", "not_clinical"
    if proc.effect and proc.failed:
        return "dropped", "effect_and_failure"
    if proc.call.kind == "dietary_exclusion":
        return ("avoid", "dietary_exclusion") if proc.effect else ("dropped", "dietary_exclusion_without_an_effect")
    if proc.effect:
        return "positive", "positive"
    if proc.failed:
        return "no_benefit", "no_benefit"
    return "dropped", "no_effect_and_no_failure_recorded"


@dataclass
class Assembly:
    truth: pd.DataFrame
    avoid: pd.DataFrame
    counts: dict


def assemble(model: Model, reference: Reference, complexes: list[tuple[str, frozenset[str]]], library: Library, bridge: dict) -> Assembly:
    counts: dict = {}
    # step 4: exclusions
    reasons_by_disease = {iri: exclusion_reasons(d, reference) for iri, d in model.diseases.items()}
    kept = {iri: d for iri, d in model.diseases.items() if not reasons_by_disease[iri] and d.genes}
    excluded_by = Counter(reason for reasons in reasons_by_disease.values() for reason in reasons)
    counts["exclusions"] = {"diseases": len(model.diseases), "diseases_left_out": sum(1 for r in reasons_by_disease.values() if r), "diseases_with_no_gene": sum(1 for d in model.diseases.values() if not d.genes),
                            "diseases_kept_with_a_gene": len(kept), "left_out_by_reason": dict(sorted(excluded_by.items()))}
    # step 5: clusters
    cluster_of = assign_clusters(list(kept.values()), complexes)
    cluster_ids = sorted(set(cluster_of.values()))
    clash = set(cluster_ids) & set().union(*reference.clusters.values())
    if clash:
        raise BuildStopped(f"{len(clash)} cluster ids of block D are already used by another block")
    present = set(cluster_of)
    others = set().union(*(reference.gene_tokens[b] for b in BLOCKS))
    complexes_touching = [members for _cid, members in complexes if members & present and members & others]
    counts["clusters"] = {"clusters": len(cluster_ids), "genes": len(cluster_of), "clusters_with_a_complex_shared_with_a_gene_of_another_block": len({cluster_of[g] for members in complexes_touching for g in members & present})}
    # steps 3, 6, 7, 8: units and labels (per procedure)
    funnel: Counter = Counter()
    outcomes: dict[str, str] = {}
    for proc in model.procedures:
        if not proc.drugs:
            funnel["names_no_drug"] += 1
            continue
        funnel["procedures_naming_a_drug"] += 1
        outcome, reason = label_procedure(proc, proc.disease in kept)
        outcomes[proc.iri] = outcome
        if reason == "disease_left_out_or_without_a_gene":
            reason = "disease_without_a_gene" if proc.disease in model.diseases and not model.diseases[proc.disease].genes else "disease_left_out"
        funnel[reason] += 1
    funnel["combination_procedures_name_no_drug_and_are_not_units"] = model.counts["combination_procedures"]
    counts["procedures"] = dict(sorted(funnel.items()))
    # step 9: mapping, per drug and per unit
    mapping_drug: dict[str, Mapped] = {}
    units: Counter = Counter()
    unit_reasons: Counter = Counter()
    pairs: dict[tuple[str, str, str], Pair] = {}
    for proc in model.procedures:
        outcome = outcomes.get(proc.iri)
        if outcome not in ("positive", "no_benefit", "avoid"):
            continue
        _clinical, clinical_classes, clinical_keys = evidence_of(proc)
        disease = kept[proc.disease]
        for drug_iri in proc.drugs:
            if drug_iri not in mapping_drug:
                mapping_drug[drug_iri] = map_drug(model.drugs[drug_iri], library, bridge)
            mapped = mapping_drug[drug_iri]
            for gene in disease.genes:
                units[outcome] += 1
                unit_reasons[(outcome, mapped.reason)] += 1
                if mapped.tid is None:
                    continue
                pair = pairs.setdefault((outcome if outcome == "avoid" else "scored", gene.key, library.canon(mapped.tid)), Pair(gene.key, library.canon(mapped.tid)))
                pair.tids.add(mapped.tid)
                pair.outcomes.add(outcome)
                pair.genes.add(gene.symbol)
                pair.diseases.add(disease.label)
                pair.groups |= set(proc.call.groups) or ({"dietary_exclusion"} if outcome == "avoid" else set())
                pair.eco |= set(clinical_classes)
                if outcome == "no_benefit":
                    pair.notes.append((proc.iri, proc.failed_text))
                else:
                    pair.clinical_keys |= set(clinical_keys)
                    pair.notes.append((proc.iri, proc.comment))
    counts["units"] = {"units_by_outcome": dict(sorted(units.items())), "units_by_outcome_and_mapping": {f"{o}|{r}": n for (o, r), n in sorted(unit_reasons.items())},
                       "drugs_by_mapping": dict(sorted(Counter(m.reason for m in mapping_drug.values()).items()))}
    # pairs: one row per gene and canonical item
    rows, avoid_rows = [], []
    conflicts = 0
    for (_kind, gene_key, canon), pair in sorted(pairs.items()):
        label = None
        if pair.outcomes == {"avoid"}:
            label = "avoid_exploratory"
        elif pair.outcomes == {"no_benefit"}:
            label = "no_benefit"
        elif pair.outcomes == {"positive"}:
            label = "positive_strict" if len(pair.clinical_keys) >= 2 else "positive_weak"
        else:
            conflicts += 1
            continue
        tid = sorted(pair.tids)[0]
        item = library.items[tid]
        note = sorted(pair.notes)[0][1] if pair.notes else ""
        record = {
            "truth_id": "", "v3_truth_id": "", "origin_split": ORIGIN_SPLIT, "cluster_id": cluster_of[gene_key], "gene": sorted(pair.genes)[0], "disorder": sorted(pair.diseases)[0],
            "intervention": item.name, "therapeutic_id": tid, "v3_intervention_id": item.v3_ids.split(";")[0] if item.v3_ids else "", "is_approved_drug": item.is_approved_drug,
            "is_supplement_nutrient": item.is_supplement_nutrient, "mechanism_class": "ddiem_" + "+".join(sorted(pair.groups)) if pair.groups else "other", "label": label,
            "evidence_level": ";".join(sorted(pair.eco)), "direction_of_disease_mechanism": "unknown",
            "source": f"DDIEM {PIN_COMMIT[:8]}" + (f"; clinical evidence: {'; '.join(sorted(pair.clinical_keys)[:6])}" if pair.clinical_keys else ""),
            "quote": words(note), "v4_split": SPLIT_NAME, "intervention_id": tid,
        }
        (avoid_rows if label == "avoid_exploratory" else rows).append(record)
    for frame_rows, prefix in ((rows, "T5D_"), (avoid_rows, "T5A_")):
        frame_rows.sort(key=lambda r: (r["cluster_id"], r["gene"].upper(), r["therapeutic_id"]))
        for n, record in enumerate(frame_rows, start=1):
            record["truth_id"] = f"{prefix}{n:04d}"
    truth = pd.DataFrame(rows, columns=OUTPUT_COLUMNS)
    avoid = pd.DataFrame(avoid_rows, columns=OUTPUT_COLUMNS)
    positives = truth[truth["label"].isin(["positive_strict", "positive_weak"])]
    counts["pairs"] = {"pairs_dropped_because_procedures_disagree": conflicts, "rows": len(truth), "positive_strict": int((truth["label"] == "positive_strict").sum()), "positive_weak": int((truth["label"] == "positive_weak").sum()),
                       "no_benefit": int((truth["label"] == "no_benefit").sum()), "genes": int(truth["gene"].nunique()), "clusters": int(truth["cluster_id"].nunique()),
                       "positive_clusters": int(positives["cluster_id"].nunique()), "positives_in_the_drug_library": int((positives["is_approved_drug"]).sum()) if len(positives) else 0,
                       "positives_in_the_nutrient_library": int((positives["is_supplement_nutrient"]).sum()) if len(positives) else 0, "exploratory_avoid_rows": len(avoid)}
    return Assembly(truth, avoid, counts)


# ---------------------------------------------------------------------------------------------
# step 10 and the run
# ---------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class RunConfig:
    freeze_record: Path = paths_v5.V5 / "benchmark" / "PROTOCOL_FROZEN_V5.json"
    out_dir: Path = paths_v5.SEALED_D_DIR
    hashes_file: Path = paths_v5.V5 / "shared" / "SEALED_D_HASHES.txt"
    block_c: Path = paths_v5.SEALED_C
    dev: Path = paths_v5.TRUTH_V4 / "truth_v4_dev.csv"
    b_regression: Path = paths_v5.TRUTH_V4 / "truth_v4_v3B_regression.csv"
    cdg_genes: Path = paths_v5.V3 / "shared" / "cdg_gene_universe_v2.csv"
    complexes: Path = paths_v5.LIBRARY_V4 / "complexportal_human.csv.gz"
    library_dir: Path = paths_v5.LIBRARY_V4
    library_record: Path | None = paths_v5.LIBRARY_V4 / "LIBRARY_V4_FROZEN.json"
    bridge_table: Path = HERE / "drugbank_bridge_v5.csv.gz"
    bridge_record: Path = HERE / "DRUGBANK_BRIDGE_V5.json"
    download_dir: Path | None = None
    omim: tuple[str, ...] = OMIM_EXCLUDED


def require_freeze(path: Path) -> dict:
    """The freeze record must exist and carry its time: block D is built after the freeze and never before."""
    if not Path(path).is_file():
        raise BuildRefused("the freeze record is absent, so block D is not built (it is built once, after the freeze)")
    try:
        record = json.loads(Path(path).read_text(encoding="utf-8"))
    except ValueError as error:
        raise BuildRefused("the freeze record is not valid JSON") from error
    if not isinstance(record, dict) or not record.get("frozen_utc"):
        raise BuildRefused("the freeze record carries no frozen_utc, so it is not a freeze record")
    return record


def output_paths(config: RunConfig) -> dict[str, Path]:
    return {"truth": Path(config.out_dir) / TRUTH_NAME, "avoid": Path(config.out_dir) / AVOID_NAME, "report": Path(config.out_dir) / REPORT_NAME, "hashes": Path(config.hashes_file)}


def require_no_outputs(config: RunConfig) -> None:
    existing = [name for name, path in output_paths(config).items() if path.exists()]
    if existing:
        raise BuildRefused("a block D output exists already (" + ", ".join(sorted(existing)) + "); block D is built once and never rebuilt")


def rel_to_v5(path: Path) -> str:
    resolved = Path(path).resolve()
    return str(resolved.relative_to(paths_v5.V5.resolve())) if paths_v5.in_package(resolved) else resolved.name


def write_outputs(config: RunConfig, assembly: Assembly, report: dict) -> dict[str, str]:
    paths = output_paths(config)
    truth_path = io_v5.write_csv(paths["truth"], assembly.truth)
    truth_sha = io_v5.sha256_file(truth_path)
    avoid_path = io_v5.write_csv(paths["avoid"], assembly.avoid)
    report["output"] = {"truth_file": TRUTH_NAME, "truth_sha256": truth_sha, "truth_rows": int(len(assembly.truth)), "avoid_file": AVOID_NAME, "avoid_sha256": io_v5.sha256_file(avoid_path),
                        "avoid_rows": int(len(assembly.avoid))}
    io_v5.write_text(paths["hashes"], "# Sealed Block D hash (written by build_block_D_v5.py after the freeze)\n# Do NOT read, tune on, or score sealed_D except through the scoring runner.\n"
                                      f"{truth_sha}  {rel_to_v5(truth_path)}\n")
    io_v5.write_json(paths["report"], report)
    return {"truth_sha256": truth_sha}


def run(config: RunConfig | None = None, transport: Transport | None = None, pin: Pin | None = None, thresholds: Thresholds | None = None, echo: Callable[[str], None] = print) -> dict:
    """Build block D once. Returns the report; raises `BuildRefused`, `HashMismatch` or `StructureCheckFailed` when the run must not go on.

    `pin`, `thresholds` and `transport` are there for the tests (a synthetic file and a mock transport); the command line cannot change them, and the registered ones are the defaults.
    """
    config = config or RunConfig()
    pin = pin or PINNED
    thresholds = thresholds or THRESHOLDS
    require_freeze(config.freeze_record)
    require_no_outputs(config)
    # the local inputs are read before the download, so that a missing or changed input stops the run before any file is fetched
    try:
        library = load_library(config.library_dir, config.library_record)
        bridge = load_bridge(config.bridge_table, config.bridge_record, library)
        complexes = read_complexes(config.complexes)
        reference = read_reference(config.dev, config.b_regression, config.block_c, config.cdg_genes, config.omim)
    except FileNotFoundError as error:
        raise BuildStopped(f"an input file is missing: {Path(error.filename).name if error.filename else 'unknown'}") from error
    path = download_pinned(pin, transport, config.download_dir)
    report: dict = {"builder_sha256": io_v5.sha256_file(Path(__file__)), "pin": {"commit": PIN_COMMIT, "path": PIN_PATH, "size": pin.size, "git_blob_sha1": pin.blob_sha1}, "schema": 1}
    graph = parse_graph(path)
    structure = StructureReport(parse_error=True) if graph is None else structure_check(graph, thresholds)
    for line in format_structure_report(structure):
        echo(line)
    report["structure"] = structure.to_json()
    if not structure.passed or graph is None:
        report["status"] = "could_not_be_built"
        report["reason"] = structure.failed_names()
        Path(config.out_dir).mkdir(parents=True, exist_ok=True)
        io_v5.write_json(output_paths(config)["report"], report)
        raise StructureCheckFailed("block D could not be built: the structure check failed (" + ", ".join(structure.failed_names()) + ")", structure)
    model = build_model(graph, build_index(graph), outcomes=True)
    assembly = assemble(model, reference, complexes, library, bridge)
    report.update(assembly.counts)
    report["status"] = "built"
    write_outputs(config, assembly, report)
    for key in ("exclusions", "clusters", "procedures", "units", "pairs"):
        echo(f"{key}: {json.dumps(report[key], sort_keys=True)}")
    return report


def build_parser() -> argparse.ArgumentParser:
    """The command line has no option that changes the pin, the thresholds or the transport: the run is the one that the protocol registers."""
    default = RunConfig()
    parser = argparse.ArgumentParser(description="Build block D once, after the freeze (protocol section 6.2).")
    parser.add_argument("--run", action="store_true", help="build block D now; without it nothing is built")
    parser.add_argument("--freeze-record", type=Path, default=default.freeze_record)
    parser.add_argument("--out-dir", type=Path, default=default.out_dir)
    parser.add_argument("--hashes-file", type=Path, default=default.hashes_file)
    parser.add_argument("--block-c", type=Path, default=default.block_c, help="block C; only its gene and cluster columns are read")
    parser.add_argument("--dev", type=Path, default=default.dev)
    parser.add_argument("--b-regression", type=Path, default=default.b_regression)
    parser.add_argument("--cdg-genes", type=Path, default=default.cdg_genes)
    parser.add_argument("--complexes", type=Path, default=default.complexes)
    parser.add_argument("--library-dir", type=Path, default=default.library_dir)
    parser.add_argument("--bridge-table", type=Path, default=default.bridge_table)
    parser.add_argument("--bridge-record", type=Path, default=default.bridge_record)
    return parser


CRASH_REPORT = "block_D_crash_report.txt"


def main(argv: list[str] | None = None) -> int:
    """Exit codes: 0 built, 1 stopped (hash, input, clash), 2 refused, 3 structure check failed, 4 an unforeseen failure, 64 called without --run."""
    parser = build_parser()
    args = parser.parse_args(argv)
    if not args.run:
        parser.print_help()
        return 64
    default = RunConfig()
    config = RunConfig(freeze_record=args.freeze_record, out_dir=args.out_dir, hashes_file=args.hashes_file, block_c=args.block_c, dev=args.dev, b_regression=args.b_regression,
                       cdg_genes=args.cdg_genes, complexes=args.complexes, library_dir=args.library_dir, library_record=default.library_record if args.library_dir == default.library_dir else None,
                       bridge_table=args.bridge_table, bridge_record=args.bridge_record)
    try:
        run(config)
    except BuildRefused as error:
        print(f"refused: {error}", file=sys.stderr)
        return 2
    except StructureCheckFailed as error:
        print(f"stopped: {error}", file=sys.stderr)
        return 3
    except BuildStopped as error:
        print(f"stopped: {error}", file=sys.stderr)
        return 1
    except Exception as error:
        # An unforeseen failure: the console (which the runner copies into a committed record) gets the type and the place and never the message, which could name a gene or a drug;
        # the full traceback goes to the work folder, outside the repository.
        place = traceback.extract_tb(error.__traceback__)[-1]
        crash = paths_v5.work_dir() / CRASH_REPORT
        crash.write_text(traceback.format_exc(), encoding="utf-8")
        print(f"failed: {type(error).__name__} at {Path(place.filename).name}:{place.lineno} in {place.name}; the traceback is in the work folder ({CRASH_REPORT})", file=sys.stderr)
        return 4
    return 0


if __name__ == "__main__":
    sys.exit(main())
