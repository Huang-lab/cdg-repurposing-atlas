#!/usr/bin/env python3
"""Fetch the inputs that version 8 does not copy from version 7, write them into `repurposing_v8/inputs/`, and record where each one came from.

Version 8 reads nothing outside its own folder, and a method that needs data version 7 never held has it fetched here, once, by a script that is kept, so that a reader can see what was asked of whom.
Each fetched file is recorded in `scripts/v8_fetched_inputs.json` with its address, its release, the day it was taken and its hash; `scripts/vendor_v8_inputs.py` adds those records to the manifest of the inputs
(kind "fetched"), and the first stage of the run checks every file against it. The fetched files are committed, because the service they came from changes and a result that cannot be run again from the same bytes
is not a result.

**structures**: the 2D structure keys of PubChem, for the look-alike method. PubChem describes every compound by 881 yes-or-no questions about its structure (does it have a ring of six, a nitrogen next to a carbon,
and so on), the answers are kept as one fingerprint, and two compounds are alike to the degree that they answer yes to the same questions: the fraction of the questions either answers yes to that both do
(the Tanimoto coefficient). The catalogue entries are looked up by InChIKey, which every entry has, and the metabolites of the metabolic model by the PubChem compound number its annotation gives.
Nothing is computed here and no chemistry library is used: the keys are PubChem's own.

**rescue**: what the model organisms say about which gene rescues which, for the genetic-rescue method. The Alliance of Genome Resources publishes the genetic interactions that BioGRID, FlyBase and WormBase
curate, and the orthologs between the species, in two files. Every row that says one gene suppresses or rescues the defect of another is read, both genes are mapped to the human genes they are orthologs of,
and one row is written for each (rescued human gene, suppressing human gene, kind of rescue, species) with how many publications say so, and how many human pairs the same finding made at the least (`fan_out`).
**Which gene is the one rescued** is read from the Alliance's own labels where it gives them: every row of its file can name the first interactor "suppressed gene" and the second "suppressor gene", and of the 44,406 rows
that say rescue or suppression, 33,046 do (every row of FlyBase, nearly all of WormBase and most of BioGRID's), and in all 33,046 the suppressed gene is the first. A row that named them the other way round would be read
the other way round, and a row whose two labels disagree is left out; both are counted in the record, and neither happens in this release. The rows with no label (all of BioGRID's synthetic rescue, and a few of
WormBase's) follow the convention of their source: the first interactor, the bait, is the gene whose defect is rescued, and the second, the hit, is the gene that rescues it. Canto, the curation tool of PomBase, which
follows BioGRID's conventions, words the relation between the bait and the hit as "synthetically rescued by", "rescued by overexpression of" and "rescued by" (for synthetic rescue, dosage rescue and phenotypic
suppression). PomBase is cited for what the words mean and nothing of it is read: the Alliance's files do not carry S. pombe, and a row of a species that this script does not name stops the run.
Only the ortholog calls that at least three of the methods that call orthologs agreed on are used, or that all of them agreed on where fewer than three could make the call (`LEAST_METHODS`). The file is the Alliance's
stringent set, which also keeps the best match of a gene when one or two methods made the call; that is mostly a paralog, and it would have counted as a human gene that rescues another.
**What a finding made.** A gene of a species can stand for several human genes (a family), so a row of the file can make several pairs. `fan_out` is how many pairs it made, not counting a gene paired with itself,
and where several rows make the same pair, the finding is the narrowest of them: only the rows that made the fewest pairs are counted, with their publications, so that a family finding is not borrowed to
make a finding about one gene look better supported. Nothing is scored or filtered by what a gene is a target of: that is for the method. The two files are large and are kept in a
work folder, not in the repository; their sizes and hashes are in the record, and each file says which release it is and when it was made, which is checked and recorded before anything is read.

usage, from the repository root:
    python3 -I scripts/fetch_v8_inputs.py structures                fetch, write the two files and their records
    python3 -I scripts/fetch_v8_inputs.py rescue --work FOLDER      fetch the two Alliance files into FOLDER, write the table and its record
    python3 -I scripts/fetch_v8_inputs.py structures --check        write nothing; say whether the files are the ones recorded
    python3 -I scripts/fetch_v8_inputs.py rescue --check
"""
from __future__ import annotations

import argparse
import collections
import csv
import datetime
import gzip
import hashlib
import io
import json
import re
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import requests

REPO = Path(__file__).resolve().parent.parent
INPUTS = REPO / "repurposing_v8" / "inputs"
RECORDS = REPO / "scripts" / "v8_fetched_inputs.json"
MANIFEST = INPUTS / "INPUTS_MANIFEST.json"

PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
PUBCHEM_RELEASE = "PubChem, rolling release as taken on the day recorded"
# PubChem asks for no more than five requests a second; this is one every quarter of a second, in batches of a hundred.
BATCH = 100
PAUSE = 0.25
CLIENT = "cdg-repurposing-fetch/1.0"

CATALOGUE_FILE = "library/catalogue_structure_keys.csv.gz"
METABOLITE_FILE = "model/metabolite_structure_keys.csv.gz"

ALLIANCE = "https://download.alliancegenome.org"
GENETIC_PATH = "9.3.0/INTERACTION-GEN/COMBINED/INTERACTION-GEN_COMBINED_11.tsv.gz"
ORTHOLOGY_PATH = "9.0.0/ORTHOLOGY-ALLIANCE/COMBINED/ORTHOLOGY-ALLIANCE_COMBINED_13.tsv.gz"
ALLIANCE_RELEASE = "Alliance of Genome Resources 9.3.0 (genetic interactions) and 9.0.0 (orthology)"
RESCUE_FILE = "networks/genetic_rescue.csv.gz"
RESCUE_HEADER = ["rescued_gene", "suppressor_gene", "kind", "organism", "rescued_in_organism", "suppressor_in_organism", "publications", "pmids", "rows", "fan_out"]
# An ortholog call is kept when at least this many of the methods that make calls for the species made it, or all of them where fewer than this many do.
LEAST_METHODS = 3
# The rows that say one gene rescues or suppresses the defect of another, by the term of the interaction, and the databases whose convention for which gene comes first is the one described above.
RESCUE_TERMS = {
    "MI:2375": "synthetic rescue", "MI:2376": "dosage rescue", "MI:2374": "phenotypic suppression",
    "MI:2379": "genetic suppression", "MI:1290": "genetic suppression", "MI:1291": "genetic suppression", "MI:1292": "genetic suppression", "MI:1294": "genetic suppression", "MI:2390": "genetic suppression",
}
RESCUE_SOURCES = ("biogrid", "flybase", "wormbase")
# What the Alliance can call the interactors of a genetic interaction in its columns of experimental roles: the gene whose defect was suppressed, and the gene that suppressed it.
SUPPRESSED_GENE, SUPPRESSOR_GENE = "MI:0582", "MI:0581"
HUMAN_TAXON = "NCBITaxon:9606"
# The species of the Alliance's two files (each file lists them in its header), by taxon. A row of a species that is not here stops the run, so that no source is left out without a word.
ORGANISMS = {
    "9606": "Homo sapiens", "559292": "Saccharomyces cerevisiae", "10090": "Mus musculus", "7227": "Drosophila melanogaster", "6239": "Caenorhabditis elegans",
    "7955": "Danio rerio", "10116": "Rattus norvegicus", "8355": "Xenopus laevis", "8364": "Xenopus tropicalis",
}
# What the counts of a run are called, in the order they are said: how the rows were read, and what the Alliance's labels said of them.
COUNTED = ("rows read", "between two species", "rows that stand for human genes",
           "rows the Alliance labels with the rescued gene first", "rows the Alliance labels the other way round", "rows whose two labels disagree", "rows with no label")
# The counts that are evidence of which way round the genes of a row are, which the record keeps.
THE_LABELS = COUNTED[3:]
# What a source calls a gene in the column of identifiers, which the orthology file names with a prefix of its own.
ORTHOLOGY_PREFIX = {"flybase": "FB", "wormbase": "WB"}
THE_FILES = {"structures": (CATALOGUE_FILE, METABOLITE_FILE), "rescue": (RESCUE_FILE,)}
THE_NAMES = {"structures": "structure keys", "rescue": "genetic rescue table"}
RDF = "{http://www.w3.org/1999/02/22-rdf-syntax-ns#}resource"
SBML = "{http://www.sbml.org/sbml/level3/version1/core}"


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def gzip_deterministic(text: str) -> bytes:
    """The same bytes every time: no file name and no time in the header."""
    out = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0, compresslevel=9) as handle:
        handle.write(text.encode("utf-8"))
    return out.getvalue()


def table(header: list[str], rows: list[list[str]]) -> bytes:
    out = io.StringIO(newline="")
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    return gzip_deterministic(out.getvalue())


def inchikeys_of_the_catalogue() -> list[str]:
    keys: set[str] = set()
    for name in ("drug_library.csv", "nutrient_library.csv"):
        with open(INPUTS / "library" / name, newline="", encoding="utf-8") as handle:
            keys |= {row["inchikey"] for row in csv.DictReader(handle) if row.get("inchikey")}
    return sorted(keys)


def compounds_of_the_model() -> list[str]:
    """The PubChem compound number of every metabolite of the model that its annotation gives one for, once each, in numeric order."""
    cids: set[str] = set()
    with gzip.open(INPUTS / "model" / "human_gem.xml.gz", "rb") as handle:
        for _event, element in ET.iterparse(handle):
            if element.tag == SBML + "species":
                for ref in element.iter():
                    resource = ref.get(RDF) or ""
                    if "pubchem.compound/" in resource:
                        cids.add(resource.rsplit("/", 1)[1])
                        break
                element.clear()
    return sorted(cids, key=int)


def ask(session: requests.Session, url: str, data: dict | None = None) -> str:
    """One request, retried a few times when the service is busy; a compound it does not know is an empty answer and not an error.

    PubChem answers the part of a batch that it knows and leaves the rest out, so a 404 means that none of the batch was known and nothing is lost by taking it as an empty answer.
    """
    for attempt in range(6):
        response = session.post(url, data=data, timeout=180) if data else session.get(url, timeout=180)
        if response.status_code == 200:
            return response.text
        if response.status_code == 404:
            return ""
        time.sleep(3 + 4 * attempt)
    raise SystemExit(f"{url}: {response.status_code} {response.text[:200]}")


def batches(items: list[str], size: int):
    for start in range(0, len(items), size):
        yield items[start:start + size]


def fetch_catalogue(session: requests.Session, keys: list[str]) -> list[list[str]]:
    rows: dict[str, list[str]] = {}
    for chunk in batches(keys, BATCH):
        text = ask(session, f"{PUBCHEM}/inchikey/property/Fingerprint2D,InChIKey/CSV", data={"inchikey": ",".join(chunk)})
        for record in csv.DictReader(io.StringIO(text)):
            rows[record["InChIKey"]] = [record["InChIKey"], record["CID"], record["Fingerprint2D"]]
        time.sleep(PAUSE)
    return [rows[key] for key in sorted(rows)]


def fetch_metabolites(session: requests.Session, cids: list[str]) -> list[list[str]]:
    rows: dict[str, list[str]] = {}
    for chunk in batches(cids, BATCH):
        text = ask(session, f"{PUBCHEM}/cid/{','.join(chunk)}/property/Fingerprint2D/CSV")
        for record in csv.DictReader(io.StringIO(text)):
            rows[record["CID"]] = [record["CID"], record["Fingerprint2D"]]
        time.sleep(PAUSE)
    return [rows[cid] for cid in sorted(rows, key=int)]


def record_of(path: str, data: bytes, role: str, url: str, today: str, asked: int, found: int,
              source: str = "PubChem, 2D structure keys", release: str = PUBCHEM_RELEASE, read: list[dict] | None = None, checks: dict[str, int] | None = None) -> dict:
    """What the manifest of the inputs keeps about one fetched file. `read` lists the files of the source that a derived table was made from, each with its address, size and hash,
    and `checks` what was counted in them that a reader would want to see before trusting the table."""
    origin = {"url": url, "retrieved": today, "release": release, "asked_for": asked, "answered": found, "script": "scripts/fetch_v8_inputs.py"}
    if read:
        origin["read"] = read
    if checks:
        origin["checks"] = checks
    return {
        "path": path,
        "kind": "fetched",
        "bytes": len(data),
        "sha256": sha256_bytes(data),
        "role": role,
        "origin": origin,
        "upstream": {"source": source, "record": "scripts/fetch_v8_inputs.py", "release": release, "retrieved": today},
    }


def structures() -> int:
    import requests     # only a fetch needs it, so that `--check` runs with nothing installed

    today = datetime.date.today().isoformat()
    session = requests.Session()
    session.headers["User-Agent"] = CLIENT
    keys, cids = inchikeys_of_the_catalogue(), compounds_of_the_model()
    print(f"asking PubChem for {len(keys):,} catalogue entries by InChIKey and {len(cids):,} metabolites by compound number", flush=True)
    catalogue, metabolites = fetch_catalogue(session, keys), fetch_metabolites(session, cids)
    print(f"answered for {len(catalogue):,} of the entries and {len(metabolites):,} of the metabolites", flush=True)
    files = {
        CATALOGUE_FILE: (
            table(["inchikey", "cid", "fingerprint"], catalogue),
            "the 2D structure keys that PubChem gives each entry of the two candidate catalogues, by InChIKey, so that the look-alike method can say how alike a candidate is to a compound the body makes",
            f"{PUBCHEM}/inchikey/property/Fingerprint2D,InChIKey/CSV", len(keys), len(catalogue),
        ),
        METABOLITE_FILE: (
            table(["cid", "fingerprint"], metabolites),
            "the 2D structure keys that PubChem gives each metabolite of the human metabolic model that has a PubChem compound number, so that the look-alike method can compare a candidate with what an enzyme makes or uses",
            f"{PUBCHEM}/cid/<compound numbers>/property/Fingerprint2D/CSV", len(cids), len(metabolites),
        ),
    }
    records = []
    for path, (data, role, url, asked, found) in files.items():
        target = INPUTS / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
        records.append(record_of(path, data, role, url, today, asked, found))
        print(f"wrote inputs/{path}: {len(data):,} bytes")
    others = [entry for entry in read_records() if entry["path"] not in files]
    RECORDS.write_text(json.dumps(sorted(others + records, key=lambda entry: entry["path"]), indent=2, sort_keys=True, ensure_ascii=True) + "\n", encoding="utf-8")
    print(f"recorded in scripts/{RECORDS.name}; now run: python3 -I scripts/vendor_v8_inputs.py")
    return 0


def universe_symbols() -> frozenset[str]:
    """The human genes of this package, by symbol, which is what a gene of another species is mapped to."""
    with open(INPUTS / "library" / "gene_universe.csv", newline="", encoding="utf-8") as handle:
        return frozenset(row["hgnc_symbol"] for row in csv.DictReader(handle))


def read_orthologs(lines) -> tuple[dict[str, frozenset[str]], dict[tuple[str, str], frozenset[str]]]:
    """The human genes each gene of another species is an ortholog of, by the identifier the Alliance gives the gene and by (species, symbol).

    The file lists every call that any of its methods made, with how many made it and how many could. A call is kept when at least `LEAST_METHODS` of them made it, or all of them where fewer than that many
    could (the species that one method alone covers): a call that one or two methods out of ten made is mostly a paralog, and the table would count it as a human gene that rescues another.
    """
    by_id: dict[str, set[str]] = collections.defaultdict(set)
    by_symbol: dict[tuple[str, str], set[str]] = collections.defaultdict(set)
    for line in lines:
        if line.startswith("#") or line.startswith("Gene1ID") or not line.strip():
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 11 or not fields[9].isdigit() or not fields[10].isdigit() or int(fields[9]) < min(LEAST_METHODS, int(fields[10])):
            continue
        for human, other in ((fields[0:4], fields[4:8]), (fields[4:8], fields[0:4])):
            if human[2] == HUMAN_TAXON and other[2] != HUMAN_TAXON:
                by_id[other[0]].add(human[1])
                by_symbol[(other[2], other[1])].add(human[1])
    return {k: frozenset(v) for k, v in by_id.items()}, {k: frozenset(v) for k, v in by_symbol.items()}


def names_of(alt: str) -> list[str]:
    """The names a BioGRID interactor goes by in its own species, the standard name first, from the alternative identifiers it lists: BioGRID writes the standard name and then the systematic name as
    `entrez gene/locuslink:` entries beside the number of the gene, and the number, and the legacy identifiers (an L or an S and nine digits), are not names."""
    out = []
    for part in alt.split("|"):
        match = re.fullmatch(r"entrez gene/locuslink:(.+)", part)
        if match and not match.group(1).isdigit() and not re.fullmatch(r"[LS]\d{9}", match.group(1)):
            out.append(match.group(1))
    return out


def public_name_of(alias: str) -> str:
    """The name FlyBase or WormBase gives a gene, which they write among the aliases; empty where there is none."""
    for part in alias.split("|"):
        match = re.fullmatch(r"(?:flybase|wormbase):(.+)\((?:public_name|gene name)\)", part)
        if match:
            return match.group(1)
    return ""


def human_genes_of(taxon: str, identifier: str, alt: str, alias: str, orthologs, universe: frozenset[str]) -> tuple[frozenset[str], str]:
    """The human genes an interactor stands for, and what it is called in its own species.

    A human gene stands for itself, by the first of its names that this package knows. A gene of another species stands for the human genes it is an ortholog of: FlyBase and WormBase genes are found by
    their identifier, which is exact, and BioGRID's by the names it gives them, in the same species. A gene with no ortholog among this package's genes stands for none.
    """
    by_id, by_symbol = orthologs
    names = names_of(alt)
    called = names[0] if names else (public_name_of(alias) or identifier.partition(":")[2])
    if taxon == "9606":
        return frozenset([n for n in names if n in universe][:1]), called
    found: set[str] = set()
    prefix, _, rest = identifier.partition(":")
    if prefix in ORTHOLOGY_PREFIX:
        found |= by_id.get(f"{ORTHOLOGY_PREFIX[prefix]}:{rest}", frozenset())
    for name in names:
        found |= by_symbol.get((f"NCBITaxon:{taxon}", name), frozenset())
    return frozenset(g for g in found if g in universe), called


def publication_of(field: str) -> tuple[str, str]:
    """(what counts the publication once, its PubMed number or nothing): FlyBase gives a reference of its own and the PubMed number, and the PubMed number is what is used where there is one."""
    ids = [x for x in field.split("|") if x and x != "-"]
    pubmed = next((x.split(":", 1)[1] for x in ids if x.startswith("pubmed:") and x.split(":", 1)[1].isdigit()), "")
    return (pubmed or (ids[0] if ids else "")), pubmed


def role_of(field: str) -> str:
    """The term in a column of experimental roles, or nothing where the Alliance gives none."""
    match = re.search(r'"(MI:\d+)"', field)
    return match.group(1) if match else ""


def which_way_round(fields: list[str]) -> str:
    """How the Alliance labels the two interactors of a row, in its two columns of experimental roles: `first` when the first is the suppressed gene and the second the suppressor (the way the
    sources define bait and hit), `second` when it is the other way round, `disagree` when the labels contradict each other, and `none` when neither is labelled. One label is enough."""
    first, second = role_of(fields[18]), role_of(fields[19])
    as_defined = first == SUPPRESSED_GENE or second == SUPPRESSOR_GENE
    other_way = first == SUPPRESSOR_GENE or second == SUPPRESSED_GENE
    return "disagree" if as_defined and other_way else "first" if as_defined else "second" if other_way else "none"


def rescue_pairs(lines, orthologs, universe: frozenset[str]) -> tuple[list[list[str]], dict[str, int]]:
    """One row for each (rescued human gene, suppressing human gene, kind of rescue, species), and what was read.

    Only a row between two genes of one species is read, and only one that both of whose genes stand for a human gene of this package. A gene that stands for several human genes (a family that one gene of
    a yeast or a fly is the ortholog of) gives a pair for each, and the table says which gene of the species each came from and, in `fan_out`, how many pairs the row made: 1 is one gene of the species
    on each side standing for one human gene each, and 60 is a yeast histone standing for sixty, which says that the family and not the gene did it. A gene is not paired with itself, and the pair a
    gene would make with itself is not counted. Where several rows make the same pair, the finding is the narrowest of them: the rows that made more pairs say less about this one, so they are
    not counted, and neither are their publications.

    The first interactor of a row is the gene that was rescued, unless the Alliance labels the interactors the other way round, which is then followed. A row of a species that is not in `ORGANISMS` stops
    the run. The counts say what was read and what the labels said, and are all of `COUNTED`.
    """
    pairs: dict[tuple[str, str, str, str], dict] = {}
    counts: collections.Counter = collections.Counter()
    counted_as = dict(zip(("first", "second", "disagree", "none"), THE_LABELS))
    for line in lines:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        fields += ["-"] * (20 - len(fields))
        term = re.search(r'"(MI:\d+)"', fields[11])
        if not term or term.group(1) not in RESCUE_TERMS or not any(source in fields[12] for source in RESCUE_SOURCES):
            continue
        counts["rows read"] += 1
        way = which_way_round(fields)
        counts[counted_as[way]] += 1
        if way == "disagree":
            continue
        if way == "second":
            for left, right in ((0, 1), (2, 3), (4, 5), (9, 10)):
                fields[left], fields[right] = fields[right], fields[left]
        one, other = re.match(r"taxid:(\d+)", fields[9]), re.match(r"taxid:(\d+)", fields[10])
        if not one or not other or one.group(1) != other.group(1):
            counts["between two species"] += 1
            continue
        taxon, kind = one.group(1), RESCUE_TERMS[term.group(1)]
        if taxon not in ORGANISMS:
            raise SystemExit(f"a row of the genetic interactions file is between genes of taxon {taxon}, which this script does not name: say which species it is in ORGANISMS, "
                             f"and whether the orthology file covers it, before anything of it is read or left out")
        rescued, rescued_called = human_genes_of(taxon, fields[0], fields[2], fields[4], orthologs, universe)
        suppressors, suppressor_called = human_genes_of(taxon, fields[1], fields[3], fields[5], orthologs, universe)
        publication, pubmed = publication_of(fields[8])
        made = [(gene, suppressor) for gene in sorted(rescued) for suppressor in sorted(suppressors) if gene != suppressor]
        for gene, suppressor in made:
            key = (gene, suppressor, kind, ORGANISMS[taxon])
            found = pairs.get(key)
            if found is None or len(made) < found["fan_out"]:
                found = pairs[key] = {"publications": set(), "pmids": set(), "rows": 0, "rescued": set(), "suppressor": set(), "fan_out": len(made)}
            if len(made) > found["fan_out"]:
                continue
            found["rows"] += 1
            found["rescued"].add(rescued_called)
            found["suppressor"].add(suppressor_called)
            if publication:
                found["publications"].add(publication)
            if pubmed:
                found["pmids"].add(pubmed)
        counts["rows that stand for human genes"] += bool(made)
    rows = [[gene, suppressor, kind, organism, "/".join(sorted(found["rescued"])[:3]), "/".join(sorted(found["suppressor"])[:3]), str(len(found["publications"])),
             ";".join(sorted(found["pmids"], key=int)[:3]), str(found["rows"]), str(found["fan_out"])]
            for (gene, suppressor, kind, organism), found in sorted(pairs.items())]
    return rows, {key: counts[key] for key in COUNTED}


def download(session: requests.Session, url: str, target: Path) -> dict:
    """The file at an address, kept in the work folder (and used from there if it is already there), with its size and its hash.

    A service that refuses, a connection that drops and a body that stops half-way are all asked again, up to six times; `requests` raises an `OSError` for the last two. A half-fetched file is never
    kept: the file is written under another name and renamed when it is whole.
    """
    if not target.is_file() or target.stat().st_size == 0:
        part = target.with_name(target.name + ".part")
        answered = None
        for attempt in range(6):
            try:
                with session.get(url, stream=True, timeout=600) as response:
                    answered = response.status_code
                    if answered == 200:
                        with open(part, "wb") as out:
                            for chunk in response.iter_content(1 << 20):
                                out.write(chunk)
                        part.replace(target)
                        break
            except OSError as trouble:
                answered = type(trouble).__name__
            time.sleep(3 + 4 * attempt)
        else:
            part.unlink(missing_ok=True)
            raise SystemExit(f"{url}: could not be fetched, the last answer was {answered}")
    data = target.read_bytes()
    return {"url": url, "bytes": len(data), "sha256": sha256_bytes(data)}


def declared_by(path: Path) -> dict[str, str]:
    """What a file of the Alliance says of itself in the comments at the head of the file: the release it is (`release`) and when it was made (`generated`, UTC).
    A key is not there where the file does not say."""
    said: dict[str, str] = {}
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            match = re.match(r"#\s*(Alliance Database Version|(?:Date file|File) generated \(UTC\)):\s*(.+?)\s*$", line)
            if match:
                said["release" if match.group(1).startswith("Alliance") else "generated"] = match.group(2)
    return said


def rescue(work: Path) -> int:
    import requests     # only a fetch needs it, so that `--check` runs with nothing installed

    today = datetime.date.today().isoformat()
    session = requests.Session()
    session.headers["User-Agent"] = CLIENT
    work.mkdir(parents=True, exist_ok=True)
    genetic_url, orthology_url = f"{ALLIANCE}/{GENETIC_PATH}", f"{ALLIANCE}/{ORTHOLOGY_PATH}"
    read = []
    for url, path in ((genetic_url, GENETIC_PATH), (orthology_url, ORTHOLOGY_PATH)):
        file = work / Path(path).name
        got = download(session, url, file)
        declared = declared_by(file)
        if declared.get("release") != path.split("/")[0]:
            raise SystemExit(f"{file} says it is release {declared.get('release') or 'nothing'}, and {url} is release {path.split('/')[0]}: "
                             f"it is not the file that address gives, so nothing was read; remove it and run again")
        read.append({**got, "generated": declared["generated"]} if "generated" in declared else got)
    with gzip.open(work / Path(ORTHOLOGY_PATH).name, "rt", encoding="utf-8") as handle:
        orthologs = read_orthologs(handle)
    with gzip.open(work / Path(GENETIC_PATH).name, "rt", encoding="utf-8") as handle:
        rows, counts = rescue_pairs(handle, orthologs, universe_symbols())
    print(f"read {counts['rows read']:,} rows that say one gene rescues or suppresses another; {counts['rows that stand for human genes']:,} stand for human genes; {len(rows):,} pairs written", flush=True)
    print("what the Alliance's labels say of them: " + "; ".join(f"{name}: {counts[name]:,}" for name in THE_LABELS), flush=True)
    data = table(RESCUE_HEADER, rows)
    target = INPUTS / RESCUE_FILE
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(data)
    role = ("which human genes rescue the defect of which, as the model organisms (yeast, fly, worm and others) and human cells show it, mapped to human orthologs, with the kind of rescue and the publications, "
            "so that the genetic-rescue method can offer a drug that acts on a gene that rescues a disease gene")
    record = record_of(RESCUE_FILE, data, role, genetic_url, today, counts["rows read"], counts["rows that stand for human genes"],
                       source="Alliance of Genome Resources, genetic interactions and orthology", release=ALLIANCE_RELEASE, read=read, checks={name: counts[name] for name in THE_LABELS})
    others = [entry for entry in read_records() if entry["path"] != RESCUE_FILE]
    RECORDS.write_text(json.dumps(sorted(others + [record], key=lambda entry: entry["path"]), indent=2, sort_keys=True, ensure_ascii=True) + "\n", encoding="utf-8")
    print(f"wrote inputs/{RESCUE_FILE}: {len(data):,} bytes; recorded in scripts/{RECORDS.name}; now run: python3 -I scripts/vendor_v8_inputs.py")
    return 0


def read_records() -> list[dict]:
    return json.loads(RECORDS.read_text(encoding="utf-8")) if RECORDS.is_file() else []


def check(what: str) -> int:
    """Write nothing. The files are the ones the record names, by size and by hash, and the manifest of the inputs says the same of them."""
    problems = []
    listed = {entry["path"]: entry for entry in read_records()}
    manifest = {entry["path"]: entry for entry in json.loads(MANIFEST.read_text(encoding="utf-8"))["files"]} if MANIFEST.is_file() else {}
    for path in THE_FILES[what]:
        record, file = listed.get(path), INPUTS / path
        if record is None:
            problems.append(f"scripts/{RECORDS.name} has no record of inputs/{path}")
        elif not file.is_file():
            problems.append(f"missing: inputs/{path}")
        elif (len(file.read_bytes()), sha256_bytes(file.read_bytes())) != (record["bytes"], record["sha256"]):
            problems.append(f"not the file that was fetched: inputs/{path}")
        elif (manifest.get(path) or {}).get("sha256") != record["sha256"] or manifest[path].get("bytes") != record["bytes"]:
            problems.append(f"the manifest of the inputs does not agree with scripts/{RECORDS.name} about inputs/{path}: run python3 -I scripts/vendor_v8_inputs.py")
    for line in problems:
        print(line)
    print(f"the fetched {THE_NAMES[what]} are the files recorded" if not problems else f"run: python3 -I scripts/fetch_v8_inputs.py {what}")
    return 1 if problems else 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=sorted(THE_FILES))
    ap.add_argument("--check", action="store_true", help="write nothing; say whether the files are the ones recorded")
    ap.add_argument("--work", type=Path, help="rescue: the folder the two large files of the source are kept in, outside the repository")
    args = ap.parse_args(argv)
    if args.check:
        return check(args.what)
    if args.what == "rescue":
        if args.work is None:
            ap.error("rescue needs --work, a folder outside the repository for the two large files")
        return rescue(args.work)
    return structures()


if __name__ == "__main__":
    sys.exit(main())
