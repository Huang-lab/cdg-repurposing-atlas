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

**matrix**: what the MATRIX model of Every Cure says about which drug goes with which disease, for the MATRIX method. MATRIX scores every drug of its list (1,743 drugs) against every disease of its list
(22,540 diseases), and its public table is 39,508,102 scores in ten shards (3.65 GB). Three small tables are made of it, and none of them says anything about the biology: they hold what the model says.
**Which gene causes which disease**: the claims that Monarch gathers from OMIM, Orphanet and ClinGen (a gene that merely raises the risk of a disease is not read, and 13,992 claims say that a gene causes a disease),
for the genes of this package and the diseases that MATRIX has a list of drugs for: 10,629 pairs. **Which entry of a catalogue a drug of MATRIX is**: three routes to the same molecule, each of them exact (the ChEBI
identifier that MATRIX gives the drug; the InChIKey that ChEBI gives that identifier; and the name of the drug, a synonym of it or the name of a drug that MATRIX folded into it, all written the same way), and an entry
that any of them reaches is the drug's: 1,394 of the 1,743 drugs stand for an entry. A fourth route, the first block of the InChIKey, was left out: it says that two molecules have the same skeleton and nothing of their
handedness, and it joins doxorubicin to epirubicin. **Where MATRIX puts a drug for a disease**: the first thirty drugs of each of those diseases, each with two places that are both counted by the final score of MATRIX
(`transformed_treat_score`), a tie going to the smaller identifier: the place of the drug among the drugs of the disease, and the place of the disease among the diseases of the drug: 223,560 rows. No two scores of a
disease or of a drug were equal in this release, and the record counts them. The documentation of MATRIX says that its public table leaves out the pairs the model was trained on, and that one of its training sets is
taken from regulatory authorities: the run stops unless the two pages of the documentation, fetched at a pinned commit, say so in those words, and no row of the table is marked as a known positive or a known negative,
which is what the first statement predicts. Every file is pinned by the commit or the release that holds it and by the size and the hash that the service states for it, and a file that is not exactly that one stops the
run and is not read. The files are large (3.75 GB together), are kept in a work folder and not in the repository, and a file that stops half-way is asked for again from where it stopped.

usage, from the repository root:
    python3 -I scripts/fetch_v8_inputs.py structures                fetch, write the two files and their records
    python3 -I scripts/fetch_v8_inputs.py rescue --work FOLDER      fetch the two Alliance files into FOLDER, write the table and its record
    python3 -I scripts/fetch_v8_inputs.py matrix --work FOLDER      fetch the files of MATRIX, Monarch and ChEBI into FOLDER, write the three tables and their records
    python3 -I scripts/fetch_v8_inputs.py structures --check        write nothing; say whether the files are the ones recorded
    python3 -I scripts/fetch_v8_inputs.py rescue --check
    python3 -I scripts/fetch_v8_inputs.py matrix --check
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
import unicodedata
import xml.etree.ElementTree as ET
from collections import defaultdict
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
# MATRIX, the model of Every Cure that scores every drug of its list against every disease. Every file it is made from is pinned: by the commit or the release that holds it, and by the size and the hash
# that the service states for it, so that a file that is not exactly that one stops the run. The scores are in ten shards; the lists name the drugs and the diseases; Monarch says which gene causes which disease;
# ChEBI gives the structure key of a MATRIX drug that a catalogue entry can be matched on; two pages of the documentation of MATRIX say what it was trained on.
HUGGING_FACE = "https://huggingface.co/datasets/everycure"
MATRIX_SCORES_COMMIT = "4a53314d0d354844464abd98409a406c42930691"
MATRIX_DRUG_LIST_COMMIT = "dc75f85084baf6f014bb8242cacf14e2b301715d"
MATRIX_DISEASE_LIST_COMMIT = "c302a048c4018c94c855635a14849ca4a848e95f"
MATRIX_DOCS_COMMIT = "233511014e57e440f3e955a415971475b4fbda84"
MATRIX_SCORES_URL = f"{HUGGING_FACE}/matrix-scores/resolve/{MATRIX_SCORES_COMMIT}"
MATRIX_DOCS = f"https://raw.githubusercontent.com/everycure-org/matrix/{MATRIX_DOCS_COMMIT}/docs/src/pipeline"
MONARCH_URL = "https://data.monarchinitiative.org/monarch-kg/2026-11-11/tsv/gene_associations/gene_disease.9606.tsv.gz"
CHEBI_URL = "https://ftp.ebi.ac.uk/pub/databases/chebi/archive/rel257/flat_files/structures.tsv.gz"
SHARDS = (
    (362103724, "fb413e4c5ab0442af5781cce11ba587eb69d0bea7ade26e9ad39dcbd5a48c193"), (371749087, "9a8433666ebe4033776081f937bc1c9d78013094caf043cbb459cb299f279575"),
    (376267326, "cfc1bf5f90fa1032f89a79cbda8ae696c0b233463deac519f7f976acf9b62fab"), (374828034, "fce360482436146244cd012e5f25915b5c648570997e2e20dab8fa81e64c0de8"),
    (369104540, "e87b6fb19f007f71f0eb04895dd394b77c4d5af7d957be3230eef73c2ff8edcf"), (370901081, "215c64546b3a5021c833731a55fd1d6ece2b8864e5a7db92412829e948e00a71"),
    (364989958, "3b59889008c2203360d639783da40d194b2d55411afbcdfe75b155dc072655ef"), (365158425, "f3390fe0d2f0329fd7c6c1d8e15cb4ec7420cf36ba380735d97b5e8e2abdc6ca"),
    (360511070, "fadb70af98278575c669b2497abd7a8835048f396c1f91293c403b11fb4d0650"), (338842794, "1afef8cda39e8c72422e45c4af77cb94ffa83bafebc6cf64d4bbfb9f5e406973"),
)
SHARD_NAMES = tuple(f"train-{n:05d}-of-{len(SHARDS):05d}.parquet" for n in range(len(SHARDS)))
DRUG_LIST, DISEASE_LIST, STRUCTURES = "drug_list.parquet", "disease_list.parquet", "structures.tsv.gz"
GROUND_TRUTH_PAGE, EVALUATION_PAGE = "ground_truth_lists.md", "evaluation_deep_dive.md"
MATRIX_SOURCES = {
    **{name: (f"{MATRIX_SCORES_URL}/data/scores/{name}", size, sha) for name, (size, sha) in zip(SHARD_NAMES, SHARDS)},
    DRUG_LIST: (f"{HUGGING_FACE}/drug-list/resolve/{MATRIX_DRUG_LIST_COMMIT}/data/train-00000-of-00001.parquet", 245953, "2565c1226371c889c0eaa7dd14481d861e3bd34e093d90535a58de24f5283cc7"),
    DISEASE_LIST: (f"{HUGGING_FACE}/disease-list/resolve/{MATRIX_DISEASE_LIST_COMMIT}/data/train-00000-of-00001.parquet", 6201198, "55c20e9f411d0d78cd50800e6f38678d8baf3c63b087badf280a52908260a553"),
    "gene_disease.9606.tsv.gz": (MONARCH_URL, 395672, "04df60a64886379d692db77651c0fc715272527ce5e14ef1ee9ad7c5573bf833"),
    STRUCTURES: (CHEBI_URL, 92958296, "4ac8473140ab293bb406709c30f394d6694cf0dd85464259d31abb7ce88d120b"),
    GROUND_TRUTH_PAGE: (f"{MATRIX_DOCS}/data/ground_truth_lists.md", 4245, "db68751d89569b1634b2293e27fcccb440243d37ec86ff00b752b9c591250f11"),
    EVALUATION_PAGE: (f"{MATRIX_DOCS}/data_science/evaluation_deep_dive.md", 13310, "479e9045d454046882c94d0211bf33ba06eb77e0f647941fd9f536ee5896f3a2"),
}
MONARCH_FILE = "gene_disease.9606.tsv.gz"
# What the manifest of the inputs calls the source of each table of MATRIX, which `rp8.resources` names the same way (a test holds the two together).
MATRIX_SOURCE_NAME = "Every Cure MATRIX scores, drug list and disease list"
MONARCH_SOURCE_NAME = "Monarch Initiative knowledge graph, causal gene-disease associations"
MATRIX_GENE_DISEASE_FILE = "networks/matrix_gene_disease.csv.gz"
MATRIX_DRUG_FILE = "networks/matrix_drug_entries.csv.gz"
MATRIX_SCORE_FILE = "networks/matrix_scores.csv.gz"
MATRIX_GENE_DISEASE_HEADER = ["gene", "disease_id", "disease", "sources", "scored_drugs"]
MATRIX_DRUG_HEADER = ["drug_id", "drug", "track", "therapeutic_id", "routes"]
MATRIX_SCORE_HEADER = ["disease_id", "drug_id", "row_rank", "column_rank", "column_of", "score"]
# How far down the list of a disease the table is kept: the first thirty drugs of each disease that a gene causes.
FIRST_OF_A_DISEASE = 30
CAUSES = "biolink:causes"
# The two tracks of the catalogues, by the names `rp8.library` gives them (a test holds the two together).
DRUG_TRACK, NUTRIENT_TRACK = "drug", "nutrient"
# What the reading of the scores counts, in the order it is said, and what the reading of the Monarch file counts.
SCORES_COUNTED = ("rows read", "rows with no Every Cure drug", "rows of a drug or a disease that the lists mark as deleted or do not know", "rows with no score",
                  "rows of an Every Cure drug marked as a known positive or a known negative", "rows that share a score with another row of the same disease", "rows that share a score with another row of the same drug")
MONARCH_COUNTED = ("rows read", "rows that say a gene causes a disease", "of them for a gene of this package", "genes of the file that are not in this package",
                   "pairs of a gene and a disease", "of them for a disease with no list of drugs")
THE_FILES = {"structures": (CATALOGUE_FILE, METABOLITE_FILE), "rescue": (RESCUE_FILE,), "matrix": (MATRIX_GENE_DISEASE_FILE, MATRIX_DRUG_FILE, MATRIX_SCORE_FILE)}
THE_NAMES = {"structures": "structure keys", "rescue": "genetic rescue table", "matrix": "MATRIX tables"}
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


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 22), b""):
            digest.update(chunk)
    return digest.hexdigest()


def download(session: requests.Session, url: str, target: Path, expect: tuple[int, str] | None = None) -> dict:
    """The file at an address, kept in the work folder (and used from there if it is already there), with its size and its hash.

    A service that refuses, a connection that drops and a body that stops half-way are all asked again, up to six times; `requests` raises an `OSError` for the last two. A file that stops half-way is asked
    for again from where it stopped (by its range), and is written again from the start where the service does not answer a range. A half-fetched file is never kept: the file is written under another name
    and renamed when it is whole, a part that an earlier run left is not trusted, and the part that came is removed when the last attempt fails.
    `expect` is the size and the hash that the address is known to give. A file that is not exactly that, fetched now or found in the folder, stops the run and is not used.
    """
    fetched = False
    if not target.is_file() or target.stat().st_size == 0:
        part = target.with_name(target.name + ".part")
        part.unlink(missing_ok=True)
        answered = None
        for attempt in range(6):
            have = part.stat().st_size if part.is_file() else 0
            try:
                with session.get(url, stream=True, timeout=600, **({"headers": {"Range": f"bytes={have}-"}} if have else {})) as response:
                    answered = response.status_code
                    if answered in (200, 206):
                        with open(part, "ab" if answered == 206 else "wb") as out:
                            for chunk in response.iter_content(1 << 20):
                                out.write(chunk)
                        part.replace(target)
                        fetched = True
                        break
                    if answered == 416:     # the range asked for is past the end of the file, so what came is not a part of it
                        part.unlink(missing_ok=True)
            except OSError as trouble:
                answered = type(trouble).__name__
            time.sleep(3 + 4 * attempt)
        else:
            part.unlink(missing_ok=True)
            raise SystemExit(f"{url}: could not be fetched, the last answer was {answered}")
    got = {"url": url, "bytes": target.stat().st_size, "sha256": sha256_file(target)}
    if expect is not None and (got["bytes"], got["sha256"]) != tuple(expect):
        if fetched:
            target.unlink()
        raise SystemExit(f"{target}: {got['bytes']:,} bytes with hash {got['sha256']}, and {url} is known to give {expect[0]:,} bytes with hash {expect[1]}: it is not the file that address gives, "
                         f"so nothing was read" + ("" if fetched else "; remove it and run again"))
    return got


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


STEREO = re.compile(r"^(?:alpha d|beta d|alpha l|beta l|dl|d|l)\s+")
TAGS = re.compile(r"</?[A-Za-z]+>")
# What the two pages of the documentation of MATRIX say, in the words they say it, which the run looks for before it records that they do.
THE_DOCUMENTATION_SAYS = {
    "the pairs used in training are left out of the table": (EVALUATION_PAGE, "we remove from the matrix any known positive or known negative pairs that were used by the model during training"),
    "one training set is taken from regulatory authorities": (GROUND_TRUTH_PAGE, "directly extracted from regulatory authorities bodies"),
    "the pipeline trains models on curated drug-disease pairs": (GROUND_TRUTH_PAGE, "integrates several ground truth datasets to train ML models"),
}


def normal_name(text) -> str:
    """A name as it is compared: tags taken off, accents taken off, lower case, every run of anything that is not a letter or a digit one space."""
    if text is None:
        return ""
    text = unicodedata.normalize("NFKD", TAGS.sub("", str(text)))
    text = "".join(ch for ch in text if not unicodedata.combining(ch))
    return re.sub(r"[^a-z0-9]+", " ", text.lower()).strip()


def without_stereo(name: str) -> str:
    """The name with a leading descriptor of handedness (D, L, DL, alpha-D, beta-L and the like) taken off, as a second attempt at a match."""
    return STEREO.sub("", name)


def ranked(group, other, score, groups: int):
    """For every row, its place among the rows of its own `group` (the best score is first, and a tie goes to the smaller `other`), and how many rows each group has.

    `group` and `other` are codes (places in a sorted list of identifiers) and `score` is the number that is ranked. Nothing depends on the order the rows came in.
    The count of rows that share a score with another row of their group (each row of a run of equal scores, so three equal scores are three rows) is the last value.
    """
    import numpy as np

    order = np.lexsort((other, -score, group))
    in_order, scores = group[order], score[order]
    starts = np.searchsorted(in_order, np.arange(groups))
    place = np.empty(len(order), dtype=np.int32)
    place[order] = np.arange(len(order), dtype=np.int64) - starts[in_order] + 1
    with_next = (in_order[1:] == in_order[:-1]) & (scores[1:] == scores[:-1])      # the row and the one after it are in one group and have one score
    tied = np.zeros(len(order), dtype=bool)
    tied[1:] |= with_next
    tied[:-1] |= with_next
    return place, np.bincount(group, minlength=groups), int(np.count_nonzero(tied))


def read_scores(files: list[Path], nodes: list[str], drugs: list[str]):
    """The score of every pair of a disease and a drug in the shards of the table, as three arrays: the place of the disease in `nodes`, the place of the drug in `drugs`, and the score.

    A row is kept when it has a drug of the Every Cure list, a disease and a score; rows of a drug or a disease that the lists mark as deleted are not in `nodes` or `drugs` and are not kept. What is left out is counted.
    """
    import numpy as np
    import pyarrow as pa
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    node_set, drug_set = pa.array(nodes, type=pa.string()), pa.array(drugs, type=pa.string())
    columns = ["target", "source_ec_id", "transformed_treat_score", "is_known_positive", "is_known_negative"]
    counted = dict.fromkeys(SCORES_COUNTED[:5], 0)
    node_codes, drug_codes, scores = [], [], []
    for path in files:
        for batch in pq.ParquetFile(path).iter_batches(batch_size=1 << 20, columns=columns):
            node, drug = pc.index_in(batch.column("target"), value_set=node_set), pc.index_in(batch.column("source_ec_id"), value_set=drug_set)
            score = batch.column("transformed_treat_score")
            keep = pc.and_(pc.and_(pc.is_valid(node), pc.is_valid(drug)), pc.is_valid(score))
            marked = pc.or_(pc.fill_null(batch.column("is_known_positive"), False), pc.fill_null(batch.column("is_known_negative"), False))

            def total(flags) -> int:
                return int(pc.sum(pc.cast(flags, pa.int64())).as_py() or 0)

            has_a_drug = pc.is_valid(batch.column("source_ec_id"))
            counted["rows read"] += batch.num_rows
            counted["rows with no Every Cure drug"] += total(pc.invert(has_a_drug))
            counted["rows of a drug or a disease that the lists mark as deleted or do not know"] += total(pc.and_(has_a_drug, pc.invert(pc.and_(pc.is_valid(node), pc.is_valid(drug)))))
            counted["rows with no score"] += total(pc.and_(pc.and_(pc.is_valid(node), pc.is_valid(drug)), pc.invert(pc.is_valid(score))))
            counted["rows of an Every Cure drug marked as a known positive or a known negative"] += total(pc.and_(marked, has_a_drug))
            node_codes.append(node.filter(keep).to_numpy(zero_copy_only=False).astype(np.int32))
            drug_codes.append(drug.filter(keep).to_numpy(zero_copy_only=False).astype(np.int32))
            scores.append(score.filter(keep).to_numpy(zero_copy_only=False).astype(np.float64))
    return np.concatenate(node_codes), np.concatenate(drug_codes), np.concatenate(scores), counted


def causal_pairs(handle, universe: frozenset[str], scored: dict[str, tuple[str, int]]) -> tuple[list[list[str]], dict[str, int]]:
    """The genes of this package and the diseases they cause, from the table of Monarch, for the diseases that MATRIX has a list of drugs for.

    A row says a gene causes a disease when its predicate is `biolink:causes` and it is not negated: that is the claim of OMIM, Orphanet and ClinGen, which Monarch gathers, and a gene that merely raises the
    risk of a disease (`associated_with_increased_likelihood_of`) is not read. A gene is known by the symbol the file gives it, which is the symbol of this package where the two use the same one; a gene
    whose symbol the file spells otherwise (a gene that was renamed, or one that is not a gene of a protein) is counted and not read. `scored` is each disease that MATRIX scores, with its name and how many drugs
    it has scores for. One row is written for a gene and a disease with the sources that say so (`omim`, `orphanet`, `clingen`), in the order of gene and disease.
    """
    counts = dict.fromkeys(MONARCH_COUNTED, 0)
    outside: set[str] = set()
    sources: dict[tuple[str, str], set[str]] = defaultdict(set)
    for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
        counts["rows read"] += 1
        if row["predicate"] != CAUSES or row["negated"].strip().lower() in ("true", "1"):
            continue
        counts["rows that say a gene causes a disease"] += 1
        gene = row["subject_label"]
        if gene not in universe:
            outside.add(gene)
            continue
        counts["of them for a gene of this package"] += 1
        sources[(gene, row["object"])].add(row["primary_knowledge_source"].removeprefix("infores:"))
    counts["genes of the file that are not in this package"] = len(outside)
    counts["pairs of a gene and a disease"] = len(sources)
    counts["of them for a disease with no list of drugs"] = sum(1 for (_gene, disease) in sources if disease not in scored)
    rows = [[gene, disease, scored[disease][0], ";".join(sorted(found)), str(scored[disease][1])] for (gene, disease), found in sorted(sources.items()) if disease in scored]
    return rows, counts


def inchikeys_of_chebi(handle, wanted: set[str]) -> dict[str, set[str]]:
    """The InChIKeys that ChEBI gives each compound of `wanted` (by identifier, as `CHEBI:n`): every key of every structure that the compound has, which is what a catalogue entry is compared with."""
    csv.field_size_limit(1 << 26)
    found: dict[str, set[str]] = defaultdict(set)
    for row in csv.DictReader(handle, delimiter="\t"):
        chebi = f"CHEBI:{row['compound_id']}"
        if chebi in wanted and row["standard_inchi_key"]:
            found[chebi].add(row["standard_inchi_key"])
    return dict(found)


def map_drugs(drugs: list[dict], library: list[dict], keys: dict[str, set[str]]) -> tuple[list[list[str]], dict[str, int]]:
    """Which entries of the two catalogues each drug of MATRIX stands for. Three independent routes to the same molecule are used, and an entry that any of them reaches is the drug's:

    - **chebi**: the identifier that MATRIX gives the drug is a ChEBI identifier, and it is the ChEBI identifier of the entry;
    - **inchikey**: ChEBI's InChIKey for that identifier is the whole InChIKey of the entry, which is the structure down to its handedness;
    - **name**: the drug's name, or a synonym of it, or a name of one of the drugs MATRIX folded into it, is the name of the entry once both are written the same way (`normal_name`).

    A fourth route was left out: the first block of the InChIKey alone says the two have the same skeleton and says nothing of their handedness, and it joins doxorubicin to epirubicin and
    dextromethorphan to levomethorphan. A match by a name is exact; there is no fuzzy match.
    Each row is one drug, one entry of one catalogue (`track`) and the routes that reached it, in the order of drug and entry.
    """
    by_name: dict[str, list[dict]] = defaultdict(list)
    by_chebi: dict[str, list[dict]] = defaultdict(list)
    by_key: dict[str, list[dict]] = defaultdict(list)
    for entry in library:
        name = normal_name(entry["name"])
        if name:
            by_name[name].append(entry)
            if without_stereo(name) != name:
                by_name[without_stereo(name)].append(entry)
        if entry["chebi_id"]:
            by_chebi[entry["chebi_id"]].append(entry)
        if entry["inchikey"]:
            by_key[entry["inchikey"]].append(entry)
    rows: list[list[str]] = []
    reached = {route: set() for route in ("chebi", "inchikey", "name")}
    mapped: set[str] = set()
    for drug in sorted(drugs, key=lambda d: d["id"]):
        found: dict[tuple[str, str], set[str]] = defaultdict(set)
        chebi = drug["translator_id"] if (drug["translator_id"] or "").startswith("CHEBI:") else ""
        for entry in by_chebi.get(chebi, ()):
            found[(entry["track"], entry["therapeutic_id"])].add("chebi")
        for key in sorted(keys.get(chebi, ())):
            for entry in by_key.get(key, ()):
                found[(entry["track"], entry["therapeutic_id"])].add("inchikey")
        names = {normal_name(text) for text in [drug["name"], *(drug["synonyms"] or []), *(drug["aggregated_with"] or [])] if text}
        names |= {without_stereo(name) for name in names}
        for name in sorted(names - {""}):
            for entry in by_name.get(name, ()):
                found[(entry["track"], entry["therapeutic_id"])].add("name")
        for (track, entry_id), routes in sorted(found.items()):
            rows.append([drug["id"], drug["name"], track, entry_id, "+".join(sorted(routes))])
            mapped.add(drug["id"])
            for route in routes:
                reached[route].add(drug["id"])
    return rows, {"drugs": len(drugs), "drugs that stand for an entry of a catalogue": len(mapped), **{f"drugs reached by the {route} route": len(found) for route, found in reached.items()}}


def library_entries() -> list[dict]:
    """The entries of the two catalogues of this package, each with the track it is on, which is what a drug of MATRIX is matched to."""
    entries = []
    for track, name in ((DRUG_TRACK, "drug_library.csv"), (NUTRIENT_TRACK, "nutrient_library.csv")):
        with open(INPUTS / "library" / name, newline="", encoding="utf-8") as handle:
            entries += [{"track": track, "therapeutic_id": row["therapeutic_id"], "name": row["name"], "chebi_id": row["chebi_id"], "inchikey": row["inchikey"]} for row in csv.DictReader(handle)]
    return entries


def what_the_documentation_says(work: Path) -> dict[str, int]:
    """For each statement about MATRIX that this package leans on, 1 where the page of the documentation says it in those words, and a stop where it does not."""
    said = {}
    for statement, (page, words) in THE_DOCUMENTATION_SAYS.items():
        text = " ".join((work / page).read_text(encoding="utf-8").split())
        if words not in text:
            raise SystemExit(f"{page} does not say '{words}': the statement that {statement} is not one this package can make of the file that was fetched")
        said[f"the documentation says that {statement}"] = 1
    return said


def matrix(work: Path) -> int:
    import numpy as np
    import pyarrow.parquet as pq
    import requests     # only a fetch needs it, so that `--check` runs with nothing installed

    today = datetime.date.today().isoformat()
    session = requests.Session()
    session.headers["User-Agent"] = CLIENT
    work.mkdir(parents=True, exist_ok=True)
    read = {name: download(session, url, work / name, expect=(size, sha)) for name, (url, size, sha) in MATRIX_SOURCES.items()}
    said = what_the_documentation_says(work)
    drugs = pq.read_table(work / DRUG_LIST, columns=["id", "name", "translator_id", "synonyms", "aggregated_with", "deleted"]).to_pylist()
    diseases = pq.read_table(work / DISEASE_LIST, columns=["id", "name", "deleted"]).to_pylist()
    drug_ids = sorted(row["id"] for row in drugs if not row["deleted"])
    node_ids = sorted(row["id"] for row in diseases if not row["deleted"])
    print(f"reading the scores of {len(SHARD_NAMES)} shards for {len(node_ids):,} diseases and {len(drug_ids):,} drugs", flush=True)
    node, drug, score, counted = read_scores([work / name for name in SHARD_NAMES], node_ids, drug_ids)
    row_rank, row_of, row_ties = ranked(node, drug, score, len(node_ids))
    column_rank, column_of, column_ties = ranked(drug, node, score, len(drug_ids))
    counted["rows that share a score with another row of the same disease"], counted["rows that share a score with another row of the same drug"] = row_ties, column_ties
    names = {row["id"]: row["name"] for row in diseases}
    scored = {node_ids[i]: (names[node_ids[i]], int(size)) for i, size in enumerate(row_of) if size}
    with gzip.open(work / MONARCH_FILE, "rt", encoding="utf-8", newline="") as handle:
        pairs, monarch = causal_pairs(handle, universe_symbols(), scored)
    print(f"read {monarch['rows read']:,} rows of Monarch; {len(pairs):,} pairs of a gene of this package and a disease with a list of drugs", flush=True)
    caused = {row[1] for row in pairs}
    in_a_table = np.array([node_id in caused for node_id in node_ids])
    chosen = np.flatnonzero((row_rank <= FIRST_OF_A_DISEASE) & in_a_table[node])
    chosen = chosen[np.lexsort((row_rank[chosen], node[chosen]))]
    score_rows = [[node_ids[node[i]], drug_ids[drug[i]], str(row_rank[i]), str(column_rank[i]), str(column_of[drug[i]]), f"{score[i]:.6f}"] for i in chosen]
    place_of_drug = {drug_id: i for i, drug_id in enumerate(drug_ids)}
    scored_drugs = {row["id"]: row for row in drugs if row["id"] in place_of_drug and column_of[place_of_drug[row["id"]]]}
    chebi = {row["translator_id"] for row in scored_drugs.values() if (row["translator_id"] or "").startswith("CHEBI:")}
    with gzip.open(work / STRUCTURES, "rt", encoding="utf-8", newline="") as handle:
        keys = inchikeys_of_chebi(handle, chebi)
    entry_rows, mapping = map_drugs(list(scored_drugs.values()), library_entries(), keys)
    print(f"{mapping['drugs that stand for an entry of a catalogue']:,} of {mapping['drugs']:,} drugs stand for an entry of a catalogue; {len(score_rows):,} rows of scores written", flush=True)

    def source(*names: str) -> list[dict]:
        return [{**read[name], "url": MATRIX_SOURCES[name][0]} for name in names]

    files = {
        MATRIX_GENE_DISEASE_FILE: (
            table(MATRIX_GENE_DISEASE_HEADER, pairs),
            "which gene causes which disease, for the diseases that MATRIX has a list of drugs for, as Monarch gathers it from OMIM, Orphanet and ClinGen, so that the MATRIX method can read the list of drugs of the diseases a gene causes",
            MONARCH_URL, monarch["rows that say a gene causes a disease"], len(pairs), MONARCH_SOURCE_NAME,
            f"Monarch knowledge graph release 2026-11-11; the disease list of Every Cure at commit {MATRIX_DISEASE_LIST_COMMIT[:10]}", source(MONARCH_FILE, DISEASE_LIST, *SHARD_NAMES), monarch,
        ),
        MATRIX_DRUG_FILE: (
            table(MATRIX_DRUG_HEADER, entry_rows),
            "which entries of the two catalogues each drug of MATRIX stands for, by ChEBI identifier, by InChIKey and by name, so that the MATRIX method can offer an entry of a catalogue for a drug that MATRIX ranks",
            MATRIX_SOURCES[DRUG_LIST][0], mapping["drugs"], mapping["drugs that stand for an entry of a catalogue"], MATRIX_SOURCE_NAME,
            f"the drug list of Every Cure at commit {MATRIX_DRUG_LIST_COMMIT[:10]} and ChEBI release 257, matched to the catalogues of this package", source(DRUG_LIST, STRUCTURES), mapping,
        ),
        MATRIX_SCORE_FILE: (
            table(MATRIX_SCORE_HEADER, score_rows),
            f"the first {FIRST_OF_A_DISEASE} drugs of the list that MATRIX gives each disease a gene causes, with the place of the drug in the list of the disease and the place of the disease in the list of the drug, "
            "so that the MATRIX method can say which drugs MATRIX puts first for a disease and which of them it puts first only for that disease",
            MATRIX_SCORES_URL, counted["rows read"], len(score_rows), MATRIX_SOURCE_NAME,
            f"Every Cure MATRIX scores, Hugging Face dataset everycure/matrix-scores at commit {MATRIX_SCORES_COMMIT[:10]}, with the drug list at commit {MATRIX_DRUG_LIST_COMMIT[:10]} and the disease list at commit {MATRIX_DISEASE_LIST_COMMIT[:10]}",
            source(*SHARD_NAMES, DRUG_LIST, DISEASE_LIST, EVALUATION_PAGE, GROUND_TRUTH_PAGE),
            {**counted, **said, "diseases ranked": int(np.count_nonzero(row_of)), "drugs ranked": int(np.count_nonzero(column_of))},
        ),
    }
    records = []
    for path, (data, role, url, asked, found, upstream, release, read_from, checks) in files.items():
        target = INPUTS / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
        records.append(record_of(path, data, role, url, today, asked, found, source=upstream, release=release, read=read_from, checks=checks))
        print(f"wrote inputs/{path}: {len(data):,} bytes")
    others = [entry for entry in read_records() if entry["path"] not in files]
    RECORDS.write_text(json.dumps(sorted(others + records, key=lambda entry: entry["path"]), indent=2, sort_keys=True, ensure_ascii=True) + "\n", encoding="utf-8")
    print(f"recorded in scripts/{RECORDS.name}; now run: python3 -I scripts/vendor_v8_inputs.py")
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
    ap.add_argument("--work", type=Path, help="rescue and matrix: the folder the large files of the source are kept in, outside the repository")
    args = ap.parse_args(argv)
    if args.check:
        return check(args.what)
    if args.what in ("rescue", "matrix"):
        if args.work is None:
            ap.error(f"{args.what} needs --work, a folder outside the repository for the large files")
        return (rescue if args.what == "rescue" else matrix)(args.work)
    return structures()


if __name__ == "__main__":
    sys.exit(main())
