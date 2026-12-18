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

**block_e**: the tables that the answer list built after the freeze is made from (`rp8/benchmark/block_e.py`). Two sources say, for a drug, which diseases it is approved for: DrugCentral (what its curators read from drug labels,
in the database dump of 25 September 2026) and MeDIC (what a model read from the labels of four regulators, release 2.0.0 of November 2026). Two resources say which gene causes which disease, Orphanet (three of its products, made in June 2026)
and MONDO (the release of 1 December 2026), and HGNC (its monthly archive of 1 December 2026) names the genes. **Nothing is chosen here.** Each of the nine tables holds what its source says, in the columns the builder reads: every row of
what DrugCentral says a drug is indicated for, contraindicated in or used for off the label, and every structure it lists with its identifiers, approvals and classes; every distinct drug, relation, disease, reliability and flag of MeDIC, and every
drug it lists with its identifiers; every association of a gene with a disorder in Orphanet, of whatever kind, the matches of Orphanet to MONDO and UMLS that it says are exact, and the disorders of its classification of inborn errors of metabolism;
every term of MONDO that is not obsolete with the identifiers it cites and the genes it names; and the genes HGNC approves with the symbols each has had. The rules that decide what a treatment is, which disease is a family of diseases and which gene
is left out belong to the builder and were frozen with the methods; none of them is applied here. The large files are kept in a work folder and not in the repository, each is pinned by its size and its hash, and a file that is not exactly that one
stops the run and is not read: the files of Orphadata are the ones the service holds now and are not versioned, so a newer release stops the run too. The notice that MeDIC asks to be shipped with its data is kept beside the tables.

**phenotype**: what the Human Phenotype Ontology says of the clinical features of the diseases of each gene, for the phenotype-neighbours method. The HPO is a vocabulary of the signs and symptoms of disease (a seizure,
an enlarged liver, low blood sugar), arranged so that each term is a kind of a broader one, and its annotation file says, for every gene, which features the diseases of that gene are recorded with. Two files of one release (v2026-09-01)
are read: the ontology and the annotations (333,983 rows). **Only the branch of phenotypic abnormalities is kept**, below its root (19,177 terms): the other branches say how a disease is inherited, when it begins, how it runs and
how often a feature is seen, and none of them is a clinical feature. **Only the genes of this package are kept**: the 45 genes the file names that the package does not have are RNA genes, loci and symbols that have since been retired.
Two tables are written and neither says anything about treatment: the pairs of a gene and a term as the annotations give them (256,589 pairs of 5,225 genes), each once however many diseases of the gene give it, and the terms of the branch
that some gene is annotated to (11,818), with their names, the terms they are a kind of (within the branch), how many genes are annotated to the term or to a term below it, and the weight of the term: the natural logarithm of how many
times rarer than the whole population of genes the term is, in millionths and rounded to a whole number, so that everything that is compared afterwards is whole numbers and the same on every machine. **Frequency is not read**: a feature that the annotation
says is rare in a disease is a feature of the gene. How alike two genes are is for the method to say, and nothing is chosen here. The two files are kept in a work folder and not in the repository; each is pinned by its size and its hash
(the release, which is a tag, and not the file that is the latest), and a file that is not exactly that one stops the run and is not read. The licence of the HPO asks that the Consortium is acknowledged and cited, that the release is shown
wherever its files are displayed, and that neither the content of the files nor the relations in them is altered: the identifiers, names and parents of the terms are kept as the release gives them, the tables hold a part of the release and say so,
and the counts and the weights are this script's own and are columns of their own (`licence` of the record).

usage, from the repository root:
    python3 -I scripts/fetch_v8_inputs.py structures                fetch, write the two files and their records
    python3 -I scripts/fetch_v8_inputs.py rescue --work FOLDER      fetch the two Alliance files into FOLDER, write the table and its record
    python3 -I scripts/fetch_v8_inputs.py matrix --work FOLDER      fetch the files of MATRIX, Monarch and ChEBI into FOLDER, write the three tables and their records
    python3 -I scripts/fetch_v8_inputs.py block_e --work FOLDER     fetch the files of DrugCentral, MeDIC, Orphadata, MONDO and HGNC into FOLDER, write the nine tables, the notice of MeDIC and their records
    python3 -I scripts/fetch_v8_inputs.py phenotype --work FOLDER   fetch the ontology and the annotations of the HPO into FOLDER, write the two tables and their records
    python3 -I scripts/fetch_v8_inputs.py structures --check        write nothing; say whether the files are the ones recorded
    python3 -I scripts/fetch_v8_inputs.py rescue --check
    python3 -I scripts/fetch_v8_inputs.py matrix --check
    python3 -I scripts/fetch_v8_inputs.py block_e --check
    python3 -I scripts/fetch_v8_inputs.py phenotype --check

A fetch that writes refuses to run once the benchmark of the package has been scored, because the freeze record pins every table it writes; `--check` runs whenever it is asked.
"""
from __future__ import annotations

import argparse
import collections
import csv
import datetime
import functools
import gzip
import hashlib
import io
import json
import math
import re
import sys
import time
import unicodedata
import xml.etree.ElementTree as ET
from collections import defaultdict
from collections.abc import Callable, Iterable
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import requests

REPO = Path(__file__).resolve().parent.parent
INPUTS = REPO / "repurposing_v8" / "inputs"
RECORDS = REPO / "scripts" / "v8_fetched_inputs.json"
MANIFEST = INPUTS / "INPUTS_MANIFEST.json"

# A table that the package keeps as it was scored although this script would now write another, and why. `--check` says so every time it runs: the record cannot, because a fetch writes it,
# and a fetch no longer runs on a benchmark that has been scored.
KEPT_AS_SCORED = {
    "block_e_sources/drugcentral_drugs.csv.gz": (
        "made by the first reading of this script, which took the parent of a salt, an ester or a hydrate from the wrong table of the dump; this script now reads it through `parentmol`, "
        "so a fetch would write another table. `KNOWN_DEFECTS.md` of the package says what the first reading touched, and the table stays as it was because the first look was scored on it"
    ),
}


def scored() -> bool:
    """The benchmark of the package that these inputs belong to has been scored.

    From then on the freeze record pins every table that this script writes, and writing one again would change what was scored, so a fetch that writes refuses to run.
    It looks for the marker beside the inputs it was pointed at, so a test that points it at a folder of its own is not held by the marker of the package.
    """
    return (INPUTS.parent / "outputs" / "benchmark" / "SCORED_MARKER.json").is_file()


def refuses_once_scored(step: Callable[..., int]) -> Callable[..., int]:
    """A step that writes refuses to run on a benchmark that has been scored, before it makes a folder, opens a connection or reads a file."""
    @functools.wraps(step)
    def guarded(*args, **kwargs) -> int:
        if scored():
            raise SystemExit(f"refused: the benchmark of this package has been scored, and every table that this script writes is pinned by its freeze record, so writing one would change what was scored; "
                             f"a changed input is a new release, made in a folder of its own, and `{step.__name__} --check` still runs")
        return step(*args, **kwargs)
    return guarded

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
# The Human Phenotype Ontology, for the phenotype-neighbours method. The release is a tag, and each of its two files is pinned by the size and the hash that the release states for it.
HPO_TAG = "v2026-09-01"
HPO_URL = f"https://github.com/obophenotype/human-phenotype-ontology/releases/download/{HPO_TAG}"
HPO_DATA_VERSION = "hp/releases/2026-09-01"     # what the ontology says of itself in its header
HPO_RELEASE = f"Human Phenotype Ontology, release {HPO_TAG} (ontology data version {HPO_DATA_VERSION})"
HPO_ONTOLOGY, HPO_ANNOTATIONS = "hp.obo", "genes_to_phenotype.txt"
HPO_SOURCES = {
    HPO_ONTOLOGY: (f"{HPO_URL}/{HPO_ONTOLOGY}", 10863613, "93dace952fcb3ec4728818857f6ba76bc2d5312f4d83266519b8694b8e798f22"),
    HPO_ANNOTATIONS: (f"{HPO_URL}/{HPO_ANNOTATIONS}", 20821704, "507a17bff9c49e6329fbd88b1f91734fa7e9fdea5c06304044c0892eb6ab248c"),
}
# What the manifest of the inputs calls the source, which `rp8.resources` names the same way (a test holds the two together).
HPO_SOURCE_NAME = "Human Phenotype Ontology, genes to phenotype annotations and the ontology"
HPO_GENE_TERMS_FILE = "networks/phenotype_gene_terms.csv.gz"
HPO_TERMS_FILE = "networks/phenotype_terms.csv.gz"
HPO_GENE_TERMS_HEADER = ["gene", "term"]
HPO_TERMS_HEADER = ["term", "name", "parents", "genes", "weight"]
HPO_ANNOTATION_HEADER = ["ncbi_gene_id", "gene_symbol", "hpo_id", "hpo_name", "frequency", "disease_id"]
# The branch of the ontology that holds the clinical features of a disease. Its other branches say how a disease is inherited, when it begins, how it runs and how often a feature is seen.
PHENOTYPIC_ABNORMALITY = "HP:0000118"
HPO_TERM = re.compile(r"HP:\d{7}")
# A weight is a whole number of millionths: the natural logarithm of how many times rarer than the whole population of genes a term is.
WEIGHT_UNIT = 1_000_000
HPO_LICENCE = (
    "the licence of the HPO (https://hpo.jax.org/app/license, read on 8 December 2026): its files are free to use if the Human Phenotype Ontology Consortium is acknowledged and cited, the release is shown wherever its files "
    "are displayed, and neither the content of the files nor the relations in them is altered; the identifiers, names and parents of the terms are kept as released, the tables hold a part of the release (the branch of "
    "phenotypic abnormalities, the genes of this package), and the counts and weights are this script's own, in columns of their own"
)
# What the reading of the annotations counts, in the order it is said.
HPO_COUNTED = ("annotation rows read", "of them to an obsolete term", "of them to a term outside the branch of phenotypic abnormalities", "of them for a gene that is not in this package", "of them used",
               "pairs of a gene and a term", "genes with a feature in the table", "genes the file names that are not in this package", "terms of the branch", "terms of the branch that no gene is annotated to")
THE_FILES = {"structures": (CATALOGUE_FILE, METABOLITE_FILE), "rescue": (RESCUE_FILE,), "matrix": (MATRIX_GENE_DISEASE_FILE, MATRIX_DRUG_FILE, MATRIX_SCORE_FILE),
             "phenotype": (HPO_GENE_TERMS_FILE, HPO_TERMS_FILE)}
THE_NAMES = {"structures": "structure keys", "rescue": "genetic rescue table", "matrix": "MATRIX tables", "block_e": "tables of the answer list built after the freeze", "phenotype": "phenotype tables"}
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
              source: str = "PubChem, 2D structure keys", release: str = PUBCHEM_RELEASE, read: list[dict] | None = None, checks: dict[str, int] | None = None, licence: str | None = None) -> dict:
    """What the manifest of the inputs keeps about one fetched file. `read` lists the files of the source that a derived table was made from, each with its address, size and hash,
    `checks` what was counted in them that a reader would want to see before trusting the table, and `licence` the terms the source gives its data under, where the table is a copy or a rearrangement of it."""
    origin = {"url": url, "retrieved": today, "release": release, "asked_for": asked, "answered": found, "script": "scripts/fetch_v8_inputs.py"}
    if read:
        origin["read"] = read
    if checks:
        origin["checks"] = checks
    if licence:
        origin["licence"] = licence
    return {
        "path": path,
        "kind": "fetched",
        "bytes": len(data),
        "sha256": sha256_bytes(data),
        "role": role,
        "origin": origin,
        "upstream": {"source": source, "record": "scripts/fetch_v8_inputs.py", "release": release, "retrieved": today},
    }


@refuses_once_scored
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


@refuses_once_scored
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


@refuses_once_scored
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


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# block_e: the tables the answer list built after the freeze is made from
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

BLOCK_E_DIR = "block_e_sources"
DRUGCENTRAL_DUMP = "Drugcentral_2026-09-25.pgdump"
MEDIC_BASE = "https://data.monarchinitiative.org/medic/v2.0.0"
ORPHADATA_BASE = "https://www.orphadata.com/data/xml"
HGNC_FILE = "hgnc_complete_set_2026-12-01.txt"
MEDIC_NODES, MEDIC_EDGES, MEDIC_NOTICE = "medic_nodes.jsonl", "medic_edges.jsonl", "MEDIC_NOTICE.md"
ORPHA_GENES, ORPHA_ALIGNMENTS, ORPHA_METABOLIC = "en_product6.xml", "en_product1.xml", "en_product3_150.xml"
MONDO_FILE = "mondo.obo"
# What each address is known to give, as its size and hash. The files of Orphadata are the ones the service holds now and are not versioned, so a newer release stops the run instead of being read.
BLOCK_E_FETCH = {
    DRUGCENTRAL_DUMP: (f"https://unmtid-dbs.net/download/DrugCentral/2027/db_dump/{DRUGCENTRAL_DUMP}", 1378106682, "5afea88f6a1916f250c28c10ab988e7464ca6fd5ccf2c42f080600473de732dc"),
    MEDIC_NODES: (f"{MEDIC_BASE}/medic_nodes.jsonl", 25052852, "38ca38b0b6904768e2d402025469e388f95074d2864a2effd484df5730c0ad78"),
    MEDIC_EDGES: (f"{MEDIC_BASE}/medic_edges.jsonl", 315331594, "ac6ca67acb6a4f583a31d2c8142bbbd891c88773191dce80a9beac68a780d3d8"),
    MEDIC_NOTICE: (f"{MEDIC_BASE}/NOTICE.md", 5951, "b039275789fe641e095d45e6d4565e50eae5ad3bee9e5ddd0d8592c2f3fb682c"),
    ORPHA_GENES: (f"{ORPHADATA_BASE}/{ORPHA_GENES}", 22612034, "f1c039f78683beea7ca5b34d1c01c4ec98f80e8ca488eee69770074db1020e39"),
    ORPHA_ALIGNMENTS: (f"{ORPHADATA_BASE}/{ORPHA_ALIGNMENTS}", 54026799, "df8d562a0c6011af36a74eb4000ce81ca7d723e8031010819fb71727c0962bbb"),
    ORPHA_METABOLIC: (f"{ORPHADATA_BASE}/{ORPHA_METABOLIC}", 909135, "8fee2d807f50ecbfa3c524d178011f8204a4a9b298ccd362c03844b6f29fca98"),
    MONDO_FILE: ("https://github.com/monarch-initiative/mondo/releases/download/v2026-12-01/mondo.obo", 53435198, "925a531c463303ea2c00e00ba9c9b36a9651ffcea288134f0bc5c40ee50d65b9"),
    HGNC_FILE: (f"https://storage.googleapis.com/public-download-files/hgnc/archive/archive/monthly/tsv/{HGNC_FILE}", 17062111, "93072525b78fe9af096a1ce20faf94aaa2f82344ee45bf690bd7111cf8937d6f"),
}
MONDO_DATA_VERSION = "releases/2026-12-01"
METABOLIC_ROOT = "MONDO:0019052"     # inborn error of metabolism: this term and every term below it
THE_TABLES = {
    "drugcentral_indications.csv.gz": ["struct_id", "concept_id", "relationship", "concept", "umls_cui", "snomed_id"],
    "drugcentral_drugs.csv.gz": ["struct_id", "name", "inchikey", "parent_ids", "approvals", "atc_codes", "chembl_ids", "pubchem_cids", "chebi_ids"],
    "medic_edges.csv.gz": ["drug", "predicate", "disease", "disease_name", "reliability", "flags"],
    "medic_drugs.csv.gz": ["drug", "name", "chembl_ids", "pubchem_cids", "chebi_ids"],
    "orphanet_genes.csv.gz": ["orpha", "association", "hgnc_id", "symbol"],
    "orphanet_matches.csv.gz": ["orpha", "source", "reference"],
    "orphanet_metabolic.csv.gz": ["orpha"],
    "mondo_terms.csv.gz": ["mondo_id", "kind", "value"],
    "hgnc.csv.gz": ["hgnc_id", "symbol", "previous", "alias"],
}
BLOCK_E_FILES = (*(f"{BLOCK_E_DIR}/{name}" for name in THE_TABLES), f"{BLOCK_E_DIR}/{MEDIC_NOTICE}")
LARGEST_FILE = 4_800_000      # the size a file may have to be kept in the repository, as the package says it


def number_first(text: str) -> tuple[int, int, str]:
    """A number sorts as a number and anything else after them, so that a table is in the same order whatever order its source gave it in."""
    return (0, int(text), "") if text.isdigit() else (1, 0, text)


# What a dump of PostgreSQL in its custom format holds: a header, a table of contents, and then the data of each table in blocks that are compressed, in the order of the table of contents when the dump was
# not written to a file that can be searched, which is the case of this one. No database is needed to read it, and nothing is run.
class DumpReader:
    """The integers, the strings and the offsets of that format, in the size the header of the dump says it writes them."""

    def __init__(self, handle):
        self.handle = handle
        self.int_size = self.offset_size = 0

    def byte(self) -> int:
        raw = self.handle.read(1)
        if not raw:
            raise EOFError("the dump ends where more was expected")
        return raw[0]

    def int(self) -> int:
        negative = self.byte()
        value = 0
        for place in range(self.int_size):
            value |= self.byte() << (8 * place)
        return -value if negative else value

    def string(self) -> str | None:
        length = self.int()
        if length < 0:
            return None
        return self.handle.read(length).decode("utf-8")

    def offset(self) -> tuple[int, int]:
        flag = self.byte()
        value = 0
        for place in range(self.offset_size):
            value |= self.byte() << (8 * place)
        return flag, value


def read_dump_header(handle) -> tuple[DumpReader, dict, list[dict]]:
    """The header of the dump and its table of contents."""
    reader = DumpReader(handle)
    if handle.read(5) != b"PGDMP":
        raise SystemExit("this is not a dump of PostgreSQL in the custom format")
    version = (reader.byte(), reader.byte(), reader.byte())
    reader.int_size, reader.offset_size, kind = reader.byte(), reader.byte(), reader.byte()
    if kind != 1 or not (1, 15, 0) <= version <= (1, 16, 0):
        raise SystemExit(f"this reader knows the custom format of versions 1.15 and 1.16 of the archive, which PostgreSQL 16 and 17 write, and this dump is version {version[0]}.{version[1]} of kind {kind}")
    compression = reader.byte()
    if compression not in (0, 1):
        raise SystemExit("the blocks of this dump are compressed in a way this reader does not know (it reads none and gzip)")
    for _ in range(7):
        reader.int()                    # when the dump was made
    header = {"version": version, "compression": compression, "database": reader.string(), "server": reader.string(), "pg_dump": reader.string()}
    toc = []
    for _ in range(reader.int()):
        entry = {"id": reader.int()}
        reader.int()                    # whether the entry has a dumper
        for name in ("table_oid", "oid", "tag", "desc"):
            entry[name] = reader.string()
        entry["section"] = reader.int()
        for name in ("definition", "drop", "copy", "namespace", "tablespace", "table_access_method"):
            entry[name] = reader.string()
        if version >= (1, 16, 0):
            reader.int()                # the kind of relation
        entry["owner"], _with_oids = reader.string(), reader.string()
        while reader.string() is not None:
            pass                        # the entries this one depends on
        entry["offset"] = reader.offset()
        toc.append(entry)
    return reader, header, toc


COPY_ESCAPES = {"b": "\b", "f": "\f", "n": "\n", "r": "\r", "t": "\t", "v": "\v", "\\": "\\"}


def copy_value(text: str) -> str:
    """One value of the text format that a dump writes a table in: a null is empty, and what was written as an escape is the character it stands for."""
    if text == "\\N":
        return ""
    if "\\" not in text:
        return text
    return re.sub(r"\\(.)", lambda found: COPY_ESCAPES.get(found.group(1), found.group(0)), text)


def dump_tables(path: Path, wanted: dict[str, tuple[str, ...]]) -> tuple[dict[str, list[dict[str, str]]], dict]:
    """The rows of the tables asked for, each as the columns asked for, read from the dump without running a database. A table that is not in the dump, or a row that has not the columns its table has, stops the run."""
    import zlib

    found: dict[str, list[dict[str, str]]] = {}
    with open(path, "rb") as handle:
        reader, header, toc = read_dump_header(handle)
        by_id = {entry["id"]: entry for entry in toc}
        columns = {}
        for entry in toc:
            if entry["desc"] == "TABLE DATA" and entry["namespace"] == "public" and entry["tag"] in wanted:
                names = re.search(r"\((.*)\)", entry["copy"] or "")
                columns[entry["id"]] = [name.strip() for name in names.group(1).split(",")] if names else []
        while True:
            block = handle.read(1)
            if not block or block[0] != 1:      # a block of data is a 1; the others hold large objects, which this dump has none of
                break
            entry = by_id.get(reader.int())
            if entry is None or entry["id"] not in columns:
                while True:
                    size = reader.int()
                    if size == 0:
                        break
                    handle.seek(size, 1)
                continue
            names = columns[entry["id"]]
            missing = [name for name in wanted[entry["tag"]] if name not in names]
            if missing:
                raise SystemExit(f"the table {entry['tag']} of the dump has no column {', '.join(missing)}")
            keep = [(name, names.index(name)) for name in wanted[entry["tag"]]]
            rows: list[dict[str, str]] = []
            raw = b""
            inflate = zlib.decompressobj() if header["compression"] else None
            chunks_done = ended = False
            while not chunks_done:
                size = reader.int()
                if size == 0:
                    chunks_done = True
                    chunk = inflate.flush() if inflate else b""
                else:
                    chunk = handle.read(size)
                    chunk = inflate.decompress(chunk) if inflate else chunk
                raw += chunk
                *lines, raw = raw.split(b"\n")
                for line in lines:
                    if ended:
                        if line:
                            raise SystemExit(f"the data of {entry['tag']} goes on after its end marker")
                    elif line == b"\\.":
                        ended = True        # the marker that ends the rows of a table, which a dump follows with empty lines
                    else:
                        values = line.decode("utf-8").split("\t")
                        if len(values) != len(names):
                            raise SystemExit(f"a row of {entry['tag']} has {len(values)} values and the table has {len(names)} columns")
                        rows.append({name: copy_value(values[place]) for name, place in keep})
            if not ended or raw:
                raise SystemExit(f"the data of {entry['tag']} does not end where the dump says it does")
            found[entry["tag"]] = rows
    missing_tables = sorted(set(wanted) - set(found))
    if missing_tables:
        raise SystemExit(f"the dump has no table {', '.join(missing_tables)}")
    return found, header


DUMP_TABLES = {
    "structures": ("id", "name", "inchikey"),
    "approval": ("struct_id", "type"),
    "struct2atc": ("struct_id", "atc_code"),
    "struct2parent": ("struct_id", "parent_id"),
    "parentmol": ("cd_id", "inchikey"),
    "identifier": ("identifier", "id_type", "struct_id"),
    "omop_relationship": ("struct_id", "concept_id", "relationship_name", "concept_name", "umls_cui", "snomed_conceptid"),
    "dbversion": ("version", "dtime"),
}
DRUGCENTRAL_IDENTIFIERS = {"ChEMBL_ID": "chembl", "PUBCHEM_CID": "pubchem", "CHEBI": "chebi"}


def parent_structures(tables: dict[str, list[dict[str, str]]], counts: dict[str, int]) -> dict[str, set[str]]:
    """For each structure, the structures of the catalogue that it is a form of (a salt, an ester, a hydrate), as the numbers of those structures.

    `struct2parent.parent_id` is the `cd_id` of a row of `parentmol`, the table of parent molecules, which the dump's own foreign key says (`struct2parent_2_parent`). It is not the number of a structure:
    the two numberings are unrelated, and reading one as the other gave a salt a parent that has nothing to do with it (the first reading of this script did, and `KNOWN_DEFECTS.md` says what it touched).
    A parent molecule is a structure of the catalogue when a structure has the same InChIKey, which is all the two tables share, so that is the only way a parent is found. A parent molecule that
    has no InChIKey, or whose InChIKey no structure has, leaves the salt with no parent in the catalogue, which is true: DrugCentral does not list that molecule as a drug.
    A parent molecule that `parentmol` does not hold means the dump breaks its own foreign key, and stops the run.
    """
    molecules = {row["cd_id"]: row for row in tables["parentmol"]}
    structure_of: dict[str, set[str]] = defaultdict(set)
    for row in tables["structures"]:
        if row["inchikey"]:
            structure_of[row["inchikey"]].add(row["id"])
    parents: dict[str, set[str]] = defaultdict(set)
    counts["links of a structure to the molecule it is a form of"] = counts["of them to a molecule that is a structure of the catalogue"] = 0
    for row in tables["struct2parent"]:
        if not row["parent_id"]:
            continue
        molecule = molecules.get(row["parent_id"])
        if molecule is None:
            raise SystemExit(f"struct2parent says that structure {row['struct_id']} is a form of the molecule {row['parent_id']}, which parentmol does not hold: the dump breaks its own foreign key, so nothing was written")
        counts["links of a structure to the molecule it is a form of"] += 1
        found = structure_of.get(molecule["inchikey"], set()) - {row["struct_id"]} if molecule["inchikey"] else set()
        if found:
            counts["of them to a molecule that is a structure of the catalogue"] += 1
            parents[row["struct_id"]] |= found
    return parents


def drugcentral_tables(tables: dict[str, list[dict[str, str]]]) -> tuple[list[list[str]], list[list[str]], dict[str, int]]:
    """The two tables of DrugCentral: what each drug is said to be indicated for, and what each drug is (its identifiers, its approvals, its classes and the structures it is a form of).
    Nothing is chosen here: a row that says contraindication, or of a drug that nobody approved, is kept, and the builder of the answer list is what decides, by rules that were frozen."""
    indications = sorted({(row["struct_id"], row["concept_id"], row["relationship_name"], row["concept_name"], row["umls_cui"].strip(), row["snomed_conceptid"].strip()) for row in tables["omop_relationship"]},
                         key=lambda row: (number_first(row[0]), number_first(row[1]), row[2:]))
    identifiers: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    counts: dict[str, int] = defaultdict(int)
    structures = {row["id"] for row in tables["structures"]}
    for row in tables["identifier"]:
        kind = DRUGCENTRAL_IDENTIFIERS.get(row["id_type"])
        value = row["identifier"].strip()
        if not kind or not value:
            continue
        if row["struct_id"] not in structures:
            counts["identifiers of a structure that the dump does not list"] += 1
            continue
        if kind == "chebi" and not value.startswith("CHEBI:"):
            value = "CHEBI:" + value
        identifiers[row["struct_id"]][kind].add(value)
        counts[f"identifiers of kind {kind}"] += 1
    approvals: dict[str, set[str]] = defaultdict(set)
    for row in tables["approval"]:
        if row["type"]:
            approvals[row["struct_id"]].add(row["type"])
    classes: dict[str, set[str]] = defaultdict(set)
    for row in tables["struct2atc"]:
        if row["atc_code"]:
            classes[row["struct_id"]].add(row["atc_code"])
    parents = parent_structures(tables, counts)
    for name in ("chembl", "pubchem", "chebi"):
        counts.setdefault(f"identifiers of kind {name}", 0)
    drugs = []
    for row in sorted(tables["structures"], key=lambda row: number_first(row["id"])):
        have = identifiers.get(row["id"], {})
        drugs.append([row["id"], row["name"], row["inchikey"], ";".join(sorted(parents.get(row["id"], ()), key=number_first)), ";".join(sorted(approvals.get(row["id"], ()))),
                      ";".join(sorted(classes.get(row["id"], ()))), ";".join(sorted(have.get("chembl", ()))), ";".join(sorted(have.get("pubchem", ()), key=number_first)),
                      ";".join(sorted(have.get("chebi", ()), key=lambda text: number_first(text.removeprefix("CHEBI:"))))])
    counts["structures"] = len(drugs)
    counts["rows that say what a drug is indicated for, is contraindicated in or is used for off the label"] = len(indications)
    counts["of them that say indication"] = sum(1 for row in indications if row[2] == "indication")
    return [list(row) for row in indications], drugs, dict(counts)


def medic_tables(nodes, edges) -> tuple[list[list[str]], list[list[str]], dict[str, int]]:
    """The two tables of MeDIC: the drugs, with the identifiers they carry, and every edge with its disease, its reliability and the flags put on it. Which edge is a treatment is the builder's rule."""
    names: dict[str, str] = {}
    drugs: list[list[str]] = []
    counts: dict[str, int] = defaultdict(int)
    for line in nodes:
        node = json.loads(line)
        categories = node.get("category") or []
        categories = [categories] if isinstance(categories, str) else categories
        names[node["id"]] = node.get("name") or ""
        if not {"biolink:Drug", "biolink:ChemicalEntity"} & set(categories):
            continue
        by_kind: dict[str, set[str]] = {"CHEMBL.COMPOUND": set(), "PUBCHEM.COMPOUND": set(), "CHEBI": set()}
        for reference in [node["id"], *(node.get("xref") or [])]:
            prefix, _, rest = reference.partition(":")
            if prefix in by_kind:
                # a cross-reference may hold several identifiers joined by commas (the other records of the same drug: a salt, an older record), and each of them is an identifier of the drug
                by_kind[prefix].update(item if prefix != "CHEBI" else f"CHEBI:{item}" for item in (part.strip() for part in rest.split(",")) if item)
        drugs.append([node["id"], node.get("name") or "", ";".join(sorted(by_kind["CHEMBL.COMPOUND"])), ";".join(sorted(by_kind["PUBCHEM.COMPOUND"], key=number_first)),
                      ";".join(sorted(by_kind["CHEBI"], key=lambda text: number_first(text.removeprefix("CHEBI:"))))])
        counts["drugs"] += 1
    rows = set()
    for line in edges:
        edge = json.loads(line)
        flags = edge.get("medic_assertion_flags") or []
        flags = [flags] if isinstance(flags, str) else flags
        rows.add((edge["subject"], edge["predicate"], edge["object"], names.get(edge["object"], ""), edge.get("medic_pair_reliability") or "", ";".join(sorted(flags))))
        counts["edges"] += 1
    counts["distinct rows of edges"] = len(rows)
    return sorted(([list(row) for row in rows])), sorted(drugs, key=lambda row: row[0]), dict(counts)


def hgnc_identifier(reference: str) -> str:
    """The identifier of a gene as HGNC writes it, from a reference that may or may not carry the prefix. A reference that is not a number after it stops the run."""
    number = (reference or "").strip().removeprefix("HGNC:")
    if not number.isdigit():
        raise SystemExit(f"a gene reference that is not an HGNC number: {reference!r}")
    return f"HGNC:{number}"


def mondo_identifier(reference: str) -> str:
    """A term of MONDO as MONDO writes it: seven digits after the prefix. Orphadata drops the leading zeros of about one reference in five (16001 for MONDO:0016001), so a number is padded,
    and a reference that is not a number of at most seven digits, the digits being 0 to 9 and no others that Python calls a digit, stops the run."""
    number = (reference or "").strip().removeprefix("MONDO:")
    if not re.fullmatch(r"[0-9]{1,7}", number):
        raise SystemExit(f"a reference to MONDO that is not a number of at most seven digits: {reference!r}")
    return f"MONDO:{number.zfill(7)}"


def gene_reference(target: str) -> str:
    """A gene that a term of MONDO names, as an HGNC identifier where HGNC is who identifies it (identifiers.org writes it as a link), and as the reference it was given where another does, such as NCBI Gene.
    A gene that HGNC does not identify cannot be told from a gene that a list names, and the builder of the answer list leaves out a disease that holds one."""
    reference = target.removeprefix("http://identifiers.org/").replace("/", ":", 1)
    kind, _, number = reference.partition(":")
    return hgnc_identifier(number) if kind.lower() == "hgnc" else reference


def orphanet_disorders(source):
    """Every disorder of a file of Orphadata, one at a time, and the date the file says it was made."""
    date = ""
    for event, element in ET.iterparse(source, events=("start", "end")):
        if event == "start":
            if not date and element.tag == "JDBOR":
                date = element.get("date", "")
            continue
        if element.tag == "Disorder":
            yield date, element
            element.clear()


def orphanet_genes_table(source) -> tuple[list[list[str]], dict[str, int], str]:
    """Which gene is said to be involved in which disorder, and how (the words Orphanet uses for it): every association is kept, and the builder reads the ones that say a germline mutation causes the disease."""
    rows, counts, date = set(), defaultdict(int), ""
    for date, disorder in orphanet_disorders(source):
        orpha = disorder.findtext("OrphaCode") or ""
        for association in disorder.findall("DisorderGeneAssociationList/DisorderGeneAssociation"):
            gene = association.find("Gene")
            references = [ref.findtext("Reference") for ref in gene.findall("ExternalReferenceList/ExternalReference") if ref.findtext("Source") == "HGNC"]
            identifiers = {hgnc_identifier(reference) for reference in references}
            counts["associations"] += 1
            if len(identifiers) > 1:
                raise SystemExit(f"Orphanet gives the gene {gene.findtext('Symbol')} of the disorder {orpha} more than one HGNC identifier ({', '.join(references)}), and which of them is the gene is not for this script to say")
            if not identifiers:
                counts["associations of a gene that has no HGNC identifier"] += 1
            rows.add((orpha, association.findtext("DisorderGeneAssociationType/Name") or "", next(iter(identifiers), ""), gene.findtext("Symbol") or ""))
    return sorted(rows, key=lambda row: (number_first(row[0]), row[1:])), dict(counts), date


# Orphadata gives about a thousand disorders the same term of MONDO twice, once in full and once without its leading zeros, so once they are written alike some of what was asked for is a repeat.
REPEATED = "exact references that repeat another one of the same disorder once written alike"


def orphanet_matches_table(source) -> tuple[list[list[str]], dict[str, int], str]:
    """Which disorder of Orphanet is the same as which term of MONDO or which concept of UMLS: only the references that Orphanet says are exact (its relation begins with E)."""
    rows, counts, date = set(), defaultdict(int), ""
    for date, disorder in orphanet_disorders(source):
        orpha = disorder.findtext("OrphaCode") or ""
        for reference in disorder.findall("ExternalReferenceList/ExternalReference"):
            kind = reference.findtext("Source")
            if kind not in ("MONDO", "UMLS"):
                continue
            counts[f"references to {kind}"] += 1
            if (reference.findtext("DisorderMappingRelation/Name") or "").split(" ")[0] != "E":
                continue
            value = reference.findtext("Reference") or ""
            row = (orpha, kind, mondo_identifier(value) if kind == "MONDO" else value.strip().removeprefix("UMLS:"))
            if row in rows:
                counts[REPEATED] += 1
            rows.add(row)
            counts[f"exact references to {kind}"] += 1
    return sorted(rows, key=lambda row: (number_first(row[0]), row[1:])), dict(counts), date


def orphanet_metabolic_table(source) -> tuple[list[list[str]], dict[str, int], str]:
    """The disorders of the classification of rare inborn errors of metabolism, at every depth of it."""
    codes, date = set(), ""
    for date, disorder in orphanet_disorders(source):
        if disorder.findtext("OrphaCode"):
            codes.add(disorder.findtext("OrphaCode"))
    return [[code] for code in sorted(codes, key=number_first)], {"disorders": len(codes)}, date


# What MONDO writes in the braces after a cross-reference when the term and the reference are the same concept: equivalent, or equivalent to a concept that has since been made obsolete.
# The others it writes are that the term is broader or narrower than the reference, or related to it, and a cross-reference that says nothing of how it relates is not taken to be the same.
SAME_CONCEPT = ("MONDO:equivalentTo", "MONDO:equivalentObsolete")


def is_the_same_concept(line: str) -> bool:
    """Whether the braces at the end of a cross-reference of MONDO (`UMLS:C0000001 {source="MONDO:equivalentTo", source="MEDGEN"}`) say that it is the same concept as the term.
    In the format of the ontology the modifiers are the last thing on a line, and a description in quotes before them is not read, whatever it holds."""
    modifiers = re.search(r"\{([^{}]*)\}\s*$", line)
    return modifiers is not None and any(relation in SAME_CONCEPT for relation in re.findall(r'source="([^"]*)"', modifiers.group(1)))


def mondo_terms_table(lines) -> tuple[list[list[str]], dict[str, int], str]:
    """The terms of MONDO that are not obsolete, with the identifiers they cite (UMLS, SNOMED CT, Orphanet), the genes they say a germline mutation in causes them, and whether they are an inborn error of metabolism
    (the term of that name or any term below it)."""
    terms: dict[str, dict] = {}
    current: dict | None = None
    data_version = ""
    for raw in lines:
        line = raw.rstrip("\n")
        if line.startswith("["):
            current = {"id": "", "obsolete": False, "is_a": [], "xref": [], "genes": []} if line == "[Term]" else None
            continue
        if current is None:
            if line.startswith("data-version:"):
                data_version = line.partition(": ")[2].strip()
            continue
        if not line:
            if current["id"]:
                terms[current["id"]] = current
            current = None
            continue
        key, _, value = line.partition(": ")
        if key == "id":
            current["id"] = value
        elif key == "is_obsolete" and value == "true":
            current["obsolete"] = True
        elif key == "is_a":
            current["is_a"].append(value.split(" ")[0])
        elif key == "xref":
            current["xref"].append((value.split(" ")[0], is_the_same_concept(value)))
        elif key == "relationship":
            relation, _, target = value.partition(" ")
            if relation == "has_material_basis_in_germline_mutation_in":
                current["genes"].append(gene_reference(target.split(" ")[0]))
    if current is not None and current["id"]:
        terms[current["id"]] = current
    live = {name: term for name, term in terms.items() if name.startswith("MONDO:") and not term["obsolete"]}
    below: dict[str, set[str]] = defaultdict(set)
    for name, term in live.items():
        for parent in term["is_a"]:
            below[parent].add(name)
    if METABOLIC_ROOT not in live:
        raise SystemExit(f"MONDO has no term {METABOLIC_ROOT} (inborn error of metabolism) that is not obsolete, so the terms below it cannot be found and nothing was written")
    metabolic, stack = set(), [METABOLIC_ROOT]
    while stack:
        name = stack.pop()
        if name not in metabolic:
            metabolic.add(name)
            stack.extend(below.get(name, ()))
    kinds = {"UMLS:": "umls", "SCTID:": "sctid", "Orphanet:": "orphanet"}
    rows, counts = set(), defaultdict(int)
    for name, term in live.items():
        for reference, same in term["xref"]:
            for prefix, kind in kinds.items():
                if reference.startswith(prefix):
                    if same:
                        rows.add((name, kind, reference[len(prefix):]))
                    else:
                        counts["cross-references that MONDO does not say are the same concept"] += 1
        for gene in term["genes"]:
            rows.add((name, "germline_gene", gene))
        if name in metabolic:
            rows.add((name, "metabolic", "1"))
    counts["genes that MONDO names by an identifier that is not HGNC's"] = sum(1 for row in rows if row[1] == "germline_gene" and not row[2].startswith("HGNC:"))
    counts["terms"] = len([name for name in terms if name.startswith("MONDO:")])
    counts["terms that are not obsolete"] = len(live)
    counts["terms that are an inborn error of metabolism"] = len(metabolic)
    for kind in (*kinds.values(), "germline_gene", "metabolic"):
        counts[f"rows of kind {kind}"] = sum(1 for row in rows if row[1] == kind)
    return sorted(([list(row) for row in rows]), key=lambda row: (number_first(row[0].removeprefix("MONDO:")), row[1:])), dict(counts), data_version


def hgnc_table(lines) -> tuple[list[list[str]], dict[str, int]]:
    """The genes that HGNC approves, with the symbols each has had and the other names it goes by, so that a gene that was renamed is still the gene."""
    reader = csv.DictReader(lines, delimiter="\t")
    rows, counts = [], defaultdict(int)
    for row in reader:
        counts["entries"] += 1
        if row["status"] != "Approved":
            continue
        previous, alias = [[name for name in row[column].split("|") if name] for column in ("prev_symbol", "alias_symbol")]
        for name in (row["symbol"], *previous, *alias):
            if ";" in name:
                raise SystemExit(f"the symbol {name!r} holds the character that separates the symbols of a gene in this table")
        rows.append([row["hgnc_id"], row["symbol"], ";".join(previous), ";".join(alias)])
    counts["approved genes"] = len(rows)
    return sorted(rows, key=lambda row: number_first(row[0].removeprefix("HGNC:"))), dict(counts)


# What each table is for, where it came from and under what licence. The text of a licence is the source's own and is not restated here.
CC_BY = "CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/)"
BLOCK_E_ABOUT = {
    "drugcentral_indications.csv.gz": (
        "what DrugCentral says each drug is indicated for, contraindicated in or used for off the label, by the disease and its UMLS and SNOMED CT identifiers, so that the builder of the answer list made after the freeze "
        "can read which diseases a drug is approved for", "DrugCentral, University of New Mexico",
        "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/legalcode), which DrugCentral gives for its data; what is made from it is shared under the same licence"),
    "drugcentral_drugs.csv.gz": (
        "what each structure of DrugCentral is: its InChIKey, the structures it is a form of, the authorities that approved it, its ATC classes and its ChEMBL, PubChem and ChEBI identifiers, "
        "so that a drug is an entry of a catalogue only by an identifier that the two share", "DrugCentral, University of New Mexico",
        "CC BY-SA 4.0 (https://creativecommons.org/licenses/by-sa/4.0/legalcode), which DrugCentral gives for its data; what is made from it is shared under the same licence"),
    "medic_edges.csv.gz": (
        "every distinct combination of drug, relation, disease, reliability of the pair and flag that MeDIC read from the labels of the FDA, the EMA, the PMDA and the CDSCO, so that the builder of the answer list "
        "made after the freeze can read which diseases a drug is approved for", "MeDIC, release 2.0.0, as the Monarch Initiative mirrors it",
        f"{CC_BY} for the release, with attribution for the EMA, the PMDA, the CDSCO, Every Cure and Mondo; the data was edited; the notice MeDIC asks to be shipped is kept beside the tables"),
    "medic_drugs.csv.gz": (
        "the drugs of MeDIC with the ChEMBL, PubChem and ChEBI identifiers they carry, so that a drug is an entry of a catalogue only by an identifier that the two share", "MeDIC, release 2.0.0, as the Monarch Initiative mirrors it",
        f"{CC_BY} for the release, with attribution for the EMA, the PMDA, the CDSCO, Every Cure and Mondo; the data was edited; the notice MeDIC asks to be shipped is kept beside the tables"),
    "orphanet_genes.csv.gz": (
        "which gene Orphanet says is involved in which rare disorder, and in what way (the words Orphanet uses for it), by the HGNC identifier of the gene, so that a disease is joined to the genes that cause it",
        "Orphadata, Orphanet (INSERM)", f"{CC_BY}, as the files of Orphadata Science state"),
    "orphanet_matches.csv.gz": (
        "which disorder of Orphanet is exactly the same as which term of MONDO or which concept of UMLS, so that a disease that a source names by one of them is joined to the genes that cause it",
        "Orphadata, Orphanet (INSERM)", f"{CC_BY}, as the files of Orphadata Science state"),
    "orphanet_metabolic.csv.gz": (
        "the disorders of the classification of rare inborn errors of metabolism of Orphanet, so that the answer list can say which of its diseases are one", "Orphadata, Orphanet (INSERM)", f"{CC_BY}, as the files of Orphadata Science state"),
    "mondo_terms.csv.gz": (
        "the terms of MONDO that are not obsolete, with the UMLS, SNOMED CT and Orphanet identifiers each cites, the gene each says a germline mutation in causes it, and whether it is an inborn error of metabolism, "
        "so that a disease is joined to the genes that cause it", "MONDO Disease Ontology, Monarch Initiative", CC_BY),
    "hgnc.csv.gz": (
        "the genes that HGNC approves, with the symbols each has had and the other names it goes by, so that a gene that was renamed is still the gene when the genes that a list names are left out",
        "HGNC complete set", "as HGNC states at https://www.genenames.org/about/license/"),
}


@refuses_once_scored
def block_e(work: Path) -> int:
    import requests     # only a fetch needs it, so that `--check` runs with nothing installed

    today = datetime.date.today().isoformat()
    session = requests.Session()
    session.headers["User-Agent"] = CLIENT
    work.mkdir(parents=True, exist_ok=True)
    read = {name: download(session, url, work / name, expect=(size, sha)) for name, (url, size, sha) in BLOCK_E_FETCH.items()}

    def source(*names: str) -> list[dict]:
        return [{**read[name], "url": BLOCK_E_FETCH[name][0]} for name in names]

    dump, _header = dump_tables(work / DRUGCENTRAL_DUMP, DUMP_TABLES)
    if not dump["dbversion"]:
        raise SystemExit("the dump of DrugCentral says nothing about the version of its database, so nothing was written")
    version = max(dump["dbversion"], key=lambda row: int(row["version"]))
    indications, drugs, from_drugcentral = drugcentral_tables(dump)
    print(f"DrugCentral: {len(dump['structures']):,} structures, {len(indications):,} rows of what a drug is indicated for or not", flush=True)
    with open(work / MEDIC_NODES, encoding="utf-8") as nodes, open(work / MEDIC_EDGES, encoding="utf-8") as edges:
        medic_edges, medic_drugs, from_medic = medic_tables(nodes, edges)
    print(f"MeDIC: {from_medic['edges']:,} edges, {len(medic_edges):,} distinct, and {len(medic_drugs):,} drugs", flush=True)
    genes, from_genes, made = orphanet_genes_table(work / ORPHA_GENES)
    matches, from_matches, made_too = orphanet_matches_table(work / ORPHA_ALIGNMENTS)
    metabolic, from_metabolic, made_three = orphanet_metabolic_table(work / ORPHA_METABOLIC)
    if not made[:10] == made_too[:10] == made_three[:10] or not made:
        raise SystemExit(f"the three files of Orphadata say they were made on {made!r}, {made_too!r} and {made_three!r}: they are not one release, so nothing was written")
    with open(work / MONDO_FILE, encoding="utf-8") as handle:
        terms, from_mondo, data_version = mondo_terms_table(handle)
    if data_version != MONDO_DATA_VERSION:
        raise SystemExit(f"{MONDO_FILE} says it is {data_version or 'nothing'} and the address gives {MONDO_DATA_VERSION}: it is not the file that address gives, so nothing was written")
    with open(work / HGNC_FILE, encoding="utf-8", newline="") as handle:
        hgnc, from_hgnc = hgnc_table(handle)
    print(f"Orphanet: {len(genes):,} associations of a gene with a disorder, {len(matches):,} exact matches, {len(metabolic):,} disorders of inborn errors of metabolism; "
          f"MONDO: {len(terms):,} rows of {from_mondo['terms that are not obsolete']:,} terms; HGNC: {len(hgnc):,} genes", flush=True)

    release = {
        "drugcentral": f"DrugCentral 2027, database dump of 2026-09-25 (database version {version['version']}, made {version['dtime'][:10]})",
        "medic": "MeDIC 2.0.0 (made 2026-11-01)", "orphanet": f"Orphadata, products 1, 6 and 3_150, made {made[:10]}", "mondo": f"MONDO, {MONDO_DATA_VERSION}", "hgnc": "HGNC complete set, monthly archive of 2026-12-01",
    }
    files = {
        "drugcentral_indications.csv.gz": (indications, BLOCK_E_FETCH[DRUGCENTRAL_DUMP][0], len(dump["omop_relationship"]), release["drugcentral"], source(DRUGCENTRAL_DUMP), from_drugcentral),
        "drugcentral_drugs.csv.gz": (drugs, BLOCK_E_FETCH[DRUGCENTRAL_DUMP][0], len(dump["structures"]), release["drugcentral"], source(DRUGCENTRAL_DUMP), from_drugcentral),
        "medic_edges.csv.gz": (medic_edges, BLOCK_E_FETCH[MEDIC_EDGES][0], from_medic["edges"], release["medic"], source(MEDIC_NODES, MEDIC_EDGES, MEDIC_NOTICE), from_medic),
        "medic_drugs.csv.gz": (medic_drugs, BLOCK_E_FETCH[MEDIC_NODES][0], from_medic["drugs"], release["medic"], source(MEDIC_NODES, MEDIC_NOTICE), from_medic),
        "orphanet_genes.csv.gz": (genes, BLOCK_E_FETCH[ORPHA_GENES][0], from_genes["associations"], release["orphanet"], source(ORPHA_GENES), from_genes),
        "orphanet_matches.csv.gz": (matches, BLOCK_E_FETCH[ORPHA_ALIGNMENTS][0], from_matches["references to MONDO"] + from_matches["references to UMLS"], release["orphanet"], source(ORPHA_ALIGNMENTS), from_matches),
        "orphanet_metabolic.csv.gz": (metabolic, BLOCK_E_FETCH[ORPHA_METABOLIC][0], from_metabolic["disorders"], release["orphanet"], source(ORPHA_METABOLIC), from_metabolic),
        "mondo_terms.csv.gz": (terms, BLOCK_E_FETCH[MONDO_FILE][0], from_mondo["terms that are not obsolete"], release["mondo"], source(MONDO_FILE), from_mondo),
        "hgnc.csv.gz": (hgnc, BLOCK_E_FETCH[HGNC_FILE][0], from_hgnc["entries"], release["hgnc"], source(HGNC_FILE), from_hgnc),
    }
    assert list(files) == list(THE_TABLES) == list(BLOCK_E_ABOUT)
    written = []
    for name, (rows, url, asked, edition, read_from, checks) in files.items():
        data = table(THE_TABLES[name], rows)
        found = len({row[0] for row in rows}) if name == "mondo_terms.csv.gz" else len(rows)     # a term of MONDO has a row for each thing it cites, and it is the terms that were asked for and that answered
        if len(data) > LARGEST_FILE:
            raise SystemExit(f"{name} is {len(data):,} bytes, which is more than a file kept in the repository may be ({LARGEST_FILE:,}); it would have to be written in parts")
        role, upstream, licence = BLOCK_E_ABOUT[name]
        written.append((f"{BLOCK_E_DIR}/{name}", data, record_of(f"{BLOCK_E_DIR}/{name}", data, role, url, today, asked, found, source=upstream, release=edition, read=read_from, checks=checks, licence=licence)))
    notice = (work / MEDIC_NOTICE).read_bytes()
    notice_path = f"{BLOCK_E_DIR}/{MEDIC_NOTICE}"
    written.append((notice_path, notice, record_of(
        notice_path, notice, "the notice that MeDIC asks to be shipped with its data: whose data it holds, what was done to it, and under what terms, which this package keeps beside the tables made from it",
        BLOCK_E_FETCH[MEDIC_NOTICE][0], today, 1, 1, source="MeDIC, release 2.0.0, as the Monarch Initiative mirrors it", release=release["medic"], read=source(MEDIC_NOTICE), licence=CC_BY)))
    for path, data, _record in written:
        target = INPUTS / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
        print(f"wrote inputs/{path}: {len(data):,} bytes")
    names = {path for path, _data, _record in written}
    others = [entry for entry in read_records() if entry["path"] not in names]
    RECORDS.write_text(json.dumps(sorted(others + [record for _path, _data, record in written], key=lambda entry: entry["path"]), indent=2, sort_keys=True, ensure_ascii=True) + "\n", encoding="utf-8")
    print(f"recorded in scripts/{RECORDS.name}; now run: python3 -I scripts/vendor_v8_inputs.py")
    return 0


THE_FILES["block_e"] = BLOCK_E_FILES


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# phenotype: the clinical features of the diseases of each gene, from the Human Phenotype Ontology
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def read_ontology(lines: Iterable[str]) -> tuple[dict[str, str], dict[str, tuple[str, ...]], frozenset[str], str]:
    """The terms of an ontology file in the OBO format: the name of each, the terms it is a kind of (`is_a`), the terms that are obsolete, and the release the header says the file is (nothing where it does not say).

    Only the stanzas of terms are read. A line of `is_a` can carry a modifier in braces and a comment after the exclamation mark, neither of which is read: the first word of the line is the parent.
    A term whose identifier is not one of the ontology's stops the run, because a line that is read as something else would be left out without a word.
    """
    names: dict[str, str] = {}
    parents: dict[str, list[str]] = {}
    obsolete: set[str] = set()
    version, state, term = "", "header", ""
    for raw in lines:
        line = raw.rstrip("\n")
        if line.startswith("["):
            state, term = ("term" if line == "[Term]" else "other"), ""
            continue
        key, _, value = line.partition(": ")
        if state == "header":
            if key == "data-version":
                version = value.strip()
        elif state == "term":
            if key == "id":
                term = value.strip()
                if not HPO_TERM.fullmatch(term):
                    raise SystemExit(f"{HPO_ONTOLOGY}: a term has the identifier {term!r}, which is not one of the ontology's (HP: and seven digits), so nothing was read")
                names.setdefault(term, "")
                parents.setdefault(term, [])
            elif term and key == "name":
                names[term] = value.strip()
            elif term and key == "is_a":
                parent = (value.split() or [""])[0]
                if not HPO_TERM.fullmatch(parent):
                    raise SystemExit(f"{HPO_ONTOLOGY}: the term {term} is a kind of {parent!r}, which is not one of the ontology's, so nothing was read")
                parents[term].append(parent)
            elif term and key == "is_obsolete" and value.strip() == "true":
                obsolete.add(term)
    return names, {term: tuple(found) for term, found in parents.items()}, frozenset(obsolete), version


def ancestors_of(parents: dict[str, tuple[str, ...]]):
    """A function that gives, for a term, every term above it, whatever the number of steps. The terms are met in any order, so what has been worked out is kept."""
    kept: dict[str, frozenset[str]] = {}

    def above(term: str) -> frozenset[str]:
        if term not in kept:
            kept[term] = frozenset()        # a loop in the ontology would end here and not run for ever
            found: set[str] = set()
            for parent in parents.get(term, ()):
                found.add(parent)
                found |= above(parent)
            kept[term] = frozenset(found)
        return kept[term]
    return above


def phenotype_tables(names: dict[str, str], parents: dict[str, tuple[str, ...]], obsolete: frozenset[str], annotations: Iterable[str], symbols: frozenset[str]) -> tuple[list[list[str]], list[list[str]], dict[str, int]]:
    """The two tables of the HPO, as rows, and what was counted on the way.

    **The branch** is every term below the root of the phenotypic abnormalities, the root itself not included, and no obsolete term. A term is in it if the root is among the terms above it.
    **The pairs** are the rows of the annotations that name a term of the branch and a gene of this package, once each, however many diseases of the gene give the pair.
    **A term** is in the second table if some gene is annotated to it or to a term below it, with the parents it has in the branch (the root is not one), the number of such genes, and its weight.
    A line that does not have the columns of the file, a file whose first line is not the header it was read with, and an annotation to a term the ontology does not hold each stop the run.
    """
    above = ancestors_of(parents)
    in_the_branch = {term for term in names if term != PHENOTYPIC_ABNORMALITY and term not in obsolete and PHENOTYPIC_ABNORMALITY in above(term)}
    lines = iter(annotations)
    header = next(lines, "").rstrip("\n").split("\t")
    if header != HPO_ANNOTATION_HEADER:
        raise SystemExit(f"{HPO_ANNOTATIONS}: the columns are {header}, and the columns this script reads are {HPO_ANNOTATION_HEADER}, so nothing was read")
    counted = dict.fromkeys(HPO_COUNTED, 0)
    named: set[str] = set()
    pairs: set[tuple[str, str]] = set()
    for raw in lines:
        if not raw.strip():
            continue
        row = raw.rstrip("\n").split("\t")
        if len(row) != len(HPO_ANNOTATION_HEADER):
            raise SystemExit(f"{HPO_ANNOTATIONS}: a line has {len(row)} columns and the file has {len(HPO_ANNOTATION_HEADER)}, so nothing was read")
        gene, term = row[1], row[2]
        if term not in names:
            raise SystemExit(f"{HPO_ANNOTATIONS}: an annotation names {term}, which the ontology does not hold, so these are not the files of one release and nothing was read")
        counted["annotation rows read"] += 1
        named.add(gene)
        if term in obsolete:
            counted["of them to an obsolete term"] += 1
        elif term not in in_the_branch:
            counted["of them to a term outside the branch of phenotypic abnormalities"] += 1
        elif gene not in symbols:
            counted["of them for a gene that is not in this package"] += 1
        else:
            counted["of them used"] += 1
            pairs.add((gene, term))
    terms_of: dict[str, set[str]] = {}
    for gene, term in pairs:
        terms_of.setdefault(gene, set()).update({term} | (above(term) & in_the_branch))
    population = len(terms_of)
    genes_with: dict[str, int] = {}
    for terms in terms_of.values():
        for term in terms:
            genes_with[term] = genes_with.get(term, 0) + 1
    term_rows = [[term, names[term], ";".join(sorted(parent for parent in parents[term] if parent in in_the_branch)), str(count), str(round(WEIGHT_UNIT * math.log(population / count)))]
                 for term, count in sorted(genes_with.items())]
    counted["pairs of a gene and a term"] = len(pairs)
    counted["genes with a feature in the table"] = population
    counted["genes the file names that are not in this package"] = len(named - symbols)
    counted["terms of the branch"] = len(in_the_branch)
    counted["terms of the branch that no gene is annotated to"] = len(in_the_branch) - len(genes_with)
    return [list(pair) for pair in sorted(pairs)], term_rows, counted


@refuses_once_scored
def phenotype(work: Path) -> int:
    import requests     # only a fetch needs it, so that `--check` runs with nothing installed

    today = datetime.date.today().isoformat()
    session = requests.Session()
    session.headers["User-Agent"] = CLIENT
    work.mkdir(parents=True, exist_ok=True)
    read = [download(session, url, work / name, expect=(size, sha)) for name, (url, size, sha) in HPO_SOURCES.items()]
    with open(work / HPO_ONTOLOGY, encoding="utf-8") as handle:
        names, parents, obsolete, version = read_ontology(handle)
    if version != HPO_DATA_VERSION:
        raise SystemExit(f"{work / HPO_ONTOLOGY} says it is {version or 'nothing'}, and {HPO_SOURCES[HPO_ONTOLOGY][0]} is {HPO_DATA_VERSION}: it is not the file that address gives, so nothing was read; remove it and run again")
    with open(work / HPO_ANNOTATIONS, encoding="utf-8") as handle:
        pairs, terms, counted = phenotype_tables(names, parents, obsolete, handle, universe_symbols())
    print(f"read {counted['annotation rows read']:,} annotations; {counted['of them used']:,} are of a term of the branch of phenotypic abnormalities and a gene of this package, "
          f"which make {counted['pairs of a gene and a term']:,} pairs of {counted['genes with a feature in the table']:,} genes and {len(terms):,} terms", flush=True)
    print("what was counted: " + "; ".join(f"{name}: {counted[name]:,}" for name in HPO_COUNTED), flush=True)
    written = {
        HPO_GENE_TERMS_FILE: (table(HPO_GENE_TERMS_HEADER, pairs), "which clinical features (terms of the Human Phenotype Ontology) are recorded for the diseases of each gene, once each, so that the phenotype-neighbours method can say how alike two genes are",
                              counted["annotation rows read"], len(pairs)),
        HPO_TERMS_FILE: (table(HPO_TERMS_HEADER, terms), "the clinical features of the Human Phenotype Ontology that some gene is annotated to, with the features each is a kind of, how many genes show it and its weight, so that two genes are alike "
                         "to the degree that they share the features that few genes have", counted["terms of the branch"], len(terms)),
    }
    records = []
    for path, (data, role, asked, found) in written.items():
        target = INPUTS / path
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
        records.append(record_of(path, data, role, HPO_SOURCES[HPO_ANNOTATIONS][0], today, asked, found, source=HPO_SOURCE_NAME, release=HPO_RELEASE, read=read,
                                 checks={name: counted[name] for name in HPO_COUNTED}, licence=HPO_LICENCE))
        print(f"wrote inputs/{path}: {len(data):,} bytes")
    others = [entry for entry in read_records() if entry["path"] not in written]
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
    for path, why in KEPT_AS_SCORED.items():
        if path in THE_FILES[what]:
            print(f"note: inputs/{path} was {why}")
    print(f"the fetched {THE_NAMES[what]} are the files recorded" if not problems else f"run: python3 -I scripts/fetch_v8_inputs.py {what}{'' if what == 'structures' else ' --work FOLDER'}")
    return 1 if problems else 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=sorted(THE_FILES))
    ap.add_argument("--check", action="store_true", help="write nothing; say whether the files are the ones recorded")
    ap.add_argument("--work", type=Path, help="rescue, matrix, block_e and phenotype: the folder the large files of the source are kept in, outside the repository")
    args = ap.parse_args(argv)
    if args.check:
        return check(args.what)
    if args.what in ("rescue", "matrix", "block_e", "phenotype"):
        if args.work is None:
            ap.error(f"{args.what} needs --work, a folder outside the repository for the large files")
        return {"rescue": rescue, "matrix": matrix, "block_e": block_e, "phenotype": phenotype}[args.what](args.work)
    return structures()


if __name__ == "__main__":
    sys.exit(main())
