"""The script that fetched the structure keys, the genetic rescue table and the MATRIX tables, and the records that say what it asked for.

Nothing is fetched here: no test reaches a network. The script is given a made-up session that answers as PubChem does (a CSV of what it knows, an empty answer for what it does not, a refusal when it is busy)
or as the Alliance does (two large files, the second after a refusal), and what it asks for is compared with what the inputs of this package hold now, so that a catalogue or a model that has changed
since the keys were fetched shows up here and not as a gap in the look-alikes. The rules that turn the Alliance's genetic interactions into a table of which human gene rescues which are tested on a few made-up
lines of its two files, each rule on the line that tests it.
The MATRIX step is tested the same way: its places, the reading of its shards, the claims of Monarch and the routes from a drug to a catalogue entry on rows that are made up, the fetch of a large file (asked for
again from where it stopped, and not read unless it is the file the address is known to give), and one whole run on made-up files whose tables were worked out by hand; then the pins, the records and the tables held here.
The phenotype step is tested the same way: the reading of an ontology and of its annotations on a few made-up terms and genes, each rule on the line that tests it, one whole run on made-up files whose tables were worked out by hand,
and then the pins, the records and the tables held here, which are recounted by a second reading that shares no code with the script.
The tables of the answer list built after the freeze have a file of tests of their own, which reads a dump of PostgreSQL that it writes itself.
The script lives beside the packages and not in this one, so these checks are skipped where it is not (a copy of this package on its own).
"""
from __future__ import annotations

import collections
import csv
import gzip
import importlib.util
import io
import json
import math
import os
import random
import re
import shutil
import sys
import types
from pathlib import Path

import pytest

from rp8 import paths

ARCHIVES = paths.PACKAGE.parent
REQUIRED = os.environ.get("CDG_REQUIRE_ARCHIVES") == "1"
THE_SCRIPT = ARCHIVES / "scripts" / "fetch_v8_inputs.py"
pytestmark = pytest.mark.skipif(
    not REQUIRED and not THE_SCRIPT.is_file(),
    reason="the script that fetches the inputs lives beside the packages and is not here; set CDG_REQUIRE_ARCHIVES=1 in the whole repository to require this check",
)


@pytest.fixture
def script():
    """The script, loaded as a module so that a test can point it at folders of its own and at a session that is made up."""
    spec = importlib.util.spec_from_file_location("fetch_v8_inputs", THE_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class Reply:
    def __init__(self, status: int, text: str = ""):
        self.status_code, self.text = status, text


class Session:
    """Answers in the order it was given, and remembers what it was asked."""

    def __init__(self, *replies: Reply):
        self.replies, self.asked = list(replies), []

    def get(self, url, timeout=None):
        self.asked.append(("get", url, None))
        return self.replies.pop(0)

    def post(self, url, data=None, timeout=None):
        self.asked.append(("post", url, data))
        return self.replies.pop(0)


def csv_of(header: list[str], rows: list[list[str]]) -> str:
    out = io.StringIO()
    writer = csv.writer(out, quoting=csv.QUOTE_NONNUMERIC)
    writer.writerow(header)
    writer.writerows(rows)
    return out.getvalue()


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What it writes and how it asks
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_table_is_written_with_the_same_bytes_every_time_and_with_no_time_or_name_in_it(script):
    one = script.table(["a", "b"], [["1", "x"], ["2", "y"]])
    assert one == script.table(["a", "b"], [["1", "x"], ["2", "y"]])
    assert one[4:8] == b"\0\0\0\0", "the time in the header of a gzip file is zero"
    assert gzip.decompress(one).decode("utf-8") == "a,b\n1,x\n2,y\n"


def test_a_list_is_asked_in_pieces_in_order(script):
    pieces = list(script.batches([str(n) for n in range(250)], 100))
    assert [len(p) for p in pieces] == [100, 100, 50] and pieces[0][0] == "0" and pieces[2][-1] == "249"


def test_a_compound_the_service_does_not_know_is_an_empty_answer_and_a_busy_service_is_asked_again(script, monkeypatch):
    monkeypatch.setattr(script.time, "sleep", lambda _seconds: None)
    assert script.ask(Session(Reply(404)), "https://x/y") == ""
    session = Session(Reply(503), Reply(503), Reply(200, "answer"))
    assert script.ask(session, "https://x/y") == "answer" and len(session.asked) == 3
    assert script.ask(Session(Reply(200, "a")), "https://x/y", data={"k": "v"}) == "a"


def test_a_service_that_stays_busy_stops_the_run_and_says_what_it_said(script, monkeypatch):
    monkeypatch.setattr(script.time, "sleep", lambda _seconds: None)
    with pytest.raises(SystemExit) as stopped:
        script.ask(Session(*[Reply(500, "busy")] * 6), "https://x/y")
    assert "500" in str(stopped.value) and "busy" in str(stopped.value)


def test_what_is_answered_is_kept_in_order_and_what_is_not_is_left_out(script, monkeypatch):
    monkeypatch.setattr(script.time, "sleep", lambda _seconds: None)
    header = ["CID", "Fingerprint2D", "InChIKey"]
    session = Session(Reply(200, csv_of(header, [["22", "fp-b", "BBBB"], ["11", "fp-a", "AAAA"]])))
    assert script.fetch_catalogue(session, ["AAAA", "BBBB", "CCCC"]) == [["AAAA", "11", "fp-a"], ["BBBB", "22", "fp-b"]], "CCCC was not known and is not in the answer"
    assert session.asked[0][2] == {"inchikey": "AAAA,BBBB,CCCC"}, "the keys go in the body, which has no limit on its length"
    session = Session(Reply(200, csv_of(["CID", "Fingerprint2D"], [["30", "fp-30"], ["4", "fp-4"], ["999", ""]])))
    assert script.fetch_metabolites(session, ["4", "30", "999"]) == [["4", "fp-4"], ["30", "fp-30"], ["999", ""]], "numeric order, and an empty record is kept as the empty record it is"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What it asked for, and the records
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_it_asked_for_exactly_what_the_inputs_now_hold(script):
    """If the catalogue or the model changes, the keys have to be fetched again. This is where that shows."""
    records = {entry["path"]: entry for entry in script.read_records()}
    assert len(script.inchikeys_of_the_catalogue()) == records[script.CATALOGUE_FILE]["origin"]["asked_for"]
    cids = script.compounds_of_the_model()
    assert len(cids) == records[script.METABOLITE_FILE]["origin"]["asked_for"] and cids == sorted(cids, key=int) and len(set(cids)) == len(cids)


def test_the_records_say_what_was_fetched_from_where_and_how_much_came_back(script):
    pubchem = ("https://pubchem.ncbi.nlm.nih.gov/", "PubChem, 2D structure keys")
    alliance = ("https://download.alliancegenome.org/", "Alliance of Genome Resources, genetic interactions and orthology")
    monarch = ("https://data.monarchinitiative.org/", "Monarch Initiative knowledge graph, causal gene-disease associations")
    everycure = ("https://huggingface.co/datasets/everycure/", "Every Cure MATRIX scores, drug list and disease list")
    drugcentral = ("https://unmtid-dbs.net/download/DrugCentral/", "DrugCentral, University of New Mexico")
    medic = ("https://data.monarchinitiative.org/medic/", "MeDIC, release 2.0.0, as the Monarch Initiative mirrors it")
    orphadata = ("https://www.orphadata.com/data/xml/", "Orphadata, Orphanet (INSERM)")
    mondo = ("https://github.com/monarch-initiative/mondo/releases/", "MONDO Disease Ontology, Monarch Initiative")
    hgnc = ("https://storage.googleapis.com/public-download-files/hgnc/", "HGNC complete set")
    hpo = ("https://github.com/obophenotype/human-phenotype-ontology/releases/", "Human Phenotype Ontology, genes to phenotype annotations and the ontology")
    in_the_folder_of_the_tables_of_the_answer_list = {f"{script.BLOCK_E_DIR}/{name}": where for name, where in {
        "drugcentral_indications.csv.gz": drugcentral, "drugcentral_drugs.csv.gz": drugcentral, "medic_edges.csv.gz": medic, "medic_drugs.csv.gz": medic, "MEDIC_NOTICE.md": medic,
        "orphanet_genes.csv.gz": orphadata, "orphanet_matches.csv.gz": orphadata, "orphanet_metabolic.csv.gz": orphadata, "mondo_terms.csv.gz": mondo, "hgnc.csv.gz": hgnc}.items()}
    from_where = {script.CATALOGUE_FILE: pubchem, script.METABOLITE_FILE: pubchem, script.RESCUE_FILE: alliance, script.MATRIX_GENE_DISEASE_FILE: monarch,
                  script.MATRIX_DRUG_FILE: everycure, script.MATRIX_SCORE_FILE: everycure, script.HPO_GENE_TERMS_FILE: hpo, script.HPO_TERMS_FILE: hpo, **in_the_folder_of_the_tables_of_the_answer_list}
    records = {entry["path"]: entry for entry in script.read_records()}
    assert sorted(records) == sorted(from_where), "every file the script writes is recorded, and nothing else is"
    for path, entry in records.items():
        origin = entry["origin"]
        assert entry["kind"] == "fetched" and origin["script"] == "scripts/fetch_v8_inputs.py"
        assert origin["url"].startswith(from_where[path][0]) and origin["retrieved"] and origin["release"]
        assert 0 < origin["answered"] <= origin["asked_for"]
        assert entry["upstream"]["source"] == from_where[path][1]


def test_the_record_of_a_derived_table_names_the_files_of_the_source_it_was_made_from_by_address_size_and_hash(script):
    """The two large files are not kept, so the hash is what lets anyone who fetches them again know that they are the files the table was made from."""
    record = next(entry for entry in script.read_records() if entry["path"] == script.RESCUE_FILE)
    read = record["origin"]["read"]
    assert [item["url"] for item in read] == [f"{script.ALLIANCE}/{script.GENETIC_PATH}", f"{script.ALLIANCE}/{script.ORTHOLOGY_PATH}"]
    assert all(item["bytes"] > 1_000_000 and len(item["sha256"]) == 64 for item in read)
    assert all(re.fullmatch(r"20\d\d-\d\d-\d\d \d\d:\d\d", item["generated"]) for item in read), "and when each file says it was made, which is what tells one file of a release from another"
    assert record["origin"]["release"] == script.ALLIANCE_RELEASE and "9.3.0" in script.ALLIANCE_RELEASE and "9.0.0" in script.ALLIANCE_RELEASE, "the record says the release the script now asks for"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The check
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.fixture
def folders_of_its_own(script, tmp_path, monkeypatch):
    """The fetched files, their records and the manifest of the inputs, copied where a test may change them, and the script pointed there."""
    inputs = tmp_path / "inputs"
    for name in (script.CATALOGUE_FILE, script.METABOLITE_FILE, script.RESCUE_FILE, *script.THE_FILES["matrix"], *script.THE_FILES["phenotype"]):
        (inputs / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(paths.INPUTS / name, inputs / name)
    shutil.copy(paths.INPUTS_MANIFEST, inputs / "INPUTS_MANIFEST.json")
    shutil.copy(script.RECORDS, tmp_path / "v8_fetched_inputs.json")
    monkeypatch.setattr(script, "INPUTS", inputs)
    monkeypatch.setattr(script, "RECORDS", tmp_path / "v8_fetched_inputs.json")
    monkeypatch.setattr(script, "MANIFEST", inputs / "INPUTS_MANIFEST.json")
    return inputs


@pytest.mark.parametrize("what, name", [("structures", "structure keys"), ("rescue", "genetic rescue table"), ("matrix", "MATRIX tables"), ("block_e", "tables of the answer list built after the freeze"),
                                        ("phenotype", "phenotype tables")])
def test_the_check_passes_on_the_files_this_package_holds(script, capsys, what, name):
    assert script.check(what) == 0
    assert f"the fetched {name} are the files recorded" in capsys.readouterr().out
    assert script.main([what, "--check"]) == 0, "and so does the command line"


@pytest.mark.parametrize("what, says", [
    ("a byte changed", "not the file that was fetched"),
    ("a file removed", "missing"),
    ("a record removed", "has no record"),
    ("the size recorded is not the size", "not the file that was fetched"),
    ("the manifest has another hash", "does not agree"),
    ("the manifest has another size", "does not agree"),
    ("the manifest does not list it", "does not agree"),
])
def test_the_check_says_when_the_files_the_records_and_the_manifest_do_not_agree(script, folders_of_its_own, capsys, what, says):
    path = folders_of_its_own / script.METABOLITE_FILE
    records = json.loads(script.RECORDS.read_text(encoding="utf-8"))
    manifest = json.loads(script.MANIFEST.read_text(encoding="utf-8"))
    mine = next(entry for entry in manifest["files"] if entry["path"] == script.METABOLITE_FILE)
    if what == "a byte changed":
        data = bytearray(path.read_bytes())
        data[-5] ^= 1
        path.write_bytes(bytes(data))
    elif what == "a file removed":
        path.unlink()
    elif what == "a record removed":
        records = [entry for entry in records if entry["path"] != script.METABOLITE_FILE]
    elif what == "the size recorded is not the size":
        next(entry for entry in records if entry["path"] == script.METABOLITE_FILE)["bytes"] += 1
    elif what == "the manifest has another hash":
        mine["sha256"] = "0" * 64
    elif what == "the manifest has another size":
        mine["bytes"] += 1
    else:
        manifest["files"] = [entry for entry in manifest["files"] if entry is not mine]
    script.RECORDS.write_text(json.dumps(records), encoding="utf-8")
    script.MANIFEST.write_text(json.dumps(manifest), encoding="utf-8")
    assert script.check("structures") == 1
    assert says in capsys.readouterr().out


def test_the_check_of_one_kind_of_file_does_not_look_at_the_other(script, folders_of_its_own, capsys):
    """A byte changed in the rescue table is not a problem of the structure keys, and the message says which table to fetch again."""
    path = folders_of_its_own / script.RESCUE_FILE
    data = bytearray(path.read_bytes())
    data[-5] ^= 1
    path.write_bytes(bytes(data))
    assert script.check("structures") == 0
    capsys.readouterr()
    assert script.check("rescue") == 1
    out = capsys.readouterr().out
    assert "not the file that was fetched" in out and "fetch_v8_inputs.py rescue" in out


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The genetic rescue table: the rules, on lines of the two files of the Alliance that are made up
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

HUMAN, YEAST, FLY, WORM, FISH = "NCBITaxon:9606", "NCBITaxon:559292", "NCBITaxon:7227", "NCBITaxon:6239", "NCBITaxon:7955"
THE_UNIVERSE = frozenset({"PMM2", "PMM1", "MPI", "PGM1", "SRD5A3", "DPAGT1", "GALE"})
ORTHOLOGY_HEADER = "Gene1ID\tGene1Symbol\tGene1SpeciesTaxonID\tGene1SpeciesName\tGene2ID\tGene2Symbol\tGene2SpeciesTaxonID\tGene2SpeciesName\tAlgorithms\tAlgorithmsMatch\tOutOfAlgorithms\tIsBestScore\tIsBestRevScore\n"


def call(human_symbol, other_id, other_symbol, taxon, matched=9, of=9, flip=False) -> str:
    """One line of the orthology file: a human gene and a gene of another species, how many methods made the call and how many could, in either order of the two genes."""
    human, other = ["HGNC:1", human_symbol, HUMAN, "Homo sapiens"], [other_id, other_symbol, taxon, "another species"]
    first, second = (other, human) if flip else (human, other)
    return "\t".join(first + second + ["InParanoid|OMA", str(matched), str(of), "Yes", "Yes"]) + "\n"


ORTHOLOGY = ORTHOLOGY_HEADER + "".join([
    call("PMM2", "SGD:S1", "SEC53", YEAST), call("PMM1", "SGD:S1", "SEC53", YEAST, matched=8),
    call("GALE", "SGD:S2", "GAL10", YEAST, matched=2),                                        # two of nine: a call that is mostly a paralog
    call("MPI", "SGD:S3", "PSA1", YEAST, flip=True),                                          # the file also lists a pair with the other species first
    call("PGM1", "FB:FBgn0001", "Pgm", FLY, matched=5, of=10), call("MPI", "FB:FBgn0002", "Mpi", FLY, matched=4, of=10),
    call("SRD5A3", "WB:WBGene0001", "srd-3", WORM, matched=4, of=10),
    call("DPAGT1", "ZFIN:ZDB1", "dpagt1", FISH, matched=1, of=1),                             # a species that one method alone covers: all of the methods that could
    call("DPAGT1", "SGD:S9", "WEAK1", YEAST, matched=1, of=9),
    call("PMM2", "SGD:S5", "SEC53B", YEAST),                                                  # a second yeast gene that stands for one human gene alone
    call("PMM2", "SGD:S6", "FAM1", YEAST), call("MPI", "SGD:S6", "FAM1", YEAST),              # a yeast gene that stands for two human genes, one of which SEC53 stands for as well
    call("NOTINTHEPACKAGE", "SGD:S4", "OUTSIDE1", YEAST),
])


def biogrid_gene(number, *names):
    """The identifier and the alternative identifiers BioGRID gives a gene: its number, then its standard name and its systematic name among the entries that look like numbers' neighbours."""
    return f"entrez gene/locuslink:{number}", f"biogrid:{number}|" + "|".join(f"entrez gene/locuslink:{name}" for name in names) + "|uniprot/swiss-prot:P00000"


SUPPRESSED, SUPPRESSOR = 'psi-mi:"MI:0582"(suppressed gene)', 'psi-mi:"MI:0581"(suppressor gene)'


def interaction(a, b, term="MI:2375", source="biogrid", publication="pubmed:100", taxon="taxid:559292", taxon_b=None, alias_a="-", alias_b="-", roles=("-", "-")) -> str:
    """One line of the genetic interactions file: (identifier, alternative identifiers) of each interactor, the term, the database, the publication and the species, and the roles
    the Alliance gives the two interactors in its columns 18 and 19 (`-` where it gives none)."""
    database = {"biogrid": 'psi-mi:"MI:0463"(biogrid)', "flybase": 'psi-mi:"MI:0478"(flybase)', "wormbase": 'psi-mi:"MI:0487"(wormbase)'}.get(source, f'psi-mi:"MI:0471"({source})')
    fields = [a[0], b[0], a[1], b[1], alias_a, alias_b, 'psi-mi:"MI:0254"(genetic interference)', "Author (2000)", publication, taxon, taxon_b or taxon,
              f'psi-mi:"{term}"(a kind)', database, "interaction:1", "-", "-", "-", "-", roles[0], roles[1]]
    return "\t".join(fields) + "\n"


SEC53, PSA1 = biogrid_gene(1, "SEC53", "YPL083W"), biogrid_gene(2, "PSA1", "YDL055C")
FAM1 = biogrid_gene(6, "FAM1", "YFAM1W")
OUTSIDE = biogrid_gene(3, "OUTSIDE1", "YXX001W")
PGM_FLY, MPI_FLY = ("flybase:FBgn0001", "flybase:CG1|entrez gene/locuslink:42037"), ("flybase:FBgn0002", "-")
FLY_TAXON = "taxid:7227(Drosophila melanogaster)"


def read_rescue(script, interactions: str):
    """The pairs and the counts the rules give for lines of the genetic interactions file, with the orthology file above."""
    orthologs = script.read_orthologs(ORTHOLOGY.splitlines(keepends=True))
    return script.rescue_pairs(interactions.splitlines(keepends=True), orthologs, THE_UNIVERSE)


def of_reading(counts: dict) -> dict:
    """The three counts that say what was read, for the tests that are not about the labels."""
    return {name: counts[name] for name in ("rows read", "between two species", "rows that stand for human genes")}


def test_an_ortholog_call_is_kept_when_enough_methods_made_it_and_the_file_is_read_in_either_order(script):
    by_id, by_symbol = script.read_orthologs(ORTHOLOGY.splitlines(keepends=True))
    assert by_symbol[(YEAST, "SEC53")] == {"PMM2", "PMM1"}, "one gene of yeast, two human genes"
    assert (YEAST, "GAL10") not in by_symbol, "two methods of nine"
    assert by_symbol[(YEAST, "PSA1")] == {"MPI"}, "read where the file lists the yeast gene first"
    assert by_id["FB:FBgn0001"] == {"PGM1"} and by_id["FB:FBgn0002"] == {"MPI"} and by_id["WB:WBGene0001"] == {"SRD5A3"}
    assert by_symbol[(FISH, "dpagt1")] == {"DPAGT1"}, "where one method alone covers a species, that method is all of those that could"
    assert (YEAST, "WEAK1") not in by_symbol, "one method of nine"
    assert not any(key[0] == HUMAN for key in by_symbol), "only genes of other species are looked up"


def test_the_least_number_of_methods_is_three_or_all_of_them_where_fewer_could(script):
    for matched, of, kept in [(3, 9, True), (2, 9, False), (3, 10, True), (2, 2, True), (1, 2, False), (1, 1, True), (0, 1, False)]:
        text = ORTHOLOGY_HEADER + call("PMM2", "SGD:S1", "X1", YEAST, matched=matched, of=of)
        assert ((YEAST, "X1") in script.read_orthologs(text.splitlines(keepends=True))[1]) is kept, (matched, of)
    assert script.LEAST_METHODS == 3


def test_a_line_that_is_not_a_call_is_not_read_as_one(script):
    lines = ["# a comment\n", ORTHOLOGY_HEADER, "\n", "too\tfew\tfields\n", call("PMM2", "SGD:S1", "X1", YEAST, matched=0, of=9).replace("\t0\t9\t", "\tmany\t9\t")]
    assert script.read_orthologs(lines) == ({}, {})


def test_the_names_of_a_biogrid_gene_are_the_standard_name_and_the_systematic_name_and_never_a_number_or_a_legacy_identifier(script):
    alt = ("biogrid:31724|entrez gene/locuslink:CDC24|entrez gene/locuslink:YAL041W|entrez gene/locuslink:851190|entrez gene/locuslink:S000000019|entrez gene/locuslink:L000000262|"
           "uniprot/swiss-prot:P11433")
    assert script.names_of(alt) == ["CDC24", "YAL041W"]
    assert script.names_of("-") == [] and script.names_of("flybase:CG10325|entrez gene/locuslink:42037") == []
    assert script.public_name_of("wormbase:dpy-21(public_name)|wormbase:Y59A8B.1(sequence_name)") == "dpy-21"
    assert script.public_name_of("flybase:abd-A(gene name)") == "abd-A"
    assert script.public_name_of("-") == ""


def test_a_human_gene_stands_for_itself_and_a_gene_of_another_species_for_the_human_genes_it_is_an_ortholog_of(script):
    orthologs = script.read_orthologs(ORTHOLOGY.splitlines(keepends=True))
    pmm2, stranger, unknown = biogrid_gene(5373, "PMM2"), biogrid_gene(9, "NOTAGENE"), biogrid_gene(7, "NOONEHASTHISNAME")
    assert script.human_genes_of("9606", pmm2[0], pmm2[1], "-", orthologs, THE_UNIVERSE) == (frozenset({"PMM2"}), "PMM2")
    assert script.human_genes_of("9606", stranger[0], stranger[1], "-", orthologs, THE_UNIVERSE)[0] == frozenset(), "a human gene this package does not know stands for nothing"
    assert script.human_genes_of("559292", SEC53[0], SEC53[1], "-", orthologs, THE_UNIVERSE) == (frozenset({"PMM2", "PMM1"}), "SEC53"), "a yeast gene by its name"
    assert script.human_genes_of("7227", *PGM_FLY, "flybase:Pgm(gene name)", orthologs, THE_UNIVERSE) == (frozenset({"PGM1"}), "Pgm"), "a fly gene by its identifier, called by its public name"
    assert script.human_genes_of("6239", "wormbase:WBGene0001", "-", "wormbase:srd-3(public_name)|wormbase:T1.1(sequence_name)", orthologs, THE_UNIVERSE) == (frozenset({"SRD5A3"}), "srd-3")
    assert script.human_genes_of("7227", "flybase:FBgn0001", "-", "-", orthologs, frozenset({"MPI"}))[0] == frozenset(), "an ortholog that is not a gene of this package is left out"
    assert script.human_genes_of("7227", "flybase:FBgn7777", "-", "-", orthologs, THE_UNIVERSE) == (frozenset(), "FBgn7777"), "a gene with no ortholog is called by its identifier"
    assert script.human_genes_of("7227", "flybase:FBgn7777", "-", "flybase:Pgm(gene name)", orthologs, THE_UNIVERSE) == (frozenset(), "Pgm"), \
        "FlyBase and WormBase genes are found by their identifier, which is exact, and not by a name, which a fly gene shares with others"
    assert script.human_genes_of("559292", unknown[0], unknown[1], "-", orthologs, THE_UNIVERSE)[0] == frozenset(), "a yeast gene no ortholog is called by"


def test_a_publication_is_its_pubmed_number_where_there_is_one_and_the_reference_of_the_database_where_there_is_not(script):
    assert script.publication_of("pubmed:3428573") == ("3428573", "3428573")
    assert script.publication_of("flybase:FBrf0221459|pubmed:23633511") == ("23633511", "23633511"), "FlyBase gives its own reference and the PubMed number, and the number is the one used"
    assert script.publication_of("flybase:FBrf0063908") == ("flybase:FBrf0063908", "")
    assert script.publication_of("-") == ("", "") and script.publication_of("") == ("", "")
    assert script.publication_of("pubmed:not-a-number|flybase:FBrf1") == ("pubmed:not-a-number", ""), "a number that is not one is not a PubMed number"


def test_the_first_interactor_is_the_gene_that_is_rescued_and_the_second_the_one_that_rescues(script):
    forward, counts = read_rescue(script, interaction(SEC53, PSA1))
    assert {(r[0], r[1]) for r in forward} == {("PMM2", "MPI"), ("PMM1", "MPI")}, "SEC53 is rescued by PSA1"
    backward, _ = read_rescue(script, interaction(PSA1, SEC53))
    assert {(r[0], r[1]) for r in backward} == {("MPI", "PMM2"), ("MPI", "PMM1")}
    assert of_reading(counts) == {"rows read": 1, "between two species": 0, "rows that stand for human genes": 1}


def test_the_alliances_labels_of_the_two_interactors_decide_which_gene_was_rescued_and_the_convention_is_followed_where_there_is_none(script):
    pairs = {("PMM2", "MPI"), ("PMM1", "MPI")}
    as_defined = interaction(SEC53, PSA1, roles=(SUPPRESSED, SUPPRESSOR))
    one_label = interaction(SEC53, PSA1, roles=("-", SUPPRESSOR)), interaction(SEC53, PSA1, roles=(SUPPRESSED, "-"))
    other_way = interaction(PSA1, SEC53, roles=(SUPPRESSOR, SUPPRESSED))
    for line in (as_defined, *one_label):
        rows, counts = read_rescue(script, line)
        assert {(r[0], r[1]) for r in rows} == pairs
        assert counts["rows the Alliance labels with the rescued gene first"] == 1 and counts["rows the Alliance labels the other way round"] == 0
    rows, counts = read_rescue(script, other_way)
    assert {(r[0], r[1]) for r in rows} == pairs, "labelled the other way round, the gene named second is the one that was rescued"
    assert (counts["rows the Alliance labels the other way round"], counts["rows the Alliance labels with the rescued gene first"], of_reading(counts)["rows read"]) == (1, 0, 1)
    rows, _ = read_rescue(script, interaction(PSA1, SEC53, roles=(SUPPRESSOR, "-")) + interaction(PSA1, SEC53, roles=("-", SUPPRESSED), publication="pubmed:7"))
    assert {(r[0], r[1]) for r in rows} == pairs and {p for r in rows for p in r[7].split(";")} == {"100", "7"}, "one label is enough, and both labelled rows are read the same way round"
    rows, counts = read_rescue(script, interaction(SEC53, PSA1))
    assert {(r[0], r[1]) for r in rows} == pairs and counts["rows with no label"] == 1, "no label: the first interactor is the bait, which is the gene that was rescued"
    flies, _ = read_rescue(script, interaction(MPI_FLY, PGM_FLY, taxon=FLY_TAXON, source="flybase", alias_a="flybase:Mpi(gene name)", alias_b="flybase:Pgm(gene name)", roles=(SUPPRESSOR, SUPPRESSED)))
    assert [(r[0], r[1], r[4], r[5]) for r in flies] == [("PGM1", "MPI", "Pgm", "Mpi")], "the other way round, the names that each gene is called by go with the genes"


def test_a_row_whose_two_labels_disagree_is_left_out_and_counted(script):
    for roles in ((SUPPRESSED, SUPPRESSED), (SUPPRESSOR, SUPPRESSOR)):
        rows, counts = read_rescue(script, interaction(SEC53, PSA1, roles=roles))
        assert rows == [] and counts["rows whose two labels disagree"] == 1 and of_reading(counts)["rows read"] == 1, roles
    assert set(counts) == set(script.COUNTED), "the counts of a run are all of them said, whether or not they are zero"
    assert script.THE_LABELS == script.COUNTED[3:] and len(script.THE_LABELS) == 4


def test_a_row_of_a_species_the_script_does_not_name_stops_the_run_and_a_row_between_two_species_does_not(script):
    pombe = "taxid:4896"
    with pytest.raises(SystemExit) as stopped:
        read_rescue(script, interaction(SEC53, PSA1, taxon=pombe))
    assert "4896" in str(stopped.value) and "ORGANISMS" in str(stopped.value)
    rows, counts = read_rescue(script, interaction(SEC53, PSA1, taxon=pombe, taxon_b="taxid:559292"))
    assert rows == [] and of_reading(counts)["between two species"] == 1, "a row between two species is not read, whatever they are"
    assert {"9606", "559292", "7227", "6239", "7955", "10090", "10116"} <= set(script.ORGANISMS) and "4896" not in script.ORGANISMS and "284812" not in script.ORGANISMS


def test_a_row_is_read_only_if_it_says_rescue_or_suppression_and_a_database_with_the_convention_wrote_it(script):
    lines = "".join([
        interaction(SEC53, PSA1, term="MI:2375"), interaction(SEC53, PSA1, term="MI:2376", publication="pubmed:200"), interaction(SEC53, PSA1, term="MI:2374", publication="pubmed:300"),
        interaction(SEC53, PSA1, term="MI:2379", publication="pubmed:400"), interaction(SEC53, PSA1, term="MI:1291", publication="pubmed:500"),
        interaction(SEC53, PSA1, term="MI:0794", publication="pubmed:600"),                       # synthetic lethality
        interaction(SEC53, PSA1, term="MI:2375", source="intact", publication="pubmed:700"),      # a database that does not follow the convention
    ])
    rows, counts = read_rescue(script, lines)
    assert {r[2] for r in rows} == {"synthetic rescue", "dosage rescue", "phenotypic suppression", "genetic suppression"}
    assert counts["rows read"] == 5 and not {"600", "700"} & {p for r in rows for p in r[7].split(";")}
    assert len(rows) == 2 * 4, "two rescued genes, and the two terms that say genetic suppression are one kind"


def test_a_row_between_two_species_is_counted_and_not_read(script):
    rows, counts = read_rescue(script, interaction(SEC53, PSA1, taxon="taxid:559292", taxon_b="taxid:7227"))
    assert rows == [] and of_reading(counts) == {"rows read": 1, "between two species": 1, "rows that stand for human genes": 0}


def test_a_gene_that_stands_for_several_human_genes_gives_a_pair_for_each_and_the_fan_out_says_how_many(script):
    rows, _ = read_rescue(script, interaction(SEC53, PSA1))
    assert [(r[0], r[1], r[4], r[5], r[9]) for r in rows] == [("PMM1", "MPI", "SEC53", "PSA1", "2"), ("PMM2", "MPI", "SEC53", "PSA1", "2")]
    flies, _ = read_rescue(script, interaction(PGM_FLY, MPI_FLY, taxon=FLY_TAXON, source="flybase", alias_a="flybase:Pgm(gene name)", alias_b="flybase:Mpi(gene name)"))
    assert [(r[0], r[1], r[3], r[4], r[5], r[9]) for r in flies] == [("PGM1", "MPI", "Drosophila melanogaster", "Pgm", "Mpi", "1")], "one gene on each side, one pair: the finding is about the gene"


def test_a_pair_that_two_findings_make_is_the_narrower_one_and_only_its_rows_and_publications_are_counted(script):
    """The same pair from a yeast gene that stands for two human genes (a finding that made two pairs) and from one that stands for one (a finding that made one): the finding about the gene is
    what the pair has, and the family finding is not borrowed to make it look better supported."""
    sec53b = biogrid_gene(5, "SEC53B", "YPL084W")
    family, alone = interaction(SEC53, PSA1, publication="pubmed:1"), interaction(sec53b, PSA1, publication="pubmed:2")
    for lines in (family + alone, alone + family):
        rows, _ = read_rescue(script, lines)
        pair = next(r for r in rows if (r[0], r[1]) == ("PMM2", "MPI"))
        other = next(r for r in rows if (r[0], r[1]) == ("PMM1", "MPI"))
        assert (pair[9], pair[6], pair[7], pair[8], pair[4]) == ("1", "1", "2", "1", "SEC53B"), "one gene alone on each side, and only its publication, its row and its name"
        assert (other[9], other[6], other[7], other[8], other[4]) == ("2", "1", "1", "1", "SEC53"), "PMM1 has only the family"


def test_rows_that_made_the_same_number_of_pairs_are_all_counted(script):
    sec53b = biogrid_gene(5, "SEC53B", "YPL084W")
    rows, _ = read_rescue(script, interaction(SEC53, PSA1, publication="pubmed:1") + interaction(SEC53, PSA1, publication="pubmed:3") + interaction(sec53b, PSA1, publication="pubmed:2")
                          + interaction(sec53b, PSA1, publication="pubmed:4"))
    pair = next(r for r in rows if (r[0], r[1]) == ("PMM2", "MPI"))
    assert (pair[9], pair[6], pair[7], pair[8]) == ("1", "2", "2;4", "2"), "the two rows that made one pair each"
    other = next(r for r in rows if (r[0], r[1]) == ("PMM1", "MPI"))
    assert (other[9], other[6], other[7], other[8]) == ("2", "2", "1;3", "2"), "and the two that made two"


def test_a_pair_that_several_rows_make_counts_each_publication_once_and_keeps_three_pubmed_numbers_in_order(script):
    lines = "".join(interaction(SEC53, PSA1, publication=f"pubmed:{n}") for n in (900, 20, 100, 20, 5))
    rows, counts = read_rescue(script, lines)
    pair = next(r for r in rows if r[0] == "PMM2")
    assert pair[6] == "4" and pair[7] == "5;20;100" and pair[8] == "5", "four publications, the three smallest PubMed numbers, five rows"
    assert counts["rows read"] == 5


def test_a_publication_with_no_pubmed_number_is_counted_by_the_reference_the_database_gives(script):
    rows, _ = read_rescue(script, interaction(PGM_FLY, MPI_FLY, taxon=FLY_TAXON, source="flybase", publication="flybase:FBrf1") + interaction(PGM_FLY, MPI_FLY, taxon=FLY_TAXON, source="flybase", publication="flybase:FBrf2|pubmed:7"))
    assert [(r[6], r[7]) for r in rows] == [("2", "7")]


def test_a_gene_is_not_paired_with_itself_and_a_gene_outside_the_package_makes_no_pair(script):
    rows, counts = read_rescue(script, interaction(SEC53, SEC53))
    assert {(r[0], r[1]) for r in rows} == {("PMM2", "PMM1"), ("PMM1", "PMM2")} and all(r[9] == "2" for r in rows), \
        "two human genes of one yeast gene rescue one another, not themselves, and the pairs of a gene with itself are not pairs that the finding made"
    rows, _ = read_rescue(script, interaction(SEC53, FAM1))
    assert {(r[0], r[1]) for r in rows} == {("PMM2", "MPI"), ("PMM1", "PMM2"), ("PMM1", "MPI")} and all(r[9] == "3" for r in rows), \
        "two genes with one human gene in common make four combinations, one of which is that gene with itself, so three pairs"
    rows, counts = read_rescue(script, interaction(SEC53, OUTSIDE) + interaction(OUTSIDE, PSA1))
    assert rows == [] and of_reading(counts) == {"rows read": 2, "between two species": 0, "rows that stand for human genes": 0}, "a yeast gene whose ortholog is not a gene of this package stands for nothing"


def test_the_table_is_in_order_and_the_same_every_time(script):
    lines = interaction(PSA1, SEC53) + interaction(SEC53, PSA1) + interaction(SEC53, PSA1, term="MI:2376")
    one, _ = read_rescue(script, lines)
    two, _ = read_rescue(script, "".join(reversed(lines.splitlines(keepends=True))))
    assert one == two == sorted(one) and len({(r[0], r[1], r[2], r[3]) for r in one}) == len(one)
    assert script.table(script.RESCUE_HEADER, one) == script.table(script.RESCUE_HEADER, two)


def test_the_table_that_was_fetched_has_the_columns_and_the_rules_the_script_gives_it(script):
    with gzip.open(paths.NETWORKS / "genetic_rescue.csv.gz", "rt", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert list(rows[0]) == script.RESCUE_HEADER and len(rows) > 50_000
    universe = script.universe_symbols()
    keys = [(r["rescued_gene"], r["suppressor_gene"], r["kind"], r["organism"]) for r in rows]
    assert keys == sorted(keys) and len(set(keys)) == len(keys), "one row for each, in order"
    assert all(r["rescued_gene"] in universe and r["suppressor_gene"] in universe and r["rescued_gene"] != r["suppressor_gene"] for r in rows)
    assert {r["kind"] for r in rows} == set(script.RESCUE_TERMS.values())
    assert all(int(r["publications"]) >= 1 and int(r["rows"]) >= 1 and int(r["fan_out"]) >= 1 for r in rows)
    assert all(len(r["pmids"].split(";")) <= 3 for r in rows)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The fetch of the two files
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

class Download:
    """What `session.get(url, stream=True)` gives: a status, the bytes in pieces, and the `with` of a response. `drops_after` is how many bytes arrive before the connection drops."""

    def __init__(self, status: int, data: bytes = b"", drops_after: int | None = None):
        self.status_code, self.data, self.drops_after = status, data, drops_after

    def __enter__(self):
        return self

    def __exit__(self, *_exc):
        return False

    def iter_content(self, size):
        data = self.data if self.drops_after is None else self.data[:self.drops_after]
        for start in range(0, len(data), size):
            yield data[start:start + size]
        if self.drops_after is not None:
            raise ConnectionError("the connection dropped before the file was whole")      # `requests` raises its own errors, which are all OSErrors


class Files:
    """A session that gives each address its answers in the order it was given (an answer that is an exception is raised, as a connection that cannot be made is),
    and remembers what it was asked and what it said it was."""

    def __init__(self, answers: dict[str, list]):
        self.answers, self.asked, self.headers, self.ranges = answers, [], {}, []

    def get(self, url, stream=False, timeout=None, headers=None):
        """`ranges` keeps what each request asked of the range (`None` where it asked for the whole file), in the order the requests were made."""
        self.asked.append(url)
        self.ranges.append((headers or {}).get("Range"))
        answer = self.answers[url].pop(0)
        if isinstance(answer, Exception):
            raise answer
        return answer


@pytest.fixture
def a_run_with_files_that_are_made_up(script, folders_of_its_own, tmp_path, monkeypatch):
    """The script pointed at folders of its own, with a short list of genes and a session that gives the two files made up above (the first after a refusal)."""
    monkeypatch.setattr(script.time, "sleep", lambda _seconds: None)
    (folders_of_its_own / "library").mkdir(exist_ok=True)
    (folders_of_its_own / "library" / "gene_universe.csv").write_text("hgnc_symbol\n" + "\n".join(sorted(THE_UNIVERSE)) + "\n", encoding="utf-8")
    release_of = {"genetic": script.GENETIC_PATH.split("/")[0], "orthology": script.ORTHOLOGY_PATH.split("/")[0]}
    genetic = gzip.compress((f"# a comment\n# Alliance Database Version: {release_of['genetic']}\n# File generated (UTC): 2026-12-07 15:07\n" + interaction(SEC53, PSA1, roles=(SUPPRESSED, SUPPRESSOR))
                             + interaction(PGM_FLY, MPI_FLY, taxon=FLY_TAXON, source="flybase")).encode("utf-8"))
    orthology = gzip.compress((f"# a comment\n# Alliance Database Version: {release_of['orthology']}\n# Date file generated (UTC): 2026-04-05 03:33\n" + ORTHOLOGY).encode("utf-8"))
    urls = (f"{script.ALLIANCE}/{script.GENETIC_PATH}", f"{script.ALLIANCE}/{script.ORTHOLOGY_PATH}")
    session = Files({urls[0]: [Download(503), Download(200, genetic)], urls[1]: [Download(200, orthology)]})
    monkeypatch.setitem(sys.modules, "requests", types.SimpleNamespace(Session=lambda: session))
    return types.SimpleNamespace(session=session, urls=urls, genetic=genetic, orthology=orthology, work=tmp_path / "work")


def test_the_two_files_are_fetched_once_kept_in_the_work_folder_and_the_table_and_its_record_are_written(script, a_run_with_files_that_are_made_up, capsys):
    run = a_run_with_files_that_are_made_up
    assert script.rescue(run.work) == 0
    assert run.session.asked == [run.urls[0], run.urls[0], run.urls[1]], "the refused request was asked again, and nothing was asked for twice after it was answered"
    assert run.session.headers["User-Agent"] == script.CLIENT and "@" not in script.CLIENT
    assert sorted(path.name for path in run.work.iterdir()) == sorted([Path(script.GENETIC_PATH).name, Path(script.ORTHOLOGY_PATH).name]), "no half-fetched file is left behind"
    with gzip.open(script.INPUTS / script.RESCUE_FILE, "rt", encoding="utf-8", newline="") as handle:
        table = list(csv.reader(handle))
    assert table[0] == script.RESCUE_HEADER
    assert {(row[0], row[1], row[2], row[3]) for row in table[1:]} == {("PMM1", "MPI", "synthetic rescue", "Saccharomyces cerevisiae"), ("PMM2", "MPI", "synthetic rescue", "Saccharomyces cerevisiae"),
                                                                       ("PGM1", "MPI", "synthetic rescue", "Drosophila melanogaster")}
    record = next(entry for entry in script.read_records() if entry["path"] == script.RESCUE_FILE)
    data = (script.INPUTS / script.RESCUE_FILE).read_bytes()
    assert (record["bytes"], record["sha256"]) == (len(data), script.sha256_bytes(data)) and record["kind"] == "fetched"
    assert record["origin"]["read"] == [{"url": run.urls[0], "bytes": len(run.genetic), "sha256": script.sha256_bytes(run.genetic), "generated": "2026-12-07 15:07"},
                                         {"url": run.urls[1], "bytes": len(run.orthology), "sha256": script.sha256_bytes(run.orthology), "generated": "2026-04-05 03:33"}]
    assert (record["origin"]["asked_for"], record["origin"]["answered"]) == (2, 2), "rows read, and the rows of them that stand for human genes"
    assert record["origin"]["checks"] == {"rows the Alliance labels with the rescued gene first": 1, "rows the Alliance labels the other way round": 0, "rows whose two labels disagree": 0,
                                          "rows with no label": 1}, "what the Alliance's labels said of the rows, kept with the record"
    said = capsys.readouterr().out
    assert "3 pairs written" in said
    assert "rows the Alliance labels with the rescued gene first: 1; rows the Alliance labels the other way round: 0" in said and "rows with no label: 1" in said, "the labels are said in the output of the run as well"
    assert {entry["path"] for entry in script.read_records()} >= {script.CATALOGUE_FILE, script.METABOLITE_FILE}, "the records of the other files are kept"


def test_a_second_run_uses_the_files_it_already_has_and_writes_the_same_bytes(script, a_run_with_files_that_are_made_up):
    run = a_run_with_files_that_are_made_up
    script.rescue(run.work)
    first, asked = (script.INPUTS / script.RESCUE_FILE).read_bytes(), list(run.session.asked)
    script.rescue(run.work)
    assert run.session.asked == asked, "nothing is fetched again"
    assert (script.INPUTS / script.RESCUE_FILE).read_bytes() == first


def test_the_manifest_of_the_inputs_disagrees_after_a_run_until_it_is_vendored_again(script, a_run_with_files_that_are_made_up, capsys):
    """The order of work is written in the message: fetch, then vendor. A table that was written and not vendored is found by the check."""
    script.rescue(a_run_with_files_that_are_made_up.work)
    capsys.readouterr()
    assert script.check("rescue") == 1
    out = capsys.readouterr().out
    assert "does not agree" in out and "vendor_v8_inputs.py" in out


def test_a_source_that_stays_busy_stops_the_run_and_names_the_address(script, a_run_with_files_that_are_made_up):
    run = a_run_with_files_that_are_made_up
    run.session.answers[run.urls[0]] = [Download(503)] * 6
    before = (script.INPUTS / script.RESCUE_FILE).read_bytes()
    with pytest.raises(SystemExit) as stopped:
        script.rescue(run.work)
    assert run.urls[0] in str(stopped.value) and "503" in str(stopped.value) and len(run.session.asked) == 6, "it says where and what the last answer was"
    assert (script.INPUTS / script.RESCUE_FILE).read_bytes() == before, "the table was not touched"
    assert not list(run.work.glob("*")), "and nothing was kept of a file that did not come"


def test_a_connection_that_drops_or_a_file_that_stops_half_way_is_asked_again(script, a_run_with_files_that_are_made_up):
    run = a_run_with_files_that_are_made_up
    run.session.answers[run.urls[0]] = [ConnectionError("no route to the host"), Download(200, run.genetic, drops_after=7), Download(503), Download(200, run.genetic)]
    assert script.rescue(run.work) == 0
    assert run.session.asked == [run.urls[0]] * 4 + [run.urls[1]], "three attempts that failed in three ways, and the fourth that came"
    assert sorted(path.name for path in run.work.iterdir()) == sorted([Path(script.GENETIC_PATH).name, Path(script.ORTHOLOGY_PATH).name]), "no half-fetched file is left behind"
    assert (run.work / Path(script.GENETIC_PATH).name).read_bytes() == run.genetic, "the whole file, and not the part that came before the connection dropped"


def test_a_source_that_cannot_be_reached_stops_the_run_and_says_what_went_wrong(script, a_run_with_files_that_are_made_up):
    run = a_run_with_files_that_are_made_up
    run.session.answers[run.urls[0]] = [ConnectionError("no route")] * 5 + [Download(200, run.genetic, drops_after=3)]
    before = (script.INPUTS / script.RESCUE_FILE).read_bytes()
    with pytest.raises(SystemExit) as stopped:
        script.rescue(run.work)
    assert run.urls[0] in str(stopped.value) and "ConnectionError" in str(stopped.value) and len(run.session.asked) == 6, "it says where and what went wrong"
    assert not list(run.work.glob("*")), "the part of a file that came is not kept"
    assert (script.INPUTS / script.RESCUE_FILE).read_bytes() == before, "the table was not touched"


@pytest.mark.parametrize("header, says", [("# Alliance Database Version: 9.2.0\n", "release 9.2.0"), ("# a comment with no release in it\n", "release nothing")])
def test_a_file_that_is_not_the_release_the_address_gives_is_refused_before_anything_is_read(script, a_run_with_files_that_are_made_up, header, says):
    """A work folder that holds the file of another release (an earlier run, a file copied by hand) would give a table that the record calls the release it is not."""
    run = a_run_with_files_that_are_made_up
    run.work.mkdir()
    (run.work / Path(script.GENETIC_PATH).name).write_bytes(gzip.compress((header + interaction(SEC53, PSA1)).encode("utf-8")))
    before = (script.INPUTS / script.RESCUE_FILE).read_bytes()
    with pytest.raises(SystemExit) as stopped:
        script.rescue(run.work)
    message = str(stopped.value)
    assert says in message and f"release {script.GENETIC_PATH.split('/')[0]}" in message and run.urls[0] in message
    assert run.session.asked == [], "the file that was there was used as it was, and so was found out without a request"
    assert (script.INPUTS / script.RESCUE_FILE).read_bytes() == before, "the table was not touched"


def test_the_release_and_the_day_a_file_declares_are_read_from_its_comments_and_from_nothing_else(script, tmp_path):
    def written(text: str) -> Path:
        path = tmp_path / "file.tsv.gz"
        path.write_bytes(gzip.compress(text.encode("utf-8")))
        return path
    assert script.declared_by(written("#\n# Alliance Database Version: 9.3.0\n# File generated (UTC): 2026-12-07 15:07\n# more\nbody\n")) == {"release": "9.3.0", "generated": "2026-12-07 15:07"}
    assert script.declared_by(written("#Alliance Database Version:   10.0.1  \n# Date file generated (UTC): 2026-04-05 03:33\n")) == {"release": "10.0.1", "generated": "2026-04-05 03:33"}, \
        "the orthology file words the day another way"
    assert script.declared_by(written("# no release\nAlliance Database Version: 9.3.0\n")) == {}, "a line of the body is not a comment of the header"
    assert script.declared_by(written("# Alliance Database Version: 9.3.0\nbody\n# File generated (UTC): 2026-12-07 15:07\n")) == {"release": "9.3.0"}, "and the header ends where the body begins"
    assert script.declared_by(written("")) == {}


def test_the_record_of_the_rescue_table_keeps_what_the_alliances_labels_said_and_the_script_quotes_it(script):
    record = next(entry for entry in script.read_records() if entry["path"] == script.RESCUE_FILE)
    checks, origin = record["origin"]["checks"], record["origin"]
    assert set(checks) == set(script.THE_LABELS)
    assert checks["rows the Alliance labels the other way round"] == 0 and checks["rows whose two labels disagree"] == 0, "in this release, in every row that is labelled, the suppressed gene is first"
    assert sum(checks.values()) == origin["asked_for"], "every row that was read is in one of the four"
    labelled = checks["rows the Alliance labels with the rescued gene first"]
    assert 0.5 < labelled / origin["asked_for"] < 1
    doc = " ".join(script.__doc__.split())
    assert f"{origin['asked_for']:,} rows" in doc and f"{labelled:,} do" in doc, "the figures the script quotes are the ones of the record"


def test_the_provenance_of_the_method_names_the_number_of_methods_the_table_asks_of_an_ortholog_call(script):
    from rp8.engines import rescue as engine
    assert script.LEAST_METHODS == 3 and "at least three methods made it" in engine.LEARNED_ON


def test_a_rescue_run_needs_a_work_folder_outside_the_repository(script):
    with pytest.raises(SystemExit) as stopped:
        script.main(["rescue"])
    assert stopped.value.code == 2


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# MATRIX: the places, the reading of the scores, the claims of Monarch, the drugs and the fetch, on files that are made up
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def write_parquet(path: Path, columns: dict) -> Path:
    """A parquet file with the columns given (a name and a pyarrow array for each)."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    path.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.table(columns), path)
    return path


def score_columns(rows) -> dict:
    """The columns of a shard of the table of scores that the script reads, and one it does not, for rows of (disease, drug, score, known positive, known negative)."""
    import pyarrow as pa

    disease, drug, score, positive, negative = zip(*rows)
    return {"target": pa.array(disease, type=pa.string()), "source_ec_id": pa.array(drug, type=pa.string()), "transformed_treat_score": pa.array(score, type=pa.float64()),
            "untransformed_treat_score": pa.array([0.0] * len(rows), type=pa.float64()), "is_known_positive": pa.array(positive, type=pa.bool_()), "is_known_negative": pa.array(negative, type=pa.bool_())}


def test_a_row_is_placed_among_the_rows_of_its_group_by_its_score_and_a_tie_goes_to_the_smaller_code(script):
    import numpy as np

    group, other, score = np.array([0, 0, 0, 1, 1, 2]), np.array([5, 3, 4, 1, 2, 9]), np.array([0.5, 0.9, 0.9, 0.1, 0.2, 0.7])
    place, size, shared = script.ranked(group, other, score, 4)
    assert place.tolist() == [3, 1, 2, 2, 1, 1], "the best score is first, and of the two rows that share 0.9 the one with the smaller code (3, and not 4) is first"
    assert size.tolist() == [3, 2, 1, 0], "a group with no row has the size 0"
    assert shared == 2, "the two rows of the first group that share a score, each of which shares it with another row"
    assert script.ranked(np.array([0, 0, 0, 0]), np.array([1, 2, 3, 4]), np.array([0.5, 0.5, 0.5, 0.1]), 1)[2] == 3, "three rows that share one score are three rows, and not two pairs"
    assert script.ranked(np.array([0, 1]), np.array([1, 1]), np.array([0.5, 0.5]), 2)[2] == 0, "the same score in two groups is not a tie"


def test_the_places_are_what_a_slow_count_gives_and_do_not_depend_on_the_order_the_rows_come_in(script):
    import numpy as np

    rng = np.random.default_rng(8)
    n, groups = 400, 12
    group, other, score = rng.integers(0, groups, n), rng.permutation(n), rng.integers(0, 6, n) / 5.0      # six scores for 400 rows, so a tie is everywhere
    place, size, shared = script.ranked(group, other, score, groups)
    slow = 0
    for g in range(groups):
        mine = sorted((i for i in range(n) if group[i] == g), key=lambda i: (-score[i], other[i]))
        assert [int(place[i]) for i in mine] == list(range(1, len(mine) + 1)) and int(size[g]) == len(mine)
        slow += sum(1 for i in mine if sum(score[j] == score[i] for j in mine) > 1)
    assert shared == slow > 0
    shuffled = rng.permutation(n)
    again, again_size, again_shared = script.ranked(group[shuffled], other[shuffled], score[shuffled], groups)
    assert again.tolist() == place[shuffled].tolist() and again_size.tolist() == size.tolist() and again_shared == shared


def test_a_row_of_the_scores_is_kept_only_with_a_drug_of_the_list_a_disease_and_a_score_and_each_kind_of_row_left_out_is_counted_on_its_own(script, tmp_path):
    nodes, drugs = ["D:1", "D:2"], ["X:1", "X:2"]
    rows = [
        ("D:2", "X:1", 0.5, False, False), ("D:1", "X:2", 0.7, None, None),     # kept, and a flag that is null is not a flag
        ("D:1", None, 0.9, False, False),                                        # a drug that is not one of Every Cure's
        ("D:3", "X:1", 0.4, False, False),                                       # a disease the list marks as deleted or does not know
        ("D:1", "X:3", 0.3, False, False),                                       # a drug the list marks as deleted or does not know
        (None, "X:1", 0.2, False, False),                                        # no disease
        ("D:1", "X:1", None, False, False),                                      # no score
        ("D:2", "X:2", 0.6, True, False), ("D:2", "X:2", 0.1, None, True),       # a known positive and a known negative (the other flag null): counted, and kept
    ]
    files = [write_parquet(tmp_path / "a.parquet", score_columns(rows[:4])), write_parquet(tmp_path / "b.parquet", score_columns(rows[4:]))]
    node, drug, score, counted = script.read_scores(files, nodes, drugs)
    assert [(nodes[n], drugs[d], float(s)) for n, d, s in zip(node, drug, score)] == [("D:2", "X:1", 0.5), ("D:1", "X:2", 0.7), ("D:2", "X:2", 0.6), ("D:2", "X:2", 0.1)], "in the order of the files"
    assert counted == {"rows read": 9, "rows with no Every Cure drug": 1, "rows of a drug or a disease that the lists mark as deleted or do not know": 3, "rows with no score": 1,
                       "rows of an Every Cure drug marked as a known positive or a known negative": 2}
    assert list(counted) == list(script.SCORES_COUNTED[:5]), "named and ordered as the record says them"


MONARCH_HEADER = ["id", "subject", "subject_label", "predicate", "object", "object_label", "negated", "primary_knowledge_source"]


def monarch_text(rows) -> str:
    """A made-up file of the claims of Monarch, for rows of (gene, predicate, disease, negated, source)."""
    lines = ["\t".join(MONARCH_HEADER)]
    for n, (gene, predicate, disease, negated, source) in enumerate(rows):
        lines.append("\t".join([f"id:{n}", f"HGNC:{n}", gene, predicate, disease, "a disease", negated, source]))
    return "\n".join(lines) + "\n"


SCORED = {"MONDO:1": ("disease one", 40), "MONDO:2": ("disease two", 7)}


def test_a_gene_causes_a_disease_only_where_monarch_says_causes_and_does_not_say_it_is_negated(script):
    rows, counts = script.causal_pairs(io.StringIO(monarch_text([
        ("PMM2", "biolink:causes", "MONDO:1", "", "infores:omim"), ("MPI", "biolink:causes", "MONDO:1", "False", "infores:omim"), ("GALE", "biolink:causes", "MONDO:1", "0", "infores:omim"),
        ("PGM1", "biolink:causes", "MONDO:1", "True", "infores:omim"), ("SRD5A3", "biolink:causes", "MONDO:1", " true ", "infores:omim"), ("DPAGT1", "biolink:causes", "MONDO:1", "1", "infores:omim"),
        ("PMM1", "biolink:contributes_to", "MONDO:1", "", "infores:omim"), ("PMM1", "biolink:associated_with_increased_likelihood_of", "MONDO:1", "", "infores:omim"),
    ])), THE_UNIVERSE, SCORED)
    assert [row[:2] for row in rows] == [["GALE", "MONDO:1"], ["MPI", "MONDO:1"], ["PMM2", "MONDO:1"]], "causes, and not negated: an empty field, False and 0; not True, true or 1; and not a risk"
    assert counts["rows read"] == 8 and counts["rows that say a gene causes a disease"] == 3


def test_a_pair_has_the_sources_that_say_so_once_each_in_order_without_the_prefix_and_a_row_is_a_gene_a_disease_its_name_and_the_length_of_its_list(script):
    rows, _ = script.causal_pairs(io.StringIO(monarch_text([
        ("PMM2", "biolink:causes", "MONDO:1", "", "infores:orphanet"), ("PMM2", "biolink:causes", "MONDO:1", "", "infores:omim"), ("PMM2", "biolink:causes", "MONDO:1", "", "infores:omim"),
        ("PMM2", "biolink:causes", "MONDO:2", "", "clingen"),
    ])), THE_UNIVERSE, SCORED)
    assert rows == [["PMM2", "MONDO:1", "disease one", "omim;orphanet", "40"], ["PMM2", "MONDO:2", "disease two", "clingen", "7"]]


def test_a_gene_outside_the_package_a_disease_with_no_list_and_a_row_of_another_claim_are_counted_and_not_read_and_the_order_is_that_of_the_gene_and_the_disease(script):
    claims = [("PMM2", "biolink:causes", "MONDO:2", "", "infores:omim"), ("PMM2", "biolink:causes", "MONDO:1", "", "infores:omim"), ("MPI", "biolink:causes", "MONDO:2", "", "infores:omim"),
              ("OUTSIDE1", "biolink:causes", "MONDO:1", "", "infores:omim"), ("OUTSIDE1", "biolink:causes", "MONDO:2", "", "infores:omim"), ("OUTSIDE2", "biolink:causes", "MONDO:2", "", "infores:omim"),
              ("PGM1", "biolink:causes", "MONDO:77", "", "infores:omim"), ("PGM1", "biolink:causes", "MONDO:78", "", "infores:omim"), ("GALE", "biolink:causes", "MONDO:77", "", "infores:omim"),
              ("PMM1", "biolink:has_phenotype", "MONDO:1", "", "infores:omim")]
    rows, counts = script.causal_pairs(io.StringIO(monarch_text(claims)), THE_UNIVERSE, SCORED)
    assert [row[:2] for row in rows] == [["MPI", "MONDO:2"], ["PMM2", "MONDO:1"], ["PMM2", "MONDO:2"]]
    assert counts == {"rows read": 10, "rows that say a gene causes a disease": 9, "of them for a gene of this package": 6, "genes of the file that are not in this package": 2,
                      "pairs of a gene and a disease": 6, "of them for a disease with no list of drugs": 3}, "a gene is counted once however many diseases it causes, and every count is said, whether or not it is zero"
    assert list(counts) == list(script.MONARCH_COUNTED)
    assert script.causal_pairs(io.StringIO(monarch_text(list(reversed(claims)))), THE_UNIVERSE, SCORED)[0] == rows, "the order of the file does not matter"


def test_the_keys_of_a_compound_are_every_key_of_every_structure_it_has_and_a_structure_with_no_key_gives_none(script):
    text = "id\tcompound_id\tstandard_inchi_key\n1\t101\tK1\n2\t101\tK1b\n3\t102\t\n4\t103\tK3\n5\t101\tK1\n"
    assert script.inchikeys_of_chebi(io.StringIO(text), {"CHEBI:101", "CHEBI:102", "CHEBI:555"}) == {"CHEBI:101": {"K1", "K1b"}}, "only the compounds asked for, and no compound with no key"


def test_a_name_is_compared_without_tags_accents_case_and_punctuation_and_a_leading_descriptor_of_handedness_is_taken_off_as_a_second_attempt(script):
    assert script.normal_name("<i>N</i>-Acetyl-D-glucosamine, 6-sulfate") == "n acetyl d glucosamine 6 sulfate"
    assert script.normal_name("Ciclosporín  A") == "ciclosporin a" and script.normal_name(None) == "" and script.normal_name("") == "" and script.normal_name("--") == ""
    assert [script.without_stereo(name) for name in ("d glucose", "l leucine", "dl alanine", "alpha d glucose", "beta l fucose", "dopamine", "d", "vitamin d", "l dopa")] == \
        ["glucose", "leucine", "alanine", "glucose", "fucose", "dopamine", "d", "vitamin d", "dopa"], "a descriptor is a whole word at the start, and a name that merely begins with the letter is not changed"


def entry(track, therapeutic_id, name, chebi="", key="") -> dict:
    return {"track": track, "therapeutic_id": therapeutic_id, "name": name, "chebi_id": chebi, "inchikey": key}


def drug(drug_id, name, translator="", synonyms=(), aggregated=()) -> dict:
    return {"id": drug_id, "name": name, "translator_id": translator, "synonyms": list(synonyms) if synonyms is not None else None, "aggregated_with": list(aggregated) if aggregated is not None else None}


def test_an_entry_is_reached_by_the_chebi_identifier_by_the_inchikey_of_that_identifier_and_by_the_name_and_the_row_says_which_of_them_did(script):
    library = [entry("drug", "D1", "Alpha", "CHEBI:101", "AAAAAAAAAAAAAA-AAAAAAAAAA-N"), entry("drug", "D2", "Beta Sodium", key="BBBBBBBBBBBBBB-AAAAAAAAAA-N"), entry("drug", "D3", "Gamma"),
               entry("nutrient", "N1", "Alpha-like nutrient", key="AAAAAAAAAAAAAA-CCCCCCCCCC-N"), entry("drug", "D4", "Delta", chebi="CHEBI:104")]
    drugs = [drug("EC:1", "alpha", "CHEBI:101"), drug("EC:2", "beta", "CHEBI:102", synonyms=["Beta Sodium"]), drug("EC:3", "gamma", "UNII:ABC"), drug("EC:4", "epsilon", "CHEBI:104"), drug("EC:5", "zeta")]
    keys = {"CHEBI:101": {"AAAAAAAAAAAAAA-AAAAAAAAAA-N", "AAAAAAAAAAAAAA-CCCCCCCCCC-N"}, "CHEBI:102": {"BBBBBBBBBBBBBB-AAAAAAAAAA-N"}}
    rows, counts = script.map_drugs(drugs, library, keys)
    assert rows == [["EC:1", "alpha", "drug", "D1", "chebi+inchikey+name"], ["EC:1", "alpha", "nutrient", "N1", "inchikey"], ["EC:2", "beta", "drug", "D2", "inchikey+name"],
                    ["EC:3", "gamma", "drug", "D3", "name"], ["EC:4", "epsilon", "drug", "D4", "chebi"]]
    assert counts == {"drugs": 5, "drugs that stand for an entry of a catalogue": 4, "drugs reached by the chebi route": 2, "drugs reached by the inchikey route": 2, "drugs reached by the name route": 3}


def test_the_first_block_of_an_inchikey_does_not_join_two_molecules_and_a_name_is_exact(script):
    """Doxorubicin and epirubicin share the first block of their keys, which is the skeleton, and differ in the handedness, which is the second."""
    library = [entry("drug", "D1", "Epirubicin", key="AOJJSUZBOXZQNB-VTZDEGQISA-N"), entry("drug", "D2", "Deltoid"), entry("drug", "D3", "Alphabet")]
    drugs = [drug("EC:1", "doxorubicin", "CHEBI:28748"), drug("EC:2", "delta"), drug("EC:3", "alpha")]
    assert script.map_drugs(drugs, library, {"CHEBI:28748": {"AOJJSUZBOXZQNB-TZSSRYMLSA-N"}})[0] == [], "the same skeleton, another handedness; a name that begins another name; a name that another name begins"


def test_a_descriptor_of_handedness_is_ignored_on_either_side_and_two_entries_of_one_name_are_both_the_drugs(script):
    library = [entry("drug", "D1", "D-Glucose"), entry("drug", "D2", "leucine"), entry("nutrient", "N1", "Leucine"), entry("drug", "D3", "Dopamine")]
    drugs = [drug("EC:1", "glucose"), drug("EC:2", "L-Leucine"), drug("EC:3", "opamine")]
    assert [row[:4] for row in script.map_drugs(drugs, library, {})[0]] == [["EC:1", "glucose", "drug", "D1"], ["EC:2", "L-Leucine", "drug", "D2"], ["EC:2", "L-Leucine", "nutrient", "N1"]]


def test_a_name_a_synonym_or_a_name_of_a_folded_drug_reaches_an_entry_and_one_entry_can_be_the_entry_of_two_drugs(script):
    library = [entry("drug", "D1", "Shared Name"), entry("drug", "D2", "Folded Salt"), entry("drug", "D3", "Synonym Name")]
    drugs = [drug("EC:1", "first", synonyms=["Shared Name!"], aggregated=["folded salt"]), drug("EC:2", "second", synonyms=None, aggregated=["Shared name", "Synonym  Name"])]
    assert [row[:4] for row in script.map_drugs(drugs, library, {})[0]] == [["EC:1", "first", "drug", "D1"], ["EC:1", "first", "drug", "D2"], ["EC:2", "second", "drug", "D1"], ["EC:2", "second", "drug", "D3"]]


def test_the_rows_are_in_the_order_of_the_drug_and_the_entry_whatever_the_order_they_were_given_in(script):
    library = [entry("nutrient", "N2", "Same"), entry("drug", "D9", "Same"), entry("drug", "D1", "Same")]
    drugs = [drug("EC:2", "same"), drug("EC:1", "same")]
    rows, _ = script.map_drugs(drugs, library, {})
    assert [(row[0], row[2], row[3], row[4]) for row in rows] == [(d, t, i, "name") for d in ("EC:1", "EC:2") for t, i in (("drug", "D1"), ("drug", "D9"), ("nutrient", "N2"))]
    assert script.map_drugs(list(reversed(drugs)), list(reversed(library)), {})[0] == rows


def test_only_a_chebi_identifier_that_matrix_gives_a_drug_is_a_route_to_an_entry(script):
    library = [entry("drug", "D1", "One", chebi="CHEBI:5"), entry("drug", "D2", "Two", chebi="UNII:5")]
    assert script.map_drugs([drug("EC:1", "x", "CHEBI:5"), drug("EC:2", "y", "UNII:5"), drug("EC:3", "z", "")], library, {})[0] == [["EC:1", "x", "drug", "D1", "chebi"]]


def pages_that_say(script, leave_out: str | None = None) -> dict[str, bytes]:
    """The two pages of the documentation of MATRIX, made up, each saying what the script looks for in the words it looks for it in, broken over lines as a page is."""
    said: dict[str, list[str]] = {}
    for statement, (page, words) in script.THE_DOCUMENTATION_SAYS.items():
        said.setdefault(page, []).append("" if statement == leave_out else words.replace(" ", "\n", 2))
    return {page: ("# A page\n\n" + "\n\n".join(text) + "\n").encode("utf-8") for page, text in said.items()}


def test_the_statements_about_the_training_are_made_only_where_the_pages_say_them_in_those_words(script, tmp_path):
    work = tmp_path / "work"
    work.mkdir()
    for page, data in pages_that_say(script).items():
        (work / page).write_bytes(data)
    assert script.what_the_documentation_says(work) == {f"the documentation says that {statement}": 1 for statement in script.THE_DOCUMENTATION_SAYS}, "whatever way the lines are broken"
    assert len(script.THE_DOCUMENTATION_SAYS) == 3
    for n, (statement, (page, words)) in enumerate(sorted(script.THE_DOCUMENTATION_SAYS.items())):
        other = tmp_path / f"other-{n}"
        other.mkdir()
        for name, data in pages_that_say(script, leave_out=statement).items():
            (other / name).write_bytes(data)
        with pytest.raises(SystemExit) as stopped:
            script.what_the_documentation_says(other)
        assert page in str(stopped.value) and words in str(stopped.value) and statement in str(stopped.value), statement


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The fetch of a large file: a half-fetched file is asked for again from where it stopped, and a file is the file the address is known to give or it is not read
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

THE_URL = "https://made.up/a-large-file"
THE_BYTES = bytes(range(256)) * 10


def test_a_file_that_is_in_the_folder_is_used_as_it_is_and_nothing_is_asked(script, tmp_path):
    target = tmp_path / "f.bin"
    target.write_bytes(b"abc")
    session = Files({})
    assert script.download(session, THE_URL, target) == {"url": THE_URL, "bytes": 3, "sha256": script.sha256_bytes(b"abc")} and session.asked == []
    target.write_bytes(b"")
    session = Files({THE_URL: [Download(200, THE_BYTES)]})
    assert script.download(session, THE_URL, target)["bytes"] == len(THE_BYTES) and session.asked == [THE_URL], "a file with nothing in it is not a file that was fetched"


def test_a_file_is_written_under_another_name_and_renamed_when_it_is_whole_and_a_part_an_earlier_run_left_is_not_trusted(script, tmp_path):
    target = tmp_path / "f.bin"
    (tmp_path / "f.bin.part").write_bytes(b"left by a run that stopped, and not a part of this file")
    session = Files({THE_URL: [Download(200, THE_BYTES)]})
    got = script.download(session, THE_URL, target, expect=(len(THE_BYTES), script.sha256_bytes(THE_BYTES)))
    assert target.read_bytes() == THE_BYTES and got == {"url": THE_URL, "bytes": len(THE_BYTES), "sha256": script.sha256_bytes(THE_BYTES)}
    assert session.ranges == [None], "the part was not asked to be continued"
    assert sorted(path.name for path in tmp_path.iterdir()) == ["f.bin"], "and it is gone"


def test_a_file_that_stops_half_way_is_asked_for_again_from_where_it_stopped_and_is_whole_when_it_is_kept(script, tmp_path, monkeypatch):
    monkeypatch.setattr(script.time, "sleep", lambda _seconds: None)
    target = tmp_path / "f.bin"
    session = Files({THE_URL: [Download(200, THE_BYTES, drops_after=1000), Download(503), Download(206, THE_BYTES[1000:])]})
    got = script.download(session, THE_URL, target, expect=(len(THE_BYTES), script.sha256_bytes(THE_BYTES)))
    assert session.ranges == [None, "bytes=1000-", "bytes=1000-"], "the first asks for the file; the next two ask for what comes after the thousand bytes that came, and the refusal did not lose them"
    assert target.read_bytes() == THE_BYTES and got["bytes"] == len(THE_BYTES) and sorted(path.name for path in tmp_path.iterdir()) == ["f.bin"]


def test_a_service_that_gives_the_whole_file_to_a_request_for_a_range_is_written_from_the_start_and_not_after_the_part(script, tmp_path, monkeypatch):
    monkeypatch.setattr(script.time, "sleep", lambda _seconds: None)
    target = tmp_path / "f.bin"
    session = Files({THE_URL: [Download(200, THE_BYTES, drops_after=1000), Download(200, THE_BYTES)]})
    script.download(session, THE_URL, target)
    assert session.ranges == [None, "bytes=1000-"] and target.read_bytes() == THE_BYTES, "the whole file once, and not the part and then the whole file"


def test_a_range_past_the_end_of_the_file_means_what_came_is_not_a_part_of_it_and_the_file_is_asked_for_from_the_start(script, tmp_path, monkeypatch):
    monkeypatch.setattr(script.time, "sleep", lambda _seconds: None)
    target = tmp_path / "f.bin"
    session = Files({THE_URL: [Download(200, b"x" * 50, drops_after=20), Download(416), Download(200, THE_BYTES)]})
    script.download(session, THE_URL, target)
    assert session.ranges == [None, "bytes=20-", None] and target.read_bytes() == THE_BYTES


def test_a_file_that_is_not_the_one_the_address_is_known_to_give_is_not_kept_when_it_was_fetched_and_not_removed_when_it_was_found(script, tmp_path):
    right = (len(THE_BYTES), script.sha256_bytes(THE_BYTES))
    other = bytearray(THE_BYTES)
    other[7] ^= 1                                                   # the same size, one bit apart
    fetched = tmp_path / "fetched.bin"
    with pytest.raises(SystemExit) as stopped:
        script.download(Files({THE_URL: [Download(200, bytes(other))]}), THE_URL, fetched, expect=right)
    message = str(stopped.value)
    assert THE_URL in message and right[1] in message and script.sha256_bytes(bytes(other)) in message and "nothing was read" in message and "remove it" not in message
    assert not fetched.exists(), "a file that came and is not the file is not kept, so a second run asks again and does not trust it"
    found = tmp_path / "found.bin"
    found.write_bytes(b"a file that was put here")
    session = Files({})
    with pytest.raises(SystemExit) as stopped:
        script.download(session, THE_URL, found, expect=right)
    assert "remove it and run again" in str(stopped.value) and found.read_bytes() == b"a file that was put here" and session.asked == [], "a file that was there is not removed by a script that did not put it there"
    short = tmp_path / "short.bin"
    with pytest.raises(SystemExit):
        script.download(Files({THE_URL: [Download(200, THE_BYTES[:-1])]}), THE_URL, short, expect=right)
    assert not short.exists()


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The whole run of the matrix step, on files that are made up: three diseases that genes cause, one that none does, four drugs, a tie, and every kind of row the script leaves out
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

TOY_ROWS_A = [
    ("MONDO:1", "EC:1", 0.9, False, False), ("MONDO:1", "EC:2", 0.8, False, False), ("MONDO:2", "EC:2", 0.95, False, False), ("MONDO:2", "EC:1", 0.5, False, False),
    ("MONDO:3", "EC:3", 0.99, False, False), ("MONDO:3", "EC:1", 0.3, False, False),
    ("MONDO:9", "EC:1", 0.77, False, False),        # a disease that the list marks as deleted
    ("MONDO:1", "EC:5", 0.55, False, False),        # a drug that the list marks as deleted
    ("MONDO:1", None, 0.45, False, False),          # a drug that is not one of Every Cure's
    ("MONDO:5", "EC:1", 0.95, False, False),        # a disease that no gene of the package causes: it takes a place in the list of its drug and has no row in the table
]
TOY_ROWS_B = [
    ("MONDO:1", "EC:3", 0.7, False, False), ("MONDO:1", "EC:4", 0.6, False, False), ("MONDO:2", "EC:3", 0.4, False, False),
    ("MONDO:2", "EC:4", 0.4, False, False),         # a tie with the row above: the drug with the smaller identifier is first
    ("MONDO:3", "EC:2", 0.2, False, True),          # marked as a known negative: counted, and kept
    ("MONDO:3", "EC:4", None, False, False),        # no score
    ("MONDO:77", "EC:2", 0.1, False, False),        # a disease the list does not know
    (None, "EC:1", 0.2, False, False),              # no disease
    ("MONDO:5", "EC:3", 0.1, False, False),
]
TOY_DRUGS = [("EC:1", "alpha", "CHEBI:101", [], [], False), ("EC:2", "beta", "CHEBI:102", ["Beta Sodium"], [], False), ("EC:3", "gamma", "UNII:ABC", [], None, False),
             ("EC:4", "delta", "CHEBI:104", None, [], False), ("EC:5", "gone", "CHEBI:105", [], [], True)]
TOY_DISEASES = [("MONDO:1", "disease one", False), ("MONDO:2", "disease two", False), ("MONDO:3", "disease three", False), ("MONDO:4", "disease four", False),
                ("MONDO:5", "disease five", False), ("MONDO:9", "disease gone", True)]
TOY_CLAIMS = [
    ("PMM2", "biolink:causes", "MONDO:1", "", "infores:omim"), ("PMM2", "biolink:causes", "MONDO:1", "", "infores:orphanet"), ("PMM2", "biolink:causes", "MONDO:2", "", "infores:clingen"),
    ("MPI", "biolink:causes", "MONDO:3", "False", "infores:omim"), ("PGM1", "biolink:causes", "MONDO:4", "", "infores:omim"),      # a disease that has no list
    ("PMM2", "biolink:associated_with_increased_likelihood_of", "MONDO:3", "", "infores:omim"), ("GALE", "biolink:causes", "MONDO:2", "True", "infores:omim"),
    ("NOTINTHEPACKAGE", "biolink:causes", "MONDO:1", "", "infores:omim"),
]
TOY_DRUG_LIBRARY = ("therapeutic_id,name,chebi_id,inchikey\nD1,Alpha,CHEBI:101,AAAAAAAAAAAAAA-AAAAAAAAAA-N\nD2,Beta Sodium,,BBBBBBBBBBBBBB-AAAAAAAAAA-N\nD3,Gamma,,\n"
                    "D5,Epidelta,,KKKKKKKKKKKKKK-ZZZZZZZZZZ-N\nD6,Deltoid,,\n")
TOY_NUTRIENT_LIBRARY = "therapeutic_id,name,chebi_id,inchikey\nN1,Alpha-like nutrient,,AAAAAAAAAAAAAA-CCCCCCCCCC-N\n"
TOY_STRUCTURES = ("id\tcompound_id\tstandard_inchi_key\n1\t101\tAAAAAAAAAAAAAA-AAAAAAAAAA-N\n2\t101\tAAAAAAAAAAAAAA-CCCCCCCCCC-N\n3\t102\tBBBBBBBBBBBBBB-AAAAAAAAAA-N\n"
                  "4\t104\tKKKKKKKKKKKKKK-YYYYYYYYYY-N\n5\t105\t\n6\t999\tZZZZZZZZZZZZZZ-AAAAAAAAAA-N\n")
# What the places are, worked out by hand. A disease's list is its drugs by score (a tie to the smaller identifier), a drug's list is its diseases by score:
#   disease one:   alpha .9, beta .8, gamma .7, delta .6              alpha:  five .95, one .9, two .5, three .3
#   disease two:   beta .95, alpha .5, gamma .4, delta .4 (the tie)   beta:   two .95, one .8, three .2
#   disease three: gamma .99, alpha .3, beta .2                       gamma:  three .99, one .7, two .4, five .1
#   disease five:  alpha .95, gamma .1                                delta:  one .6, two .4
THE_SCORES = [
    ["MONDO:1", "EC:1", "1", "2", "4", "0.900000"], ["MONDO:1", "EC:2", "2", "2", "3", "0.800000"], ["MONDO:1", "EC:3", "3", "2", "4", "0.700000"], ["MONDO:1", "EC:4", "4", "1", "2", "0.600000"],
    ["MONDO:2", "EC:2", "1", "1", "3", "0.950000"], ["MONDO:2", "EC:1", "2", "3", "4", "0.500000"], ["MONDO:2", "EC:3", "3", "3", "4", "0.400000"], ["MONDO:2", "EC:4", "4", "2", "2", "0.400000"],
    ["MONDO:3", "EC:3", "1", "1", "4", "0.990000"], ["MONDO:3", "EC:1", "2", "4", "4", "0.300000"], ["MONDO:3", "EC:2", "3", "3", "3", "0.200000"],
]
THE_CLAIMS = [["MPI", "MONDO:3", "disease three", "omim", "3"], ["PMM2", "MONDO:1", "disease one", "omim;orphanet", "4"], ["PMM2", "MONDO:2", "disease two", "clingen", "4"]]
THE_ENTRIES = [["EC:1", "alpha", "drug", "D1", "chebi+inchikey+name"], ["EC:1", "alpha", "nutrient", "N1", "inchikey"], ["EC:2", "beta", "drug", "D2", "inchikey+name"], ["EC:3", "gamma", "drug", "D3", "name"]]


def rows_of(path: Path) -> list[list[str]]:
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.reader(handle))


def made_up_matrix(script, inputs: Path, tmp_path: Path, monkeypatch, leave_out: str | None = None, shards=("shard-a.parquet", "shard-b.parquet"), tamper: dict | None = None):
    """The script pointed at the folders of a test, with the files of MATRIX made up as above and a session that gives each of them once (`tamper` gives other bytes for a file than the ones its hash is of)."""
    import pyarrow as pa

    monkeypatch.setattr(script.time, "sleep", lambda _seconds: None)
    (inputs / "library").mkdir(exist_ok=True)
    (inputs / "library" / "gene_universe.csv").write_text("hgnc_symbol\n" + "\n".join(sorted(THE_UNIVERSE)) + "\n", encoding="utf-8")
    (inputs / "library" / "drug_library.csv").write_text(TOY_DRUG_LIBRARY, encoding="utf-8")
    (inputs / "library" / "nutrient_library.csv").write_text(TOY_NUTRIENT_LIBRARY, encoding="utf-8")
    source = tmp_path / "source"
    strings, lists = pa.string(), pa.list_(pa.string())
    files = {
        "shard-a.parquet": write_parquet(source / "shard-a.parquet", score_columns(TOY_ROWS_A)).read_bytes(),
        "shard-b.parquet": write_parquet(source / "shard-b.parquet", score_columns(TOY_ROWS_B)).read_bytes(),
        script.DRUG_LIST: write_parquet(source / script.DRUG_LIST, {
            "id": pa.array([d[0] for d in TOY_DRUGS], type=strings), "name": pa.array([d[1] for d in TOY_DRUGS], type=strings), "translator_id": pa.array([d[2] for d in TOY_DRUGS], type=strings),
            "synonyms": pa.array([d[3] for d in TOY_DRUGS], type=lists), "aggregated_with": pa.array([d[4] for d in TOY_DRUGS], type=lists), "deleted": pa.array([d[5] for d in TOY_DRUGS], type=pa.bool_())}).read_bytes(),
        script.DISEASE_LIST: write_parquet(source / script.DISEASE_LIST, {
            "id": pa.array([d[0] for d in TOY_DISEASES], type=strings), "name": pa.array([d[1] for d in TOY_DISEASES], type=strings), "deleted": pa.array([d[2] for d in TOY_DISEASES], type=pa.bool_())}).read_bytes(),
        script.MONARCH_FILE: gzip.compress(monarch_text(TOY_CLAIMS).encode("utf-8")),
        script.STRUCTURES: gzip.compress(TOY_STRUCTURES.encode("utf-8")),
        **pages_that_say(script, leave_out),
    }
    urls = {name: f"https://made.up/{name}" for name in files}
    names = (*shards, script.DRUG_LIST, script.DISEASE_LIST, script.MONARCH_FILE, script.STRUCTURES, script.GROUND_TRUTH_PAGE, script.EVALUATION_PAGE)
    sources = {name: (urls[name], len(files[name]), script.sha256_bytes(files[name])) for name in names}
    monkeypatch.setattr(script, "SHARD_NAMES", shards)
    monkeypatch.setattr(script, "MATRIX_SOURCES", sources)
    served = {**files, **(tamper or {})}
    session = Files({urls[name]: [Download(200, served[name])] for name in names})
    monkeypatch.setitem(sys.modules, "requests", types.SimpleNamespace(Session=lambda: session))
    return types.SimpleNamespace(session=session, urls=urls, files=files, work=tmp_path / "work", sources=sources)


@pytest.fixture
def a_matrix_run(script, folders_of_its_own, tmp_path, monkeypatch):
    return made_up_matrix(script, folders_of_its_own, tmp_path, monkeypatch)


def test_a_run_on_made_up_files_writes_the_places_the_claims_and_the_entries_that_were_worked_out_by_hand(script, a_matrix_run, capsys):
    run = a_matrix_run
    assert script.matrix(run.work) == 0
    assert run.session.asked == [run.sources[name][0] for name in run.sources], "every file was asked for once, in the order of the table of sources"
    assert run.session.headers["User-Agent"] == script.CLIENT and "@" not in script.CLIENT
    assert sorted(path.name for path in run.work.iterdir()) == sorted(run.sources), "every file is kept in the work folder, and no half-fetched file is left"
    assert rows_of(script.INPUTS / script.MATRIX_SCORE_FILE) == [script.MATRIX_SCORE_HEADER, *THE_SCORES]
    assert rows_of(script.INPUTS / script.MATRIX_GENE_DISEASE_FILE) == [script.MATRIX_GENE_DISEASE_HEADER, *THE_CLAIMS]
    assert rows_of(script.INPUTS / script.MATRIX_DRUG_FILE) == [script.MATRIX_DRUG_HEADER, *THE_ENTRIES]
    said = capsys.readouterr().out
    assert "reading the scores of 2 shards for 5 diseases and 4 drugs" in said and "3 pairs of a gene of this package and a disease with a list of drugs" in said
    assert "3 of 4 drugs stand for an entry of a catalogue; 11 rows of scores written" in said and "now run: python3 -I scripts/vendor_v8_inputs.py" in said


def test_the_places_count_every_disease_of_the_drug_and_not_only_the_diseases_that_genes_cause(script, a_matrix_run):
    """Disease five is caused by no gene and has no row in the table, but it is the first of alpha's diseases: alpha is second for disease one, among four, and not first among three."""
    script.matrix(a_matrix_run.work)
    table = rows_of(script.INPUTS / script.MATRIX_SCORE_FILE)[1:]
    assert not any(row[0] == "MONDO:5" for row in table)
    assert next(row for row in table if row[:2] == ["MONDO:1", "EC:1"])[2:5] == ["1", "2", "4"]


def test_the_records_of_a_run_say_what_each_table_was_made_from_how_many_came_back_and_what_was_counted(script, a_matrix_run):
    run = a_matrix_run
    script.matrix(run.work)
    records = {entry["path"]: entry for entry in script.read_records()}
    assert {script.CATALOGUE_FILE, script.METABOLITE_FILE, script.RESCUE_FILE} <= set(records), "the records of the other files are kept"
    claims, entries, scores = (records[path] for path in script.THE_FILES["matrix"])

    def read(*names):
        return [{"url": run.urls[name], "bytes": len(run.files[name]), "sha256": script.sha256_bytes(run.files[name])} for name in names]

    for path, record, source in ((script.MATRIX_GENE_DISEASE_FILE, claims, script.MONARCH_SOURCE_NAME), (script.MATRIX_DRUG_FILE, entries, script.MATRIX_SOURCE_NAME), (script.MATRIX_SCORE_FILE, scores, script.MATRIX_SOURCE_NAME)):
        data = (script.INPUTS / path).read_bytes()
        assert (record["bytes"], record["sha256"], record["kind"]) == (len(data), script.sha256_bytes(data), "fetched")
        assert record["upstream"]["source"] == source and re.fullmatch(r"20\d\d-\d\d-\d\d", record["origin"]["retrieved"]) and record["origin"]["script"] == "scripts/fetch_v8_inputs.py"
    assert claims["origin"]["read"] == read(script.MONARCH_FILE, script.DISEASE_LIST, *script.SHARD_NAMES)
    assert entries["origin"]["read"] == read(script.DRUG_LIST, script.STRUCTURES)
    assert scores["origin"]["read"] == read(*script.SHARD_NAMES, script.DRUG_LIST, script.DISEASE_LIST, script.EVALUATION_PAGE, script.GROUND_TRUTH_PAGE)
    assert (claims["origin"]["asked_for"], claims["origin"]["answered"], claims["origin"]["url"]) == (6, 3, script.MONARCH_URL), "the claims that a gene causes a disease, and the pairs written"
    assert (entries["origin"]["asked_for"], entries["origin"]["answered"], entries["origin"]["url"]) == (4, 3, run.urls[script.DRUG_LIST]), "the drugs, and the drugs that stand for an entry"
    assert (scores["origin"]["asked_for"], scores["origin"]["answered"], scores["origin"]["url"]) == (19, 11, script.MATRIX_SCORES_URL), "the rows read, the rows written, and the address of the dataset the shards are in"
    assert claims["origin"]["checks"] == {"rows read": 8, "rows that say a gene causes a disease": 6, "of them for a gene of this package": 5, "genes of the file that are not in this package": 1,
                                         "pairs of a gene and a disease": 4, "of them for a disease with no list of drugs": 1}
    assert entries["origin"]["checks"] == {"drugs": 4, "drugs that stand for an entry of a catalogue": 3, "drugs reached by the chebi route": 1, "drugs reached by the inchikey route": 2, "drugs reached by the name route": 3}
    assert scores["origin"]["checks"] == {
        "rows read": 19, "rows with no Every Cure drug": 1, "rows of a drug or a disease that the lists mark as deleted or do not know": 4, "rows with no score": 1,
        "rows of an Every Cure drug marked as a known positive or a known negative": 1, "rows that share a score with another row of the same disease": 2, "rows that share a score with another row of the same drug": 0,
        "diseases ranked": 4, "drugs ranked": 4, **{f"the documentation says that {statement}": 1 for statement in script.THE_DOCUMENTATION_SAYS}}


def test_only_the_first_of_each_disease_are_kept_and_their_places_are_still_the_places_among_all_of_them(script, a_matrix_run, monkeypatch):
    monkeypatch.setattr(script, "FIRST_OF_A_DISEASE", 2)
    script.matrix(a_matrix_run.work)
    assert rows_of(script.INPUTS / script.MATRIX_SCORE_FILE)[1:] == [row for row in THE_SCORES if int(row[2]) <= 2]


def test_a_second_run_uses_the_files_it_has_and_writes_the_same_bytes_and_the_manifest_disagrees_until_it_is_vendored_again(script, a_matrix_run, capsys):
    run = a_matrix_run
    script.matrix(run.work)
    first, asked = {path: (script.INPUTS / path).read_bytes() for path in script.THE_FILES["matrix"]}, list(run.session.asked)
    script.matrix(run.work)
    assert run.session.asked == asked, "nothing is fetched again"
    assert {path: (script.INPUTS / path).read_bytes() for path in script.THE_FILES["matrix"]} == first
    capsys.readouterr()
    assert script.check("matrix") == 1
    out = capsys.readouterr().out
    assert "does not agree" in out and "vendor_v8_inputs.py" in out


def test_the_tables_are_the_same_whatever_the_order_the_shards_are_read_in(script, folders_of_its_own, tmp_path, monkeypatch):
    made = {}
    for name, shards in (("one", ("shard-a.parquet", "shard-b.parquet")), ("two", ("shard-b.parquet", "shard-a.parquet"))):
        run = made_up_matrix(script, folders_of_its_own, tmp_path / name, monkeypatch, shards=shards)
        script.matrix(run.work)
        made[name] = {path: (script.INPUTS / path).read_bytes() for path in script.THE_FILES["matrix"]}
    assert made["one"] == made["two"]


def test_a_run_stops_before_anything_is_written_where_a_page_of_the_documentation_does_not_say_what_the_tables_lean_on(script, folders_of_its_own, tmp_path, monkeypatch):
    before = {path: (script.INPUTS / path).read_bytes() for path in script.THE_FILES["matrix"]}
    records = script.RECORDS.read_bytes()
    for n, (statement, (page, words)) in enumerate(sorted(script.THE_DOCUMENTATION_SAYS.items())):
        run = made_up_matrix(script, folders_of_its_own, tmp_path / str(n), monkeypatch, leave_out=statement)
        with pytest.raises(SystemExit) as stopped:
            script.matrix(run.work)
        assert page in str(stopped.value) and words in str(stopped.value), statement
        assert {path: (script.INPUTS / path).read_bytes() for path in script.THE_FILES["matrix"]} == before and script.RECORDS.read_bytes() == records, f"nothing was written ({statement})"


def test_a_file_that_is_not_the_one_the_address_is_known_to_give_stops_the_run_before_it_is_read_and_is_not_kept(script, folders_of_its_own, tmp_path, monkeypatch):
    run = made_up_matrix(script, folders_of_its_own, tmp_path, monkeypatch, tamper={script.DRUG_LIST: b"another file"})
    before = {path: (script.INPUTS / path).read_bytes() for path in script.THE_FILES["matrix"]}
    with pytest.raises(SystemExit) as stopped:
        script.matrix(run.work)
    message = str(stopped.value)
    assert run.urls[script.DRUG_LIST] in message and script.sha256_bytes(run.files[script.DRUG_LIST]) in message and "nothing was read" in message
    assert sorted(path.name for path in run.work.iterdir()) == ["shard-a.parquet", "shard-b.parquet"], "the files that were right are kept, and the one that was not is not"
    assert {path: (script.INPUTS / path).read_bytes() for path in script.THE_FILES["matrix"]} == before


def test_a_matrix_run_needs_a_work_folder_outside_the_repository_and_the_command_line_reaches_the_step_that_was_asked_for(script, monkeypatch, tmp_path):
    with pytest.raises(SystemExit) as stopped:
        script.main(["matrix"])
    assert stopped.value.code == 2
    reached = []
    monkeypatch.setattr(script, "matrix", lambda work: reached.append(("matrix", work)) or 0)
    monkeypatch.setattr(script, "rescue", lambda work: reached.append(("rescue", work)) or 0)
    assert script.main(["matrix", "--work", str(tmp_path)]) == 0 and script.main(["rescue", "--work", str(tmp_path)]) == 0
    assert reached == [("matrix", tmp_path), ("rescue", tmp_path)]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What was fetched: the pins, the records and the tables that this package holds
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_every_file_of_matrix_is_pinned_by_a_commit_or_a_release_and_by_a_size_and_a_hash(script):
    sources = script.MATRIX_SOURCES
    assert set(sources) == {*script.SHARD_NAMES, script.DRUG_LIST, script.DISEASE_LIST, script.MONARCH_FILE, script.STRUCTURES, script.GROUND_TRUTH_PAGE, script.EVALUATION_PAGE}
    assert len(script.SHARD_NAMES) == len(script.SHARDS) == 10 and len(set(script.SHARD_NAMES)) == 10 and script.SHARD_NAMES[0] == "train-00000-of-00010.parquet"
    assert all(url.startswith("https://") and size > 0 and re.fullmatch(r"[0-9a-f]{64}", sha) for url, size, sha in sources.values())
    assert len({sha for _url, _size, sha in sources.values()}) == len(sources), "no two files are the same file"
    assert all(sources[name][0] == f"{script.MATRIX_SCORES_URL}/data/scores/{name}" and f"/resolve/{script.MATRIX_SCORES_COMMIT}/" in sources[name][0] for name in script.SHARD_NAMES), "a commit, and not a branch that moves"
    assert f"/drug-list/resolve/{script.MATRIX_DRUG_LIST_COMMIT}/" in sources[script.DRUG_LIST][0] and f"/disease-list/resolve/{script.MATRIX_DISEASE_LIST_COMMIT}/" in sources[script.DISEASE_LIST][0]
    assert all(f"/everycure-org/matrix/{script.MATRIX_DOCS_COMMIT}/" in sources[name][0] for name in (script.GROUND_TRUTH_PAGE, script.EVALUATION_PAGE))
    assert all(re.fullmatch(r"[0-9a-f]{40}", commit) for commit in (script.MATRIX_SCORES_COMMIT, script.MATRIX_DRUG_LIST_COMMIT, script.MATRIX_DISEASE_LIST_COMMIT, script.MATRIX_DOCS_COMMIT))
    assert "/monarch-kg/2026-11-11/" in sources[script.MONARCH_FILE][0] and "/rel257/" in sources[script.STRUCTURES][0], "a release, and not the latest"
    assert round(sum(sources[name][1] for name in script.SHARD_NAMES) / 1e9, 2) == 3.65, "the size the script says the shards come to"


def test_each_record_of_a_matrix_table_names_the_files_it_was_made_from_by_address_size_and_hash_and_they_are_the_files_the_script_pins(script):
    by_url = {url: (size, sha) for url, size, sha in script.MATRIX_SOURCES.values()}
    wanted = {
        script.MATRIX_GENE_DISEASE_FILE: [script.MONARCH_FILE, script.DISEASE_LIST, *script.SHARD_NAMES],
        script.MATRIX_DRUG_FILE: [script.DRUG_LIST, script.STRUCTURES],
        script.MATRIX_SCORE_FILE: [*script.SHARD_NAMES, script.DRUG_LIST, script.DISEASE_LIST, script.EVALUATION_PAGE, script.GROUND_TRUTH_PAGE],
    }
    records = {entry["path"]: entry for entry in script.read_records()}
    for path, names in wanted.items():
        read = records[path]["origin"]["read"]
        assert [item["url"] for item in read] == [script.MATRIX_SOURCES[name][0] for name in names], path
        assert all((item["bytes"], item["sha256"]) == by_url[item["url"]] for item in read), path
    assert records[script.MATRIX_SCORE_FILE]["origin"]["url"] == script.MATRIX_SCORES_URL == f"{script.HUGGING_FACE}/matrix-scores/resolve/{script.MATRIX_SCORES_COMMIT}", "the dataset at the commit, which every shard is in"
    assert records[script.MATRIX_DRUG_FILE]["origin"]["url"] == script.MATRIX_SOURCES[script.DRUG_LIST][0] and records[script.MATRIX_GENE_DISEASE_FILE]["origin"]["url"] == script.MONARCH_URL
    releases = {path: records[path]["origin"]["release"] for path in wanted}
    assert "2026-11-11" in releases[script.MATRIX_GENE_DISEASE_FILE] and script.MATRIX_DISEASE_LIST_COMMIT[:10] in releases[script.MATRIX_GENE_DISEASE_FILE]
    assert script.MATRIX_DRUG_LIST_COMMIT[:10] in releases[script.MATRIX_DRUG_FILE] and "ChEBI release 257" in releases[script.MATRIX_DRUG_FILE]
    assert all(commit[:10] in releases[script.MATRIX_SCORE_FILE] for commit in (script.MATRIX_SCORES_COMMIT, script.MATRIX_DRUG_LIST_COMMIT, script.MATRIX_DISEASE_LIST_COMMIT))


def test_the_counts_of_the_records_agree_with_one_another_and_with_the_tables_that_were_written(script):
    records = {entry["path"]: entry for entry in script.read_records()}
    claims, entries, scores = (records[path] for path in script.THE_FILES["matrix"])
    claim_rows, entry_rows, score_rows = (rows_of(paths.INPUTS / path)[1:] for path in script.THE_FILES["matrix"])
    assert len(claim_rows) == claims["origin"]["answered"] == claims["origin"]["checks"]["pairs of a gene and a disease"] - claims["origin"]["checks"]["of them for a disease with no list of drugs"]
    assert len(score_rows) == scores["origin"]["answered"]
    assert len({row[0] for row in entry_rows}) == entries["origin"]["answered"] == entries["origin"]["checks"]["drugs that stand for an entry of a catalogue"]
    assert entries["origin"]["asked_for"] == entries["origin"]["checks"]["drugs"] == scores["origin"]["checks"]["drugs ranked"], "the drugs that were matched are the drugs that have a place in a list"
    assert {row[1] for row in claim_rows} == {row[0] for row in score_rows}, "every disease a gene causes has its first drugs, and no other disease has"
    assert scores["origin"]["asked_for"] == scores["origin"]["checks"]["rows read"] and {row[3] for row in score_rows} <= {row[3] for row in score_rows}
    assert all(scores["origin"]["checks"][f"the documentation says that {statement}"] == 1 for statement in script.THE_DOCUMENTATION_SAYS)


def test_the_tables_that_were_fetched_have_the_columns_and_the_order_the_script_gives_them(script):
    headers = {script.MATRIX_GENE_DISEASE_FILE: script.MATRIX_GENE_DISEASE_HEADER, script.MATRIX_DRUG_FILE: script.MATRIX_DRUG_HEADER, script.MATRIX_SCORE_FILE: script.MATRIX_SCORE_HEADER}
    tables = {path: rows_of(paths.INPUTS / path) for path in headers}
    assert all(table[0] == headers[path] and len(table) > 1_000 for path, table in tables.items())
    claims, entries, scores = (tables[path][1:] for path in script.THE_FILES["matrix"])
    universe = script.universe_symbols()
    assert all(row[0] in universe for row in claims) and [row[:2] for row in claims] == sorted(row[:2] for row in claims) and len({tuple(row[:2]) for row in claims}) == len(claims)
    assert all(set(row[3].split(";")) <= {"omim", "orphanet", "clingen"} and row[3].split(";") == sorted(set(row[3].split(";"))) and int(row[4]) >= 1 for row in claims)
    assert [(row[0], row[2], row[3]) for row in entries] == sorted((row[0], row[2], row[3]) for row in entries) and len({tuple(row[:1] + row[2:4]) for row in entries}) == len(entries)
    assert {row[2] for row in entries} == {script.DRUG_TRACK, script.NUTRIENT_TRACK}
    assert all(row[4].split("+") == sorted(set(row[4].split("+"))) and set(row[4].split("+")) <= {"chebi", "inchikey", "name"} for row in entries)
    assert [(row[0], int(row[2])) for row in scores] == sorted((row[0], int(row[2])) for row in scores) and len({(row[0], row[1]) for row in scores}) == len(scores)
    assert all(1 <= int(row[2]) <= script.FIRST_OF_A_DISEASE and 1 <= int(row[3]) <= int(row[4]) and float(row[5]) > 0 for row in scores), "a place in the first thirty of the disease, and a place in the drug's diseases"
    records = {entry["path"]: entry for entry in script.read_records()}
    assert records[script.MATRIX_SCORE_FILE]["origin"]["checks"]["rows that share a score with another row of the same disease"] == 0
    assert all(float(a[5]) >= float(b[5]) for a, b in zip(scores, scores[1:]) if a[0] == b[0]), "the score never rises as the place rises (two scores that differ in the seventh decimal are written the same: the places were counted before)"


def test_the_names_the_script_gives_the_tracks_and_the_sources_are_the_names_of_the_package(script):
    from rp8 import library, resources

    assert (script.DRUG_TRACK, script.NUTRIENT_TRACK) == (library.DRUG, library.NUTRIENT)
    assert script.MATRIX_SOURCE_NAME == resources.IN_THE_INPUTS[resources.MATRIX] and script.MONARCH_SOURCE_NAME == resources.IN_THE_INPUTS[resources.MONARCH]


def test_the_figures_the_script_quotes_of_matrix_are_the_ones_of_its_records_and_of_its_pins(script):
    records = {entry["path"]: entry for entry in script.read_records()}
    claims, entries, scores = (records[path]["origin"] for path in script.THE_FILES["matrix"])
    doc = " ".join(script.__doc__.split())
    quoted = [f"{scores['checks']['drugs ranked']:,} drugs", f"{scores['checks']['diseases ranked']:,} diseases", f"{scores['checks']['rows read']:,} scores", f"{claims['asked_for']:,} claims",
              f"{claims['answered']:,} pairs", f"{entries['answered']:,} of the {entries['asked_for']:,} drugs", f"{scores['answered']:,} rows"]
    assert all(figure in doc for figure in quoted), [figure for figure in quoted if figure not in doc]
    sizes = [size for _url, size, _sha in script.MATRIX_SOURCES.values()]
    assert f"({round(sum(script.MATRIX_SOURCES[name][1] for name in script.SHARD_NAMES) / 1e9, 2)} GB)" in doc and f"({round(sum(sizes) / 1e9, 2)} GB together)" in doc
    assert "matrix --work FOLDER" in script.__doc__ and "matrix --check" in script.__doc__


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The phenotype tables: the reading of an ontology and its annotations, a whole run on made-up files, and the tables held here, recounted
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

TOY_ONTOLOGY = """format-version: 1.2
data-version: hp/releases/2026-09-01
ontology: hp

[Term]
id: HP:0000001
name: All

[Term]
id: HP:0000118
name: Phenotypic abnormality
is_a: HP:0000001 ! All

[Term]
id: HP:0000005
name: Mode of inheritance
is_a: HP:0000001 ! All

[Term]
id: HP:0000007
name: Autosomal recessive inheritance
is_a: HP:0000005 ! Mode of inheritance

[Term]
id: HP:0000707
name: Abnormality of the nervous system
is_a: HP:0000118 ! Phenotypic abnormality

[Term]
id: HP:0001250
name: Seizure
is_a: HP:0000707 {source="HPO:probinson"} ! Abnormality of the nervous system

[Term]
id: HP:0001263
name: Global developmental delay
is_a: HP:0000707 ! Abnormality of the nervous system
is_obsolete: false

[Term]
id: HP:0001939
name: Abnormality of metabolism/homeostasis
is_a: HP:0000118 ! Phenotypic abnormality

[Term]
id: HP:0001943
name: Hypoglycemia
is_a: HP:0001939 ! Abnormality of metabolism/homeostasis
is_a: HP:0000005 ! Mode of inheritance

[Term]
id: HP:0002000
name: Abnormality of the skeletal system, general
is_a: HP:0000118 ! Phenotypic abnormality

[Term]
id: HP:0009999
name: Obsolete something
is_obsolete: true
is_a: HP:0000118 ! Phenotypic abnormality

[Typedef]
id: part_of
name: part of
"""
ANNOTATION_COLUMNS = ("ncbi_gene_id", "gene_symbol", "hpo_id", "hpo_name", "frequency", "disease_id")


def annotations_of(*rows: tuple[str, ...]) -> str:
    return "".join("\t".join(row) + "\n" for row in (ANNOTATION_COLUMNS, *rows))


# Eight rows. PMM2 has seizures from two diseases and an inheritance, MPI two features, PGM1 one, XIST is not a gene of this package, and one row names an obsolete term.
TOY_ROWS = (
    ("5373", "PMM2", "HP:0001250", "Seizure", "-", "OMIM:212065"),
    ("5373", "PMM2", "HP:0001250", "Seizure", "1/2", "ORPHA:79318"),
    ("5373", "PMM2", "HP:0000007", "Autosomal recessive inheritance", "-", "OMIM:212065"),
    ("4351", "MPI", "HP:0001943", "Hypoglycemia", "-", "OMIM:602579"),
    ("4351", "MPI", "HP:0001263", "Global developmental delay", "-", "OMIM:602579"),
    ("5236", "PGM1", "HP:0001943", "Hypoglycemia", "-", "OMIM:614921"),
    ("7503", "XIST", "HP:0001250", "Seizure", "-", "OMIM:000000"),
    ("5373", "PMM2", "HP:0009999", "Obsolete something", "-", "OMIM:212065"),
)
TOY_ANNOTATIONS = annotations_of(*TOY_ROWS)
# Worked out by hand. Three genes show a feature, so a term that one of them shows is weighed ln(3) and one that two show ln(3/2), in whole millionths: 1,098,612 and 405,465.
# The root of the branch is not a term, the branch of inheritance is not read, the obsolete term is not read, the second parent of Hypoglycemia (inheritance) is not a parent in the branch,
# and the skeletal system, which no gene is annotated to, is not in the table.
PAIRS_BY_HAND = [["MPI", "HP:0001263"], ["MPI", "HP:0001943"], ["PGM1", "HP:0001943"], ["PMM2", "HP:0001250"]]
TERMS_BY_HAND = [
    ["HP:0000707", "Abnormality of the nervous system", "", "2", "405465"],
    ["HP:0001250", "Seizure", "HP:0000707", "1", "1098612"],
    ["HP:0001263", "Global developmental delay", "HP:0000707", "1", "1098612"],
    ["HP:0001939", "Abnormality of metabolism/homeostasis", "", "2", "405465"],
    ["HP:0001943", "Hypoglycemia", "HP:0001939", "2", "405465"],
]
COUNTED_BY_HAND = {
    "annotation rows read": 8, "of them to an obsolete term": 1, "of them to a term outside the branch of phenotypic abnormalities": 1, "of them for a gene that is not in this package": 1,
    "of them used": 5, "pairs of a gene and a term": 4, "genes with a feature in the table": 3, "genes the file names that are not in this package": 1,
    "terms of the branch": 6, "terms of the branch that no gene is annotated to": 1,
}


def read_toy(script, annotations: str = TOY_ANNOTATIONS, ontology: str = TOY_ONTOLOGY, symbols=THE_UNIVERSE):
    names, parent_ids, obsolete, _version = script.read_ontology(io.StringIO(ontology))
    return script.phenotype_tables(names, parent_ids, obsolete, io.StringIO(annotations), frozenset(symbols))


def test_an_ontology_is_read_as_terms_with_their_names_parents_and_obsolete_marks_and_the_header_says_the_release(script):
    names, parent_ids, obsolete, version = script.read_ontology(io.StringIO(TOY_ONTOLOGY))
    assert version == "hp/releases/2026-09-01"
    assert names["HP:0001250"] == "Seizure" and "part_of" not in names and len(names) == 11, "a stanza that is not a term is not read"
    assert parent_ids["HP:0001250"] == ("HP:0000707",), "a modifier in braces and the comment after the exclamation mark are not read: the first word of the line is the parent"
    assert parent_ids["HP:0001943"] == ("HP:0001939", "HP:0000005") and parent_ids["HP:0000001"] == (), "every parent is kept, in the order the file gives them, and a term with none has none"
    assert obsolete == {"HP:0009999"}
    assert script.read_ontology(io.StringIO("[Term]\nid: HP:0000001\nname: All\n"))[3] == "", "a file that does not say which release it is says nothing"
    assert script.read_ontology(io.StringIO("[Term]\nid: HP:0000001\nname: All\ndata-version: hp/releases/2020-01-01\n"))[3] == "", "only the header says the release, and not a line of a term"


@pytest.mark.parametrize("text, says", [
    ("[Term]\nid: GO:0000001\nname: x\n", "'GO:0000001'"),
    ("[Term]\nid: HP:0000001\nname: All\nis_a: GO:0000001 ! x\n", "'GO:0000001'"),
    ("[Term]\nid: HP:0000001\nname: All\nis_a: \n", "''"),
    ("[Term]\nid: HP:12345\nname: x\n", "'HP:12345'"),
    ("[Term]\nid: HP:00012345\nname: x\n", "'HP:00012345'"),
    ("[Term]\nid: HP:0000001x\nname: x\n", "'HP:0000001x'"),
    ("[Term]\nid: HP:0000001\nname: All\nis_a: HP:0000118x ! x\n", "'HP:0000118x'"),
])
def test_a_term_or_a_parent_that_is_not_one_of_the_ontologys_stops_the_run_and_nothing_is_read(script, text, says):
    with pytest.raises(SystemExit) as stopped:
        script.read_ontology(io.StringIO(text))
    assert says in str(stopped.value) and "nothing was read" in str(stopped.value)


def test_the_tables_hold_the_branch_of_phenotypic_abnormalities_and_the_genes_of_the_package_and_were_worked_out_by_hand(script):
    pairs, terms, counted = read_toy(script)
    assert pairs == PAIRS_BY_HAND, "the inheritance of PMM2, the obsolete term and XIST are not here, and the seizures of PMM2 from two diseases are one pair"
    assert terms == TERMS_BY_HAND
    assert counted == COUNTED_BY_HAND and list(counted) == list(script.HPO_COUNTED), "what is counted, in the order it is said"
    assert not any(row[0] == script.PHENOTYPIC_ABNORMALITY for row in terms), "the root of the branch is not a feature"
    assert "HP:0000005" not in {parent for row in terms for parent in row[2].split(";")}, "a parent outside the branch is not a parent"


def test_every_row_that_was_read_is_counted_in_one_of_four_places(script):
    _pairs, _terms, counted = read_toy(script)
    assert counted["annotation rows read"] == len(TOY_ROWS)
    assert (counted["of them to an obsolete term"] + counted["of them to a term outside the branch of phenotypic abnormalities"] + counted["of them for a gene that is not in this package"]
            + counted["of them used"]) == counted["annotation rows read"]
    _pairs, _terms, none = read_toy(script, symbols=())
    assert none["of them used"] == 0 and none["of them for a gene that is not in this package"] == 6 and none["genes the file names that are not in this package"] == 4 and none["genes with a feature in the table"] == 0
    assert read_toy(script, symbols=())[:2] == ([], []), "no gene of the package, no table, and no logarithm of nothing"


def test_a_gene_is_counted_once_for_a_term_however_many_of_the_terms_below_it_it_is_annotated_to(script):
    """PGM1 has seizures and developmental delay, both kinds of an abnormality of the nervous system, which three genes now show, so it is the whole population and the term says nothing: its weight is nothing."""
    more = annotations_of(*TOY_ROWS, ("5236", "PGM1", "HP:0001250", "Seizure", "-", "OMIM:614921"), ("5236", "PGM1", "HP:0001263", "Global developmental delay", "-", "OMIM:614921"))
    _pairs, terms, _counted = read_toy(script, annotations=more)
    by_term = {row[0]: row for row in terms}
    assert by_term["HP:0000707"][3:] == ["3", "0"], "three genes of three, counted once each, and the logarithm of one is nothing"
    assert by_term["HP:0001250"][3:] == ["2", "405465"] and by_term["HP:0001263"][3:] == ["2", "405465"]


def test_a_term_that_no_gene_is_annotated_to_is_not_in_the_table_and_is_counted(script):
    _pairs, terms, counted = read_toy(script)
    assert "HP:0002000" not in {row[0] for row in terms} and counted["terms of the branch that no gene is annotated to"] == 1 and counted["terms of the branch"] == 6


def test_a_name_with_a_comma_is_written_and_read_back_as_it_is(script):
    more = annotations_of(*TOY_ROWS, ("4351", "MPI", "HP:0002000", "Abnormality of the skeletal system, general", "-", "OMIM:602579"))
    _pairs, terms, _counted = read_toy(script, annotations=more)
    written = script.table(script.HPO_TERMS_HEADER, terms)
    read_back = list(csv.reader(io.StringIO(gzip.decompress(written).decode("utf-8"))))
    assert ["HP:0002000", "Abnormality of the skeletal system, general", "", "1", "1098612"] in read_back


def test_the_tables_are_the_same_whatever_the_order_of_the_annotations(script):
    shuffled = list(TOY_ROWS)
    random.Random(7).shuffle(shuffled)
    assert shuffled != list(TOY_ROWS)
    assert read_toy(script, annotations=annotations_of(*shuffled)) == read_toy(script)


def test_an_annotation_to_a_term_the_ontology_does_not_hold_stops_the_run_because_the_two_files_are_not_of_one_release(script):
    with pytest.raises(SystemExit) as stopped:
        read_toy(script, annotations=annotations_of(*TOY_ROWS, ("4351", "MPI", "HP:0000999", "Something", "-", "OMIM:602579")))
    assert "HP:0000999" in str(stopped.value) and "not of one release" not in str(stopped.value) and "one release" in str(stopped.value) and "nothing was read" in str(stopped.value)


def test_the_readme_says_what_every_fetch_of_the_script_brings_and_no_line_of_it_stops_in_the_middle_of_a_list(script):
    """The paragraph about the script ended on a semicolon, with the item for the answer list built after the freeze missing, and the review of the phenotype method found it."""
    said_of = {"structures": "structure keys of PubChem", "rescue": "genetic-rescue method", "matrix": "MATRIX method", "block_e": "answer list that no earlier version opened", "phenotype": "Human Phenotype Ontology"}
    assert set(said_of) == set(script.THE_FILES), "a fetch that is added is added here, with what the README says of it"
    readme = (paths.PACKAGE / "README.md").read_text(encoding="utf-8")
    paragraph = next(block for block in readme.split("\n\n") if "`scripts/fetch_v8_inputs.py` is the script" in block)
    for mode, words in said_of.items():
        assert words in paragraph, f"the README does not say what `fetch_v8_inputs.py {mode}` brings: it should name {words!r}"
    assert not [line for line in readme.splitlines() if line.rstrip().endswith(";")], "a line that ends on a semicolon is a list that was left unfinished"


@pytest.mark.parametrize("annotations, says", [
    ("gene\tterm\n5373\tPMM2\n", "the columns are ['gene', 'term']"),
    ("", "the columns are ['']"),
    (annotations_of(("5373", "PMM2", "HP:0001250", "Seizure", "-")), "a line has 5 columns and the file has 6"),
])
def test_a_header_that_is_not_the_one_read_and_a_line_with_the_wrong_number_of_columns_stop_the_run(script, annotations, says):
    with pytest.raises(SystemExit) as stopped:
        read_toy(script, annotations=annotations)
    assert says in str(stopped.value) and "nothing was read" in str(stopped.value)


def test_a_blank_line_is_not_an_annotation(script):
    assert read_toy(script, annotations=TOY_ANNOTATIONS + "\n\n") == read_toy(script)


def test_a_space_at_the_end_of_a_line_is_not_part_of_what_it_says(script):
    names, parent_ids, _obsolete, version = script.read_ontology(io.StringIO("data-version: hp/releases/2026-09-01 \n\n[Term]\nid: HP:0000118 \nname: Phenotypic abnormality \nis_a: HP:0000001 \n"))
    assert version == "hp/releases/2026-09-01" and names == {"HP:0000118": "Phenotypic abnormality"} and parent_ids == {"HP:0000118": ("HP:0000001",)}


def test_a_stanza_of_a_term_that_has_no_identifier_changes_nothing_of_the_term_before_it(script):
    text = "[Term]\nid: HP:0000118\nname: Phenotypic abnormality\n\n[Term]\nname: Nobody\nis_a: HP:0000001\nis_obsolete: true\n\n[Typedef]\nname: part of\n"
    names, parent_ids, obsolete, _version = script.read_ontology(io.StringIO(text))
    assert names == {"HP:0000118": "Phenotypic abnormality"} and parent_ids == {"HP:0000118": ()} and obsolete == frozenset()


def test_a_loop_through_the_root_does_not_make_the_root_a_feature_of_its_own_branch(script):
    looped = TOY_ONTOLOGY.replace("name: Phenotypic abnormality\nis_a: HP:0000001 ! All\n", "name: Phenotypic abnormality\nis_a: HP:0000001 ! All\nis_a: HP:0000707 ! Abnormality of the nervous system\n")
    assert looped != TOY_ONTOLOGY
    _pairs, terms, _counted = read_toy(script, ontology=looped)
    assert script.PHENOTYPIC_ABNORMALITY not in {row[0] for row in terms} | {parent for row in terms for parent in row[2].split(";")}


def test_a_weight_is_rounded_to_the_nearest_millionth_and_not_cut(script):
    """Five genes show a feature, so a feature that one gene shows is weighed ln(5) = 1.6094379..., which is 1,609,438 millionths and not 1,609,437; two genes, ln(2.5) = 0.9162907..., 916,291; three, ln(5/3) = 0.5108256..., 510,826."""
    rows = [("1", "G1", "HP:0001250", "Seizure", "-", "OMIM:1"), ("2", "G2", "HP:0001263", "Global developmental delay", "-", "OMIM:2"), ("3", "G3", "HP:0001943", "Hypoglycemia", "-", "OMIM:3"),
            ("4", "G4", "HP:0001943", "Hypoglycemia", "-", "OMIM:4"), ("5", "G5", "HP:0001943", "Hypoglycemia", "-", "OMIM:5")]
    _pairs, terms, _counted = read_toy(script, annotations=annotations_of(*rows), symbols={"G1", "G2", "G3", "G4", "G5"})
    assert {row[0]: row[3:] for row in terms} == {"HP:0001250": ["1", "1609438"], "HP:0001263": ["1", "1609438"], "HP:0000707": ["2", "916291"], "HP:0001943": ["3", "510826"], "HP:0001939": ["3", "510826"]}


def test_the_parents_of_a_term_are_written_in_order_and_only_those_in_the_branch(script):
    both = TOY_ONTOLOGY.replace("[Term]\nid: HP:0002000\n", "[Term]\nid: HP:0002001\nname: Both\nis_a: HP:0001939 ! b\nis_a: HP:0000707 ! a\nis_a: HP:0000005 ! outside\n\n[Term]\nid: HP:0002000\n")
    _pairs, terms, _counted = read_toy(script, ontology=both, annotations=annotations_of(*TOY_ROWS, ("5236", "PGM1", "HP:0002001", "Both", "-", "OMIM:614921")))
    assert [row[2] for row in terms if row[0] == "HP:0002001"] == ["HP:0000707;HP:0001939"], "in the order of the identifiers, and the parent in the branch of inheritance is not one"


def test_a_loop_in_an_ontology_ends_and_does_not_run_for_ever(script):
    above = script.ancestors_of({"A": ("B",), "B": ("A",), "C": ("A",)})
    assert above("C") == {"A", "B"} and above("A") <= {"A", "B"}
    assert script.ancestors_of({"A": (), "B": ("A",), "C": ("A", "B")})("C") == {"A", "B"}, "the terms above a term, whatever the number of steps, once each"


def made_up_phenotype(script, inputs: Path, tmp_path: Path, monkeypatch, ontology: str = TOY_ONTOLOGY, annotations: str = TOY_ANNOTATIONS, tamper: dict | None = None):
    """The script pointed at the folders of a test, with the two files of the HPO made up as above and a session that gives each of them once (`tamper` gives other bytes for a file than the ones its hash is of)."""
    monkeypatch.setattr(script.time, "sleep", lambda _seconds: None)
    (inputs / "library").mkdir(exist_ok=True)
    (inputs / "library" / "gene_universe.csv").write_text("hgnc_symbol\n" + "\n".join(sorted(THE_UNIVERSE)) + "\n", encoding="utf-8")
    files = {script.HPO_ONTOLOGY: ontology.encode("utf-8"), script.HPO_ANNOTATIONS: annotations.encode("utf-8")}
    urls = {name: f"https://made.up/hpo/{name}" for name in files}
    sources = {name: (urls[name], len(files[name]), script.sha256_bytes(files[name])) for name in files}
    monkeypatch.setattr(script, "HPO_SOURCES", sources)
    served = {**files, **(tamper or {})}
    session = Files({urls[name]: [Download(200, served[name])] for name in files})
    monkeypatch.setitem(sys.modules, "requests", types.SimpleNamespace(Session=lambda: session))
    return types.SimpleNamespace(session=session, urls=urls, files=files, work=tmp_path / "work", sources=sources)


@pytest.fixture
def a_phenotype_run(script, folders_of_its_own, tmp_path, monkeypatch):
    return made_up_phenotype(script, folders_of_its_own, tmp_path, monkeypatch)


def test_the_two_files_are_fetched_once_kept_in_the_work_folder_and_the_two_tables_and_their_records_are_written(script, a_phenotype_run, capsys):
    run = a_phenotype_run
    assert script.phenotype(run.work) == 0
    assert run.session.asked == [run.urls[script.HPO_ONTOLOGY], run.urls[script.HPO_ANNOTATIONS]], "each file was asked for once, the ontology first"
    assert run.session.headers["User-Agent"] == script.CLIENT and "@" not in script.CLIENT
    assert sorted(path.name for path in run.work.iterdir()) == sorted(run.sources), "both files are kept in the work folder, and no half-fetched file is left"
    assert rows_of(script.INPUTS / script.HPO_GENE_TERMS_FILE) == [script.HPO_GENE_TERMS_HEADER, *PAIRS_BY_HAND]
    assert rows_of(script.INPUTS / script.HPO_TERMS_FILE) == [script.HPO_TERMS_HEADER, *TERMS_BY_HAND]
    records = {entry["path"]: entry for entry in script.read_records()}
    for path in script.THE_FILES["phenotype"]:
        data = (script.INPUTS / path).read_bytes()
        record = records[path]
        assert (record["bytes"], record["sha256"], record["kind"]) == (len(data), script.sha256_bytes(data), "fetched")
        assert record["origin"]["read"] == [{"url": run.sources[name][0], "bytes": run.sources[name][1], "sha256": run.sources[name][2]} for name in (script.HPO_ONTOLOGY, script.HPO_ANNOTATIONS)]
        assert record["origin"]["release"] == script.HPO_RELEASE == record["upstream"]["release"] and record["upstream"]["source"] == script.HPO_SOURCE_NAME
        assert record["origin"]["licence"] == script.HPO_LICENCE and record["origin"]["checks"] == COUNTED_BY_HAND
    pairs, terms = (records[path]["origin"] for path in script.THE_FILES["phenotype"])
    assert (pairs["asked_for"], pairs["answered"]) == (8, 4), "the rows read, and the pairs they made"
    assert (terms["asked_for"], terms["answered"]) == (6, 5), "the terms of the branch, and the terms that some gene shows"
    said = capsys.readouterr().out
    assert "read 8 annotations; 5 are of a term of the branch of phenotypic abnormalities and a gene of this package, which make 4 pairs of 3 genes and 5 terms" in said
    assert "annotation rows read: 8; of them to an obsolete term: 1" in said and "terms of the branch that no gene is annotated to: 1" in said, "what was counted is said in the output of the run as well"
    assert {entry["path"] for entry in script.read_records()} >= {script.CATALOGUE_FILE, script.METABOLITE_FILE, script.RESCUE_FILE}, "the records of the other files are kept"


def test_a_second_phenotype_run_uses_the_files_it_already_has_and_writes_the_same_bytes(script, a_phenotype_run):
    run = a_phenotype_run
    script.phenotype(run.work)
    first = {path: (script.INPUTS / path).read_bytes() for path in script.THE_FILES["phenotype"]}
    asked = list(run.session.asked)
    script.phenotype(run.work)
    assert run.session.asked == asked, "nothing is fetched again"
    assert {path: (script.INPUTS / path).read_bytes() for path in script.THE_FILES["phenotype"]} == first


def test_the_manifest_of_the_inputs_disagrees_after_a_phenotype_run_until_it_is_vendored_again(script, a_phenotype_run, capsys):
    script.phenotype(a_phenotype_run.work)
    capsys.readouterr()
    assert script.check("phenotype") == 1
    out = capsys.readouterr().out
    assert "does not agree" in out and "vendor_v8_inputs.py" in out


def test_a_file_that_is_not_the_one_the_release_gives_stops_the_run_before_it_is_read_and_is_not_kept(script, folders_of_its_own, tmp_path, monkeypatch):
    run = made_up_phenotype(script, folders_of_its_own, tmp_path, monkeypatch, tamper={"genes_to_phenotype.txt": b"another file, of the same name"})
    before = {path: (script.INPUTS / path).read_bytes() for path in script.THE_FILES["phenotype"]}
    with pytest.raises(SystemExit) as stopped:
        script.phenotype(run.work)
    message = str(stopped.value)
    assert run.urls[script.HPO_ANNOTATIONS] in message and "is known to give" in message and "nothing was read" in message
    assert not (run.work / script.HPO_ANNOTATIONS).exists(), "what came was not kept"
    assert {path: (script.INPUTS / path).read_bytes() for path in script.THE_FILES["phenotype"]} == before, "the tables were not touched"


@pytest.mark.parametrize("header, says", [("data-version: hp/releases/2026-08-01\n", "says it is hp/releases/2026-08-01"), ("ontology: hp\n", "says it is nothing")])
def test_an_ontology_that_says_it_is_another_release_than_the_one_pinned_stops_the_run(script, folders_of_its_own, tmp_path, monkeypatch, header, says):
    """The hash decides which file it is. What the file says of itself is the second check, and the record keeps the release it asked for."""
    other = TOY_ONTOLOGY.replace("data-version: hp/releases/2026-09-01\n", header)
    run = made_up_phenotype(script, folders_of_its_own, tmp_path, monkeypatch, ontology=other)
    before = {path: (script.INPUTS / path).read_bytes() for path in script.THE_FILES["phenotype"]}
    with pytest.raises(SystemExit) as stopped:
        script.phenotype(run.work)
    assert says in str(stopped.value) and f"is {script.HPO_DATA_VERSION}" in str(stopped.value) and "nothing was read" in str(stopped.value)
    assert {path: (script.INPUTS / path).read_bytes() for path in script.THE_FILES["phenotype"]} == before, "the tables were not touched"


def test_a_phenotype_run_needs_a_work_folder_outside_the_repository_and_the_command_line_reaches_it(script, a_phenotype_run, monkeypatch):
    with pytest.raises(SystemExit) as stopped:
        script.main(["phenotype"])
    assert stopped.value.code == 2
    assert script.main(["phenotype", "--work", str(a_phenotype_run.work)]) == 0 and sorted(path.name for path in a_phenotype_run.work.iterdir()) == sorted(a_phenotype_run.sources)


def test_every_file_of_the_phenotype_tables_is_pinned_by_a_release_and_by_a_size_and_a_hash(script):
    sources = script.HPO_SOURCES
    assert set(sources) == {script.HPO_ONTOLOGY, script.HPO_ANNOTATIONS}
    assert all(url == f"https://github.com/obophenotype/human-phenotype-ontology/releases/download/{script.HPO_TAG}/{name}" and size > 0 and re.fullmatch(r"[0-9a-f]{64}", sha)
               for name, (url, size, sha) in sources.items())
    assert len({sha for _url, _size, sha in sources.values()}) == 2 and "/latest/" not in "".join(url for url, _size, _sha in sources.values()), "a release, and not the latest"
    assert re.fullmatch(r"v\d{4}-\d{2}-\d{2}", script.HPO_TAG) and script.HPO_DATA_VERSION == f"hp/releases/{script.HPO_TAG[1:]}"
    assert script.HPO_TAG in script.HPO_RELEASE and script.HPO_DATA_VERSION in script.HPO_RELEASE


def test_each_record_of_a_phenotype_table_names_the_two_files_it_was_made_from_by_address_size_and_hash_and_they_are_the_files_the_script_pins(script):
    records = {entry["path"]: entry for entry in script.read_records()}
    names = (script.HPO_ONTOLOGY, script.HPO_ANNOTATIONS)
    for path in script.THE_FILES["phenotype"]:
        origin = records[path]["origin"]
        assert [item["url"] for item in origin["read"]] == [script.HPO_SOURCES[name][0] for name in names], path
        assert all((item["bytes"], item["sha256"]) == tuple(script.HPO_SOURCES[name][1:]) for item, name in zip(origin["read"], names)), path
        assert origin["release"] == script.HPO_RELEASE and origin["url"] == script.HPO_SOURCES[script.HPO_ANNOTATIONS][0] and origin["retrieved"][:2] == "20"
        assert records[path]["upstream"]["source"] == script.HPO_SOURCE_NAME


def test_the_record_says_under_what_licence_the_tables_are_kept_and_what_the_conditions_of_it_are(script):
    licence = " ".join(script.HPO_LICENCE.split())
    for words in ("https://hpo.jax.org/app/license", "acknowledged and cited", "the release is shown wherever its files are displayed", "neither the content of the files nor the relations in them is altered",
                  "kept as released", "a part of the release"):
        assert words in licence, words
    assert all(entry["origin"]["licence"] == script.HPO_LICENCE for entry in script.read_records() if entry["path"] in script.THE_FILES["phenotype"])


def test_the_name_the_script_gives_the_source_of_the_phenotype_tables_is_the_name_of_the_package(script):
    from rp8 import resources

    assert script.HPO_SOURCE_NAME == resources.IN_THE_INPUTS[resources.HPO]


def test_the_counts_of_the_phenotype_records_agree_with_one_another_and_with_the_tables_that_were_written(script):
    records = {entry["path"]: entry for entry in script.read_records()}
    pairs, terms = (records[path]["origin"] for path in script.THE_FILES["phenotype"])
    pair_rows, term_rows = (rows_of(paths.INPUTS / path)[1:] for path in script.THE_FILES["phenotype"])
    assert pairs["checks"] == terms["checks"] and list(pairs["checks"]) == sorted(script.HPO_COUNTED), "one reading made both tables, and the record keeps its counts in the order of the keys"
    counted = pairs["checks"]
    assert len(pair_rows) == pairs["answered"] == counted["pairs of a gene and a term"] and len(term_rows) == terms["answered"]
    assert pairs["asked_for"] == counted["annotation rows read"] and terms["asked_for"] == counted["terms of the branch"]
    assert counted["terms of the branch"] - counted["terms of the branch that no gene is annotated to"] == len(term_rows)
    assert len({gene for gene, _term in pair_rows}) == counted["genes with a feature in the table"]
    assert (counted["of them to an obsolete term"] + counted["of them to a term outside the branch of phenotypic abnormalities"] + counted["of them for a gene that is not in this package"]
            + counted["of them used"]) == counted["annotation rows read"], "every annotation that was read is in one of the four"
    assert counted["of them used"] >= counted["pairs of a gene and a term"], "the same pair is given by more than one disease"


def test_the_phenotype_tables_that_were_fetched_are_recounted_by_a_second_reading_that_shares_no_code_with_the_script(script):
    """The tables say, for each term, how many genes show it or a term below it, and its weight. Nothing here calls the script's own propagation: the parents the table lists are walked again."""
    pairs, terms = (rows_of(paths.INPUTS / path) for path in script.THE_FILES["phenotype"])
    assert pairs[0] == script.HPO_GENE_TERMS_HEADER and terms[0] == script.HPO_TERMS_HEADER
    pairs, terms = pairs[1:], terms[1:]
    universe = script.universe_symbols()
    assert pairs == sorted(pairs) and len({tuple(pair) for pair in pairs}) == len(pairs) and all(gene in universe for gene, _term in pairs), "in order, once each, and genes of this package"
    assert [row[0] for row in terms] == sorted(row[0] for row in terms) and len({row[0] for row in terms}) == len(terms)
    parent_ids = {row[0]: [parent for parent in row[2].split(";") if parent] for row in terms}
    assert all(re.fullmatch(r"HP:\d{7}", term) for term in parent_ids) and "HP:0000118" not in parent_ids, "the root of the branch is not a term of it"
    assert all(set(found) <= set(parent_ids) for found in parent_ids.values()), "every parent of a term is a term of the table, because a gene that shows a term shows what it is a kind of"
    assert all(list(found) == sorted(found) for found in parent_ids.values())

    def above(term: str) -> set[str]:
        seen, queue = set(), list(parent_ids[term])
        while queue:
            parent = queue.pop()
            if parent not in seen:
                seen.add(parent)
                queue.extend(parent_ids[parent])
        return seen

    genes_of: dict[str, set[str]] = collections.defaultdict(set)
    for gene, term in pairs:
        assert term in parent_ids, f"{term} is the term of a pair and is not in the table of terms"
        for each in {term} | above(term):
            genes_of[each].add(gene)
    population = len({gene for gene, _term in pairs})
    assert set(genes_of) == set(parent_ids), "every term of the table is shown by some gene, and every term that some gene shows is in the table"
    for term, _name, _parents, genes, weight in terms:
        assert len(genes_of[term]) == int(genes) >= 1, term
        exact = 1_000_000 * math.log(population / int(genes))
        assert int(weight) == round(exact), term
        assert abs(exact % 1 - 0.5) > 1e-6, f"{term}: a weight this near a rounding boundary could come out differently on another machine"


def test_the_figures_the_script_quotes_of_the_phenotype_tables_are_the_ones_of_its_records(script):
    records = {entry["path"]: entry for entry in script.read_records()}
    pairs, terms = (records[path]["origin"] for path in script.THE_FILES["phenotype"])
    doc = " ".join(script.__doc__.split())
    quoted = [f"({pairs['asked_for']:,} rows)", f"({terms['asked_for']:,} terms)", f"the {pairs['checks']['genes the file names that are not in this package']} genes the file names that the package does not have",
              f"({pairs['answered']:,} pairs of {pairs['checks']['genes with a feature in the table']:,} genes)", f"annotated to ({terms['answered']:,})"]
    assert all(figure in doc for figure in quoted), [figure for figure in quoted if figure not in doc]
    assert "phenotype --work FOLDER" in script.__doc__ and "phenotype --check" in script.__doc__ and script.HPO_TAG in script.__doc__
