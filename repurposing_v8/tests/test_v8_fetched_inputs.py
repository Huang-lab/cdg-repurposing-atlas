"""The script that fetched the structure keys and the genetic rescue table, and the records that say what it asked for.

Nothing is fetched here: no test reaches a network. The script is given a made-up session that answers as PubChem does (a CSV of what it knows, an empty answer for what it does not, a refusal when it is busy)
or as the Alliance does (two large files, the second after a refusal), and what it asks for is compared with what the inputs of this package hold now, so that a catalogue or a model that has changed
since the keys were fetched shows up here and not as a gap in the look-alikes. The rules that turn the Alliance's genetic interactions into a table of which human gene rescues which are tested on a few made-up
lines of its two files, each rule on the line that tests it.
The script lives beside the packages and not in this one, so these checks are skipped where it is not (a copy of this package on its own).
"""
from __future__ import annotations

import csv
import gzip
import importlib.util
import io
import json
import os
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
    from_where = {script.CATALOGUE_FILE: pubchem, script.METABOLITE_FILE: pubchem, script.RESCUE_FILE: alliance}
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
    for name in (script.CATALOGUE_FILE, script.METABOLITE_FILE, script.RESCUE_FILE):
        (inputs / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(paths.INPUTS / name, inputs / name)
    shutil.copy(paths.INPUTS_MANIFEST, inputs / "INPUTS_MANIFEST.json")
    shutil.copy(script.RECORDS, tmp_path / "v8_fetched_inputs.json")
    monkeypatch.setattr(script, "INPUTS", inputs)
    monkeypatch.setattr(script, "RECORDS", tmp_path / "v8_fetched_inputs.json")
    monkeypatch.setattr(script, "MANIFEST", inputs / "INPUTS_MANIFEST.json")
    return inputs


@pytest.mark.parametrize("what, name", [("structures", "structure keys"), ("rescue", "genetic rescue table")])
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
        self.answers, self.asked, self.headers = answers, [], {}

    def get(self, url, stream=False, timeout=None):
        self.asked.append(url)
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
