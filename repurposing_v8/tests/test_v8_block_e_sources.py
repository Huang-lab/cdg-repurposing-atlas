"""The tables that the answer list built after the freeze is made from: how the script reads each of its five sources, and the tables this package holds.

Nothing is fetched here: no test reaches a network. Each reader is given a few made-up lines in the format of its source, each rule on the line that tests it. The dump of DrugCentral is a dump of PostgreSQL in its
custom format, which is written here byte by byte as `pg_dump` writes it (a header, a table of contents, the data of each table in blocks that are compressed), so that the reader is tested on a file it has to
parse and not on a function it is handed. The whole run is given made-up files of every source, under the addresses and the pins of made-up files, and the tables and records it writes are worked out by hand.
Then the pins, the records and the tables that this package holds are checked against one another and against the builder that reads them.
The script lives beside the packages and not in this one, so these checks are skipped where it is not (a copy of this package on its own).
"""
from __future__ import annotations

import csv
import datetime
import gzip
import importlib.util
import io
import json
import os
import re
import shutil
import sys
import types
import zlib
from pathlib import Path

import pytest

from rp8 import paths
from rp8.benchmark import block_e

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


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A dump of PostgreSQL in its custom format, written the way pg_dump writes it
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def pg_int(value: int, size: int = 4) -> bytes:
    """An integer as the dump writes it: a byte that says whether it is negative, then the bytes of its size, the least significant first."""
    return bytes([1 if value < 0 else 0]) + abs(value).to_bytes(size, "little")


def pg_string(text: str | None, size: int = 4) -> bytes:
    """A string as the dump writes it: its length in bytes as an integer (-1 for no string at all) and then the bytes."""
    if text is None:
        return pg_int(-1, size)
    raw = text.encode("utf-8")
    return pg_int(len(raw), size) + raw


def data_table(tag: str, columns: list[str], rows: list[list[str]], namespace: str = "public", **more) -> dict:
    """An entry of the dump that holds the rows of a table: the rows as the text of a COPY writes them (so a null is `\\N` and a tab inside a value is `\\t`), which a dump ends with `\\.` and two empty lines."""
    return {"tag": tag, "desc": "TABLE DATA", "namespace": namespace, "columns": columns, "rows": rows, **more}


def dump_bytes(entries: list[dict], version=(1, 15, 0), compression: int = 1, kind: int = 1, piece: int = 0, closing: bytes = b"\x03") -> bytes:
    """The bytes of a dump. `piece` is how many bytes a block of data is written in at the most (all in one where it is 0), so that a row can stand across two of them."""
    size, offset_size = 4, 8
    out = b"PGDMP" + bytes(version) + bytes([size, offset_size, kind, compression])
    for value in (7, 8, 9, 10, 11, 126, 0):
        out += pg_int(value, size)                                  # when the dump was made
    for text in ("a_database", "16.15 (Debian)", "16.15 (Debian)"):
        out += pg_string(text, size)
    out += pg_int(len(entries), size)
    for number, entry in enumerate(entries, 1):
        has_data = entry["desc"] == "TABLE DATA"
        out += pg_int(number, size) + pg_int(1 if has_data else 0, size)
        for text in ("1259", "859156", entry["tag"], entry["desc"]):
            out += pg_string(text, size)
        out += pg_int(3 if has_data else 2, size)
        copy = f"COPY {entry['namespace']}.{entry['tag']} ({', '.join(entry['columns'])}) FROM stdin;\n" if has_data else None
        for text in ("", "", copy, entry["namespace"], "", "heap"):
            out += pg_string(text, size)
        if version >= (1, 16, 0):
            out += pg_int(114, size)                                # the kind of relation (the letter r), which version 1.16 added
        out += pg_string("root", size) + pg_string("false", size)
        for dependency in ("1259", "1260") if has_data else ():
            out += pg_string(dependency, size)                      # the entries this one depends on, and then no string
        out += pg_string(None, size)
        out += bytes([1 if has_data else 3]) + (0).to_bytes(offset_size, "little")
    for number, entry in enumerate(entries, 1):
        if entry["desc"] != "TABLE DATA":
            continue
        out += b"\x01" + pg_int(number, size)
        if "bytes" in entry:
            body = entry["bytes"]
        else:
            text = entry.get("text")
            raw = (text if text is not None else "".join("\t".join(row) + "\n" for row in entry["rows"]) + "\\.\n\n\n").encode("utf-8")
            body = zlib.compress(raw) if compression else raw
        for start in range(0, len(body), piece or len(body) or 1):
            chunk = body[start:start + (piece or len(body))]
            out += pg_int(len(chunk), size) + chunk
        out += pg_int(0, size)
    return out + closing


def write_dump(path: Path, entries: list[dict], **format) -> Path:
    path.write_bytes(dump_bytes(entries, **format))
    return path


STRUCTURES = data_table("structures", ["cd_id", "id", "name", "inchikey", "status"], [["101", "1", "alpha", "AAAAAAAAAAAAAA-AAAAAAAAAA-N", "x"], ["102", "2", "beta\\tsodium", "\\N", "x"]])
IDENTIFIERS = data_table("identifier", ["id", "identifier", "id_type", "struct_id", "parent_match"], [["1", "CHEMBL25", "ChEMBL_ID", "1", "f"]])
A_TABLE_NOBODY_ASKED_FOR = data_table("pharma_class", ["id", "name"], [[str(n), "a class of drugs " * 5] for n in range(60)], bytes=b"\xff" * 300)      # not a stream that can be inflated: only a reader that skips it gets by
WANTED = {"structures": ("name", "id", "inchikey"), "identifier": ("identifier", "struct_id")}
THE_ROWS = {"structures": [{"name": "alpha", "id": "1", "inchikey": "AAAAAAAAAAAAAA-AAAAAAAAAA-N"}, {"name": "beta\tsodium", "id": "2", "inchikey": ""}],
            "identifier": [{"identifier": "CHEMBL25", "struct_id": "1"}]}
STANDARD = [{"tag": "structures", "desc": "TABLE", "namespace": "public"}, STRUCTURES, A_TABLE_NOBODY_ASKED_FOR,
            data_table("structures", ["id", "name", "inchikey"], [["9", "a table of the same name in another schema", "ZZZZZZZZZZZZZZ-AAAAAAAAAA-N"]], namespace="stage"), IDENTIFIERS]


@pytest.mark.parametrize("version, compression, piece", [((1, 15, 0), 1, 0), ((1, 15, 0), 1, 7), ((1, 15, 0), 0, 5), ((1, 16, 0), 1, 13), ((1, 16, 0), 0, 0)])
def test_a_dump_is_read_for_the_tables_and_the_columns_asked_for_whatever_way_it_is_compressed_and_cut_into_blocks(script, tmp_path, version, compression, piece):
    path = write_dump(tmp_path / "a.pgdump", STANDARD, version=version, compression=compression, piece=piece)
    found, header = script.dump_tables(path, WANTED)
    assert found == THE_ROWS, "the columns asked for, in the order they were asked for; a null is empty and a tab that was written as an escape is a tab; no row of another schema; the table nobody asked for is skipped unread"
    assert header == {"version": version, "compression": compression, "database": "a_database", "server": "16.15 (Debian)", "pg_dump": "16.15 (Debian)"}


def test_the_data_of_a_dump_may_end_with_no_empty_line_after_its_marker_or_hold_no_rows(script, tmp_path):
    cases = [{**STRUCTURES, "text": "1\t1\talpha\tAAAAAAAAAAAAAA-AAAAAAAAAA-N\tx\n\\.\n"}, {**STRUCTURES, "text": "\\.\n\n\n"}, {**STRUCTURES, "text": "\\.\n"}]
    for entry, rows in zip(cases, ([{"name": "alpha", "id": "1", "inchikey": "AAAAAAAAAAAAAA-AAAAAAAAAA-N"}], [], [])):
        path = write_dump(tmp_path / "a.pgdump", [entry, IDENTIFIERS])
        assert script.dump_tables(path, WANTED)[0]["structures"] == rows


def test_a_row_that_stands_across_two_blocks_of_a_dump_is_one_row(script, tmp_path):
    rows = [[str(n), str(n), f"name {n}", "", "x"] for n in range(400)]
    path = write_dump(tmp_path / "a.pgdump", [data_table("structures", ["cd_id", "id", "name", "inchikey", "status"], rows), IDENTIFIERS], compression=0, piece=37)
    found = script.dump_tables(path, WANTED)[0]["structures"]
    assert [row["name"] for row in found] == [f"name {n}" for n in range(400)] and all(row["inchikey"] == "" for row in found)


def test_a_table_that_is_asked_for_twice_in_two_schemas_is_the_one_of_the_public_schema(script, tmp_path):
    path = write_dump(tmp_path / "a.pgdump", [data_table("identifier", ["identifier", "struct_id"], [["CHEMBL1", "1"]], namespace="stage"), data_table("identifier", ["identifier", "struct_id"], [["CHEMBL2", "2"]])])
    assert script.dump_tables(path, {"identifier": ("identifier", "struct_id")})[0] == {"identifier": [{"identifier": "CHEMBL2", "struct_id": "2"}]}


@pytest.mark.parametrize("text, value", [
    ("\\N", ""), ("plain", "plain"), ("", ""), ("a\\tb", "a\tb"), ("a\\nb", "a\nb"), ("a\\rb", "a\rb"), ("back\\\\slash", "back\\slash"), ("\\b\\f\\v", "\b\f\v"),
    ("\\\\N", "\\N"),                                       # a backslash and an N, which is not a null
    ("a\\qb", "a\\qb"),                                     # an escape the reader does not know is kept as it was written (a dump does not write one)
])
def test_a_value_of_the_text_a_dump_writes_a_table_in_is_what_it_stands_for(script, text, value):
    assert script.copy_value(text) == value


@pytest.mark.parametrize("what, make, says", [
    ("not a dump", lambda: b"this is not a dump of anything at all", "not a dump of PostgreSQL"),
    ("version 1.14", lambda: dump_bytes(STANDARD, version=(1, 14, 0)), "versions 1.15 and 1.16 of the archive"),
    ("version 1.17", lambda: dump_bytes(STANDARD, version=(1, 17, 0)), "this dump is version 1.17"),
    ("a dump that is a tar", lambda: dump_bytes(STANDARD, kind=3), "of kind 3"),
    ("blocks compressed with something else", lambda: dump_bytes(STANDARD, compression=2), "does not know (it reads none and gzip)"),
    ("a table that is not in the dump", lambda: dump_bytes([STRUCTURES]), "the dump has no table identifier"),
    ("a column the table does not have", lambda: dump_bytes([data_table("structures", ["id", "name"], [["1", "a"]]), IDENTIFIERS]), "the table structures of the dump has no column inchikey"),
    ("a row with another number of values", lambda: dump_bytes([{**STRUCTURES, "text": "1\t1\talpha\tAAAA\n\\.\n\n\n"}, IDENTIFIERS]), "has 4 values and the table has 5 columns"),
    ("rows with no marker that ends them", lambda: dump_bytes([{**STRUCTURES, "text": "1\t1\talpha\tAAAA\tx\n"}, IDENTIFIERS]), "does not end where the dump says it does"),
    ("a row that is not ended", lambda: dump_bytes([{**STRUCTURES, "text": "1\t1\talpha\tAAAA\tx\n\\.\n\n\nrow after the end"}, IDENTIFIERS]), "does not end where the dump says it does"),
    ("rows after the marker", lambda: dump_bytes([{**STRUCTURES, "text": "1\t1\talpha\tAAAA\tx\n\\.\n\nanother row\n"}, IDENTIFIERS]), "goes on after its end marker"),
])
def test_a_dump_that_is_not_the_dump_the_reader_knows_stops_the_run_and_says_what_it_found(script, tmp_path, what, make, says):
    path = tmp_path / "a.pgdump"
    path.write_bytes(make())
    with pytest.raises(SystemExit) as stopped:
        script.dump_tables(path, WANTED)
    assert says in str(stopped.value), what


def test_a_row_of_a_dump_that_is_not_text_stops_the_run_and_so_does_a_dump_that_is_cut_short(script, tmp_path):
    path = write_dump(tmp_path / "a.pgdump", [{**STRUCTURES, "bytes": b"1\t1\talpha\t\xff\tx\n\\.\n\n\n"}, IDENTIFIERS], compression=0)
    with pytest.raises(UnicodeDecodeError):
        script.dump_tables(path, WANTED)
    whole = dump_bytes(STANDARD)
    for cut in (30, 120, len(whole) // 2, len(whole) - 40):
        path.write_bytes(whole[:cut])
        with pytest.raises((EOFError, SystemExit)):
            script.dump_tables(path, WANTED)


def test_a_number_sorts_as_a_number_and_anything_else_after_the_numbers(script):
    assert sorted(["10", "9", "x2", "100", "a", "0"], key=script.number_first) == ["0", "9", "10", "100", "a", "x2"]
    assert sorted(["HGNC:10", "HGNC:9"], key=lambda text: script.number_first(text.removeprefix("HGNC:"))) == ["HGNC:9", "HGNC:10"]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# DrugCentral, MeDIC, Orphanet, MONDO, HGNC: what each reader keeps, on rows that are made up
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def rows(columns: str, *lines: str) -> list[dict[str, str]]:
    """Rows of a table as the dump reader gives them, from the columns and the values written with a bar between them."""
    names = columns.split()
    return [dict(zip(names, line.split("|"))) for line in lines]


DC = {
    "structures": rows("id name inchikey", "10|gamma|", "1|alpha|AAAAAAAAAAAAAA-AAAAAAAAAA-N", "2|beta sodium|BBBBBBBBBBBBBB-AAAAAAAAAA-N"),
    "approval": rows("struct_id type", "1|FDA", "1|", "1|EMA", "1|FDA", "2|PMDA", "10|"),
    "struct2atc": rows("struct_id atc_code", "1|N02BA01", "1|", "1|A10BA02", "10|"),
    # parent_id numbers a row of parentmol and not a structure. The molecule 10 is alpha (the structure 1) and the structure 10 is gamma, which has nothing to do with it: the number alone says nothing.
    # The molecule 1 is one that no structure of the catalogue is, and the molecule 9 has no InChIKey. The molecule 11 is alpha again, so that a structure that is its own molecule is not its own parent.
    "struct2parent": rows("struct_id parent_id", "2|10", "2|", "2|1", "2|9", "1|11"),
    "parentmol": rows("cd_id inchikey", "10|AAAAAAAAAAAAAA-AAAAAAAAAA-N", "1|ZZZZZZZZZZZZZZ-AAAAAAAAAA-N", "9|", "11|AAAAAAAAAAAAAA-AAAAAAAAAA-N"),
    "identifier": rows("identifier id_type struct_id", "CHEMBL25|ChEMBL_ID|1", "2244|PUBCHEM_CID|1", "15365|CHEBI|1", "DB00945|DRUGBANK_ID|1", "CHEMBL99|ChEMBL_ID|2", "CHEMBL7|ChEMBL_ID|404", "|PUBCHEM_CID|10"),
    "omop_relationship": rows("struct_id concept_id relationship_name concept_name umls_cui snomed_conceptid", "1|20|indication|disease b|C0000002|222", "1|3|indication|disease a|C0000001|", "1|3|indication|disease a|C0000001|",
                              "2|3|contraindication|disease a|C0000001|", "10|5|off-label use|disease e||"),
}
DC_INDICATIONS = [["1", "3", "indication", "disease a", "C0000001", ""], ["1", "20", "indication", "disease b", "C0000002", "222"], ["2", "3", "contraindication", "disease a", "C0000001", ""],
                  ["10", "5", "off-label use", "disease e", "", ""]]
DC_DRUGS = [["1", "alpha", "AAAAAAAAAAAAAA-AAAAAAAAAA-N", "", "EMA;FDA", "A10BA02;N02BA01", "CHEMBL25", "2244", "CHEBI:15365"], ["2", "beta sodium", "BBBBBBBBBBBBBB-AAAAAAAAAA-N", "1", "PMDA", "", "CHEMBL99", "", ""],
            ["10", "gamma", "", "", "", "", "", "", ""]]


def test_what_drugcentral_says_is_kept_whole_and_in_the_order_of_the_numbers_and_nothing_is_chosen(script):
    indications, drugs, counts = script.drugcentral_tables(DC)
    assert indications == DC_INDICATIONS, "a row said twice is one row, a contraindication and an off-label use are kept, and the rows go by the number of the structure and then of the concept"
    assert drugs == DC_DRUGS, "each structure with its approvals, its classes, the structures it is a form of and its identifiers, each list sorted and joined by a semicolon; the structure with the number 10 is after the one with 2"
    assert counts == {"identifiers of kind chembl": 2, "identifiers of kind pubchem": 1, "identifiers of kind chebi": 1, "identifiers of a structure that the dump does not list": 1, "structures": 3,
                      "links of a structure to the molecule it is a form of": 4, "of them to a molecule that is a structure of the catalogue": 1,
                      "rows that say what a drug is indicated for, is contraindicated in or is used for off the label": 4, "of them that say indication": 2}


def test_a_structure_is_a_form_of_the_structure_that_has_the_inchikey_of_its_parent_molecule_and_not_of_the_one_that_has_the_number_of_it(script):
    """The first reading of this script took the number of a parent molecule for the number of a structure, and so gave a salt a parent that had only the number in common with it:
    in this made-up dump the molecule 10 is alpha and the structure 10 is gamma, and beta sodium is a form of alpha. In the dump of DrugCentral the same reading made tetrabenazine a form of anileridine."""
    assert script.parent_structures(DC, {}) == {"2": {"1"}}


def test_a_parent_molecule_that_no_structure_is_or_that_has_no_inchikey_gives_no_parent_and_a_structure_is_not_its_own_parent_and_each_is_counted(script):
    counts: dict[str, int] = {}
    assert script.parent_structures({**DC, "struct2parent": rows("struct_id parent_id", "2|1", "2|9", "1|11")}, counts) == {}
    assert counts == {"links of a structure to the molecule it is a form of": 3, "of them to a molecule that is a structure of the catalogue": 0}, "the molecule 1 is no structure, the molecule 9 has no InChIKey, and the molecule 11 is the structure itself"


def test_a_parent_molecule_that_the_dump_does_not_hold_stops_the_run_because_the_dump_breaks_its_own_foreign_key(script):
    with pytest.raises(SystemExit) as stopped:
        script.drugcentral_tables({**DC, "struct2parent": rows("struct_id parent_id", "2|10", "2|77")})
    assert "the molecule 77, which parentmol does not hold" in str(stopped.value) and "nothing was written" in str(stopped.value)


def test_the_script_reads_the_table_of_parent_molecules_from_the_dump(script):
    assert script.DUMP_TABLES["parentmol"] == ("cd_id", "inchikey") and script.DUMP_TABLES["struct2parent"] == ("struct_id", "parent_id")


def test_a_chebi_identifier_of_drugcentral_is_written_with_its_prefix_and_the_other_kinds_of_identifier_are_not_kept(script):
    tables = {**DC, "identifier": rows("identifier id_type struct_id", "15365|CHEBI|1", "CHEBI:15366|CHEBI|1", "DB1|DRUGBANK_ID|1", "X|UNII|1", "2|INN_ID|1")}
    drugs = script.drugcentral_tables(tables)[1]
    assert drugs[0][6:] == ["", "", "CHEBI:15365;CHEBI:15366"]


def test_the_identifiers_of_a_structure_are_sorted_as_numbers_where_they_are_numbers(script):
    tables = {**DC, "identifier": rows("identifier id_type struct_id", "CHEMBL20|ChEMBL_ID|1", "CHEMBL3|ChEMBL_ID|1", "20|PUBCHEM_CID|1", "3|PUBCHEM_CID|1", "CHEBI:20|CHEBI|1", "CHEBI:3|CHEBI|1")}
    assert script.drugcentral_tables(tables)[1][0][6:] == ["CHEMBL20;CHEMBL3", "3;20", "CHEBI:3;CHEBI:20"], "a ChEMBL identifier is text and the others are numbers"


def test_an_identifier_of_drugcentral_that_has_a_space_after_it_is_the_identifier(script):
    tables = {**DC, "omop_relationship": rows("struct_id concept_id relationship_name concept_name umls_cui snomed_conceptid", "1|3|indication|disease a|C0000001 | 222 "),
              "identifier": rows("identifier id_type struct_id", "CHEMBL25 |ChEMBL_ID|1", " 2244|PUBCHEM_CID|1", "  |CHEBI|1")}
    indications, drugs, counts = script.drugcentral_tables(tables)
    assert indications == [["1", "3", "indication", "disease a", "C0000001", "222"]] and drugs[0][6:] == ["CHEMBL25", "2244", ""], "one that is nothing but spaces is no identifier"
    assert counts["identifiers of kind chembl"] == 1 and counts["identifiers of kind pubchem"] == 1 and counts["identifiers of kind chebi"] == 0


def test_a_dump_with_no_identifier_of_a_kind_says_that_it_has_none_and_does_not_leave_the_count_out(script):
    counts = script.drugcentral_tables({**DC, "identifier": []})[2]
    assert counts["identifiers of kind chembl"] == counts["identifiers of kind pubchem"] == counts["identifiers of kind chebi"] == 0


MEDIC_NODES = [
    {"id": "UNII:Q1", "name": "beta", "category": "biolink:ChemicalEntity", "xref": ["CHEBI:20,3", "PUBCHEM.COMPOUND:30, 4", "CHEMBL.COMPOUND:CHEMBL9,CHEMBL10,CHEMBL9", "PUBCHEM.COMPOUND:"]},
    {"id": "CHEBI:15365", "name": "alpha", "category": ["biolink:Drug"], "xref": ["CHEMBL.COMPOUND:CHEMBL25", "PUBCHEM.COMPOUND:2244", "DRUGBANK:DB00945"]},
    {"id": "MONDO:1", "name": "disease one", "category": ["biolink:Disease"]},
    {"id": "X:1", "name": "something else"},
]
MEDIC_EDGES = [
    {"subject": "CHEBI:15365", "predicate": "biolink:treats", "object": "MONDO:1", "medic_pair_reliability": "HIGH", "medic_assertion_flags": ["b_flag", "a_flag"]},
    {"subject": "CHEBI:15365", "predicate": "biolink:treats", "object": "MONDO:1", "medic_pair_reliability": "HIGH", "medic_assertion_flags": ["a_flag", "b_flag"]},
    {"subject": "UNII:Q1", "predicate": "biolink:contraindicated_in", "object": "MONDO:2", "medic_pair_reliability": "LOW", "medic_assertion_flags": "one_flag"},
    {"subject": "UNII:Q1", "predicate": "biolink:treats", "object": "MONDO:2"},
]
MEDIC_EDGE_ROWS = [["CHEBI:15365", "biolink:treats", "MONDO:1", "disease one", "HIGH", "a_flag;b_flag"], ["UNII:Q1", "biolink:contraindicated_in", "MONDO:2", "", "LOW", "one_flag"],
                   ["UNII:Q1", "biolink:treats", "MONDO:2", "", "", ""]]
MEDIC_DRUG_ROWS = [["CHEBI:15365", "alpha", "CHEMBL25", "2244", "CHEBI:15365"], ["UNII:Q1", "beta", "CHEMBL10;CHEMBL9", "4;30", "CHEBI:3;CHEBI:20"]]


def lines_of(records: list[dict]) -> list[str]:
    return [json.dumps(record) + "\n" for record in records]


def test_what_medic_says_is_kept_whole_with_the_drugs_it_names_and_the_identifiers_they_carry(script):
    edges, drugs, counts = script.medic_tables(lines_of(MEDIC_NODES), lines_of(MEDIC_EDGES))
    assert edges == MEDIC_EDGE_ROWS, "an edge that is the same with its flags in another order is one row; the name of a disease is the one its node gives, or none; the flags are sorted"
    assert drugs == MEDIC_DRUG_ROWS, ("a drug is a node that is a drug or a chemical entity (a category that is one word and not a list is read too); an identifier of ChEBI may be the node's own, and numbers sort as numbers; "
                                      "a cross-reference that holds several identifiers joined by commas is each of them (the other records of one drug: a salt, an older record), once, and one that holds none is nothing")
    assert counts == {"drugs": 2, "edges": 4, "distinct rows of edges": 3}


def orphanet(*disorders: str, date: str = "2026-06-23 04:37:04") -> io.BytesIO:
    return io.BytesIO(f'<?xml version="1.0" encoding="UTF-8"?><JDBOR date="{date}" version="1.3.38"><DisorderList count="{len(disorders)}">{"".join(disorders)}</DisorderList></JDBOR>'.encode())


def association(symbol: str, kind: str, *references: tuple[str, str]) -> str:
    listed = "".join(f"<ExternalReference><Source>{source}</Source><Reference>{reference}</Reference></ExternalReference>" for source, reference in references)
    return (f'<DisorderGeneAssociation><Gene><Name lang="en">a gene</Name><Symbol>{symbol}</Symbol><ExternalReferenceList count="{len(references)}">{listed}</ExternalReferenceList></Gene>'
            f'<DisorderGeneAssociationType><Name lang="en">{kind}</Name></DisorderGeneAssociationType></DisorderGeneAssociation>')


CAUSES, SUSCEPTIBILITY = "Disease-causing germline mutation(s) in", "Major susceptibility factor in"
GENES_OF_DISORDERS = (
    f'<Disorder><OrphaCode>100</OrphaCode><Name lang="en">disorder one</Name><DisorderGeneAssociationList count="3">{association("PMM2", CAUSES, ("Ensembl", "ENSG1"), ("HGNC", "9115"))}'
    f'{association("GENE2", SUSCEPTIBILITY, ("HGNC", "HGNC:42"))}{association("PMM2", CAUSES, ("HGNC", "9115"))}</DisorderGeneAssociationList></Disorder>',
    f'<Disorder><OrphaCode>20</OrphaCode><DisorderGeneAssociationList count="1">{association("NOHGNC", CAUSES, ("Ensembl", "ENSG2"))}</DisorderGeneAssociationList></Disorder>',
    '<Disorder><OrphaCode>3</OrphaCode><Name lang="en">a disorder with no gene</Name></Disorder>',
)


def test_every_association_of_orphanet_is_kept_with_its_kind_and_the_one_a_gene_has_no_hgnc_identifier_for_is_kept_and_counted(script):
    found, counts, date = script.orphanet_genes_table(orphanet(*GENES_OF_DISORDERS))
    assert found == [("20", CAUSES, "", "NOHGNC"), ("100", CAUSES, "HGNC:9115", "PMM2"), ("100", SUSCEPTIBILITY, "HGNC:42", "GENE2")], "a number of HGNC is written as an identifier whether or not Orphanet gave the prefix; a repeated association is one row; 20 is before 100"
    assert counts == {"associations": 4, "associations of a gene that has no HGNC identifier": 1} and date == "2026-06-23 04:37:04"


def reference(source: str, value: str, relation: str | None) -> str:
    mapping = f'<DisorderMappingRelation><Name lang="en">{relation}</Name></DisorderMappingRelation>' if relation else ""
    return f"<ExternalReference><Source>{source}</Source><Reference>{value}</Reference>{mapping}</ExternalReference>"


EXACT, BROADER = "E (Exact mapping: the two concepts are equivalent)", "BTNT (ORPHA code's Broader Term maps to a Narrower Term)"
ALIGNMENTS = (
    f'<Disorder><OrphaCode>100</OrphaCode><ExternalReferenceList count="6">{reference("MONDO", "0000001", EXACT)}{reference("MONDO", "0000002", BROADER)}{reference("UMLS", "C0000001", EXACT)}'
    f'{reference("OMIM", "100000", EXACT)}{reference("UMLS", "C0000009", "NTBT (ORPHA code\'s Narrower Term maps to a Broader Term)")}{reference("UMLS", "C0000008", None)}</ExternalReferenceList></Disorder>',
    f'<Disorder><OrphaCode>20</OrphaCode><ExternalReferenceList count="1">{reference("MONDO", "MONDO:0000003", EXACT)}</ExternalReferenceList></Disorder>',
)


def test_only_the_references_of_orphanet_to_mondo_and_umls_that_it_calls_exact_are_kept(script):
    found, counts, date = script.orphanet_matches_table(orphanet(*ALIGNMENTS))
    assert found == [("20", "MONDO", "MONDO:0000003"), ("100", "MONDO", "MONDO:0000001"), ("100", "UMLS", "C0000001")], "not a reference to another resource, not one that is broader or narrower, not one that says nothing of itself"
    assert counts == {"references to MONDO": 3, "references to UMLS": 3, "exact references to MONDO": 2, "exact references to UMLS": 1} and date == "2026-06-23 04:37:04"


def test_every_disorder_of_the_classification_of_inborn_errors_of_metabolism_is_kept_at_every_depth_of_it(script):
    nested = ('<ClassificationList count="1"><Classification><Name lang="en">inborn errors of metabolism</Name><ClassificationNodeRootList count="1"><ClassificationNode>'
              '<Disorder><OrphaCode>100</OrphaCode></Disorder><ClassificationNodeChildList count="1"><ClassificationNode><Disorder><OrphaCode>7</OrphaCode></Disorder>'
              '<ClassificationNodeChildList count="2"><ClassificationNode><Disorder><OrphaCode>20</OrphaCode></Disorder></ClassificationNode><ClassificationNode><Disorder><OrphaCode>20</OrphaCode></Disorder>'
              '</ClassificationNode></ClassificationNodeChildList></ClassificationNode></ClassificationNodeChildList></ClassificationNode></ClassificationNodeRootList></Classification></ClassificationList>')
    source = io.BytesIO(f'<JDBOR date="2026-06-23 04:37:04" version="1.3.38">{nested}</JDBOR>'.encode())
    found, counts, date = script.orphanet_metabolic_table(source)
    assert found == [["7"], ["20"], ["100"]] and counts == {"disorders": 3} and date == "2026-06-23 04:37:04"


def test_a_reference_of_orphanet_with_spaces_around_it_is_the_reference(script):
    spaced = f'<Disorder><OrphaCode>5</OrphaCode><ExternalReferenceList count="2">{reference("UMLS", "  C0000005 ", EXACT)}{reference("MONDO", " 0000005\n", EXACT)}</ExternalReferenceList></Disorder>'
    assert script.orphanet_matches_table(orphanet(spaced))[0] == [("5", "MONDO", "MONDO:0000005"), ("5", "UMLS", "C0000005")]


@pytest.mark.parametrize("written, kept", [("0000005", "MONDO:0000005"), ("MONDO:0000005", "MONDO:0000005"), ("16001", "MONDO:0016001"), ("9612", "MONDO:0009612"), ("MONDO:13028", "MONDO:0013028"), ("99", "MONDO:0000099")])
def test_a_reference_of_orphanet_to_mondo_is_written_with_the_seven_digits_mondo_writes_whatever_zeros_orphanet_dropped(script, written, kept):
    """Orphadata writes 16001 where MONDO writes MONDO:0016001, for about one reference in five, so a number that was not padded would match no term of MONDO and the disorder would lose the disease it is the same as."""
    exact = f'<Disorder><OrphaCode>5</OrphaCode><ExternalReferenceList count="1">{reference("MONDO", written, EXACT)}</ExternalReferenceList></Disorder>'
    assert script.orphanet_matches_table(orphanet(exact))[0] == [("5", "MONDO", kept)]


@pytest.mark.parametrize("written", ["MONDO:abc", "12345678", "1.5", "-3", "MONDO:", "MONDO:MONDO:1", "\u00b2", "\u0663", "\uff11\uff12", "MONDO:\u0660\u0660\u0661"])
def test_a_reference_of_orphanet_to_mondo_that_is_not_a_number_of_at_most_seven_digits_stops_the_run(script, written):
    """Digits are the ones from 0 to 9: a superscript two, an Arabic-Indic three and a full-width one are digits to Python and are not what MONDO writes, so they would be padded into a term that does not exist."""
    exact = f'<Disorder><OrphaCode>5</OrphaCode><ExternalReferenceList count="1">{reference("MONDO", written, EXACT)}</ExternalReferenceList></Disorder>'
    with pytest.raises(SystemExit) as stopped:
        script.orphanet_matches_table(orphanet(exact))
    assert "MONDO" in str(stopped.value) and repr(written) in str(stopped.value) and "at most seven digits" in str(stopped.value)


def test_references_of_one_disorder_that_are_the_same_once_written_alike_are_one_row_and_each_repeat_is_counted(script):
    """Orphadata gives about a thousand disorders the same term of MONDO twice, once in full and once without its leading zeros.
    What was asked for is then more than what answered, and the difference is counted and stated, so that a table that lost references some other way would not look the same."""
    twice = (f'<Disorder><OrphaCode>5</OrphaCode><ExternalReferenceList count="4">{reference("MONDO", "0016001", EXACT)}{reference("MONDO", "16001", EXACT)}'
             f'{reference("UMLS", "C0000005", EXACT)}{reference("UMLS", "UMLS:C0000005", EXACT)}</ExternalReferenceList></Disorder>'
             f'<Disorder><OrphaCode>6</OrphaCode><ExternalReferenceList count="3">{reference("MONDO", "16001", EXACT)}{reference("MONDO", "0016001", EXACT)}{reference("MONDO", "0016001", BROADER)}</ExternalReferenceList></Disorder>')
    found, counts, _ = script.orphanet_matches_table(orphanet(twice))
    assert found == [("5", "MONDO", "MONDO:0016001"), ("5", "UMLS", "C0000005"), ("6", "MONDO", "MONDO:0016001")], "one row for each disorder and term, and the same term of another disorder is not a repeat"
    assert counts[script.REPEATED] == 3, "the second of each pair in the first disorder, and the second in the other; a reference that is not exact is not a repeat, it is not read"
    assert len(found) + counts[script.REPEATED] == counts["exact references to MONDO"] + counts["exact references to UMLS"], "every exact reference is a row or a counted repeat"


def test_a_table_with_no_repeated_reference_has_no_count_of_repeats(script):
    assert script.REPEATED not in script.orphanet_matches_table(orphanet(*ALIGNMENTS))[1]


def test_a_reference_of_orphanet_to_umls_is_the_concept_whether_or_not_it_carries_the_prefix(script):
    exact = f'<Disorder><OrphaCode>5</OrphaCode><ExternalReferenceList count="2">{reference("UMLS", "UMLS:C0000005", EXACT)}{reference("UMLS", "C0000006", EXACT)}</ExternalReferenceList></Disorder>'
    assert script.orphanet_matches_table(orphanet(exact))[0] == [("5", "UMLS", "C0000005"), ("5", "UMLS", "C0000006")]


def test_a_gene_that_orphanet_gives_two_hgnc_identifiers_stops_the_run_and_the_same_one_twice_does_not(script):
    twice = f'<Disorder><OrphaCode>7</OrphaCode><DisorderGeneAssociationList count="1">{association("PMM2", CAUSES, ("HGNC", "9115"), ("HGNC", "HGNC:9115"))}</DisorderGeneAssociationList></Disorder>'
    assert script.orphanet_genes_table(orphanet(twice))[0] == [("7", CAUSES, "HGNC:9115", "PMM2")]
    two = f'<Disorder><OrphaCode>7</OrphaCode><DisorderGeneAssociationList count="1">{association("PMM2", CAUSES, ("HGNC", "9115"), ("HGNC", "9116"))}</DisorderGeneAssociationList></Disorder>'
    with pytest.raises(SystemExit) as stopped:
        script.orphanet_genes_table(orphanet(two))
    assert "PMM2" in str(stopped.value) and "7" in str(stopped.value) and "9115, 9116" in str(stopped.value)


def test_the_date_an_orphadata_file_says_it_was_made_is_the_date_of_its_first_line_and_a_file_that_says_none_has_none(script):
    assert script.orphanet_genes_table(orphanet(*GENES_OF_DISORDERS, date="2025-01-02 03:04:05"))[2] == "2025-01-02 03:04:05"
    assert script.orphanet_genes_table(io.BytesIO(b"<JDBOR><DisorderList/></JDBOR>"))[2] == ""


THE_OBO = """format-version: 1.2
data-version: releases/2026-12-01
ontology: mondo

[Term]
id: MONDO:0019052
name: inborn errors of metabolism

[Term]
id: MONDO:0000001
name: disorder one
is_a: MONDO:0019052 ! inborn errors of metabolism
xref: UMLS:C0000001 {source="MONDO:equivalentTo", source="MEDGEN"}
xref: SCTID:111 {source="MONDO:equivalentTo"}
xref: SCTID:112 {source="MONDO:relatedTo"}
xref: SCTID:113 {source="MONDO:mondoIsBroaderThanSource"}
xref: SCTID:114 {source="MONDO:mondoIsNarrowerThanSource"}
xref: SCTID:115
xref: SCTID:116 {source="MONDO:equivalentObsolete"}
xref: Orphanet:100 {source="OMIM:100000", source="MONDO:equivalentTo"}
xref: Orphanet:101 {source="MONDO:equivalentObsolete"}
xref: Orphanet:102 {source="MONDO:relatedTo"}
xref: OMIM:100000 {source="MONDO:equivalentTo"}
xref: UMLS_CUI:C0000777 {source="MONDO:equivalentTo"}
relationship: has_material_basis_in_germline_mutation_in HGNC:9115 {source="x"} ! PMM2

[Term]
id: MONDO:0000002
name: obsolete thing
is_obsolete: true
is_a: MONDO:0019052 ! inborn errors of metabolism
xref: UMLS:C0000002

[Term]
id: MONDO:0000003
name: disorder three
is_a: MONDO:0000001 ! disorder one
is_a: MONDO:0000009 ! unrelated
xref: UMLS:C0000003 {source="MONDO:equivalentTo"}
xref: UMLS:C0000333 {source="MONDO:relatedTo"}
relationship: has_material_basis_in_germline_mutation_in http://identifiers.org/ncbigene/55 ! GENE55
relationship: part_of MONDO:0000009 ! unrelated

[Term]
id: MONDO:0000009
name: unrelated
xref: Orphanet:200 {source="MONDO:equivalentTo"}
relationship: has_material_basis_in_germline_mutation_in http://identifiers.org/hgnc/9116 ! G

[Typedef]
id: has_material_basis_in_germline_mutation_in
xref: UMLS:C9999999

[Term]
id: HP:0000001
name: a term of another ontology
is_a: MONDO:0019052
xref: UMLS:C0000042

[Term]
id: MONDO:0000008
name: the last one, which no empty line follows
xref: UMLS:C0000008 {source="MONDO:equivalentTo"}"""
THE_TERMS = [
    ["MONDO:0000001", "germline_gene", "HGNC:9115"], ["MONDO:0000001", "metabolic", "1"], ["MONDO:0000001", "orphanet", "100"], ["MONDO:0000001", "orphanet", "101"], ["MONDO:0000001", "sctid", "111"],
    ["MONDO:0000001", "sctid", "116"], ["MONDO:0000001", "umls", "C0000001"],
    ["MONDO:0000003", "germline_gene", "ncbigene:55"], ["MONDO:0000003", "metabolic", "1"], ["MONDO:0000003", "umls", "C0000003"],
    ["MONDO:0000008", "umls", "C0000008"],
    ["MONDO:0000009", "germline_gene", "HGNC:9116"], ["MONDO:0000009", "orphanet", "200"],
    ["MONDO:0019052", "metabolic", "1"],
]


def test_the_terms_of_mondo_that_are_not_obsolete_are_kept_with_what_they_cite_and_the_genes_they_name_and_whether_they_are_metabolic(script):
    found, counts, version = script.mondo_terms_table(THE_OBO.splitlines(keepends=True))
    assert found == THE_TERMS, ("only UMLS, SCTID and Orphanet are kept of what a term cites, and of those only what MONDO says is the same concept, equivalent or equivalent to a concept that is obsolete; "
                                "and only the relation of a germline mutation of what it names; an obsolete term is not here, and neither are its children's flags; "
                                "a term of another ontology is not; the term of metabolism is metabolic itself, and so is a term below any metabolic term; the last term is read although no line follows it")
    assert version == "releases/2026-12-01"
    assert counts == {"terms": 6, "terms that are not obsolete": 5, "terms that are an inborn error of metabolism": 3, "genes that MONDO names by an identifier that is not HGNC's": 1,
                      "cross-references that MONDO does not say are the same concept": 6, "rows of kind umls": 3, "rows of kind sctid": 2, "rows of kind orphanet": 3, "rows of kind germline_gene": 3, "rows of kind metabolic": 3}


@pytest.mark.parametrize("line, same", [
    ('UMLS:C0000001 {source="MONDO:equivalentTo", source="MEDGEN"}', True),
    ('SCTID:116 {source="MONDO:equivalentObsolete"}', True),
    ('SCTID:115 {source="MONDO:equivalentTo"}  \r', True),
    ('SCTID:112 {source="MONDO:relatedTo"}', False),
    ('SCTID:113 {source="MEDGEN", source="MONDO:mondoIsBroaderThanSource"}', False),
    ('SCTID:115', False),
    ('SCTID:115 {}', False),
    ('Orphanet:7 "a description with {a brace" {source="MONDO:equivalentTo"}', True),
    ('Orphanet:7 "says {source="MONDO:equivalentTo"} here" {source="MONDO:relatedTo"}', False),
    ('Orphanet:7 "says {source="MONDO:equivalentTo"}"', False),
    ('Orphanet:7 {source="MONDO:relatedTo"} {source="MONDO:equivalentTo"}', True),
    ('Orphanet:7 {source="MONDO:equivalentTo"} {source="MONDO:relatedTo"}', False),
])
def test_what_a_cross_reference_of_mondo_says_of_how_it_relates_is_read_from_the_braces_at_the_end_of_the_line_and_from_nowhere_else(script, line, same):
    """In the format of the ontology the modifiers of a line are the last thing on it, and a quoted description before them is a description, whatever it holds, even what looks like a modifier."""
    assert script.is_the_same_concept(line) is same


def test_a_term_below_an_obsolete_term_is_not_metabolic_for_being_below_it_and_a_term_with_two_parents_is_metabolic_if_one_is(script):
    text = ("data-version: releases/x\n\n[Term]\nid: MONDO:0019052\n\n[Term]\nid: MONDO:2\nis_obsolete: true\nis_a: MONDO:0019052\n\n[Term]\nid: MONDO:3\nis_a: MONDO:2\n\n"
            "[Term]\nid: MONDO:4\nis_a: MONDO:9\nis_a: MONDO:0019052\n\n[Term]\nid: MONDO:9\n")
    found = script.mondo_terms_table(text.splitlines(keepends=True))[0]
    assert [row[0] for row in found if row[1] == "metabolic"] == ["MONDO:4", "MONDO:0019052"], "numbers sort as numbers, and MONDO:3 is not metabolic: its only parent is obsolete"


def test_a_file_of_mondo_that_has_no_term_for_inborn_errors_of_metabolism_stops_the_run(script):
    with pytest.raises(SystemExit) as stopped:
        script.mondo_terms_table(["data-version: releases/x\n", "\n", "[Term]\n", "id: MONDO:1\n", "\n"])
    assert "MONDO:0019052" in str(stopped.value) and "nothing was written" in str(stopped.value)
    with pytest.raises(SystemExit):
        script.mondo_terms_table(["[Term]\n", "id: MONDO:0019052\n", "is_obsolete: true\n", "\n"])


@pytest.mark.parametrize("target, kept", [("HGNC:9115", "HGNC:9115"), ("http://identifiers.org/hgnc/9115", "HGNC:9115"), ("http://identifiers.org/hgnc.symbol/PMM2", "hgnc.symbol:PMM2"),
                                          ("http://identifiers.org/ncbigene/5373", "ncbigene:5373"), ("ENSG00000140650", "ENSG00000140650")])
def test_a_gene_that_mondo_names_is_an_hgnc_identifier_where_hgnc_identifies_it_and_the_reference_it_was_given_where_another_does(script, target, kept):
    assert script.gene_reference(target) == kept


@pytest.mark.parametrize("target", ["HGNC:abc", "http://identifiers.org/hgnc/", "http://identifiers.org/hgnc/PMM2"])
def test_a_gene_that_mondo_says_is_one_of_hgnc_by_something_that_is_not_its_number_stops_the_run(script, target):
    with pytest.raises(SystemExit) as stopped:
        script.gene_reference(target)
    assert "not an HGNC number" in str(stopped.value)


@pytest.mark.parametrize("reference, kept", [("9115", "HGNC:9115"), ("HGNC:9115", "HGNC:9115"), (" 9115 ", "HGNC:9115")])
def test_a_number_of_hgnc_is_written_as_an_identifier(script, reference, kept):
    assert script.hgnc_identifier(reference) == kept


@pytest.mark.parametrize("reference", ["", "HGNC:", "PMM2", "HGNC:12a", None])
def test_a_reference_that_is_not_a_number_of_hgnc_stops_the_run(script, reference):
    with pytest.raises(SystemExit) as stopped:
        script.hgnc_identifier(reference)
    assert "not an HGNC number" in str(stopped.value)


HGNC_HEADER = "hgnc_id\tsymbol\tname\tlocus_group\tstatus\talias_symbol\tprev_symbol\n"


def test_the_genes_hgnc_approves_are_kept_with_the_symbols_each_has_had_and_the_names_it_goes_by(script):
    text = (HGNC_HEADER + "HGNC:9115\tPMM2\tphosphomannomutase 2\tprotein-coding gene\tApproved\tCDG1|CDGS\tPMM-2\n" + "HGNC:100\tAAA1\tname\tprotein-coding gene\tApproved\t\t\n"
            + "HGNC:5\tOLD1\tname\tother\tSymbol Withdrawn\tX\tY\n" + "HGNC:20\tBBB2\tname\tother\tApproved\t\tOLD2\n")
    found, counts = script.hgnc_table(text.splitlines())
    assert found == [["HGNC:20", "BBB2", "OLD2", ""], ["HGNC:100", "AAA1", "", ""], ["HGNC:9115", "PMM2", "PMM-2", "CDG1;CDGS"]], "approved genes only, in the order of the numbers"
    assert counts == {"entries": 4, "approved genes": 3}


@pytest.mark.parametrize("column", [5, 6])
def test_a_symbol_that_holds_the_character_that_separates_the_symbols_stops_the_run(script, column):
    fields = ["HGNC:1", "AAA1", "name", "group", "Approved", "", ""]
    fields[column] = "A;B"
    with pytest.raises(SystemExit) as stopped:
        script.hgnc_table((HGNC_HEADER + "\t".join(fields) + "\n").splitlines())
    assert "'A;B'" in str(stopped.value)
    fields[column], fields[1] = "", "A;B"
    with pytest.raises(SystemExit):
        script.hgnc_table((HGNC_HEADER + "\t".join(fields) + "\n").splitlines())


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The whole run, on files that are made up: the tables and the records it writes, worked out by hand
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

class Download:
    """What `session.get(url, stream=True)` gives: a status and the bytes in pieces, and the `with` of a response."""

    def __init__(self, status: int, data: bytes = b""):
        self.status_code, self.data = status, data

    def __enter__(self):
        return self

    def __exit__(self, *_exc):
        return False

    def iter_content(self, size):
        for start in range(0, len(self.data), size):
            yield self.data[start:start + size]


class Files:
    """A session that gives each address its answers in the order it was given, and remembers what it was asked and what it said it was."""

    def __init__(self, answers: dict[str, list]):
        self.answers, self.asked, self.headers = answers, [], {}

    def get(self, url, stream=False, timeout=None, headers=None):
        self.asked.append(url)
        return self.answers[url].pop(0)


DUMP = [
    data_table("structures", ["cd_id", "id", "name", "inchikey", "status"], [["103", "10", "gamma", "\\N", "x"], ["101", "1", "alpha", "AAAAAAAAAAAAAA-AAAAAAAAAA-N", "x"], ["102", "2", "beta sodium", "BBBBBBBBBBBBBB-AAAAAAAAAA-N", "x"]]),
    data_table("approval", ["id", "struct_id", "approval", "type", "applicant", "orphan"], [["1", "1", "d", "FDA", "A", "\\N"], ["2", "1", "d", "EMA", "A", "\\N"], ["3", "1", "d", "FDA", "B", "\\N"], ["4", "2", "d", "PMDA", "A", "\\N"],
                                                                                           ["5", "10", "d", "\\N", "A", "\\N"], ["6", "1", "d", "\\N", "A", "\\N"]]),
    data_table("struct2atc", ["struct_id", "atc_code", "id"], [["1", "N02BA01", "1"], ["1", "A10BA02", "2"], ["10", "\\N", "3"], ["1", "\\N", "4"]]),
    data_table("struct2parent", ["struct_id", "parent_id"], [["2", "10"], ["2", "\\N"], ["2", "1"], ["2", "9"], ["1", "11"]]),
    data_table("parentmol", ["cd_id", "name", "inchikey"], [["10", "alpha", "AAAAAAAAAAAAAA-AAAAAAAAAA-N"], ["1", "a molecule that is no structure", "ZZZZZZZZZZZZZZ-AAAAAAAAAA-N"], ["9", "a molecule with no key", "\\N"],
                                                           ["11", "alpha again", "AAAAAAAAAAAAAA-AAAAAAAAAA-N"]]),
    A_TABLE_NOBODY_ASKED_FOR,
    data_table("identifier", ["id", "identifier", "id_type", "struct_id", "parent_match"], [["1", "CHEMBL25", "ChEMBL_ID", "1", "f"], ["2", "2244", "PUBCHEM_CID", "1", "f"], ["3", "15365", "CHEBI", "1", "f"],
                                                                                            ["4", "DB00945", "DRUGBANK_ID", "1", "f"], ["5", "CHEMBL99", "ChEMBL_ID", "2", "f"], ["6", "CHEMBL7", "ChEMBL_ID", "404", "f"],
                                                                                            ["7", "\\N", "PUBCHEM_CID", "10", "f"]]),
    data_table("omop_relationship", ["id", "struct_id", "concept_id", "relationship_name", "concept_name", "umls_cui", "snomed_full_name", "cui_semantic_type", "snomed_conceptid"],
               [["1", "1", "20", "indication", "disease b", "C0000002", "x", "T047", "222"], ["2", "1", "3", "indication", "disease a", "C0000001", "x", "T047", "\\N"],
                ["3", "1", "3", "indication", "disease a", "C0000001", "x", "T047", "\\N"], ["4", "2", "3", "contraindication", "disease a", "C0000001", "x", "T047", "\\N"],
                ["5", "10", "5", "off-label use", "disease e", "\\N", "x", "T047", "\\N"]]),
    data_table("dbversion", ["version", "dtime"], [["9", "2026-05-01 00:00:00.000"], ["56", "2026-09-02 00:55:33.731"]]),
]
THE_HGNC = (HGNC_HEADER + "HGNC:9115\tPMM2\tphosphomannomutase 2\tprotein-coding gene\tApproved\tCDG1|CDGS\tPMM-2\n" + "HGNC:100\tAAA1\tname\tprotein-coding gene\tApproved\t\t\n"
            + "HGNC:5\tOLD1\tname\tother\tSymbol Withdrawn\tX\tY\n" + "HGNC:20\tBBB2\tname\tother\tApproved\t\tOLD2\n")
THE_NOTICE = "# NOTICE\n\nThis notice applies to **every asset in this made-up release**.\n"
ORPHA_NESTED = ('<ClassificationList count="1"><Classification><ClassificationNodeRootList count="1"><ClassificationNode><Disorder><OrphaCode>100</OrphaCode></Disorder><ClassificationNodeChildList count="1">'
                '<ClassificationNode><Disorder><OrphaCode>7</OrphaCode></Disorder><ClassificationNodeChildList count="1"><ClassificationNode><Disorder><OrphaCode>20</OrphaCode></Disorder></ClassificationNode>'
                '</ClassificationNodeChildList></ClassificationNode></ClassificationNodeChildList></ClassificationNode></ClassificationNodeRootList></Classification></ClassificationList>')


def made_up_files(script, tmp_path: Path, date: str = "2026-06-23 04:37:04", obo: str = THE_OBO) -> dict[str, bytes]:
    """The nine files of the five sources, made up as the sources make them, under the names the script keeps them by."""
    return {
        script.DRUGCENTRAL_DUMP: dump_bytes(DUMP, piece=64),
        script.MEDIC_NODES: "".join(lines_of(MEDIC_NODES)).encode(), script.MEDIC_EDGES: "".join(lines_of(MEDIC_EDGES)).encode(), script.MEDIC_NOTICE: THE_NOTICE.encode(),
        script.ORPHA_GENES: orphanet(*GENES_OF_DISORDERS, date=date).getvalue(), script.ORPHA_ALIGNMENTS: orphanet(*ALIGNMENTS, date=date).getvalue(),
        script.ORPHA_METABOLIC: f'<JDBOR date="{date}" version="1.3.38">{ORPHA_NESTED}</JDBOR>'.encode(),
        script.MONDO_FILE: obo.encode(), script.HGNC_FILE: THE_HGNC.encode(),
    }


class FixedDate(datetime.date):
    @classmethod
    def today(cls):
        return cls(2026, 12, 8)


@pytest.fixture
def a_block_e_run(script, tmp_path, monkeypatch):
    """The script pointed at folders of its own, with the records it has now (so that a record it does not write is seen to be kept), the pins of made-up files, and a session that gives each of them once."""
    monkeypatch.setattr(script.time, "sleep", lambda _seconds: None)
    monkeypatch.setattr(script, "datetime", types.SimpleNamespace(date=FixedDate))
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    shutil.copy(script.RECORDS, tmp_path / "v8_fetched_inputs.json")
    monkeypatch.setattr(script, "INPUTS", inputs)
    monkeypatch.setattr(script, "RECORDS", tmp_path / "v8_fetched_inputs.json")
    files = made_up_files(script, tmp_path)
    urls = {name: f"https://made.up/{name}" for name in files}
    pins = {name: (urls[name], len(data), script.sha256_bytes(data)) for name, data in files.items()}
    monkeypatch.setattr(script, "BLOCK_E_FETCH", pins)
    session = Files({urls[name]: [Download(200, files[name])] for name in files})
    monkeypatch.setitem(sys.modules, "requests", types.SimpleNamespace(Session=lambda: session))
    return types.SimpleNamespace(session=session, urls=urls, files=files, pins=pins, work=tmp_path / "work", inputs=inputs, tmp_path=tmp_path, monkeypatch=monkeypatch)


def rows_of(path: Path) -> list[list[str]]:
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.reader(handle))


THE_TABLES_WORKED_OUT = {
    "drugcentral_indications.csv.gz": DC_INDICATIONS,
    "drugcentral_drugs.csv.gz": DC_DRUGS,
    "medic_edges.csv.gz": MEDIC_EDGE_ROWS,
    "medic_drugs.csv.gz": MEDIC_DRUG_ROWS,
    "orphanet_genes.csv.gz": [["20", CAUSES, "", "NOHGNC"], ["100", CAUSES, "HGNC:9115", "PMM2"], ["100", SUSCEPTIBILITY, "HGNC:42", "GENE2"]],
    "orphanet_matches.csv.gz": [["20", "MONDO", "MONDO:0000003"], ["100", "MONDO", "MONDO:0000001"], ["100", "UMLS", "C0000001"]],
    "orphanet_metabolic.csv.gz": [["7"], ["20"], ["100"]],
    "mondo_terms.csv.gz": THE_TERMS,
    "hgnc.csv.gz": [["HGNC:20", "BBB2", "OLD2", ""], ["HGNC:100", "AAA1", "", ""], ["HGNC:9115", "PMM2", "PMM-2", "CDG1;CDGS"]],
}


def test_the_run_writes_the_nine_tables_and_the_notice_that_were_worked_out_by_hand(script, a_block_e_run, capsys):
    run = a_block_e_run
    assert script.block_e(run.work) == 0
    assert run.session.asked == [run.urls[name] for name in run.pins], "every file was asked for once, in the order of the table of pins"
    assert run.session.headers["User-Agent"] == script.CLIENT and "@" not in script.CLIENT
    assert sorted(path.name for path in run.work.iterdir()) == sorted(run.pins), "every file is kept in the work folder, and no half-fetched file is left"
    folder = run.inputs / script.BLOCK_E_DIR
    assert sorted(path.name for path in folder.iterdir()) == sorted([*script.THE_TABLES, script.MEDIC_NOTICE])
    for name, header in script.THE_TABLES.items():
        assert rows_of(folder / name) == [header, *THE_TABLES_WORKED_OUT[name]], name
    assert (folder / script.MEDIC_NOTICE).read_bytes() == THE_NOTICE.encode(), "the notice MeDIC asks to be shipped is kept as it is"
    said = capsys.readouterr().out
    assert "DrugCentral: 3 structures, 4 rows of what a drug is indicated for or not" in said and "MeDIC: 4 edges, 3 distinct, and 2 drugs" in said
    assert "Orphanet: 3 associations of a gene with a disorder, 3 exact matches, 3 disorders of inborn errors of metabolism; MONDO: 14 rows of 5 terms; HGNC: 3 genes" in said
    assert "now run: python3 -I scripts/vendor_v8_inputs.py" in said


def test_the_run_gives_the_same_bytes_every_time_and_asks_for_nothing_it_already_holds(script, a_block_e_run):
    run = a_block_e_run
    script.block_e(run.work)
    first = {path.name: path.read_bytes() for path in (run.inputs / script.BLOCK_E_DIR).iterdir()}
    first_records = script.RECORDS.read_bytes()
    shutil.rmtree(run.inputs / script.BLOCK_E_DIR)
    asked = list(run.session.asked)
    script.block_e(run.work)
    assert run.session.asked == asked, "a file that is in the work folder is used as it is, and nothing is asked again"
    assert {path.name: path.read_bytes() for path in (run.inputs / script.BLOCK_E_DIR).iterdir()} == first and script.RECORDS.read_bytes() == first_records
    assert all(data[4:8] == b"\0\0\0\0" for name, data in first.items() if name.endswith(".gz")), "the time in the header of a gzip file is zero"


THE_RELEASES = {
    "drugcentral": "DrugCentral 2027, database dump of 2026-09-25 (database version 56, made 2026-09-02)", "medic": "MeDIC 2.0.0 (made 2026-11-01)", "orphanet": "Orphadata, products 1, 6 and 3_150, made 2026-06-23",
    "mondo": "MONDO, releases/2026-12-01", "hgnc": "HGNC complete set, monthly archive of 2026-12-01",
}
#           table                              the file it is read from      the files it was read from                     the release       asked  answered
THE_RECORDS = {
    "drugcentral_indications.csv.gz": ("DRUGCENTRAL_DUMP", ("DRUGCENTRAL_DUMP",), "drugcentral", 5, 4),
    "drugcentral_drugs.csv.gz": ("DRUGCENTRAL_DUMP", ("DRUGCENTRAL_DUMP",), "drugcentral", 3, 3),
    "medic_edges.csv.gz": ("MEDIC_EDGES", ("MEDIC_NODES", "MEDIC_EDGES", "MEDIC_NOTICE"), "medic", 4, 3),
    "medic_drugs.csv.gz": ("MEDIC_NODES", ("MEDIC_NODES", "MEDIC_NOTICE"), "medic", 2, 2),
    "orphanet_genes.csv.gz": ("ORPHA_GENES", ("ORPHA_GENES",), "orphanet", 4, 3),
    "orphanet_matches.csv.gz": ("ORPHA_ALIGNMENTS", ("ORPHA_ALIGNMENTS",), "orphanet", 6, 3),
    "orphanet_metabolic.csv.gz": ("ORPHA_METABOLIC", ("ORPHA_METABOLIC",), "orphanet", 3, 3),
    "mondo_terms.csv.gz": ("MONDO_FILE", ("MONDO_FILE",), "mondo", 5, 5),
    "hgnc.csv.gz": ("HGNC_FILE", ("HGNC_FILE",), "hgnc", 4, 3),
    "MEDIC_NOTICE.md": ("MEDIC_NOTICE", ("MEDIC_NOTICE",), "medic", 1, 1),
}


def test_the_record_of_each_file_says_where_it_came_from_what_it_was_read_from_how_much_and_under_what_licence(script, a_block_e_run):
    run = a_block_e_run
    script.block_e(run.work)
    records = {entry["path"]: entry for entry in script.read_records()}
    for name, (from_file, read_from, release, asked, answered) in THE_RECORDS.items():
        record = records[f"{script.BLOCK_E_DIR}/{name}"]
        data = (run.inputs / script.BLOCK_E_DIR / name).read_bytes()
        assert (record["kind"], record["bytes"], record["sha256"]) == ("fetched", len(data), script.sha256_bytes(data)), name
        origin = record["origin"]
        assert origin["url"] == run.urls[getattr(script, from_file)] and origin["retrieved"] == "2026-12-08" and origin["script"] == "scripts/fetch_v8_inputs.py", name
        assert origin["release"] == THE_RELEASES[release] and (origin["asked_for"], origin["answered"]) == (asked, answered), name
        assert origin["read"] == [{"url": run.urls[getattr(script, file)], "bytes": len(run.files[getattr(script, file)]), "sha256": script.sha256_bytes(run.files[getattr(script, file)])} for file in read_from], name
        assert origin["licence"] and ("CC BY" in origin["licence"] or name == "hgnc.csv.gz"), name
        assert record["role"] and record["upstream"]["source"] and record["upstream"]["release"] == THE_RELEASES[release] and record["upstream"]["retrieved"] == "2026-12-08", name
    assert "CC BY-SA 4.0" in records[f"{script.BLOCK_E_DIR}/drugcentral_drugs.csv.gz"]["origin"]["licence"] and "genenames.org" in records[f"{script.BLOCK_E_DIR}/hgnc.csv.gz"]["origin"]["licence"]
    assert records[f"{script.BLOCK_E_DIR}/drugcentral_drugs.csv.gz"]["origin"]["checks"]["structures"] == 3
    assert records[f"{script.BLOCK_E_DIR}/mondo_terms.csv.gz"]["origin"]["checks"]["terms"] == 6
    assert "notice" in records[f"{script.BLOCK_E_DIR}/MEDIC_NOTICE.md"]["role"]


def test_the_records_the_run_does_not_write_are_kept_and_the_ones_it_wrote_before_are_replaced(script, a_block_e_run):
    run = a_block_e_run
    before = {entry["path"]: entry for entry in script.read_records()}
    stale = [entry for path, entry in before.items() if path.startswith(f"{script.BLOCK_E_DIR}/")]
    assert len(stale) == len(script.THE_FILES["block_e"]), "the records this package holds have a record for every one of the files"
    script.block_e(run.work)
    after = {entry["path"]: entry for entry in script.read_records()}
    assert sorted(after) == sorted(before), "the same paths, and each of the others is the record it was"
    assert all(after[path] == entry for path, entry in before.items() if not path.startswith(f"{script.BLOCK_E_DIR}/"))
    assert all(after[path]["origin"]["url"].startswith("https://made.up/") for path in after if path.startswith(f"{script.BLOCK_E_DIR}/")), "and each of these is the record of this run"
    text = script.RECORDS.read_text(encoding="utf-8")
    assert list(after) == sorted(after) and text.endswith("\n") and json.loads(text) == [after[path] for path in sorted(after)]


def test_a_file_that_is_not_the_file_the_address_is_known_to_give_stops_the_run_before_anything_is_read_or_written(script, a_block_e_run):
    run = a_block_e_run
    other = bytearray(run.files[script.MEDIC_EDGES])
    other[3] ^= 1
    run.session.answers[run.urls[script.MEDIC_EDGES]] = [Download(200, bytes(other))]
    records = script.RECORDS.read_bytes()
    with pytest.raises(SystemExit) as stopped:
        script.block_e(run.work)
    assert run.urls[script.MEDIC_EDGES] in str(stopped.value) and "it is not the file that address gives" in str(stopped.value)
    assert not (run.inputs / script.BLOCK_E_DIR).exists() and script.RECORDS.read_bytes() == records
    assert not (run.work / script.MEDIC_EDGES).exists(), "the file that came is not kept, so a second run asks again and does not trust it"


def test_files_of_orphadata_that_were_not_made_on_one_day_are_not_one_release_and_stop_the_run(script, a_block_e_run):
    run = a_block_e_run
    newer = orphanet(*ALIGNMENTS, date="2026-12-01 04:37:04").getvalue()
    run.pins[script.ORPHA_ALIGNMENTS] = (run.urls[script.ORPHA_ALIGNMENTS], len(newer), script.sha256_bytes(newer))
    run.session.answers[run.urls[script.ORPHA_ALIGNMENTS]] = [Download(200, newer)]
    with pytest.raises(SystemExit) as stopped:
        script.block_e(run.work)
    assert "they are not one release, so nothing was written" in str(stopped.value) and "2026-06-23" in str(stopped.value) and "2026-12-01" in str(stopped.value)
    assert not (run.inputs / script.BLOCK_E_DIR).exists()


def give(run, script, name: str, data: bytes) -> None:
    """The made-up file another file than the one the pins were made for, with the pin of it."""
    run.pins[name] = (run.urls[name], len(data), script.sha256_bytes(data))
    run.session.answers[run.urls[name]] = [Download(200, data)]


@pytest.mark.parametrize("which, date", [("ORPHA_GENES", "2026-06-24 04:37:04"), ("ORPHA_ALIGNMENTS", "2026-06-22 23:59:59"), ("ORPHA_METABOLIC", "2025-06-23 04:37:04")])
def test_each_of_the_three_files_of_orphadata_is_held_to_the_day_of_the_others(script, a_block_e_run, which, date):
    run = a_block_e_run
    name = getattr(script, which)
    other = {"ORPHA_GENES": orphanet(*GENES_OF_DISORDERS, date=date).getvalue(), "ORPHA_ALIGNMENTS": orphanet(*ALIGNMENTS, date=date).getvalue(),
             "ORPHA_METABOLIC": f'<JDBOR date="{date}" version="1.3.38">{ORPHA_NESTED}</JDBOR>'.encode()}[which]
    give(run, script, name, other)
    with pytest.raises(SystemExit) as stopped:
        script.block_e(run.work)
    assert "not one release" in str(stopped.value)


def test_files_of_orphadata_made_on_one_day_at_different_times_are_one_release(script, a_block_e_run):
    run = a_block_e_run
    give(run, script, script.ORPHA_GENES, orphanet(*GENES_OF_DISORDERS, date="2026-06-23 23:59:59").getvalue())
    give(run, script, script.ORPHA_METABOLIC, f'<JDBOR date="2026-06-23 00:00:01" version="1.3.38">{ORPHA_NESTED}</JDBOR>'.encode())
    assert script.block_e(run.work) == 0
    release = next(entry for entry in script.read_records() if entry["path"].endswith("orphanet_genes.csv.gz"))["origin"]["release"]
    assert release == "Orphadata, products 1, 6 and 3_150, made 2026-06-23", "the day, and not the time, is what the record says"


def test_files_of_orphadata_that_say_no_date_are_not_a_release_at_all(script, a_block_e_run):
    run = a_block_e_run
    for name, data in ((script.ORPHA_GENES, orphanet(*GENES_OF_DISORDERS, date="").getvalue()), (script.ORPHA_ALIGNMENTS, orphanet(*ALIGNMENTS, date="").getvalue()),
                       (script.ORPHA_METABOLIC, f'<JDBOR date="" version="1.3.38">{ORPHA_NESTED}</JDBOR>'.encode())):
        give(run, script, name, data)
    with pytest.raises(SystemExit) as stopped:
        script.block_e(run.work)
    assert "not one release" in str(stopped.value)


def test_a_file_of_mondo_that_is_not_the_release_the_address_gives_stops_the_run(script, a_block_e_run):
    run = a_block_e_run
    older = THE_OBO.replace("releases/2026-12-01", "releases/2026-11-01").encode()
    run.pins[script.MONDO_FILE] = (run.urls[script.MONDO_FILE], len(older), script.sha256_bytes(older))
    run.session.answers[run.urls[script.MONDO_FILE]] = [Download(200, older)]
    with pytest.raises(SystemExit) as stopped:
        script.block_e(run.work)
    assert "releases/2026-11-01" in str(stopped.value) and "releases/2026-12-01" in str(stopped.value) and "nothing was written" in str(stopped.value)
    assert not (run.inputs / script.BLOCK_E_DIR).exists()


def test_a_table_larger_than_a_file_of_the_repository_may_be_stops_the_run_before_any_table_is_written(script, a_block_e_run):
    run = a_block_e_run
    run.monkeypatch.setattr(script, "LARGEST_FILE", 150)
    with pytest.raises(SystemExit) as stopped:
        script.block_e(run.work)
    assert "which is more than a file kept in the repository may be (150)" in str(stopped.value)
    assert not (run.inputs / script.BLOCK_E_DIR).exists(), "a table that is too large is found before the first of them is written"


def test_a_dump_that_says_nothing_of_the_version_of_its_database_stops_the_run(script, a_block_e_run):
    run = a_block_e_run
    without = dump_bytes([entry for entry in DUMP if entry["tag"] != "dbversion"] + [data_table("dbversion", ["version", "dtime"], [])])
    run.pins[script.DRUGCENTRAL_DUMP] = (run.urls[script.DRUGCENTRAL_DUMP], len(without), script.sha256_bytes(without))
    run.session.answers[run.urls[script.DRUGCENTRAL_DUMP]] = [Download(200, without)]
    with pytest.raises(SystemExit) as stopped:
        script.block_e(run.work)
    assert "says nothing about the version of its database" in str(stopped.value)


def test_the_command_line_runs_the_step_only_with_a_folder_for_the_large_files(script, a_block_e_run, capsys):
    run = a_block_e_run
    with pytest.raises(SystemExit):
        script.main(["block_e"])
    assert "block_e needs --work" in capsys.readouterr().err
    assert script.main(["block_e", "--work", str(run.work)]) == 0
    assert (run.inputs / script.BLOCK_E_DIR / "hgnc.csv.gz").is_file()


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the script asks for and what this package holds: the pins, the records, the tables
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_every_file_the_script_asks_for_is_pinned_by_an_address_a_size_and_a_hash_and_is_kept_under_the_last_part_of_its_address_and_the_notice_under_a_name_that_says_whose_it_is(script):
    assert set(script.BLOCK_E_FETCH) == {script.DRUGCENTRAL_DUMP, script.MEDIC_NODES, script.MEDIC_EDGES, script.MEDIC_NOTICE, script.ORPHA_GENES, script.ORPHA_ALIGNMENTS, script.ORPHA_METABOLIC,
                                         script.MONDO_FILE, script.HGNC_FILE}
    for name, (url, size, sha) in script.BLOCK_E_FETCH.items():
        assert url.startswith("https://") and url.endswith("/NOTICE.md" if name == script.MEDIC_NOTICE else f"/{name}") and size > 0 and re.fullmatch(r"[0-9a-f]{64}", sha), name
    assert script.MEDIC_NOTICE == "MEDIC_NOTICE.md", "a name of a file in a folder of the inputs that does not say whose notice it is would be the notice of anything"
    assert len({url for url, _size, _sha in script.BLOCK_E_FETCH.values()}) == len(script.BLOCK_E_FETCH)
    assert "2026-09-25" in script.DRUGCENTRAL_DUMP and "/medic/v2.0.0/" in script.BLOCK_E_FETCH[script.MEDIC_EDGES][0] and "v2026-12-01" in script.BLOCK_E_FETCH[script.MONDO_FILE][0]
    assert script.MONDO_DATA_VERSION == "releases/2026-12-01" and "2026-12-01" in script.HGNC_FILE
    assert script.METABOLIC_ROOT == "MONDO:0019052"


def test_the_tables_the_script_writes_are_the_tables_the_builder_reads_by_name_and_by_column(script):
    assert sorted(script.THE_TABLES) == sorted(block_e.FILES.values())
    by_file = {file: name for name, file in block_e.FILES.items()}
    for file, header in script.THE_TABLES.items():
        assert tuple(header) == block_e.TABLE_COLUMNS[by_file[file]], file
    assert tuple(script.THE_FILES["block_e"]) == tuple(f"{script.BLOCK_E_DIR}/{name}" for name in [*script.THE_TABLES, script.MEDIC_NOTICE])
    assert paths.BLOCK_E_SOURCES == paths.INPUTS / script.BLOCK_E_DIR, "the script writes where the builder reads"
    assert set(script.BLOCK_E_ABOUT) == set(script.THE_TABLES), "every table says what it is for, where it came from and under what licence"


def test_the_records_this_package_holds_have_a_record_for_each_file_that_say_the_pins_and_the_counts_of_the_tables_that_are_held(script):
    records = {entry["path"]: entry for entry in script.read_records()}
    folder = paths.BLOCK_E_SOURCES
    for path in script.THE_FILES["block_e"]:
        name = Path(path).name
        record = records[path]
        data = (folder / name).read_bytes()
        assert (record["bytes"], record["sha256"]) == (len(data), script.sha256_bytes(data)) and len(data) <= script.LARGEST_FILE, name
        origin = record["origin"]
        assert origin["licence"] and origin["release"] and origin["retrieved"] and 0 < origin["answered"] <= origin["asked_for"], name
        if name.endswith(".csv.gz"):
            held = rows_of(folder / name)
            assert held[0] == script.THE_TABLES[name]
            counted = len({row[0] for row in held[1:]}) if name == "mondo_terms.csv.gz" else len(held) - 1
            assert counted == origin["answered"], f"{name} holds {counted} and its record says {origin['answered']}"
        if name == "orphanet_matches.csv.gz":
            checks = origin["checks"]
            exact = checks["exact references to MONDO"] + checks["exact references to UMLS"]
            assert origin["answered"] + checks[script.REPEATED] == exact, "every exact reference of Orphanet is a row of the table or a repeat that the record counts, so none was lost in being written alike"
            assert checks[script.REPEATED] > 0, "Orphadata does repeat a term of MONDO, in full and without its zeros, so a record with no repeat is not of this release"


def test_every_file_the_records_read_a_table_from_is_one_of_the_pins_and_is_the_file_the_pins_say(script):
    records = {entry["path"]: entry for entry in script.read_records()}
    pinned = {(url, size, sha) for url, size, sha in script.BLOCK_E_FETCH.values()}
    for path in script.THE_FILES["block_e"]:
        for read in records[path]["origin"]["read"]:
            assert (read["url"], read["bytes"], read["sha256"]) in pinned, (path, read["url"])


def test_the_figures_the_script_quotes_of_its_sources_are_the_dates_of_the_pins_and_the_records(script):
    doc = " ".join(script.__doc__.split())
    block = doc[doc.index("**block_e**"):]
    assert "2026-09-25" in script.DRUGCENTRAL_DUMP and "25 September 2026" in block
    assert "v2026-12-01" in script.BLOCK_E_FETCH[script.MONDO_FILE][0] and "the release of 1 December 2026" in block
    assert "2026-12-01" in script.HGNC_FILE and "monthly archive of 1 December 2026" in block
    records = {entry["path"]: entry for entry in script.read_records()}
    assert "made 2026-06-23" in records[f"{script.BLOCK_E_DIR}/orphanet_genes.csv.gz"]["origin"]["release"] and "three of its products, made in June 2026" in block
    assert "release 2.0.0 of November 2026" in block and "made 2026-11-01" in records[f"{script.BLOCK_E_DIR}/medic_edges.csv.gz"]["origin"]["release"]
    assert "block_e --work FOLDER" in script.__doc__ and "block_e --check" in script.__doc__


def test_a_table_may_be_as_large_as_a_file_of_this_package_may_be_and_no_larger(script):
    from rp8 import io

    assert script.LARGEST_FILE == io.MAX_COMMITTED_BYTES == 4_800_000


def test_the_notice_that_medic_asks_to_be_shipped_is_kept_beside_the_tables_made_from_its_data():
    text = (paths.BLOCK_E_SOURCES / "MEDIC_NOTICE.md").read_text(encoding="utf-8")
    assert "every asset in this MeDIC release" in text and "EveryCure" in text and "Mondo Disease Ontology" in text and "creativecommons.org/licenses/by/4.0" in text


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The tables this package holds, read by the builder, in the formats it expects
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.fixture(scope="module")
def held():
    return block_e.read_tables()


def column(table, name):
    return [row[name] for row in table]


def listed(table, name):
    return [item for row in table for item in row[name].split(";") if item]


def test_the_identifiers_in_the_tables_this_package_holds_are_written_the_way_the_builder_compares_them(held):
    assert all(re.fullmatch(r"HGNC:\d+", value) for value in column(held.hgnc, "hgnc_id"))
    assert all(re.fullmatch(r"HGNC:\d+", value) or value == "" for value in column(held.orphanet_genes, "hgnc_id"))
    assert all(re.fullmatch(r"CHEMBL\d+", value) for table, name in ((held.dc_drugs, "chembl_ids"), (held.medic_drugs, "chembl_ids")) for value in listed(table, name))
    assert all(re.fullmatch(r"\d+", value) for table, name in ((held.dc_drugs, "pubchem_cids"), (held.medic_drugs, "pubchem_cids")) for value in listed(table, name))
    assert all(re.fullmatch(r"CHEBI:\d+", value) for table, name in ((held.dc_drugs, "chebi_ids"), (held.medic_drugs, "chebi_ids")) for value in listed(table, name))
    assert all(re.fullmatch(r"[A-Z]{14}-[A-Z]{10}-[A-Z]", value) for value in column(held.dc_drugs, "inchikey") if value)
    assert all(re.fullmatch(r"C[0-9]+", row["umls_cui"]) or row["umls_cui"] == "" for row in held.dc_indications) and all(re.fullmatch(r"[0-9]+", row["snomed_id"]) or row["snomed_id"] == "" for row in held.dc_indications)
    assert all(re.fullmatch(r"C[0-9]+", row["value"]) for row in held.mondo if row["kind"] == "umls") and all(re.fullmatch(r"[0-9]+", row["value"]) for row in held.mondo if row["kind"] in ("sctid", "orphanet"))
    assert all(re.fullmatch(r"HGNC:\d+|[A-Za-z.]+:\S+", row["value"]) for row in held.mondo if row["kind"] == "germline_gene"), "a gene MONDO names by another reference than HGNC's keeps the reference it was given"
    assert all(re.fullmatch(r"MONDO:[0-9]{7}", value) for value in column(held.mondo, "mondo_id")), "a term of MONDO has seven digits"
    assert all(re.fullmatch(r"MONDO:[0-9]{7}", row["reference"]) for row in held.orphanet_matches if row["source"] == "MONDO"), "and so does what Orphanet matches to it, though Orphanet drops the zeros of some of them"
    assert all(re.fullmatch(r"C[0-9]{7}", row["reference"]) for row in held.orphanet_matches if row["source"] == "UMLS")
    assert all(re.fullmatch(r"\d+", value) for value in column(held.orphanet_genes, "orpha") + column(held.orphanet_matches, "orpha") + column(held.orphanet_metabolic, "orpha"))
    assert all(re.fullmatch(r"\d+", value) for value in column(held.dc_drugs, "struct_id") + column(held.dc_indications, "struct_id") + listed(held.dc_drugs, "parent_ids"))


def test_the_words_the_builder_looks_for_are_the_words_the_tables_this_package_holds_use(held):
    assert {block_e.INDICATION} <= set(column(held.dc_indications, "relationship"))
    assert set(block_e.APPROVED_BY) <= {item for row in held.dc_drugs for item in row["approvals"].split(";")}
    assert {block_e.TREATS} <= set(column(held.medic_edges, "predicate")) and block_e.RELIABLE in set(column(held.medic_edges, "reliability"))
    assert set(block_e.CAUSAL_ASSOCIATIONS) <= set(column(held.orphanet_genes, "association"))
    assert set(column(held.orphanet_matches, "source")) == {"MONDO", "UMLS"} and set(column(held.mondo, "kind")) == {"umls", "sctid", "orphanet", "germline_gene", "metabolic"}
    assert all(prefix in {value.split(":")[0] + ":" for value in column(held.medic_edges, "disease")} for prefix in block_e.DISEASE_PREFIXES)
    atc = {code[:3] for code in listed(held.dc_drugs, "atc_codes")}
    assert set(block_e.SYMPTOMATIC_ATC) <= atc, "every class the builder calls symptomatic is a class the table has a drug in"


def test_a_symbol_of_hgnc_is_not_a_second_gene_and_no_symbol_holds_the_character_that_joins_them(held):
    approved = column(held.hgnc, "symbol")
    assert len(set(approved)) == len(approved) and all(";" not in symbol and symbol for symbol in approved)
    assert all(name and ";" not in name for name in listed(held.hgnc, "previous") + listed(held.hgnc, "alias"))
    assert column(held.hgnc, "hgnc_id") == sorted(column(held.hgnc, "hgnc_id"), key=lambda text: int(text.removeprefix("HGNC:"))), "in the order of the numbers"


def test_a_table_this_package_holds_has_no_row_twice(held):
    for name in block_e.FILES:
        table = [tuple(row.values()) for row in getattr(held, name)]
        assert len(set(table)) == len(table), name


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The check
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.fixture
def folders_of_its_own(script, tmp_path, monkeypatch):
    """The files of this step, their records and the manifest of the inputs, copied where a test may change them, and the script pointed there."""
    inputs = tmp_path / "inputs"
    for name in [name for kind in script.THE_FILES for name in script.THE_FILES[kind]]:
        (inputs / name).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy(paths.INPUTS / name, inputs / name)
    shutil.copy(paths.INPUTS_MANIFEST, inputs / "INPUTS_MANIFEST.json")
    shutil.copy(script.RECORDS, tmp_path / "v8_fetched_inputs.json")
    monkeypatch.setattr(script, "INPUTS", inputs)
    monkeypatch.setattr(script, "RECORDS", tmp_path / "v8_fetched_inputs.json")
    monkeypatch.setattr(script, "MANIFEST", inputs / "INPUTS_MANIFEST.json")
    return inputs


@pytest.mark.parametrize("name", ["hgnc.csv.gz", "MEDIC_NOTICE.md"])
def test_the_check_says_which_step_to_run_again_when_a_byte_of_a_table_or_of_the_notice_has_changed(script, folders_of_its_own, capsys, name):
    path = folders_of_its_own / script.BLOCK_E_DIR / name
    data = bytearray(path.read_bytes())
    data[-5] ^= 1
    path.write_bytes(bytes(data))
    assert script.check("block_e") == 1
    out = capsys.readouterr().out
    assert "not the file that was fetched" in out and name in out and "fetch_v8_inputs.py block_e" in out
    assert script.check("structures") == 0, "and the other kinds of file are not the problem"


@pytest.mark.parametrize("what, command", [("structures", "run: python3 -I scripts/fetch_v8_inputs.py structures\n"), ("rescue", "run: python3 -I scripts/fetch_v8_inputs.py rescue --work FOLDER\n"),
                                           ("matrix", "run: python3 -I scripts/fetch_v8_inputs.py matrix --work FOLDER\n"), ("block_e", "run: python3 -I scripts/fetch_v8_inputs.py block_e --work FOLDER\n")])
def test_the_check_says_the_command_that_fetches_again_and_what_it_needs(script, folders_of_its_own, capsys, what, command):
    path = folders_of_its_own / script.THE_FILES[what][0]
    path.write_bytes(path.read_bytes() + b"x")
    assert script.check(what) == 1
    assert capsys.readouterr().out.endswith(command)


def test_the_check_says_when_a_table_of_this_step_is_missing_or_has_no_record(script, folders_of_its_own, capsys):
    (folders_of_its_own / script.BLOCK_E_DIR / "mondo_terms.csv.gz").unlink()
    assert script.check("block_e") == 1
    assert "missing" in capsys.readouterr().out
    records = [entry for entry in json.loads(script.RECORDS.read_text(encoding="utf-8")) if not entry["path"].endswith("orphanet_genes.csv.gz")]
    script.RECORDS.write_text(json.dumps(records), encoding="utf-8")
    assert script.check("block_e") == 1
    assert "has no record" in capsys.readouterr().out


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# After the score: a fetch that writes no longer runs, and the check says which table is the first reading of the script
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_fetch_that_writes_refuses_to_run_once_the_benchmark_has_been_scored_and_creates_nothing(script, tmp_path, monkeypatch):
    """Every table that the script writes is pinned by the freeze record, so writing one on a scored benchmark would change what was scored and make the freeze check fail afterwards.
    The refusal comes first: no folder is made and no file is touched."""
    package = tmp_path / "package"
    (package / "outputs" / "benchmark").mkdir(parents=True)
    (package / "outputs" / "benchmark" / "SCORED_MARKER.json").write_text("{}", encoding="utf-8")
    monkeypatch.setattr(script, "INPUTS", package / "inputs")
    work = tmp_path / "work"
    assert script.scored()
    for what in sorted(script.THE_FILES):
        with pytest.raises(SystemExit) as stopped:
            script.main([what, "--work", str(work)])
        assert "has been scored" in str(stopped.value) and f"{what} --check" in str(stopped.value), what
        with pytest.raises(SystemExit):
            getattr(script, what)(*([] if what == "structures" else [work]))
    assert not work.exists() and not (package / "inputs").exists(), "and so is a call of the step itself, and nothing was made before either said so"


def test_the_guard_looks_beside_the_inputs_it_was_given_so_a_run_on_a_folder_of_its_own_is_not_held_by_the_marker_of_the_package(script, tmp_path, monkeypatch):
    monkeypatch.setattr(script, "INPUTS", tmp_path / "inputs")
    assert not script.scored(), "the tests of every step that write to a folder of their own rely on this"


def test_this_package_has_been_scored_so_a_fetch_that_writes_is_refused_here_and_the_check_still_runs(script, capsys):
    assert script.INPUTS == paths.INPUTS and script.scored() and paths.SCORED_MARKER.is_file()
    with pytest.raises(SystemExit) as stopped:
        script.main(["block_e", "--work", "an-address-that-is-never-made"])
    assert "has been scored" in str(stopped.value)
    assert script.main(["block_e", "--check"]) == 0 and "are the files recorded" in capsys.readouterr().out


def test_the_check_says_beside_the_table_of_drugcentral_that_it_is_the_first_reading_and_beside_no_other_table(script, capsys):
    assert script.KEPT_AS_SCORED and set(script.KEPT_AS_SCORED) <= set(script.THE_FILES["block_e"]), "a note names a table that this step holds, so that a renamed table cannot leave it behind"
    assert script.check("block_e") == 0
    said = capsys.readouterr().out
    assert "note: inputs/block_e_sources/drugcentral_drugs.csv.gz was made by the first reading of this script" in said and "`parentmol`" in said and "KNOWN_DEFECTS.md" in said
    for what in sorted(set(script.THE_FILES) - {"block_e"}):
        assert script.check(what) == 0 and "note:" not in capsys.readouterr().out, what


def test_the_committed_table_of_drugcentral_keeps_the_first_reading_of_the_parents_which_the_known_defects_describe():
    """Tetrabenazine is made a form of anileridine, because the first reading took `struct2parent.parent_id` for the number of a structure when it is the number of a row of `parentmol`.

    The first look was scored on this table, so it stays. When a release builds the first look again from the mended script this changes, and this test is to be replaced by one that holds the new reading.
    """
    with gzip.open(paths.BLOCK_E_SOURCES / "drugcentral_drugs.csv.gz", "rt", encoding="utf-8", newline="") as handle:
        rows = {row["struct_id"]: row for row in csv.DictReader(handle)}
    (tetrabenazine,) = [row for row in rows.values() if row["name"].lower() == "tetrabenazine"]
    assert tetrabenazine["parent_ids"] == "220" and rows["220"]["name"].lower() == "anileridine"
