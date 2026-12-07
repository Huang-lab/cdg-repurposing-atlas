"""Tests of the block D builder and of the DrugBank bridge builder (protocol sections 6.1 to 6.3), on a synthetic file only.

Nothing here touches the network (a fixture makes any request fail), reads a row of the real block C, reads a DDIEM data row, or writes a block D file: every output goes to a temporary folder.
The synthetic file is `repurposing_v5/benchmark/truth_v5/fixtures/ddiem_synthetic_v5.rdf`: fabricated diseases, drugs, genes, identifiers and outcomes in the shape of `ddiem.shex`.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_block_d.py
"""
from __future__ import annotations

import ast
import builtins
import gzip
import hashlib
import io
import json
import os
import re
import sys
from pathlib import Path
from types import SimpleNamespace

import pandas as pd
import pytest
from rdflib import Graph, Literal, URIRef
from rdflib.namespace import RDF, RDFS

V5 = Path(__file__).resolve().parents[1]
TRUTH = V5 / "benchmark" / "truth_v5"
FIXTURE = TRUTH / "fixtures" / "ddiem_synthetic_v5.rdf"
for _folder in (V5 / "shared", TRUTH):
    sys.path.insert(0, str(_folder))

import build_block_D_v5 as bd  # noqa: E402
import build_drugbank_bridge_v5 as bridge  # noqa: E402
import io_v5  # noqa: E402
import paths_v5  # noqa: E402

EM_DASH = chr(0x2014)
SYN = "http://ddiem.phenomebrowser.net/synthetic/"
FIXTURE_BYTES = FIXTURE.read_bytes()
FIXTURE_PIN = bd.Pin(url="https://raw.githubusercontent.com/synthetic/fixture/ddiem_synthetic_v5.rdf", size=len(FIXTURE_BYTES), blob_sha1=bd.git_blob_sha1(FIXTURE_BYTES), filename="synthetic.rdf")
# the numbers of the unmodified fixture, counted by hand
FIXTURE_THRESHOLDS = bd.Thresholds(min_diseases=25, min_drugs=33, min_procedures_naming_a_drug=66, min_share_of_drugs_with_an_identifier=0.5, max_shape_violations=0, min_clinical_procedures=58)


@pytest.fixture(autouse=True)
def no_network(monkeypatch):
    """No test may reach the network: the requests entry points and every socket connection fail."""
    import socket

    import requests

    def refuse(*args, **kwargs):
        raise AssertionError("a test must not use the network")

    for name in ("get", "post", "request", "head"):
        monkeypatch.setattr(requests, name, refuse)
    monkeypatch.setattr(requests.Session, "request", refuse)
    monkeypatch.setattr(socket.socket, "connect", refuse)
    monkeypatch.setattr(socket, "create_connection", refuse)


def make_open_guard(forbidden_folder: Path, real_open):
    """An `open` that refuses every file below a folder; used with the folder of the real block C, so that no test can read a row of it, not even by mistake."""
    forbidden = str(Path(forbidden_folder).resolve())

    def guarded(file, *args, **kwargs):
        if isinstance(file, (str, bytes, os.PathLike)) and (str(Path(os.fsdecode(file)).resolve()) + os.sep).startswith(forbidden + os.sep):
            raise AssertionError("a test must not open a file of the real block C")
        return real_open(file, *args, **kwargs)

    return guarded


@pytest.fixture(autouse=True)
def never_open_the_real_block_c(monkeypatch):
    guard = make_open_guard(paths_v5.SEALED_C.parent, builtins.open)
    monkeypatch.setattr(builtins, "open", guard)
    monkeypatch.setattr(io, "open", guard)


@pytest.fixture()
def work(tmp_path, monkeypatch):
    monkeypatch.setenv("CDG_V5_WORK", str(tmp_path / "work"))
    return tmp_path / "work"


def node(kind: str, key: str) -> URIRef:
    return URIRef(f"{SYN}{kind}/{key}")


def fixture_graph() -> Graph:
    graph = Graph()
    graph.parse(str(FIXTURE), format="xml")
    return graph


def drop_type(graph: Graph, subject: URIRef, type_iri: URIRef) -> None:
    graph.remove((subject, RDF.type, type_iri))


# ---------------------------------------------------------------------------------------------
# the synthetic world around the fixture: libraries, bridge, complexes, the other blocks, the freeze record
# ---------------------------------------------------------------------------------------------
LIB_COLUMNS = ["therapeutic_id", "v3_ids", "name", "chembl_id", "chebi_id", "pubchem_cid", "is_approved_drug", "is_supplement_nutrient"]


def lib_row(tid, name, chembl="", chebi="", pubchem="", approved=True, nutrient=False, v3=""):
    return {"therapeutic_id": tid, "v3_ids": v3, "name": name, "chembl_id": chembl, "chebi_id": chebi, "pubchem_cid": pubchem, "is_approved_drug": str(approved), "is_supplement_nutrient": str(nutrient)}


DUAL = lib_row("T4:90010", "testdual-eta", chebi="CHEBI:9100010", approved=True, nutrient=True, v3="D:9010;N:9010")
LIB_DRUG = [
    lib_row("T4:90001", "TESTDRUG-ALPHA", chembl="CHEMBL9100001", chebi="CHEBI:9100001", pubchem="910000001", v3="D:9001"),
    lib_row("T4:90002", "TESTDRUG-BETA", chembl="CHEMBL9100002", pubchem="910000002"),
    lib_row("T4:90003", "TESTDRUG-GAMMA", chembl="CHEMBL9100003"),
    lib_row("T4:90005", "testdrug-epsilon"),
    lib_row("T4:90006", "testdrug zeta"),
    lib_row("T4:90007", "testdrug zeta hydrochloride"),
    lib_row("T4:90008", "testdrug-twin", chembl="CHEMBL9100008"),
    lib_row("T4:90009", "testdrug-twin", chembl="CHEMBL9100009"),
    lib_row("T4:90011", "TESTDRUG-ALPHA-SALT", chembl="CHEMBL9100001"),
    lib_row("T4:90040", "testdrug-theta"),
    *[lib_row(f"T4:900{20 + n}", f"testdrug-c{n}") for n in range(1, 9)],
    *[lib_row(f"T4:900{30 + n}", f"testdrug-e{n}") for n in range(1, 9)],
    DUAL,
]
LIB_NUTR = [lib_row("T4:90004", "testnutrient-delta", chebi="CHEBI:9100004", pubchem="910000004", approved=False, nutrient=True, v3="N:9004"), DUAL]
EQUIVALENCE = [("T4:90006", "N:1", "EQ4:EQ:test:zeta", "zeta", "salt", "testdrug zeta"), ("T4:90007", "N:2", "EQ4:EQ:test:zeta", "zeta", "salt", "testdrug zeta hydrochloride")]
BRIDGE_ROWS = [("DB99001", "T4:90003", "chembl"), ("DB99002", "T4:90001", "chebi|chembl"), ("DB99002", "T4:90011", "chembl"), ("DB99003", "T4:90008", "chembl"), ("DB99003", "T4:90009", "chembl")]
COMPLEXES = [("CPX-FAKE1", "TESTGENE8;TESTGENE9;TESTGENE99"), ("CPX-FAKE2", "TESTGENE1;TESTGENE30"), ("CPX-FAKE3", "TESTGENE3;TESTGENE8")]
POISON = "SENTINEL-FROM-BLOCK-C-MUST-NOT-BE-LOADED"


def write_bridge(folder: Path, rows=BRIDGE_ROWS, library_dir: Path | None = None, **record_overrides) -> tuple[Path, Path]:
    table = io_v5.write_csv(folder / "bridge.csv.gz", pd.DataFrame(rows, columns=bd.BRIDGE_COLUMNS))
    hashes = {name: io_v5.sha256_file((library_dir or folder) / name) for name in bd.LIBRARY_FILES}
    record = {"table_sha256": io_v5.sha256_file(table), "library_sha256": hashes, **record_overrides}
    return table, io_v5.write_json(folder / "bridge.json", record)


def make_world(root: Path, transport_data: bytes = FIXTURE_BYTES) -> SimpleNamespace:
    root.mkdir(parents=True, exist_ok=True)
    library = root / "library"
    library.mkdir(exist_ok=True)
    pd.DataFrame(LIB_DRUG, columns=LIB_COLUMNS).to_csv(library / "L_drug_approved_v4.csv", index=False)
    pd.DataFrame(LIB_NUTR, columns=LIB_COLUMNS).to_csv(library / "L_nutr_clean_v4.csv", index=False)
    pd.DataFrame(EQUIVALENCE, columns=["therapeutic_id", "v3_id", "group_id", "group_name", "rule", "member_name"]).to_csv(library / "equivalence_v4.csv", index=False)
    table, record = write_bridge(root, library_dir=library)
    dev = root / "dev.csv"
    pd.DataFrame({"truth_id": ["T4R_1", "T4R_2"], "gene": ["TESTGENE3", "OTHERGENE1"], "cluster_id": ["CL001", "CL002"], "label": ["positive_weak"] * 2}).to_csv(dev, index=False)
    b_regression = root / "b.csv"
    pd.DataFrame({"truth_id": ["T4R_3"], "gene": ["TESTGENE4"], "cluster_id": ["CL101"], "label": ["positive_weak"]}).to_csv(b_regression, index=False)
    block_c = root / "mini_block_c.csv"
    pd.DataFrame({"truth_id": ["T4R_4"], "cluster_id": ["CL_C1"], "gene": ["TESTGENE5"], "therapeutic_id": [POISON], "label": [POISON], "quote": [POISON], "intervention_id": [POISON]}).to_csv(block_c, index=False)
    cdg = root / "cdg.csv"
    pd.DataFrame({"gene": ["TESTGENE6", "TESTGENE6X"], "hgnc_id": ["HGNC:9000001", "HGNC:9000006"], "entrez_id": ["9000001", "9000006"], "ensembl_gene_id": ["ENSG00000900001", "ENSG00000900006"],
                  "previous_symbols": ["TESTGENE6OLD|TESTGENE6PREV", ""], "phenotypes": ["not read", "not read"]}).to_csv(cdg, index=False)
    complexes = root / "complexes.csv.gz"
    io_v5.write_csv(complexes, pd.DataFrame([(cid, cid, 2, "", genes) for cid, genes in COMPLEXES], columns=["complex_id", "complex_name", "n_uniprot", "uniprot_accs", "genes"]))
    freeze = root / "PROTOCOL_FROZEN_V5.json"
    freeze.write_text(json.dumps({"frozen_utc": "2026-12-01T00:00:00Z"}), encoding="utf-8")
    config = bd.RunConfig(freeze_record=freeze, out_dir=root / "sealed_D", hashes_file=root / "SEALED_D_HASHES.txt", block_c=block_c, dev=dev, b_regression=b_regression, cdg_genes=cdg, complexes=complexes,
                          library_dir=library, library_record=None, bridge_table=table, bridge_record=record, download_dir=root / "download")
    calls: list[str] = []

    def transport(url: str) -> bytes:
        calls.append(url)
        return transport_data

    return SimpleNamespace(root=root, config=config, block_c=block_c, library=library, freeze=freeze, transport=transport, calls=calls, dev=dev, bridge_table=table, bridge_record=record)


@pytest.fixture()
def world(work):
    return make_world(work / "world")


def run_world(world, thresholds=FIXTURE_THRESHOLDS, **overrides):
    lines: list[str] = []
    config = world.config if not overrides else bd.RunConfig(**{**world.config.__dict__, **overrides})
    report = bd.run(config, transport=world.transport, pin=FIXTURE_PIN, thresholds=thresholds, echo=lines.append)
    return report, lines


@pytest.fixture()
def built(world):
    report, lines = run_world(world)
    truth = pd.read_csv(world.config.out_dir / bd.TRUTH_NAME, dtype=str, keep_default_na=False)
    avoid = pd.read_csv(world.config.out_dir / bd.AVOID_NAME, dtype=str, keep_default_na=False)
    return SimpleNamespace(world=world, report=report, lines=lines, truth=truth, avoid=avoid)


# the labels that the unmodified fixture must give, derived by hand from the contents of the fixture (see BUILDER_NOTES_V5.md)
EXPECTED_ROWS = {
    ("TESTGENE1", "T4:90001"): "positive_strict", ("TESTGENE1", "T4:90003"): "positive_weak", ("TESTGENE1", "T4:90004"): "positive_weak",
    ("TESTGENE2A", "T4:90002"): "positive_strict", ("TESTGENE2B", "T4:90002"): "positive_strict",
    ("TESTGENE8", "T4:90003"): "positive_weak", ("TESTGENE9", "T4:90005"): "positive_weak",
    ("TESTGENE10", "T4:90001"): "no_benefit",
    **{("TESTGENE15", f"T4:900{20 + n}"): "positive_weak" for n in range(1, 9)},
    ("TESTGENE16", "T4:90001"): "positive_weak", ("TESTGENE16", "T4:90002"): "positive_weak", ("TESTGENE16", "T4:90010"): "positive_weak",
    ("TESTGENE20", "T4:90040"): "positive_strict", ("TESTGENE20", "T4:90006"): "positive_strict",
    ("TESTGENE21", "T4:90031"): "positive_strict", ("TESTGENE21", "T4:90032"): "positive_strict", ("TESTGENE21", "T4:90033"): "positive_weak",
    ("TESTGENE21", "T4:90034"): "positive_weak", ("TESTGENE21", "T4:90035"): "positive_weak", ("TESTGENE21", "T4:90038"): "positive_strict",
}
CLUSTER_ORDER = ["TESTGENE1", "TESTGENE10", "TESTGENE11", "TESTGENE12", "TESTGENE13", "TESTGENE14", "TESTGENE15", "TESTGENE16", "TESTGENE19", "TESTGENE20", "TESTGENE21", "TESTGENE23", "TESTGENE2A", "TESTGENE8"]


# ---------------------------------------------------------------------------------------------
# step 1: the pinned file
# ---------------------------------------------------------------------------------------------
def test_the_pin_is_the_one_of_the_protocol():
    text = (V5 / "benchmark" / "PROTOCOL_V5.md").read_text(encoding="utf-8")
    assert bd.PINNED.size == 2_219_471 and bd.PINNED.blob_sha1 == "bf71d119fc2cd7eaf66f8c5ef386a9076dccf883" and bd.PIN_COMMIT == "ab6845d2e53c229a565d9c8b31e72367cb2b5e73"
    for needle in (bd.PIN_COMMIT, bd.PINNED.blob_sha1, "2,219,471", bd.PIN_PATH):
        assert needle in text, needle
    assert bd.PINNED.url == f"https://raw.githubusercontent.com/bio-ontology-research-group/DDIEM/{bd.PIN_COMMIT}/{bd.PIN_PATH}" and bd.PINNED.host == "raw.githubusercontent.com"
    assert bd.PIN_PATH == "data/ddiem-data.2021-07-04.rdf"


def test_the_blob_hash_is_the_one_that_git_hash_object_gives():
    # the values were produced with `git hash-object --stdin`
    assert bd.git_blob_sha1(b"") == "e69de29bb2d1d6434b8b29ae775ad8c2e48c5391"
    assert bd.git_blob_sha1(b"test content\n") == "d670460b4b4aece5915caf5c68d12f560a9fe3e4"
    assert bd.git_blob_sha1(b"hello world\n") == "3b18e512dba79e4c8300dd08aeb37f8e728b8dad"
    data = b"x" * 1000
    assert bd.git_blob_sha1(data) == hashlib.sha1(b"blob 1000\0" + data).hexdigest()


def test_the_download_checks_size_and_blob_hash_and_keeps_the_file(world, work):
    path = bd.download_pinned(FIXTURE_PIN, world.transport, work / "dl")
    assert path.read_bytes() == FIXTURE_BYTES and path.name == "synthetic.rdf" and world.calls == [FIXTURE_PIN.url]
    again = bd.download_pinned(FIXTURE_PIN, world.transport, work / "dl")
    assert again == path and world.calls == [FIXTURE_PIN.url], "a file that is there and right is not downloaded again"
    assert not list((work / "dl").glob("*.part"))


def test_the_run_stops_when_the_hash_differs(world, work):
    same_size_other_bytes = b"y" * len(FIXTURE_BYTES)
    with pytest.raises(bd.HashMismatch, match="blob hash"):
        bd.download_pinned(FIXTURE_PIN, lambda url: same_size_other_bytes, work / "dl")
    with pytest.raises(bd.HashMismatch, match="bytes"):
        bd.download_pinned(FIXTURE_PIN, lambda url: FIXTURE_BYTES + b"\n", work / "dl")
    assert not list((work / "dl").glob("*")), "a file that fails the check is not kept"
    # a file already in the folder is checked the same way and is not replaced
    (work / "dl").mkdir(parents=True, exist_ok=True)
    (work / "dl" / "synthetic.rdf").write_bytes(b"z" * len(FIXTURE_BYTES))
    with pytest.raises(bd.HashMismatch):
        bd.download_pinned(FIXTURE_PIN, world.transport, work / "dl")
    assert (work / "dl" / "synthetic.rdf").read_bytes() == b"z" * len(FIXTURE_BYTES) and world.calls == []


def test_a_run_with_a_wrong_file_stops_before_anything_is_written(world):
    bad = make_world(world.root.parent / "bad", transport_data=FIXTURE_BYTES + b" ")
    with pytest.raises(bd.HashMismatch):
        run_world(bad)
    assert not bad.config.out_dir.exists() and not bad.config.hashes_file.exists()


def test_the_real_transport_calls_only_the_pinned_host():
    with pytest.raises(bd.BuildStopped, match="only raw.githubusercontent.com"):
        bd.http_transport("https://example.org/ddiem.rdf")


def test_the_command_line_has_no_option_that_changes_the_pin_the_thresholds_or_the_transport():
    options = {o for action in bd.build_parser()._actions for o in action.option_strings}
    assert options == {"-h", "--help", "--run", "--freeze-record", "--out-dir", "--hashes-file", "--block-c", "--dev", "--b-regression", "--cdg-genes", "--complexes", "--library-dir", "--bridge-table", "--bridge-record"}
    assert bd.THRESHOLDS == bd.Thresholds(150, 200, 300, 0.5, 0, 50)


# ---------------------------------------------------------------------------------------------
# step 2: the structure check, its thresholds, and what it prints
# ---------------------------------------------------------------------------------------------
def conforming_graph(diseases=150, drugs=200, procedures=300, clinical=50, with_identifier=100) -> Graph:
    """A graph that satisfies every shape, with exactly these numbers."""
    graph = Graph()
    for i in range(diseases):
        s = node("disease", f"G{i}")
        graph.add((s, RDF.type, bd.T_DISEASE))
        graph.add((s, RDFS.label, Literal(f"Synthetic disease {i}")))
        graph.add((s, bd.DC_IDENTIFIER, Literal(f"OMIM:{900000 + i}")))
    for j in range(drugs):
        s = node("drug", f"G{j}")
        graph.add((s, RDF.type, bd.T_DRUG))
        graph.add((s, RDFS.label, Literal(f"Synthetic drug {j}")))
        if j < with_identifier:
            graph.add((s, bd.DC_IDENTIFIER, Literal(f"SYNTHETIC:{j}")))
    for k in range(procedures):
        s = node("procedure", f"G{k}")
        for iri in (URIRef(bd.OBO + "DDIEM_0000011"), bd.T_PROCEDURE):
            graph.add((s, RDF.type, iri))
        if k < clinical:
            graph.add((s, RDF.type, URIRef(bd.OBO + "ECO_0007121")))
        graph.add((s, bd.P_HAS_PARTICIPANT, node("drug", f"G{k % max(drugs, 1)}")))
        if diseases:
            graph.add((s, bd.P_ABOUT_DISEASE, node("disease", f"G{k % diseases}")))
    return graph


def failed_criteria(graph: Graph) -> list[str]:
    return bd.structure_check(graph).failed_names()


def test_the_registered_thresholds_are_each_exact():
    """Section 6.2 step 2: fewer than 150 diseases, 200 drugs, 300 procedures that name a drug, half of the drugs with an identifier, a shape violation, fewer than 50 clinical procedures."""
    assert bd.structure_check(conforming_graph()).passed
    assert failed_criteria(conforming_graph(diseases=149)) == ["diseases"]
    assert failed_criteria(conforming_graph(drugs=199, with_identifier=100)) == ["drugs"]
    assert failed_criteria(conforming_graph(drugs=199, with_identifier=99)) == ["drugs", "drugs_with_any_identifier"]
    assert failed_criteria(conforming_graph(procedures=299)) == ["procedures_naming_a_drug"]
    assert failed_criteria(conforming_graph(with_identifier=99)) == ["drugs_with_any_identifier"], "fewer than half of the drugs"
    assert failed_criteria(conforming_graph(drugs=201, with_identifier=100)) == ["drugs_with_any_identifier"]
    assert bd.structure_check(conforming_graph(drugs=201, with_identifier=101)).passed
    assert failed_criteria(conforming_graph(clinical=49)) == ["procedures_classed_clinical"]
    graph = conforming_graph()
    graph.remove((node("disease", "G0"), RDFS.label, None))
    assert failed_criteria(graph) == ["shape_violations"], "one shape violation is enough"
    empty = bd.structure_check(Graph())
    assert not empty.passed and set(empty.failed_names()) == {"diseases", "drugs", "procedures_naming_a_drug", "drugs_with_any_identifier", "procedures_classed_clinical"}


def test_the_fixture_passes_its_own_thresholds_and_the_registered_ones_stop_it():
    report = bd.structure_check(fixture_graph(), FIXTURE_THRESHOLDS)
    assert report.passed and report.counts["shape_violations"] == 0
    registered = bd.structure_check(fixture_graph())
    assert registered.failed_names() == ["diseases", "drugs", "procedures_naming_a_drug"], "a small synthetic file cannot pass the registered minimums"
    counts = report.counts
    assert (counts["diseases"], counts["drugs"], counts["procedures_naming_a_drug"], counts["procedures_classed_clinical"], counts["drugs_with_any_identifier"]) == (25, 33, 66, 58, 27)
    assert (counts["combination_procedures"], counts["genes"], counts["phenotypes"], counts["proteins_or_enzymes"], counts["evidence_nodes"]) == (1, 25, 5, 2, 76)
    assert counts["procedures_naming_a_disease"] == 65 and counts["diseases_with_a_gene"] == 24 and counts["unlisted_evidence_classes"] == 1 and counts["procedures_with_an_unlisted_evidence_class"] == 2


def test_the_fixture_falls_below_each_threshold_when_it_is_altered():
    graph = fixture_graph()
    drop_type(graph, node("disease", "D23"), bd.T_DISEASE)      # no procedure refers to it
    report = bd.structure_check(graph, FIXTURE_THRESHOLDS)
    assert report.failed_names() == ["diseases"] and report.counts["diseases"] == 24
    graph = fixture_graph()
    for key in ("ALPHA", "BETA", "GAMMA", "DELTA", "CONFLICT", "DB_SPECIFIC", "DB_TWIN", "UNK_ID", "CID", "NUTR_DUAL", "UNQUALIFIED"):
        for predicate in (bd.DC_IDENTIFIER, bd.P_URL):
            graph.remove((node("drug", key), predicate, None))
    for key in [f"C{n}" for n in range(1, 9)] + [f"E{n}" for n in range(1, 9)]:
        graph.remove((node("drug", key), bd.DC_IDENTIFIER, None))
    report = bd.structure_check(graph, FIXTURE_THRESHOLDS)
    assert report.failed_names() == ["drugs_with_any_identifier"] and report.counts["drugs_with_any_identifier"] == 0
    graph = fixture_graph()
    keep = 16                     # 16 of 33 is below half, 17 is not
    ids = [f"C{n}" for n in range(1, 9)] + [f"E{n}" for n in range(1, 9)] + ["ALPHA", "GAMMA", "DELTA", "UNK_ID", "CID", "NUTR_DUAL", "DB_SPECIFIC", "DB_TWIN", "CONFLICT", "UNQUALIFIED", "BETA"]
    for key in ids[keep:]:
        for predicate in (bd.DC_IDENTIFIER, bd.P_URL):
            graph.remove((node("drug", key), predicate, None))
    assert bd.structure_check(graph, FIXTURE_THRESHOLDS).counts["drugs_with_any_identifier"] == keep
    assert bd.structure_check(graph, FIXTURE_THRESHOLDS).failed_names() == ["drugs_with_any_identifier"]
    graph = fixture_graph()
    for evidence in ("E001", "E002"):          # the two clinical records of P01
        for eco in ("ECO_0007121", "ECO_0006017"):
            graph.remove((node("evidence", evidence), RDF.type, URIRef(bd.OBO + eco)))
    report = bd.structure_check(graph, FIXTURE_THRESHOLDS)
    assert report.failed_names() == ["procedures_classed_clinical"] and report.counts["procedures_classed_clinical"] == 57
    graph = fixture_graph()
    graph.remove((node("disease", "D23"), RDFS.label, None))
    report = bd.structure_check(graph, FIXTURE_THRESHOLDS)
    assert report.failed_names() == ["shape_violations"] and report.violations == {"Disease|rdfs:label|missing": 1}


def test_every_kind_of_shape_violation_is_found_and_counted_by_shape_and_never_by_node():
    base = bd.structure_check(fixture_graph(), FIXTURE_THRESHOLDS)
    assert base.violations == {}

    def violations(mutate) -> dict:
        graph = fixture_graph()
        mutate(graph)
        return bd.structure_check(graph, FIXTURE_THRESHOLDS).violations

    p01, d01, e = node("procedure", "P01"), node("disease", "D01"), node("evidence", "E003")
    assert violations(lambda g: g.add((d01, RDFS.label, Literal("a second label")))) == {"Disease|rdfs:label|too_many": 1}
    assert violations(lambda g: g.remove((d01, bd.DC_IDENTIFIER, None))) == {"Disease|dc:identifier|missing": 1}
    assert violations(lambda g: g.add((d01, bd.P_GENE_OF_DISEASE, node("drug", "ALPHA")))) == {"Disease|obo:RO_0004020|reference_to_a_node_of_another_shape": 1}
    assert violations(lambda g: g.add((d01, bd.P_GENE_OF_DISEASE, URIRef(SYN + "gene/NOT_TYPED")))) == {"Disease|obo:RO_0004020|reference_to_a_node_of_another_shape": 1}
    assert violations(lambda g: g.add((d01, RDFS.label, URIRef(SYN + "x")))) == {"Disease|rdfs:label|too_many": 1}, "an IRI as a second label is one value too many"
    assert violations(lambda g: g.add((e, RDF.type, bd.T_GENE))) == {"Evidence|rdf:type|unexpected_type": 1, "Gene|rdf:type|unexpected_type": 1, "Gene|rdfs:label|missing": 1}
    assert violations(lambda g: g.add((e, RDF.type, URIRef("http://example.org/synthetic/other-class")))) == {"Evidence|rdf:type|unexpected_type": 1}
    assert violations(lambda g: g.add((e, RDF.type, URIRef(bd.OBO + "ECO_0007121")))) == {}, "an ECO class on an evidence record is read, not refused"
    assert violations(lambda g: g.remove((p01, bd.P_HAS_PARTICIPANT, None))) == {"Procedure|obo:RO_0000057|missing": 1}
    assert violations(lambda g: g.add((p01, bd.P_ABOUT_DISEASE, node("disease", "D02")))) == {"Procedure|obo:RO_0002599|too_many": 1}
    assert violations(lambda g: g.add((p01, bd.P_ABOUT_DISEASE, node("gene", "G1")))) == {"Procedure|obo:RO_0002599|too_many": 1}
    assert violations(lambda g: [g.remove((p01, bd.P_ABOUT_DISEASE, None)), g.add((p01, bd.P_ABOUT_DISEASE, node("gene", "G1")))]) == {"Procedure|obo:RO_0002599|reference_to_a_node_of_another_shape": 1}
    assert violations(lambda g: g.remove((p01, RDF.type, bd.T_PROCEDURE))) == {"Procedure|rdf:type|missing_type_OGMS_0000112": 1}
    only = fixture_graph()
    for t in list(only.objects(p01, RDF.type)):
        if t != bd.T_PROCEDURE:
            only.remove((p01, RDF.type, t))
    assert bd.structure_check(only, FIXTURE_THRESHOLDS).violations == {"Procedure|rdf:type|missing_a_type_besides_OGMS_0000112": 1}
    assert violations(lambda g: g.add((p01, bd.P_HAS_EVIDENCE, node("drug", "ALPHA")))) == {"Procedure|obo:RO_0002558|reference_to_a_node_of_another_shape": 1}
    assert violations(lambda g: g.add((p01, bd.P_FAILED, URIRef(SYN + "not-a-literal")))) == {"Procedure|ddiem:failedToContributeToCondition|not_a_literal": 1}
    assert violations(lambda g: g.add((node("drug", "ALPHA"), bd.P_PARTICIPATES_IN, Literal("not an iri")))) == {"Drug|ddiem:RO_0000056|not_an_iri": 1}
    assert violations(lambda g: g.remove((node("drug", "ALPHA"), RDFS.label, None))) == {"Drug|rdfs:label|missing": 1}
    assert violations(lambda g: g.remove((node("gene", "G1"), RDFS.label, None))) == {"Gene|rdfs:label|missing": 1}
    assert violations(lambda g: g.remove((node("phenotype", "PH01"), RDFS.label, None))) == {"Phenotype|rdfs:label|missing": 1}
    assert violations(lambda g: g.remove((node("protein", "PR1"), RDFS.label, None))) == {"ProtienOrEnzyme|rdfs:label|missing": 1}
    assert violations(lambda g: g.add((node("protein", "PR1"), bd.P_GENE_OF_PROTEIN, node("disease", "D01")))) == {"ProtienOrEnzyme|obo:RO_0002204|reference_to_a_node_of_another_shape": 1}
    combo = node("procedure", "CP1")
    assert violations(lambda g: g.remove((combo, bd.DC_PROVENANCE, None))) == {"Combination_Procedure|dc:provenance|missing": 1}
    assert violations(lambda g: g.remove((combo, bd.P_ABOUT_DISEASE, None))) == {"Combination_Procedure|obo:RO_0002599|missing": 1}
    assert violations(lambda g: g.remove((combo, bd.P_PART_OF, None))) == {"Combination_Procedure|obo:BFO_0000050|missing": 1}
    assert violations(lambda g: g.remove((combo, bd.P_HAS_EVIDENCE, None))) == {"Combination_Procedure|obo:RO_0002558|missing": 1}
    assert violations(lambda g: g.add((combo, RDF.type, URIRef(bd.OBO + "DDIEM_0000011")))) == {"Combination_Procedure|rdf:type|unexpected_type": 1}
    assert violations(lambda g: g.add((combo, bd.P_PART_OF, combo))) == {"Combination_Procedure|obo:BFO_0000050|reference_to_a_node_of_another_shape": 1}


def test_a_typed_blank_node_and_a_type_that_is_not_an_iri_are_violations():
    from rdflib import BNode

    graph = fixture_graph()
    blank = BNode()
    graph.add((blank, RDF.type, bd.T_DISEASE))
    graph.add((blank, RDFS.label, Literal("blank")))
    graph.add((blank, bd.DC_IDENTIFIER, Literal("OMIM:1")))
    assert bd.structure_check(graph, FIXTURE_THRESHOLDS).violations == {"Disease|node|not_an_iri": 1}
    graph = fixture_graph()
    graph.add((node("disease", "D01"), RDF.type, Literal("a literal type")))
    assert bd.structure_check(graph, FIXTURE_THRESHOLDS).violations == {"Disease|rdf:type|type_not_an_iri": 1}


def sensitive_strings(graph: Graph, node_names: bool = True) -> set[str]:
    """Every literal and (optionally) every node name of the fixture: a gene, a drug, a disease, a comment, an outcome or an identifier (an ECO class id is a type of evidence, which the check prints)."""
    found = {str(o) for o in graph.objects() if isinstance(o, Literal)}
    if node_names:
        found |= {str(s).rsplit("/", 1)[-1] for s in graph.subjects() if isinstance(s, URIRef)}
    return {s for s in found if len(s) >= 4 and not bd.eco_ids_in(s)}


def test_the_structure_check_prints_counts_and_class_ids_and_never_a_gene_a_drug_or_an_outcome(world, capsys):
    graph = fixture_graph()
    secrets = sensitive_strings(graph)
    assert {"TESTGENE1", "Testdrug-Alpha", "Synthetic disorder 01", "SYNTHETIC-EVIDENCE-001"} <= secrets
    assert any("failed to contribute" in s for s in secrets) and any(s.startswith("SYNTHETIC COMMENT") for s in secrets)
    # a violation line is printed too: it holds schema terms only
    graph.add((node("disease", "D01"), RDFS.label, Literal("a second label that must not be printed")))
    secrets.add("a second label that must not be printed")
    report = bd.structure_check(graph, FIXTURE_THRESHOLDS)
    printed = "\n".join(bd.format_structure_report(report))
    assert "Disease|rdfs:label|too_many: 1" in printed and "DDIEM_0000011 (metabolite replacement)" in printed and "ECO:0007121 on an evidence record" in printed
    lowered = printed.lower()
    for secret in secrets:
        assert secret.lower() not in lowered, f"the structure check printed {secret!r}"
    # and the whole run, which prints the structure check and then counts
    report, lines = run_world(world)
    end = next(i for i, line in enumerate(lines) if line.startswith("  result:"))
    structure_text, later_text = "\n".join(lines[: end + 1]).lower(), "\n".join(lines[end + 1:]).lower()
    for secret in sensitive_strings(fixture_graph()):
        assert secret.lower() not in structure_text, f"the structure check printed {secret!r}"
    for secret in sensitive_strings(fixture_graph(), node_names=False):   # the counts that follow name reasons such as "conflict", but no label, identifier, comment or gene symbol
        assert secret.lower() not in later_text, f"the run printed {secret!r}"
    text = structure_text + later_text
    assert capsys.readouterr().out == "", "the run prints only through the function that it is given"
    # the other class IRI that is not a schema class is shown by a hash, never in clear
    assert re.search(r"other_type_[0-9a-f]{8}: 1", "\n".join(lines)) and "class-without-a-ddiem-class" not in text


def test_the_structure_check_reads_no_outcome():
    """Cutting every outcome property out of the file changes no count of the check: it does not look at what a procedure did."""
    def without_size(report):
        data = report.to_json()
        data["counts"] = {k: v for k, v in data["counts"].items() if k != "triples"}   # the number of triples of the file is a count of the file, not of an outcome
        return data

    full = without_size(bd.structure_check(fixture_graph(), FIXTURE_THRESHOLDS))
    graph = fixture_graph()
    for predicate in (bd.P_FAILED, bd.P_EFFECT_ON_PHENOTYPE, bd.P_CONTRIBUTES, RDFS.comment):
        for s, o in list(graph.subject_objects(predicate)):
            if str(s).startswith(SYN + "procedure/"):
                graph.remove((s, predicate, o))
    assert without_size(bd.structure_check(graph, FIXTURE_THRESHOLDS)) == full
    model = bd.build_model(fixture_graph(), bd.build_index(fixture_graph()))
    assert not any(p.effect or p.failed or p.comment or p.failed_text for p in model.procedures), "the model of the check holds no outcome"
    labelled = bd.build_model(fixture_graph(), bd.build_index(fixture_graph()), outcomes=True)
    assert any(p.effect for p in labelled.procedures) and any(p.failed for p in labelled.procedures)


def test_parsing_never_lets_a_warning_with_a_node_name_reach_the_console(work, capfd, caplog):
    odd = work / "odd.rdf"
    odd.parent.mkdir(parents=True, exist_ok=True)
    odd.write_text('<?xml version="1.0"?>\n<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#">\n'
                   '  <rdf:Description rdf:about="http://example.org/drug/SECRET DRUG NAME with spaces"><rdfs:label>SECRET LABEL</rdfs:label>'
                   '<rdf:type rdf:resource="http://example.org/has space/Type"/></rdf:Description>\n</rdf:RDF>\n', encoding="utf-8")
    with caplog.at_level("DEBUG"):
        graph = bd.parse_graph(odd)
    captured = capfd.readouterr()
    assert graph is not None and len(graph) == 2
    assert "SECRET" not in captured.out + captured.err + caplog.text, "no node name on the console or in the log"
    assert bd.logging.getLogger("rdflib").level == 0, "the level of the rdflib logger is restored"
    assert bd.parse_graph(work / "missing.rdf") is None


def test_the_structure_check_counts_the_class_and_evidence_types_it_found():
    report = bd.structure_check(fixture_graph(), FIXTURE_THRESHOLDS)
    assert report.class_counts["DDIEM_0000011 (metabolite replacement)"] == 45 and report.class_counts["DDIEM_0000009 (dietary exclusion)"] == 2 and report.class_counts["no DDIEM class"] == 1
    assert sum(1 for k in report.class_counts if k.startswith("DDIEM_")) == 16 and sum(1 for k in report.class_counts if k.startswith("other_type_")) == 1
    assert report.evidence_counts["ECO:0007121 on a procedure"] == 3 and report.evidence_counts["ECO:0000501 on an evidence record"] == 2
    assert report.evidence_counts["ECO:0001565 on an evidence record"] == 1 and report.evidence_counts["ECO:0000305 on an evidence record"] == 1
    assert report.counts["procedures_with_an_unlisted_evidence_class"] == 2 and "ECO:0000501" not in bd.CLINICAL_ECO and "ECO:0000501" not in bd.NOT_CLINICAL_ECO


def test_a_file_that_is_not_rdf_xml_stops_the_run_with_a_report_and_no_labels(world):
    broken = make_world(world.root.parent / "broken", transport_data=b"<not xml")
    pin = bd.Pin(url=FIXTURE_PIN.url, size=len(b"<not xml"), blob_sha1=bd.git_blob_sha1(b"<not xml"), filename="broken.rdf")
    lines: list[str] = []
    with pytest.raises(bd.StructureCheckFailed, match="file_is_not_readable_rdf_xml"):
        bd.run(broken.config, transport=broken.transport, pin=pin, thresholds=FIXTURE_THRESHOLDS, echo=lines.append)
    report = json.loads((broken.config.out_dir / bd.REPORT_NAME).read_text(encoding="utf-8"))
    assert report["status"] == "could_not_be_built" and report["reason"] == ["file_is_not_readable_rdf_xml"]
    assert not (broken.config.out_dir / bd.TRUTH_NAME).exists() and not broken.config.hashes_file.exists()
    assert any("could not be read as RDF/XML" in line for line in lines)


def test_a_failed_structure_check_writes_the_reason_and_no_label_and_a_second_run_refuses(world):
    tight = bd.Thresholds(min_diseases=26, min_drugs=33, min_procedures_naming_a_drug=66, min_share_of_drugs_with_an_identifier=0.5, max_shape_violations=0, min_clinical_procedures=58)
    lines: list[str] = []
    with pytest.raises(bd.StructureCheckFailed) as caught:
        bd.run(world.config, transport=world.transport, pin=FIXTURE_PIN, thresholds=tight, echo=lines.append)
    assert caught.value.report.failed_names() == ["diseases"] and "block D could not be built" in str(caught.value)
    assert any("STOP" in line and "diseases" in line for line in lines)
    out = world.config.out_dir
    assert sorted(p.name for p in out.iterdir()) == [bd.REPORT_NAME], "only the report of the reason is written"
    report = json.loads((out / bd.REPORT_NAME).read_text(encoding="utf-8"))
    assert report["status"] == "could_not_be_built" and report["reason"] == ["diseases"] and "pairs" not in report and "units" not in report
    assert not world.config.hashes_file.exists()
    with pytest.raises(bd.BuildRefused, match="exists already"):
        run_world(world)


# ---------------------------------------------------------------------------------------------
# step 3 and 4: the unit and what is left out
# ---------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def module_work(tmp_path_factory):
    """A work folder for the fixtures that are built once per module; version 5 code writes only inside the package or its work folder."""
    path = tmp_path_factory.mktemp("module_work")
    patch = pytest.MonkeyPatch()
    patch.setenv("CDG_V5_WORK", str(path))
    yield path
    patch.undo()


@pytest.fixture(scope="module")
def reference(module_work) -> bd.Reference:
    world = make_world(module_work / "reference")
    return bd.read_reference(world.dev, world.config.b_regression, world.block_c, world.config.cdg_genes)


def fixture_model(outcomes=True) -> bd.Model:
    graph = fixture_graph()
    return bd.build_model(graph, bd.build_index(graph), outcomes=outcomes)


def test_exclusions_by_gene_block_cdg_gene_and_omim_number(reference):
    model = fixture_model()
    reasons = {iri.rsplit("/", 1)[-1]: bd.exclusion_reasons(d, reference) for iri, d in model.diseases.items()}
    assert reasons["D03"] == ["gene_in_dev_v4"] and reasons["D04"] == ["gene_in_v3_B_regression"] and reasons["D05"] == ["gene_in_sealed_C"]
    assert reasons["D06"] == ["gene_in_cdg198"], "the symbol of a CDG gene"
    assert reasons["D06B"] == ["gene_in_cdg198"], "a previous symbol of a CDG gene"
    assert reasons["D06C"] == ["gene_in_cdg198"], "the HGNC identifier of a CDG gene on a gene node with another label"
    assert reasons["D07"] == ["omim_number"], "an excluded OMIM number in the identifier"
    assert reasons["D07B"] == ["omim_number"], "an excluded OMIM number in the label"
    assert reasons["D22"] == ["gene_in_dev_v4"], "one excluded gene is enough, and the disease is left out whole"
    left_out = {k for k, v in reasons.items() if v}
    assert left_out == {"D03", "D04", "D05", "D06", "D06B", "D06C", "D07", "D07B", "D22"}
    assert not any(reasons[k] for k in reasons if k not in left_out)


def test_the_ten_omim_numbers_are_those_of_the_protocol_and_are_matched_as_whole_numbers():
    text = (V5 / "benchmark" / "PROTOCOL_V5.md").read_text(encoding="utf-8")
    assert bd.OMIM_EXCLUDED == ("162300", "227810", "232400", "234500", "248360", "261600", "602522", "606785", "608643", "611283")
    assert all(n in text for n in bd.OMIM_EXCLUDED)
    ref = bd.Reference({b: frozenset() for b in bd.BLOCKS}, {b: frozenset() for b in bd.BLOCKS})

    def disease(label="x", text=""):
        return bd.DiseaseRec("http://example.org/d", label, f"{label} | {text}", ())

    assert bd.exclusion_reasons(disease(text="OMIM:261600"), ref) == ["omim_number"]
    assert bd.exclusion_reasons(disease(text="PS261600 and others"), ref) == ["omim_number"]
    assert bd.exclusion_reasons(disease(text="2616001"), ref) == [] and bd.exclusion_reasons(disease(text="9261600"), ref) == []
    assert bd.exclusion_reasons(disease(label="Disease (OMIM 611283)"), ref) == ["omim_number"]
    assert bd.exclusion_reasons(disease(text="OMIM:261601"), ref) == []


def test_the_exclusions_count_each_reason_in_the_report(built):
    exclusions = built.report["exclusions"]
    assert exclusions == {"diseases": 25, "diseases_left_out": 9, "diseases_with_no_gene": 1, "diseases_kept_with_a_gene": 15,
                          "left_out_by_reason": {"gene_in_cdg198": 3, "gene_in_dev_v4": 2, "gene_in_sealed_C": 1, "gene_in_v3_B_regression": 1, "omim_number": 2}}
    for gene in ("TESTGENE3", "TESTGENE4", "TESTGENE5", "TESTGENE6", "TESTGENE6OLD", "TESTGENE6ID", "TESTGENE7", "TESTGENE7B", "TESTGENE22"):
        assert gene not in set(built.truth["gene"]) | set(built.avoid["gene"])


def test_the_real_reference_files_load_with_the_counts_of_the_protocol():
    """The development, block B and CDG files are open to everyone; block C is never opened here (a mini file stands in)."""
    dev = bd.read_columns(paths_v5.TRUTH_V4 / "truth_v4_dev.csv", ["gene", "cluster_id"])
    b = bd.read_columns(paths_v5.TRUTH_V4 / "truth_v4_v3B_regression.csv", ["gene", "cluster_id"])
    cdg = bd.read_columns(paths_v5.V3 / "shared" / "cdg_gene_universe_v2.csv", ["gene", "hgnc_id", "entrez_id", "ensembl_gene_id", "previous_symbols"])
    assert (dev["gene"].nunique(), dev["cluster_id"].nunique(), b["gene"].nunique(), b["cluster_id"].nunique(), len(cdg), cdg["gene"].nunique()) == (170, 97, 65, 51, 198, 198)
    default = bd.RunConfig()
    assert default.dev == paths_v5.TRUTH_V4 / "truth_v4_dev.csv" and default.b_regression == paths_v5.TRUTH_V4 / "truth_v4_v3B_regression.csv"
    assert default.cdg_genes == paths_v5.V3 / "shared" / "cdg_gene_universe_v2.csv" and default.complexes == paths_v5.LIBRARY_V4 / "complexportal_human.csv.gz"
    assert default.block_c == paths_v5.SEALED_C and default.out_dir == paths_v5.SEALED_D_DIR and default.hashes_file == V5 / "shared" / "SEALED_D_HASHES.txt"
    assert default.freeze_record == V5 / "benchmark" / "PROTOCOL_FROZEN_V5.json"
    complexes = bd.read_complexes(default.complexes)
    assert len(complexes) > 100 and all(isinstance(g, frozenset) and all(x == x.upper() for x in g) for _cid, g in complexes)
    library = bd.load_library(default.library_dir, default.library_record)
    equivalence = pd.read_csv(default.library_dir / "equivalence_v4.csv", dtype=str)
    assert len(library.items) == 4375 + 1078 - 129 and len(equivalence) == 108 and len(library.group_of) == int(equivalence["therapeutic_id"].isin(set(library.items)).sum()) == 83
    table = bd.load_bridge(default.bridge_table, default.bridge_record, library)
    assert len(table) == 2967 and sum(len(v) for v in table.values()) == 4095


# ---------------------------------------------------------------------------------------------
# step 5: clusters
# ---------------------------------------------------------------------------------------------
def kept_diseases(model, reference):
    return [d for d in model.diseases.values() if d.genes and not bd.exclusion_reasons(d, reference)]


def test_clusters_are_components_of_the_disease_gene_graph_merged_through_shared_complexes(reference):
    model = fixture_model()
    kept = kept_diseases(model, reference)
    plain = bd.assign_clusters(kept, [])
    assert plain["TESTGENE2A"] == plain["TESTGENE2B"], "two genes of one disease"
    assert plain["TESTGENE8"] != plain["TESTGENE9"], "no complex, no merge"
    assert len(set(plain.values())) == 15 and set(plain) == {k for d in kept for g in d.genes for k in [g.key]}
    complexes = [(cid, frozenset(g.split(";"))) for cid, g in COMPLEXES]
    merged = bd.assign_clusters(kept, complexes)
    assert merged["TESTGENE8"] == merged["TESTGENE9"], "two diseases that share a ComplexPortal complex are one cluster"
    assert len(set(merged.values())) == 14
    assert merged["TESTGENE1"] != merged["TESTGENE2A"], "a complex with one gene of the file does not merge anything"
    assert "TESTGENE99" not in merged and "TESTGENE30" not in merged and "TESTGENE3" not in merged, "genes that are not in a kept disease are not in the graph"
    ordered = sorted(set(merged.values()))
    assert ordered == [f"D5_CL{n:03d}" for n in range(1, 15)]
    first_of_cluster = {}
    for gene, cluster in sorted(merged.items()):
        first_of_cluster.setdefault(cluster, gene)
    assert [first_of_cluster[c] for c in ordered] == CLUSTER_ORDER, "clusters are numbered by their smallest gene"


def test_a_chain_of_complexes_joins_diseases_and_cluster_ids_are_deterministic():
    def gene(key):
        return bd.GeneRec(key, key, frozenset({key}))

    diseases = [bd.DiseaseRec(f"d{i}", f"d{i}", "", (gene(f"GENE{i}"),)) for i in range(1, 6)]
    complexes = [("c1", frozenset({"GENE1", "GENE2"})), ("c2", frozenset({"GENE2", "GENE3"})), ("c3", frozenset({"GENE5", "GENE4"}))]
    first = bd.assign_clusters(diseases, complexes)
    assert first["GENE1"] == first["GENE2"] == first["GENE3"] and first["GENE4"] == first["GENE5"] and first["GENE1"] != first["GENE4"]
    assert bd.assign_clusters(list(reversed(diseases)), list(reversed(complexes))) == first
    assert sorted(set(first.values())) == ["D5_CL001", "D5_CL002"]
    many = [bd.DiseaseRec(f"d{i}", "d", "", (gene(f"G{i:04d}"),)) for i in range(1200)]
    assert max(bd.assign_clusters(many, []).values()) == "D5_CL1200", "the number of digits grows with the number of clusters"
    assert bd.assign_clusters([], complexes) == {}


def test_cluster_ids_do_not_collide_with_those_of_other_blocks_and_the_run_stops_if_they_do(world):
    pd.DataFrame({"truth_id": ["T4R_1"], "gene": ["TESTGENE3"], "cluster_id": ["D5_CL001"]}).to_csv(world.dev, index=False)
    with pytest.raises(bd.BuildStopped, match="cluster ids of block D are already used"):
        run_world(world)


def test_the_report_counts_clusters_and_those_that_share_a_complex_with_another_block(built):
    clusters = built.report["clusters"]
    assert clusters == {"clusters": 14, "genes": 16, "clusters_with_a_complex_shared_with_a_gene_of_another_block": 1}, "CPX-FAKE3 holds a gene of the development block and TESTGENE8"
    assert sorted(set(built.truth["cluster_id"])) == ["D5_CL001", "D5_CL002", "D5_CL007", "D5_CL008", "D5_CL010", "D5_CL011", "D5_CL013", "D5_CL014"]
    by_gene = dict(zip(built.truth["gene"], built.truth["cluster_id"]))
    assert by_gene["TESTGENE8"] == by_gene["TESTGENE9"] == "D5_CL014" and by_gene["TESTGENE2A"] == by_gene["TESTGENE2B"] == "D5_CL013"


# ---------------------------------------------------------------------------------------------
# step 6: the clinical rule
# ---------------------------------------------------------------------------------------------
def proc(model, key):
    return next(p for p in model.procedures if p.iri.endswith("/procedure/" + key))


def test_the_clinical_rule_and_the_evidence_classes():
    assert bd.CLINICAL_ECO == {"ECO:0007121", "ECO:0006017"} and set(bd.NOT_CLINICAL_ECO) == {"ECO:0000179", "ECO:0001565", "ECO:0000305"}
    model = fixture_model()
    expect = {
        "P01": (True, {"ECO:0007121", "ECO:0006017"}, 2),      # two clinical records
        "P03": (True, {"ECO:0007121"}, 2),                       # the class sits on the procedure, the two records have none and take it
        "P09": (True, {"ECO:0006017"}, 1),
        "P10": (True, {"ECO:0007121"}, 1),                       # one clinical record and one animal record
        "P15": (False, set(), 0), "P16": (False, set(), 0), "P17": (False, set(), 0),   # animal, cell-based, curator inference
        "P18": (False, set(), 0),                                # a class that is not listed
        "P19": (False, set(), 0),                                # no class at all
        "P70": (True, {"ECO:0007121"}, 2), "P71": (True, {"ECO:0007121", "ECO:0006017"}, 2), "P72": (True, {"ECO:0007121"}, 1),
        "P73": (True, {"ECO:0007121"}, 0),                       # clinical and animal on the procedure: clinical, but no record can be placed
        "P74": (True, {"ECO:0007121"}, 1),                       # two records with one identifier are one record
        "P75": (False, set(), 0), "P76": (False, set(), 0),
        "P77": (True, {"ECO:0007121", "ECO:0006017"}, 2),        # the class is read from the identifier of the record, which is then not its key
    }
    for key, (clinical, classes, records) in expect.items():
        got_clinical, got_classes, keys = bd.evidence_of(proc(model, key))
        assert (got_clinical, set(got_classes), len(keys)) == (clinical, classes, records), key
    assert bd.evidence_of(proc(model, "P77"))[2] == {"https://example.org/synthetic-evidence/u1", "https://example.org/synthetic-evidence/u2"}
    assert bd.evidence_of(proc(model, "P74"))[2] == {"SYNTHETIC-SHARED-RECORD"}


def test_an_unlisted_evidence_class_is_not_clinical_and_is_counted(built):
    structure = built.report["structure"]
    assert structure["counts"]["unlisted_evidence_classes"] == 1 and structure["evidence_counts"]["ECO:0000501 on an evidence record"] == 2
    assert built.report["procedures"]["not_clinical"] == 8


def test_eco_ids_are_read_from_types_and_exact_curies_only():
    assert bd.eco_ids_in("http://purl.obolibrary.org/obo/ECO_0007121") == {"ECO:0007121"} and bd.eco_ids_in("ECO:0006017") == {"ECO:0006017"}
    assert bd.eco_ids_in("RECO_0007121") == set() and bd.eco_ids_in("ECO:00071210") == set() and bd.eco_ids_in("ECO:123") == set()


# ---------------------------------------------------------------------------------------------
# steps 7 and 8: the labels
# ---------------------------------------------------------------------------------------------
def outcome(model, key, kept=True):
    return bd.label_procedure(proc(model, key), kept)


def test_the_classes_of_the_protocol_and_every_child_class_are_eligible():
    assert bd.ELIGIBLE_GROUPS == {"metabolite_replacement": "DDIEM_0000011", "dietary_supplementation": "DDIEM_0000010", "activity_modification": "DDIEM_0000012", "functional_complementation": "DDIEM_0000021"}
    kinds = {c: bd.classify([c]).kind for c in bd.CLASSES}
    eligible = {c for c, k in kinds.items() if k == "eligible"}
    assert eligible == {"DDIEM_0000010", "DDIEM_0000011", "DDIEM_0000012", "DDIEM_0000017", "DDIEM_0000018", "DDIEM_0000019", "DDIEM_0000021", "DDIEM_0000015", "DDIEM_0000016"}
    assert kinds["DDIEM_0000013"] == "symptomatic" and kinds["DDIEM_0000009"] == "dietary_exclusion"
    assert {c for c, k in kinds.items() if k == "other"} == {"DDIEM_0000001", "DDIEM_0000002", "DDIEM_0000004", "DDIEM_0000005", "DDIEM_0000006", "DDIEM_0000008", "DDIEM_0000014", "DDIEM_0000020", "DDIEM_0000022", "DDIEM_0000023"}
    assert bd.classify(["DDIEM_0000011", "DDIEM_0000013"]).kind == "mixed" and bd.classify(["DDIEM_0000010", "DDIEM_0000009"]).kind == "mixed" and bd.classify(["DDIEM_0000013", "DDIEM_0000009"]).kind == "mixed"
    assert bd.classify([]).kind == "other" and bd.classify(["DDIEM_0000011", "DDIEM_0000012"]).groups == ("activity_modification", "metabolite_replacement")


def test_the_class_tree_is_the_one_of_ddiem_owl():
    """Every class of the ontology file at the pinned commit, with its parent and label (read from ddiem.owl on 30 Nov 2026)."""
    assert len(bd.CLASSES) == 21 and all(parent == "OGMS_0000112" or parent in bd.CLASSES for _label, parent in bd.CLASSES.values())
    assert bd.CLASSES["DDIEM_0000011"] == ("metabolite replacement", "DDIEM_0000006") and bd.CLASSES["DDIEM_0000010"] == ("dietary supplementation", "DDIEM_0000008")
    assert bd.CLASSES["DDIEM_0000012"][0].startswith("activity modification") and bd.CLASSES["DDIEM_0000021"][0] == "functional complementation of a genetically defective protein"
    assert bd.closure(["DDIEM_0000017"]) == {"DDIEM_0000017", "DDIEM_0000012", "DDIEM_0000006", "DDIEM_0000002", "DDIEM_0000005", "DDIEM_0000001"}
    assert bd.CLASSES["DDIEM_0000023"] == ("combination therapeutic procedure", "OGMS_0000112")


def test_each_branch_of_the_labels():
    model = fixture_model()
    assert outcome(model, "P01") == ("positive", "positive")
    assert outcome(model, "P10") == ("positive", "positive")
    assert outcome(model, "P11") == ("no_benefit", "no_benefit"), "a failed-to-contribute statement and no phenotype effect"
    assert outcome(model, "P12") == ("dropped", "effect_and_failure"), "an effect and a failure: dropped and counted"
    assert outcome(model, "P11B") == ("dropped", "no_effect_and_no_failure_recorded"), "the contributes-to-condition text is no effect"
    assert outcome(model, "P13") == ("dropped", "symptomatic_not_counted")
    assert outcome(model, "P14") == ("avoid", "dietary_exclusion") and outcome(model, "P14B") == ("dropped", "not_clinical")
    assert all(outcome(model, k) == ("dropped", "not_clinical") for k in ("P15", "P16", "P17", "P18", "P19", "P75", "P76"))
    assert all(outcome(model, k) == ("dropped", "class_not_eligible") for k in ("P50", "P51", "P52", "P53", "P54", "P55"))
    assert outcome(model, "P56") == ("dropped", "mixed_class")
    assert outcome(model, "P41") == ("dropped", "names_no_disease")
    assert outcome(model, "P04", kept=False) == ("dropped", "disease_left_out_or_without_a_gene")
    assert all(outcome(model, f"P{n}")[0] == "positive" for n in range(20, 28)), "every eligible class and child class"
    assert outcome(model, "P65") == ("no_benefit", "no_benefit")


def test_no_benefit_needs_the_same_class_and_clinical_gates_as_a_positive():
    model = fixture_model()
    failed_only = bd.ProcRec(**{**proc(model, "P11").__dict__, "class_ids": ("DDIEM_0000013",), "call": bd.classify(["DDIEM_0000013"])})
    assert bd.label_procedure(failed_only, True) == ("dropped", "symptomatic_not_counted")
    other = bd.ProcRec(**{**proc(model, "P11").__dict__, "class_ids": ("DDIEM_0000020",), "call": bd.classify(["DDIEM_0000020"])})
    assert bd.label_procedure(other, True) == ("dropped", "class_not_eligible")
    animal = bd.ProcRec(**{**proc(model, "P11").__dict__, "eco_own": frozenset({"ECO:0000179"}), "evidence": ()})
    assert bd.label_procedure(animal, True) == ("dropped", "not_clinical")


def test_the_procedure_funnel_of_the_report(built):
    assert built.report["procedures"] == {
        "procedures_naming_a_drug": 66, "names_no_disease": 1, "disease_left_out": 9, "disease_without_a_gene": 1, "symptomatic_not_counted": 1, "mixed_class": 1, "class_not_eligible": 6,
        "not_clinical": 8, "effect_and_failure": 1, "no_effect_and_no_failure_recorded": 1, "dietary_exclusion": 1, "positive": 34, "no_benefit": 2, "combination_procedures_name_no_drug_and_are_not_units": 1}
    p = built.report["procedures"]
    assert p["procedures_naming_a_drug"] == sum(v for k, v in p.items() if k not in ("procedures_naming_a_drug", "combination_procedures_name_no_drug_and_are_not_units"))


def test_a_combination_procedure_names_no_drug_and_makes_no_unit():
    model = fixture_model()
    assert model.counts["combination_procedures"] == 1 and all(p.drugs for p in model.procedures)
    assert not any(p.iri.endswith("/CP1") for p in model.procedures)


def test_no_contraindicated_label_is_ever_built(built):
    assert set(built.truth["label"]) == {"positive_strict", "positive_weak", "no_benefit"} and set(built.avoid["label"]) == {"avoid_exploratory"}
    assert "contraindicated" not in set(built.truth["label"]) | set(built.avoid["label"])


def test_strict_needs_two_distinct_clinical_records_and_records_are_pooled_over_a_pair(built):
    rows = {(r.gene, r.therapeutic_id): r for r in built.truth.itertuples()}
    assert rows[("TESTGENE20", "T4:90040")].label == "positive_strict", "two procedures, one clinical record each, one pair"
    assert rows[("TESTGENE1", "T4:90001")].label == "positive_strict" and rows[("TESTGENE1", "T4:90003")].label == "positive_weak"
    assert rows[("TESTGENE21", "T4:90035")].label == "positive_weak", "two records with the same identifier"
    assert rows[("TESTGENE21", "T4:90034")].label == "positive_weak" and rows[("TESTGENE21", "T4:90033")].label == "positive_weak"
    assert "SYNTHETIC-SHARED-RECORD" in rows[("TESTGENE21", "T4:90035")].source


# ---------------------------------------------------------------------------------------------
# step 9: the mapping
# ---------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def mapping_inputs(module_work):
    world = make_world(module_work / "mapping")
    library = bd.load_library(world.library)
    bridge_rows = bd.load_bridge(world.bridge_table, world.bridge_record, library)
    return library, bridge_rows


def drug_record(key) -> bd.DrugRec:
    return fixture_model().drugs[SYN + "drug/" + key]


def test_the_mapping_reasons_one_by_one(mapping_inputs):
    library, bridge_rows = mapping_inputs
    got = {key: bd.map_drug(drug_record(key), library, bridge_rows) for key in ("ALPHA", "BETA", "GAMMA", "DELTA", "EPSILON", "ZETA", "ZETAHCL", "TWIN", "DB_TWIN", "CONFLICT", "DB_SPECIFIC", "UNK_ID", "NOID", "UNQUALIFIED", "CID", "NUTR_DUAL", "THETA", "C3")}
    assert got["ALPHA"] == bd.Mapped("T4:90001", "mapped_by_chebi")
    assert got["DELTA"] == bd.Mapped("T4:90004", "mapped_by_chebi"), "a nutrient that only the nutrient library holds"
    assert got["NUTR_DUAL"] == bd.Mapped("T4:90010", "mapped_by_chebi")
    assert got["BETA"] == bd.Mapped("T4:90002", "mapped_by_pubchem"), "the compound identifier from a PubChem url"
    assert got["CID"] == bd.Mapped("T4:90002", "mapped_by_pubchem"), "an identifier written CID:number"
    assert got["GAMMA"] == bd.Mapped("T4:90003", "mapped_by_drugbank"), "through the bridge table"
    assert got["DB_SPECIFIC"] == bd.Mapped("T4:90001", "mapped_by_drugbank"), "a link through ChEBI wins over a link that only the ChEMBL family gives"
    assert got["EPSILON"] == bd.Mapped("T4:90005", "mapped_by_name"), "the salt-stripped lower-cased name"
    assert got["ZETA"] == bd.Mapped("T4:90006", "mapped_by_name") and got["ZETAHCL"] == bd.Mapped("T4:90007", "mapped_by_name"), "the exact name comes first and is not stripped"
    assert got["THETA"] == bd.Mapped("T4:90040", "mapped_by_name") and got["C3"] == bd.Mapped("T4:90023", "mapped_by_name")
    assert got["CONFLICT"] == bd.Mapped(None, "unmapped_identifier_conflict"), "two identifiers that point at two items"
    assert got["DB_TWIN"] == bd.Mapped(None, "unmapped_identifier_ambiguous"), "a family without a specific link"
    assert got["TWIN"] == bd.Mapped(None, "unmapped_name_ambiguous"), "one name, two items that are not equivalent"
    assert got["UNK_ID"] == bd.Mapped(None, "unmapped_identifier_not_in_library_and_no_name_match")
    assert got["NOID"] == bd.Mapped(None, "unmapped_no_identifier_and_no_name_match")
    assert got["UNQUALIFIED"] == bd.Mapped(None, "unmapped_no_identifier_and_no_name_match"), "PubChem:number without compound or CID is not an identifier"


def test_identifiers_are_read_from_ids_urls_and_curies_and_a_bare_number_is_not_an_identifier():
    ids = bd.drug_ids(["CHEBI:15377", "http://purl.obolibrary.org/obo/CHEBI_00123", "https://go.drugbank.com/drugs/DB00945", "db01234", "https://pubchem.ncbi.nlm.nih.gov/compound/2244",
                       "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/5793", "https://pubchem.ncbi.nlm.nih.gov/compound?cid=311", "http://identifiers.org/pubchem.compound/702",
                       "PubChem Compound: 3333", "PubChem CID 4444", "CID:5555", "CID 6666"])
    assert ids.chebi == {"CHEBI:15377", "CHEBI:123"} and ids.drugbank == {"DB00945", "DB01234"}
    assert ids.pubchem == {"2244", "5793", "311", "702", "3333", "4444", "5555"}, "a bare 'CID 6666' without a colon is not read"
    for text in ("12345", "PubChem:12345", "PubChem substance 12345", "SID:12345", "cid=12345", "ADB12345", "DB1234", "DB123456", "CHEBI:", "KEGG:C00001", "https://example.org/cid=77"):
        assert not bd.drug_ids([text]).any, text
    assert bd.drug_ids(["DB00945", "DB00945"]).drugbank == {"DB00945"}


def test_salt_stripping_is_exact_and_leaves_names_that_are_only_salt_words():
    assert bd.strip_salts("sodium phenylbutyrate") == "phenylbutyrate" and bd.strip_salts("pyridoxine hydrochloride") == "pyridoxine"
    assert bd.strip_salts("zinc sulfate heptahydrate") == "zinc" and bd.strip_salts("disodium phosphate monohydrate") == "disodium phosphate monohydrate"
    assert bd.strip_salts("sodium chloride") == "sodium chloride" and bd.strip_salts("calcium carbonate") == "calcium carbonate" and bd.strip_salts("sodium") == "sodium"
    assert bd.strip_salts("l-carnitine") == "l-carnitine" and bd.strip_salts("potassium sodium tartrate") == "potassium sodium tartrate"
    assert bd.norm_name("  Testdrug  BETA ") == "testdrug beta" and bd.norm_name("Åcid") == "åcid", "lower case after Unicode normalisation"


def test_there_is_no_fuzzy_matching(mapping_inputs):
    library, bridge_rows = mapping_inputs

    def drug(*labels, ids=bd.IdSet()):
        return bd.DrugRec("http://example.org/x", labels, ids, False)

    assert bd.map_drug(drug("testdrug-alph"), library, bridge_rows).tid is None and bd.map_drug(drug("testdrug-alpha2"), library, bridge_rows).tid is None
    assert bd.map_drug(drug("Testdrug-Alpha"), library, bridge_rows).tid == "T4:90001" and bd.map_drug(drug("TESTDRUG-ALPHA", "something else"), library, bridge_rows).tid == "T4:90001"
    assert bd.map_drug(drug("testdrug-alpha", "testdrug-beta"), library, bridge_rows).reason == "unmapped_name_ambiguous", "two labels that name two items"
    assert bd.map_drug(drug("", "  "), library, bridge_rows).tid is None
    assert bd.map_drug(drug("sodium testdrug-epsilon hydrochloride"), library, bridge_rows).tid == "T4:90005"
    # an identifier that matches stops the fall to the name, so a name never repairs a conflict
    conflict = drug("testdrug-gamma", ids=bd.IdSet(chebi=frozenset({"CHEBI:9100001"}), pubchem=frozenset({"910000002"})))
    assert bd.map_drug(conflict, library, bridge_rows) == bd.Mapped(None, "unmapped_identifier_conflict")
    agree = drug("nothing", ids=bd.IdSet(chebi=frozenset({"CHEBI:9100001"}), drugbank=frozenset({"DB99002"})))
    assert bd.map_drug(agree, library, bridge_rows) == bd.Mapped("T4:90001", "mapped_by_chebi"), "identifiers that agree"
    refine = drug("nothing", ids=bd.IdSet(drugbank=frozenset({"DB99002"}), pubchem=frozenset({"910000001"})))
    assert bd.map_drug(refine, library, bridge_rows).tid == "T4:90001"
    unknown_bridge = drug("testdrug-gamma", ids=bd.IdSet(drugbank=frozenset({"DB99777"})))
    assert bd.map_drug(unknown_bridge, library, bridge_rows) == bd.Mapped("T4:90003", "mapped_by_name"), "an identifier that matches nothing leaves the name"


def test_an_item_of_an_equivalence_group_maps_to_the_smallest_member_that_matched(mapping_inputs):
    library, bridge_rows = mapping_inputs
    assert library.canon("T4:90006") == library.canon("T4:90007") == "EQ4:EQ:test:zeta" and library.canon("T4:90001") == "T4:90001"
    both = bd.DrugRec("http://example.org/z", ("testdrug zeta", "testdrug zeta hydrochloride"), bd.IdSet(), False)
    assert bd.map_drug(both, library, bridge_rows) == bd.Mapped("T4:90006", "mapped_by_name"), "two names, two members of one group: one item"


def test_the_mapping_counts_of_the_report(built):
    units = built.report["units"]
    assert units["units_by_outcome"] == {"avoid": 1, "no_benefit": 2, "positive": 36}
    assert units["units_by_outcome_and_mapping"] == {
        "avoid|mapped_by_chebi": 1, "no_benefit|mapped_by_chebi": 1, "no_benefit|mapped_by_pubchem": 1,
        "positive|mapped_by_chebi": 4, "positive|mapped_by_drugbank": 3, "positive|mapped_by_name": 19, "positive|mapped_by_pubchem": 4,
        "positive|unmapped_identifier_ambiguous": 1, "positive|unmapped_identifier_conflict": 1, "positive|unmapped_identifier_not_in_library_and_no_name_match": 1,
        "positive|unmapped_name_ambiguous": 1, "positive|unmapped_no_identifier_and_no_name_match": 2}
    assert units["drugs_by_mapping"] == {"mapped_by_chebi": 3, "mapped_by_drugbank": 2, "mapped_by_name": 18, "mapped_by_pubchem": 2, "unmapped_identifier_ambiguous": 1, "unmapped_identifier_conflict": 1,
                                         "unmapped_identifier_not_in_library_and_no_name_match": 1, "unmapped_name_ambiguous": 1, "unmapped_no_identifier_and_no_name_match": 2}


def test_unmapped_rows_are_dropped_and_never_in_the_output(built):
    assert set(built.truth["therapeutic_id"]) | set(built.avoid["therapeutic_id"]) <= {i["therapeutic_id"] for i in LIB_DRUG + LIB_NUTR}
    assert not (set(built.truth["gene"]) & {"TESTGENE19", "TESTGENE11", "TESTGENE12", "TESTGENE14", "TESTGENE23"})
    assert (built.truth["intervention_id"] == built.truth["therapeutic_id"]).all() and (built.truth["therapeutic_id"] != "").all()


def test_the_bridge_is_read_only_when_its_hash_matches_and_it_belongs_to_the_libraries(world):
    library = bd.load_library(world.library)
    assert bd.load_bridge(world.bridge_table, world.bridge_record, library)["DB99002"] == [("T4:90001", frozenset({"chebi", "chembl"})), ("T4:90011", frozenset({"chembl"}))]
    wrong, record = write_bridge(world.root / "wrong", rows=BRIDGE_ROWS + [("DB99004", "T4:90005", "pubchem")], library_dir=world.library)
    original = json.loads(world.bridge_record.read_text(encoding="utf-8"))
    record.write_text(json.dumps({**json.loads(record.read_text(encoding="utf-8")), "table_sha256": original["table_sha256"]}), encoding="utf-8")
    with pytest.raises(bd.BuildStopped, match="sha256 differs"):
        bd.load_bridge(wrong, record, library)
    other_library = {**json.loads(world.bridge_record.read_text(encoding="utf-8")), "library_sha256": {"L_drug_approved_v4.csv": "0" * 64, "L_nutr_clean_v4.csv": "1" * 64}}
    changed = world.root / "changed.json"
    changed.write_text(json.dumps(other_library), encoding="utf-8")
    with pytest.raises(bd.BuildStopped, match="not built from the library files"):
        bd.load_bridge(world.bridge_table, changed, library)
    unknown_item, record2 = write_bridge(world.root / "unknown", rows=[("DB99009", "T4:00000", "chembl")], library_dir=world.library)
    with pytest.raises(bd.BuildStopped, match="item that is not in the libraries"):
        bd.load_bridge(unknown_item, record2, library)
    columns = io_v5.write_csv(world.root / "cols" / "t.csv.gz", pd.DataFrame({"a": ["x"]}))
    record3 = write_bridge(world.root / "cols", rows=[], library_dir=world.library)[1]
    record3.write_text(json.dumps({**json.loads(record3.read_text(encoding="utf-8")), "table_sha256": io_v5.sha256_file(columns)}), encoding="utf-8")
    with pytest.raises(bd.BuildStopped, match="columns"):
        bd.load_bridge(columns, record3, library)


def test_a_run_with_a_changed_bridge_table_stops_before_the_download(world):
    with gzip.open(world.bridge_table, "ab") as handle:
        handle.write(b"DB99005,T4:90005,pubchem\n")
    with pytest.raises(bd.BuildStopped, match="sha256 differs"):
        run_world(world)
    assert world.calls == [], "nothing was downloaded"


def test_a_run_with_changed_libraries_stops_when_the_record_names_other_files(world):
    record = world.root / "library_record.json"
    record.write_text(json.dumps({"sha256": {"L_drug_approved_v4.csv": "0" * 64, "L_nutr_clean_v4.csv": "0" * 64}}), encoding="utf-8")
    with pytest.raises(bd.BuildStopped, match="is not the file that library_record.json names"):
        run_world(world, library_record=record)
    assert world.calls == []


# ---------------------------------------------------------------------------------------------
# step 10: the output
# ---------------------------------------------------------------------------------------------
def test_the_output_has_the_columns_of_the_development_truth_and_the_rows_that_the_fixture_must_give(built):
    header = (paths_v5.TRUTH_V4 / "truth_v4_dev.csv").read_text(encoding="utf-8").splitlines()[0]
    assert ",".join(bd.OUTPUT_COLUMNS) == header and list(built.truth.columns) == bd.OUTPUT_COLUMNS and list(built.avoid.columns) == bd.OUTPUT_COLUMNS
    got = {(r.gene, r.therapeutic_id): r.label for r in built.truth.itertuples()}
    assert got == EXPECTED_ROWS
    assert len(built.truth) == 27 and built.truth["truth_id"].is_unique and built.truth["truth_id"].iloc[0] == "T5D_0001" and built.truth["truth_id"].iloc[-1] == "T5D_0027"
    assert built.truth["truth_id"].tolist() == [f"T5D_{n:04d}" for n in range(1, 28)]
    assert list(zip(built.truth["cluster_id"], built.truth["gene"].str.upper(), built.truth["therapeutic_id"])) == sorted(zip(built.truth["cluster_id"], built.truth["gene"].str.upper(), built.truth["therapeutic_id"]))
    assert set(built.truth["v4_split"]) == {"sealed_D"} and set(built.truth["origin_split"]) == {"ddiem_2021_07_04"} and set(built.truth["direction_of_disease_mechanism"]) == {"unknown"}
    assert set(built.truth["v3_truth_id"]) == {""}


def test_the_avoid_set_is_a_separate_file_and_is_not_in_the_scored_file(built):
    assert [(r.gene, r.therapeutic_id, r.label) for r in built.avoid.itertuples()] == [("TESTGENE13", "T4:90004", "avoid_exploratory")]
    assert built.avoid["truth_id"].tolist() == ["T5A_0001"] and built.avoid["mechanism_class"].tolist() == ["ddiem_dietary_exclusion"]
    assert "TESTGENE13" not in set(built.truth["gene"])
    assert built.report["pairs"]["exploratory_avoid_rows"] == 1


def test_a_pair_with_a_positive_and_a_no_benefit_procedure_is_dropped_and_counted(built):
    assert ("TESTGENE20", "T4:90002") not in {(r.gene, r.therapeutic_id) for r in built.truth.itertuples()}
    assert built.report["pairs"]["pairs_dropped_because_procedures_disagree"] == 1


def test_two_items_of_one_equivalence_group_make_one_pair(built):
    rows = built.truth[(built.truth["gene"] == "TESTGENE20") & built.truth["therapeutic_id"].isin(["T4:90006", "T4:90007"])]
    assert rows["therapeutic_id"].tolist() == ["T4:90006"] and rows["label"].tolist() == ["positive_strict"]
    assert rows["intervention"].tolist() == ["testdrug zeta"]


def test_the_columns_of_a_row(built):
    rows = {(r.gene, r.therapeutic_id): r for r in built.truth.itertuples()}
    row = rows[("TESTGENE1", "T4:90001")]
    assert (row.disorder, row.intervention, row.v3_intervention_id, row.is_approved_drug, row.is_supplement_nutrient, row.intervention_id) == ("Synthetic disorder 01", "TESTDRUG-ALPHA", "D:9001", "True", "False", "T4:90001")
    assert row.mechanism_class == "ddiem_metabolite_replacement" and row.evidence_level == "ECO:0006017;ECO:0007121" and row.cluster_id == "D5_CL001"
    assert row.source.startswith("DDIEM ab6845d2; clinical evidence: SYNTHETIC-EVIDENCE-") and len(row.source.split("; ")) == 2 + 3 - 1
    dual = rows[("TESTGENE16", "T4:90010")]
    assert (dual.is_approved_drug, dual.is_supplement_nutrient, dual.v3_intervention_id) == ("True", "True", "D:9010")
    nutrient = rows[("TESTGENE1", "T4:90004")]
    assert (nutrient.is_approved_drug, nutrient.is_supplement_nutrient, nutrient.mechanism_class, nutrient.v3_intervention_id) == ("False", "True", "ddiem_dietary_supplementation", "N:9004")
    assert rows[("TESTGENE15", "T4:90021")].mechanism_class == "ddiem_activity_modification" and rows[("TESTGENE15", "T4:90024")].mechanism_class == "ddiem_functional_complementation"
    assert rows[("TESTGENE9", "T4:90005")].mechanism_class == "ddiem_functional_complementation"
    failed = rows[("TESTGENE10", "T4:90001")]
    assert failed.quote.startswith("SYNTHETIC statement: the fabricated procedure failed to contribute") and failed.source == "DDIEM ab6845d2" and failed.evidence_level == "ECO:0007121"
    assert row.quote.startswith("SYNTHETIC COMMENT P01") and row.quote.endswith("[...]") and len(row.quote.replace(" [...]", "").split()) == 25, "a quote is cut at 25 words"


def test_the_sha256_line_and_the_report(built):
    world = built.world
    truth_path = world.config.out_dir / bd.TRUTH_NAME
    digest = hashlib.sha256(truth_path.read_bytes()).hexdigest()
    lines = world.config.hashes_file.read_text(encoding="utf-8").splitlines()
    assert lines[-1] == f"{digest}  {bd.TRUTH_NAME}" and len(lines) == 3 and lines[0].startswith("# Sealed Block D hash") and all(line.startswith("#") for line in lines[:-1])
    report = json.loads((world.config.out_dir / bd.REPORT_NAME).read_text(encoding="utf-8"))
    assert report["status"] == "built" and report["output"]["truth_sha256"] == digest and report["output"]["truth_rows"] == 27 and report["output"]["avoid_rows"] == 1
    assert report["output"]["avoid_sha256"] == hashlib.sha256((world.config.out_dir / bd.AVOID_NAME).read_bytes()).hexdigest()
    assert report["pin"] == {"commit": bd.PIN_COMMIT, "path": bd.PIN_PATH, "size": FIXTURE_PIN.size, "git_blob_sha1": FIXTURE_PIN.blob_sha1}
    assert report["builder_sha256"] == hashlib.sha256((TRUTH / "build_block_D_v5.py").read_bytes()).hexdigest()
    assert report["pairs"] == {"clusters": 8, "exploratory_avoid_rows": 1, "genes": 10, "no_benefit": 1, "pairs_dropped_because_procedures_disagree": 1, "positive_clusters": 7, "positive_strict": 8, "positive_weak": 18,
                               "positives_in_the_drug_library": 25, "positives_in_the_nutrient_library": 2, "rows": 27}
    assert report["structure"]["passed"] is True and report["structure"]["counts"]["shape_violations"] == 0
    assert str(world.root) not in json.dumps(report), "the report holds no path of this machine"


def test_the_rel_path_in_the_hash_line_is_relative_to_the_package_when_inside_it():
    assert bd.rel_to_v5(paths_v5.SEALED_D_DIR / bd.TRUTH_NAME) == "benchmark/truth_v5/sealed_D/truth_v5_sealed_D.csv"


def test_the_output_bytes_are_deterministic(work):
    first = make_world(work / "first")
    second = make_world(work / "second")
    run_world(first)
    run_world(second)
    for name in (bd.TRUTH_NAME, bd.AVOID_NAME, bd.REPORT_NAME):
        assert (first.config.out_dir / name).read_bytes() == (second.config.out_dir / name).read_bytes(), name
    assert first.config.hashes_file.read_bytes() == second.config.hashes_file.read_bytes()
    data = (first.config.out_dir / bd.TRUTH_NAME).read_bytes()
    assert b"\r" not in data and data.endswith(b"\n") and EM_DASH.encode() not in data


def test_the_output_does_not_depend_on_the_order_of_the_input_file(work):
    """The same triples in another order (the file written by another serializer) give the same bytes."""
    shuffled = Graph()
    triples = sorted(fixture_graph(), key=lambda t: hashlib.sha256(repr(t).encode()).hexdigest())
    for triple in triples:
        shuffled.add(triple)
    data = shuffled.serialize(format="xml").encode("utf-8")
    other = make_world(work / "other", transport_data=data)
    pin = bd.Pin(url=FIXTURE_PIN.url, size=len(data), blob_sha1=bd.git_blob_sha1(data), filename="shuffled.rdf")
    bd.run(other.config, transport=other.transport, pin=pin, thresholds=FIXTURE_THRESHOLDS, echo=lambda line: None)
    base = make_world(work / "base")
    run_world(base)
    assert (other.config.out_dir / bd.TRUTH_NAME).read_bytes() == (base.config.out_dir / bd.TRUTH_NAME).read_bytes()
    assert (other.config.out_dir / bd.AVOID_NAME).read_bytes() == (base.config.out_dir / bd.AVOID_NAME).read_bytes()


def test_the_scorer_can_read_the_output(built):
    """The columns that the frozen scorer needs are there, the cluster of a gene is unique and truth ids are unique."""
    for column in ("truth_id", "gene", "intervention_id", "label", "mechanism_class", "cluster_id"):
        assert column in built.truth.columns
    assert built.truth.groupby("gene")["cluster_id"].nunique().max() == 1 and built.truth["truth_id"].is_unique
    assert not (set(built.truth["truth_id"]) & set(built.avoid["truth_id"]))
    dev_ids = set(pd.read_csv(paths_v5.TRUTH_V4 / "truth_v4_dev.csv", usecols=["truth_id"])["truth_id"])
    assert not (set(built.truth["truth_id"]) & dev_ids)


def test_the_frozen_scorer_reads_the_output_and_the_avoid_set_is_not_scorable_by_mistake(built):
    """`load_truth` of the frozen version 3 scorer (loaded under a private name and without writing bytecode into the frozen folder) accepts the table."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("frozen_v3_scorer_for_the_block_d_test", paths_v5.V3 / "benchmark" / "harness" / "score.py")
    module = importlib.util.module_from_spec(spec)
    previous = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = previous
    truth = module.load_truth([built.world.config.out_dir / bd.TRUTH_NAME])
    assert len(truth) == 27 and set(truth["label"]) == {"positive_strict", "positive_weak", "no_benefit"}
    assert set(truth["label"]) - set(module.POS_LABELS) == {"no_benefit"} and int(truth["label"].isin(module.POS_LABELS).sum()) == 26
    assert truth["cluster_id"].str.startswith("D5_CL").all() and truth["mechanism_class"].str.startswith("ddiem_").all()


def test_a_file_without_any_positive_gives_a_header_only_table_and_a_report(world):
    thresholds = bd.Thresholds(min_diseases=0, min_drugs=0, min_procedures_naming_a_drug=0, min_share_of_drugs_with_an_identifier=0.0, max_shape_violations=0, min_clinical_procedures=0)
    graph = fixture_graph()
    for s, o in list(graph.subject_objects(bd.P_EFFECT_ON_PHENOTYPE)):
        graph.remove((s, bd.P_EFFECT_ON_PHENOTYPE, o))
    for s, o in list(graph.subject_objects(bd.P_FAILED)):
        graph.remove((s, bd.P_FAILED, o))
    data = graph.serialize(format="xml").encode("utf-8")
    empty = make_world(world.root.parent / "empty", transport_data=data)
    pin = bd.Pin(url=FIXTURE_PIN.url, size=len(data), blob_sha1=bd.git_blob_sha1(data), filename="empty.rdf")
    report = bd.run(empty.config, transport=empty.transport, pin=pin, thresholds=thresholds, echo=lambda line: None)
    assert report["pairs"]["rows"] == 0 and report["status"] == "built"
    assert (empty.config.out_dir / bd.TRUTH_NAME).read_text(encoding="utf-8").strip() == ",".join(bd.OUTPUT_COLUMNS)


# ---------------------------------------------------------------------------------------------
# refusals: the freeze, and outputs that exist
# ---------------------------------------------------------------------------------------------
def test_the_builder_refuses_without_a_freeze_record_and_writes_nothing(world):
    world.freeze.unlink()
    with pytest.raises(bd.BuildRefused, match="freeze record is absent"):
        run_world(world)
    assert world.calls == [] and not world.config.out_dir.exists() and not world.config.hashes_file.exists() and not (world.config.download_dir or Path("/nonexistent")).exists()


def test_a_freeze_record_must_carry_its_time(world):
    for content in ("not json", "[]", "{}", '{"frozen_utc": ""}'):
        world.freeze.write_text(content, encoding="utf-8")
        with pytest.raises(bd.BuildRefused):
            run_world(world)
    assert world.calls == [] and not world.config.out_dir.exists()
    world.freeze.write_text('{"frozen_utc": "2026-12-01T00:00:00Z", "anything": 1}', encoding="utf-8")
    assert run_world(world)[0]["status"] == "built"


@pytest.mark.parametrize("which", ["truth", "avoid", "report", "hashes"])
def test_the_builder_refuses_to_run_when_a_block_d_output_exists(world, which):
    config = world.config
    paths = bd.output_paths(config)
    paths[which].parent.mkdir(parents=True, exist_ok=True)
    paths[which].write_text("already here\n", encoding="utf-8")
    with pytest.raises(bd.BuildRefused, match="exists already"):
        run_world(world)
    assert world.calls == [] and paths[which].read_text(encoding="utf-8") == "already here\n", "nothing is overwritten"


def test_a_second_run_after_a_complete_one_is_refused_and_changes_nothing(built):
    before = {p.name: p.read_bytes() for p in built.world.config.out_dir.iterdir()}
    with pytest.raises(bd.BuildRefused, match="never rebuilt"):
        run_world(built.world)
    assert {p.name: p.read_bytes() for p in built.world.config.out_dir.iterdir()} == before


def cli_arguments(config) -> list[str]:
    return ["--run", "--freeze-record", str(config.freeze_record), "--out-dir", str(config.out_dir), "--hashes-file", str(config.hashes_file), "--block-c", str(config.block_c), "--dev", str(config.dev),
            "--b-regression", str(config.b_regression), "--cdg-genes", str(config.cdg_genes), "--complexes", str(config.complexes), "--library-dir", str(config.library_dir),
            "--bridge-table", str(config.bridge_table), "--bridge-record", str(config.bridge_record)]


def test_the_command_line_uses_the_registered_thresholds_and_stops_a_file_that_is_too_small(world, monkeypatch, capsys):
    monkeypatch.setattr(bd, "PINNED", FIXTURE_PIN)
    monkeypatch.setattr(bd, "http_transport", world.transport)
    code = bd.main(cli_arguments(world.config))
    captured = capsys.readouterr()
    assert code == 3 and "STRUCTURE CHECK" in captured.out and "STOP" in captured.out and "block D could not be built" in captured.err
    assert json.loads((world.config.out_dir / bd.REPORT_NAME).read_text(encoding="utf-8"))["status"] == "could_not_be_built"
    assert not (world.config.out_dir / bd.TRUTH_NAME).exists() and not world.config.hashes_file.exists()


def test_the_command_line_runs_the_whole_build_on_the_fixture(world, monkeypatch, capsys):
    monkeypatch.setattr(bd, "PINNED", FIXTURE_PIN)
    monkeypatch.setattr(bd, "http_transport", world.transport)
    monkeypatch.setattr(bd, "THRESHOLDS", FIXTURE_THRESHOLDS)
    assert bd.main(cli_arguments(world.config)) == 0
    out = capsys.readouterr().out
    assert "the structure is as the schema promises" in out and "pairs:" in out
    truth = pd.read_csv(world.config.out_dir / bd.TRUTH_NAME, dtype=str, keep_default_na=False)
    assert {(r.gene, r.therapeutic_id): r.label for r in truth.itertuples()} == EXPECTED_ROWS
    assert not any(gene in out for gene in ("TESTGENE1", "TESTGENE15")) and not any(name in out for name in ("TESTDRUG", "testdrug-c", "Synthetic disorder"))


def test_the_command_line_returns_distinct_codes_and_prints_no_label(world, capsys):
    world.freeze.unlink()
    assert bd.main(cli_arguments(world.config)) == 2
    assert "refused: the freeze record is absent" in capsys.readouterr().err


def test_nothing_is_built_without_the_run_flag_and_the_runner_of_the_freeze_uses_that_flag(world, capsys):
    assert bd.main([]) == 64 and bd.main(cli_arguments(world.config)[1:]) == 64
    assert "--run" in capsys.readouterr().out and world.calls == [] and not world.config.out_dir.exists()
    runner = (V5 / "benchmark" / "freeze_and_score_sealed_D.py").read_text(encoding="utf-8") if (V5 / "benchmark" / "freeze_and_score_sealed_D.py").exists() else ""
    if runner:
        assert '"-I", str(BLOCK_D_BUILDER), "--run"' in runner, "the runner calls the builder as `python -I build_block_D_v5.py --run`"


def test_an_unforeseen_failure_shows_its_type_and_place_and_never_its_message(world, monkeypatch, capsys, work):
    def explode(*args, **kwargs):
        raise KeyError("SECRET-DRUG-NAME-IN-A-MESSAGE")

    monkeypatch.setattr(bd, "PINNED", FIXTURE_PIN)
    monkeypatch.setattr(bd, "http_transport", world.transport)
    monkeypatch.setattr(bd, "THRESHOLDS", FIXTURE_THRESHOLDS)
    monkeypatch.setattr(bd, "assemble", explode)
    assert bd.main(cli_arguments(world.config)) == 4
    captured = capsys.readouterr()
    assert "SECRET-DRUG-NAME-IN-A-MESSAGE" not in captured.out + captured.err
    assert "failed: KeyError at test_v5_block_d.py" in captured.err and bd.CRASH_REPORT in captured.err
    assert "SECRET-DRUG-NAME-IN-A-MESSAGE" in (work / bd.CRASH_REPORT).read_text(encoding="utf-8"), "the full traceback is kept outside the repository"
    assert not (world.config.out_dir / bd.TRUTH_NAME).exists()


# ---------------------------------------------------------------------------------------------
# more refusals and stops: missing inputs, where it may write, the real transport, tolerated types
# ---------------------------------------------------------------------------------------------
def test_a_missing_local_input_stops_the_run_before_the_download(world):
    world.config.complexes.unlink()
    with pytest.raises(bd.BuildStopped, match="an input file is missing: complexes.csv.gz"):
        run_world(world)
    assert world.calls == [] and not world.config.out_dir.exists()


def test_the_builder_writes_only_inside_the_package_or_the_work_folder(world, tmp_path):
    outside = tmp_path / "outside"
    with pytest.raises(PermissionError):
        run_world(world, out_dir=outside)
    assert not outside.exists() and not world.config.hashes_file.exists()


def test_the_real_transport_sends_the_generic_client_name_follows_no_redirect_and_retries_only_what_may_be_retried(monkeypatch):
    import requests

    sleeps, seen = [], []

    class Reply:
        def __init__(self, status, content=b"x"):
            self.status_code, self.content = status, content

    def script(*statuses):
        queue = list(statuses)

        def fake_get(url, headers=None, timeout=None, allow_redirects=None):
            seen.append((url, headers, allow_redirects))
            status = queue.pop(0)
            if status == "error":
                raise requests.ConnectionError("synthetic")
            return Reply(status)

        return fake_get

    monkeypatch.setattr(bd.time, "sleep", sleeps.append)
    monkeypatch.setattr(requests, "get", script(503, "error", 200))
    assert bd.http_transport(bd.PINNED.url) == b"x" and sleeps == [5.0, 15.0]
    assert all(call == (bd.PINNED.url, {"User-Agent": "generic-client"}, False) for call in seen) and len(seen) == 3
    seen.clear()
    monkeypatch.setattr(requests, "get", script(404))
    with pytest.raises(bd.BuildStopped, match="HTTP 404"):
        bd.http_transport(bd.PINNED.url)
    assert len(seen) == 1, "a 404 is not retried"
    seen.clear()
    monkeypatch.setattr(requests, "get", script("error", "error", "error"))
    with pytest.raises(bd.BuildStopped, match="ConnectionError"):
        bd.http_transport(bd.PINNED.url)
    assert len(seen) == 3
    seen.clear()
    monkeypatch.setattr(requests, "get", script(302))
    with pytest.raises(bd.BuildStopped, match="HTTP 302"):
        bd.http_transport(bd.PINNED.url)
    assert len(seen) == 1, "a redirect is not followed and not retried"


def test_only_the_owl_api_type_is_tolerated_and_any_other_extra_type_is_a_violation():
    """Amendment 7: owl:NamedIndividual, which an OWL API export adds to every individual, carries no label information and does not stop the run; nothing else is tolerated."""
    from rdflib.namespace import OWL

    graph = fixture_graph()
    assert bd.TOLERATED_EXTRA_TYPES == frozenset({OWL.NamedIndividual})
    for subject in {s for s in graph.subjects(RDF.type, None) if str(s).startswith(SYN)}:
        graph.add((subject, RDF.type, OWL.NamedIndividual))
    assert bd.structure_check(graph, FIXTURE_THRESHOLDS).passed, "the OWL API type on every individual is tolerated"
    victim = next(s for s in graph.subjects(RDF.type, None) if str(s).startswith(SYN) and (s, RDF.type, bd.T_DISEASE) in graph)
    graph.add((victim, RDF.type, URIRef("http://example.org/AnyOtherType")))
    strict = bd.structure_check(graph, FIXTURE_THRESHOLDS)
    assert not strict.passed and strict.failed_names() == ["shape_violations"]
    assert strict.violations["Disease|rdf:type|unexpected_type"] == 1, "one disease carries a type that nothing tolerates"


# ---------------------------------------------------------------------------------------------
# block C: two columns, and only here
# ---------------------------------------------------------------------------------------------
def test_block_c_is_read_through_its_gene_and_cluster_columns_and_nothing_else(world, monkeypatch):
    frame = bd.read_block_c_gene_and_cluster(world.block_c)
    assert list(frame.columns) == ["gene", "cluster_id"] and frame.to_dict("records") == [{"gene": "TESTGENE5", "cluster_id": "CL_C1"}]
    assert POISON not in frame.to_csv()
    calls = []
    real = pd.read_csv

    def spy(path, *args, **kwargs):
        calls.append((str(path), kwargs.get("usecols")))
        return real(path, *args, **kwargs)

    monkeypatch.setattr(bd.pd, "read_csv", spy)
    report, lines = run_world(world)
    on_block_c = [c for c in calls if c[0] == str(world.block_c)]
    assert len(on_block_c) == 1 and list(on_block_c[0][1]) == ["gene", "cluster_id"], "one read, of two columns"
    everything = "\n".join(lines) + json.dumps(report) + "".join(p.read_text(encoding="utf-8") for p in world.config.out_dir.iterdir()) + world.config.hashes_file.read_text(encoding="utf-8")
    assert POISON not in everything, "no value of another column of block C reaches an output"


def test_the_guard_that_keeps_these_tests_away_from_the_real_block_c_works(tmp_path):
    folder = tmp_path / "sealed_C"
    folder.mkdir()
    (folder / "x.csv").write_text("gene\nA\n", encoding="utf-8")
    (tmp_path / "other.csv").write_text("gene\nB\n", encoding="utf-8")
    guard = make_open_guard(folder, open)
    with pytest.raises(AssertionError, match="real block C"):
        guard(folder / "x.csv")
    with pytest.raises(AssertionError, match="real block C"):
        guard(str(folder / ".." / "sealed_C" / "x.csv"))
    with guard(tmp_path / "other.csv", encoding="utf-8") as handle:
        assert handle.read() == "gene\nB\n"
    assert paths_v5.SEALED_C.parent.name == "sealed_C", "the fixture guards the folder of the real block C"


def test_a_block_c_file_without_the_gene_or_cluster_column_stops_the_run(world):
    pd.DataFrame({"gene": ["TESTGENE5"], "label": ["x"]}).to_csv(world.block_c, index=False)
    with pytest.raises(bd.BuildStopped, match="gene and cluster columns of block C were not found"):
        run_world(world)
    assert world.calls == []


def test_block_c_is_named_in_the_block_d_builder_only_and_is_read_by_one_call_of_two_columns():
    source = (TRUTH / "build_block_D_v5.py").read_text(encoding="utf-8")
    assert "build_block_D_v5.py" in paths_v5.MAY_READ_BLOCK_C and "build_drugbank_bridge_v5.py" not in paths_v5.MAY_READ_BLOCK_C
    tree = ast.parse(source)
    assert bd.BLOCK_C_COLUMNS == ("gene", "cluster_id")
    reader = next(n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef) and n.name == "read_block_c_gene_and_cluster")
    reads = [n for n in ast.walk(reader) if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == "read_csv"]
    assert len(reads) == 1 and any(k.arg == "usecols" for k in reads[0].keywords)
    other_reads = [n for n in ast.walk(reader) if isinstance(n, ast.Call) and isinstance(n.func, (ast.Attribute, ast.Name)) and getattr(n.func, "attr", getattr(n.func, "id", "")) in ("open", "read_text", "read_bytes", "readlines", "read")]
    assert other_reads == [], "no other way into the file"
    users = {n.name for n in ast.walk(tree) if isinstance(n, ast.FunctionDef) and any(isinstance(c, ast.Name) and c.id == "read_block_c_gene_and_cluster" or isinstance(c, ast.Attribute) and c.attr == "read_block_c_gene_and_cluster" for c in ast.walk(n))}
    assert users == {"read_reference"}, "the reader is called by one function"
    for name in ("build_drugbank_bridge_v5.py",):
        other = ast.parse((TRUTH / name).read_text(encoding="utf-8"))
        names = [n.id for n in ast.walk(other) if isinstance(n, ast.Name)] + [n.attr for n in ast.walk(other) if isinstance(n, ast.Attribute)] + [n.value for n in ast.walk(other) if isinstance(n, ast.Constant) and isinstance(n.value, str)]
        assert not any(re.search(r"sealed_c", s, re.I) for s in names), f"{name} must not name block C"


# ---------------------------------------------------------------------------------------------
# the bridge builder, with a mock transport
# ---------------------------------------------------------------------------------------------
def pair_file(source: bridge.Source, pairs: list[tuple[str, str]], pad: int = bridge.MIN_ROWS) -> bytes:
    """A gzip table in the layout of UniChem; padding pairs make it long enough to pass the size check."""
    rows = [f"From src:'{source.left}'\tTo src:'{source.right}'"]
    filler = []
    for i in range(pad):
        other = {"chembl": f"CHEMBL{8000000 + i}", "chebi": f"CHEBI:{8000000 + i}", "pubchem": str(8000000 + i)}[source.kind]
        filler.append((f"DB{90000 + i:05d}", other))
    for drugbank, other in pairs + filler:
        rows.append(f"{other}\t{drugbank}" if not source.drugbank_left else f"{drugbank}\t{other}")
    return gzip.compress(("\n".join(rows) + "\n").encode("utf-8"), mtime=0)


class FakeUniChem:
    def __init__(self, pairs_by_kind, statuses=None, headers=None):
        self.calls: list[str] = []
        self.files = {BASE + s.path: pair_file(s, pairs_by_kind.get(s.kind, [])) for s in bridge.SOURCES for BASE in [bridge.BASE_URL]}
        self.statuses = dict(statuses or {})

    def __call__(self, url: str) -> bridge.Reply:
        self.calls.append(url)
        queue = self.statuses.get(url)
        if queue:
            status = queue.pop(0)
            if status == "raise":
                raise TimeoutError("synthetic timeout")
            if status != 200:
                return bridge.Reply(status, b"")
        return bridge.Reply(200, self.files[url], "Sat, 21 Nov 2026 20:02:00 GMT", '"etag"')


BRIDGE_PAIRS = {"chembl": [("DB99001", "CHEMBL9100003"), ("DB99002", "CHEMBL9100001")], "chebi": [("DB99002", "CHEBI:9100001"), ("DB99010", "CHEBI:9100004")], "pubchem": [("DB99020", "910000002"), ("DB99002", "910000001")]}
NOW = bridge.dt.datetime(2026, 12, 1, 12, 0, 0, tzinfo=bridge.dt.timezone.utc)


def build_bridge_world(root: Path, transport, **kw):
    library = root / "library"
    library.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(LIB_DRUG, columns=LIB_COLUMNS).to_csv(library / "L_drug_approved_v4.csv", index=False)
    pd.DataFrame(LIB_NUTR, columns=LIB_COLUMNS).to_csv(library / "L_nutr_clean_v4.csv", index=False)
    return bridge.build(library_dir=library, out_dir=root / "out", transport=transport, work_dir=root / "w", sleep=lambda s: None, now=lambda: NOW, **kw)


def test_the_bridge_builder_joins_the_identifiers_of_the_library_items_to_drugbank(work):
    fake = FakeUniChem(BRIDGE_PAIRS)
    result = build_bridge_world(work / "b", fake)
    table = pd.read_csv(result["table"], dtype=str, keep_default_na=False)
    assert list(table.columns) == ["drugbank_id", "therapeutic_id", "via"]
    assert [tuple(r) for r in table.itertuples(index=False)] == [("DB99001", "T4:90003", "chembl"), ("DB99002", "T4:90001", "chebi|pubchem|chembl"), ("DB99002", "T4:90011", "chembl"), ("DB99010", "T4:90004", "chebi"),
                                                                    ("DB99020", "T4:90002", "pubchem")]
    assert fake.calls == [bridge.BASE_URL + s.path for s in bridge.SOURCES], "three files, one request each, no question about a compound"
    record = json.loads(Path(result["record"]).read_text(encoding="utf-8"))
    assert record["table_sha256"] == io_v5.sha256_file(result["table"])
    assert record["counts"] == {"drugbank_ids": 4, "drugbank_ids_with_more_than_one_item": 1, "items_with_a_drugbank_id": 5, "links_by_kind": {"chebi": 2, "pubchem": 2, "chembl": 3}, "rows": 5}
    assert record["client"] == "generic-client" and record["downloaded_utc"] == "2026-12-01T12:00:00Z" and set(record["files"]) == {"src1src2.txt.gz", "src2src7.txt.gz", "src2src22.txt.gz"}
    assert record["files"]["src1src2.txt.gz"]["last_modified"] == "Sat, 21 Nov 2026 20:02:00 GMT" and record["files"]["src2src22.txt.gz"]["pairs"] == bridge.MIN_ROWS + 2
    assert record["library_sha256"] == {n: io_v5.sha256_file(work / "b" / "library" / n) for n in bridge.LIBRARY_FILES}
    assert EM_DASH not in json.dumps(record)


def test_the_bridge_is_byte_for_byte_the_same_from_the_cache_and_from_the_download(work):
    first = build_bridge_world(work / "b", FakeUniChem(BRIDGE_PAIRS))
    again = bridge.build(library_dir=work / "b" / "library", out_dir=work / "b" / "out2", transport=None, work_dir=work / "b" / "w", offline=True, sleep=lambda s: None)
    assert Path(first["table"]).read_bytes() == Path(again["table"]).read_bytes() and Path(first["record"]).read_bytes() == Path(again["record"]).read_bytes()
    assert Path(first["table"]).read_bytes()[4:8] == b"\x00\x00\x00\x00", "no time stamp in the gzip file"


def test_the_bridge_builder_never_calls_a_host_other_than_the_one_of_unichem_and_sends_only_the_generic_client_name(monkeypatch):
    seen = {}

    class Response:
        status_code, content, headers = 200, b"", {}

    def get(url, headers=None, timeout=None, allow_redirects=None):
        seen.update(url=url, headers=headers, allow_redirects=allow_redirects)
        return Response()

    import requests

    monkeypatch.setattr(requests, "get", get)
    bridge.http_transport(bridge.BASE_URL + bridge.SOURCES[0].path)
    assert seen["headers"] == {"User-Agent": "generic-client"} and seen["allow_redirects"] is False and seen["url"].startswith("https://ftp.ebi.ac.uk/")
    with pytest.raises(bridge.BridgeError, match="only ftp.ebi.ac.uk"):
        bridge.http_transport("https://example.org/src1src2.txt.gz")
    assert bridge.USER_AGENT == bd.USER_AGENT == "generic-client"


def test_the_bridge_builder_pauses_between_files_retries_a_failure_and_stops_on_a_wrong_file(work):
    sleeps = []
    urls = [bridge.BASE_URL + s.path for s in bridge.SOURCES]
    fake = FakeUniChem(BRIDGE_PAIRS, statuses={urls[0]: [503, "raise", 200]})
    library = work / "library"
    library.mkdir(parents=True)
    pd.DataFrame(LIB_DRUG, columns=LIB_COLUMNS).to_csv(library / "L_drug_approved_v4.csv", index=False)
    pd.DataFrame(LIB_NUTR, columns=LIB_COLUMNS).to_csv(library / "L_nutr_clean_v4.csv", index=False)
    bridge.build(library_dir=library, out_dir=work / "out", transport=fake, work_dir=work / "w", sleep=sleeps.append, now=lambda: NOW)
    assert fake.calls.count(urls[0]) == 3 and sleeps == [5.0, 15.0, bridge.PAUSE_BETWEEN_FILES_S, bridge.PAUSE_BETWEEN_FILES_S]
    never = FakeUniChem(BRIDGE_PAIRS, statuses={urls[0]: [500, 500, 500]})
    with pytest.raises(bridge.BridgeError, match="could not be downloaded"):
        bridge.build(library_dir=library, out_dir=work / "out2", transport=never, work_dir=work / "w2", sleep=lambda s: None, now=lambda: NOW)
    missing = FakeUniChem(BRIDGE_PAIRS, statuses={urls[0]: [404]})
    with pytest.raises(bridge.BridgeError, match="HTTP 404"):
        bridge.build(library_dir=library, out_dir=work / "out3", transport=missing, work_dir=work / "w3", sleep=lambda s: None, now=lambda: NOW)
    assert missing.calls.count(urls[0]) == 1, "a 404 is not retried"
    with pytest.raises(bridge.BridgeError, match="not in the cache and the run is offline"):
        bridge.build(library_dir=library, out_dir=work / "out4", transport=None, work_dir=work / "w4", offline=True)
    assert not (work / "out4").exists()


# `gzip.compress` writes the time of the run into the header, so without `mtime=0` the bytes of these four bodies, and with them the name pytest gives each case, differ from run to run.
@pytest.mark.parametrize("body, message", [
    (gzip.compress(b"From src:'9'\tTo src:'2'\n" + b"CHEMBL1\tDB00001\n" * 1200, mtime=0), "header"),
    (gzip.compress(b"From src:'1'\tTo src:'2'\nCHEMBL1\n" + b"CHEMBL1\tDB00001\n" * 1200, mtime=0), "not a pair"),
    (gzip.compress(b"From src:'1'\tTo src:'2'\n" + b"CHEMBL1\tDB1\n" * 1200, mtime=0), "unexpected shape"),
    (gzip.compress(b"From src:'1'\tTo src:'2'\n" + b"CHEMBL1\tDB00001\n" * 10, mtime=0), "only 10 pairs"),
    (b"not gzip", "not a gzip"),
], ids=["wrong_header", "a_line_that_is_not_a_pair", "an_identifier_of_the_wrong_shape", "too_few_pairs", "not_a_gzip_file"])
def test_a_table_that_is_not_the_expected_one_is_never_cached(tmp_path, body, message):
    source = bridge.SOURCES[0]
    folder = tmp_path / "cache"
    with pytest.raises(bridge.BridgeError, match=message):
        bridge.fetch_source(source, lambda url: bridge.Reply(200, body), folder, sleep=lambda s: None)
    assert not folder.exists() or not list(folder.glob("*")), "a wrong file is not cached"


def test_the_bridge_builder_stops_when_the_libraries_are_not_those_of_version_4(tmp_path):
    record = tmp_path / "record.json"
    record.write_text(json.dumps({"sha256": {"L_drug_approved_v4.csv": "0" * 64, "L_nutr_clean_v4.csv": "0" * 64}}), encoding="utf-8")
    with pytest.raises(bridge.BridgeError, match="is not the file named by record.json"):
        bridge.check_library_against_record(bridge.library_hashes(), record)
    bridge.check_library_against_record(bridge.library_hashes())      # the real files against the real version 4 record


def test_the_committed_bridge_table_matches_its_record_and_the_libraries():
    record = json.loads((TRUTH / bridge.RECORD_NAME).read_text(encoding="utf-8"))
    table = TRUTH / bridge.TABLE_NAME
    assert record["table"] == bridge.TABLE_NAME and record["table_sha256"] == io_v5.sha256_file(table) and record["client"] == "generic-client"
    frame = pd.read_csv(table, dtype=str, keep_default_na=False)
    assert list(frame.columns) == bridge.TABLE_COLUMNS and len(frame) == record["counts"]["rows"] == 4095 and frame["drugbank_id"].nunique() == record["counts"]["drugbank_ids"]
    assert frame["therapeutic_id"].nunique() == record["counts"]["items_with_a_drugbank_id"] and frame["drugbank_id"].str.fullmatch(r"DB\d{5}").all()
    assert frame.equals(frame.sort_values(["drugbank_id", "therapeutic_id"], kind="mergesort").reset_index(drop=True)) and not frame.duplicated(["drugbank_id", "therapeutic_id"]).any()
    assert set("|".join(frame["via"]).split("|")) == {"chebi", "pubchem", "chembl"}
    frozen = json.loads((paths_v5.LIBRARY_V4 / "LIBRARY_V4_FROZEN.json").read_text(encoding="utf-8"))["sha256"]
    assert record["library_sha256"] == {n: frozen[n] for n in bridge.LIBRARY_FILES}
    assert table.stat().st_size < 100_000 and all(f["url"].startswith("https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/") for f in record["files"].values())
    assert gzip.open(table).read(4) == b"drug" and table.read_bytes()[4:8] == b"\x00\x00\x00\x00"
    library_ids = set(pd.concat([pd.read_csv(paths_v5.LIBRARY_V4 / n, dtype=str)["therapeutic_id"] for n in bridge.LIBRARY_FILES]))
    assert set(frame["therapeutic_id"]) <= library_ids


def test_the_bridge_links_are_exact_cross_references_of_the_library_identifiers():
    """Spot checks of the committed table against the identifiers of the library: a link through chebi is an item with that ChEBI identifier, and so on."""
    frame = pd.read_csv(TRUTH / bridge.TABLE_NAME, dtype=str, keep_default_na=False)
    library = pd.concat([pd.read_csv(paths_v5.LIBRARY_V4 / n, dtype=str, keep_default_na=False) for n in bridge.LIBRARY_FILES]).drop_duplicates("therapeutic_id").set_index("therapeutic_id")
    for row in frame.sample(300, random_state=20261130).itertuples(index=False):
        item = library.loc[row.therapeutic_id]
        for kind in row.via.split("|"):
            assert item[bridge.LIBRARY_COLUMN[kind]] != "", (row.drugbank_id, kind)


# ---------------------------------------------------------------------------------------------
# house rules, and the guard that these tests wrote no block D file
# ---------------------------------------------------------------------------------------------
def test_the_new_files_follow_the_house_style():
    for name in ("build_block_D_v5.py", "build_drugbank_bridge_v5.py", "BUILDER_NOTES_V5.md", "DRUGBANK_BRIDGE_V5.json", "fixtures/ddiem_synthetic_v5.rdf"):
        path = TRUTH / name
        assert path.exists(), name
        text = path.read_text(encoding="utf-8")
        assert EM_DASH not in text, f"{name} holds an em dash"
        assert "\r" not in text
    for name in ("build_block_D_v5.py", "build_drugbank_bridge_v5.py"):
        assert name.endswith("_v5.py")
    notes = (TRUTH / "BUILDER_NOTES_V5.md").read_text(encoding="utf-8")
    assert "This work is for non-commercial research use only." in notes and "non-commercial research use only" in (TRUTH / "fixtures" / "ddiem_synthetic_v5.rdf").read_text(encoding="utf-8")
    in_code = False
    for line in notes.splitlines():
        if line.lstrip().startswith("```"):
            in_code = not in_code
            continue
        if in_code or not line.strip() or line.lstrip().startswith(("|", "#")):
            continue
        body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line)
        body = re.sub(r"`[^`]*`", "x", body)
        assert not re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", body), f"two sentences on one line: {line[:100]}"


def test_the_fixture_holds_no_ddiem_data_row_and_only_fabricated_names():
    graph = fixture_graph()
    subjects = {str(s) for s in graph.subjects() if isinstance(s, URIRef)}
    assert subjects and all(s.startswith(SYN) for s in subjects), "every node of the fixture is in the synthetic namespace"
    labels = [str(o) for s, o in graph.subject_objects(RDFS.label)]
    assert all(re.match(r"(TESTGENE|Testdrug|Testnutrient|Synthetic|Sodium testdrug)", label) for label in labels), "every label is fabricated"
    text = FIXTURE.read_text(encoding="utf-8")
    assert "SYNTHETIC TEST FIXTURE" in text and "contains no row of any DDIEM data file" in text
    omim = set(re.findall(r"OMIM[: ]\s*(\d{6})", text))
    assert omim & set(bd.OMIM_EXCLUDED) == {"611283", "227810"}, "only the two diseases that test the exclusion carry a number of the list"
    assert all(n.startswith("9") for n in omim - set(bd.OMIM_EXCLUDED))
    for real_looking in ("PMID", "pubmed", "ncbi.nlm.nih.gov/pubmed"):
        assert real_looking.lower() not in text.lower()


def test_these_tests_wrote_no_block_d_file_and_no_hash_record():
    """Stage-aware. Before the one-shot run nothing exists. After it, the folder holds exactly the three files that the run wrote, and the hash record, the marker and the report agree on them."""
    marker_path = V5 / "benchmark" / "results" / "BLOCK_D_SCORED_V5.json"
    hash_record = V5 / "shared" / "SEALED_D_HASHES.txt"
    sealed = paths_v5.SEALED_D_DIR
    assert not any(TRUTH.glob("truth_v5_sealed_D*")) and not any(TRUTH.glob("block_D_report*")), "no block D file ever sits beside the builder"
    if not marker_path.exists():
        assert not sealed.exists() or not any(sealed.iterdir())
        assert not hash_record.exists() and not (TRUTH / "sealed_D").exists()
        return
    names = sorted(p.name for p in sealed.iterdir())
    assert names == ["block_D_report_v5.json", "truth_v5_sealed_D.csv", "truth_v5_sealed_D_avoid_exploratory.csv"], "the tests added or removed a file of the sealed folder"
    marker = json.loads(marker_path.read_text(encoding="utf-8"))
    report = json.loads((sealed / "block_D_report_v5.json").read_text(encoding="utf-8"))
    truth_sha = hashlib.sha256((sealed / "truth_v5_sealed_D.csv").read_bytes()).hexdigest()
    avoid_sha = hashlib.sha256((sealed / "truth_v5_sealed_D_avoid_exploratory.csv").read_bytes()).hexdigest()
    recorded = [line.split()[0] for line in hash_record.read_text(encoding="utf-8").splitlines() if line and not line.startswith("#")]
    assert recorded == [truth_sha], "the hash record does not match the block D file"
    assert marker["block_D_sha256"] == truth_sha == report["output"]["truth_sha256"], "marker, report and file disagree"
    assert avoid_sha == report["output"]["avoid_sha256"], "the exploratory avoid file changed after the run"
