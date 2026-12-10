"""The links of the Every Cure knowledge graph behind a lead of MATRIX: that the table of them is the one that was made, that every relation and every source in it has plain words, and that a link reads from the drug onwards.

Nothing here reaches a network or needs the graph (2.8 GB, which `scripts/fetch_v8_trail.py` reads once and which is not in the repository). What the package holds is a table of the links, a summary of how often each kind of link exists, and a manifest
that records the release of the graph, its licence and the hash of each file. The tests that read the script live beside the packages, and are skipped where the script is not (a copy of this package on its own).
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
from collections import Counter, defaultdict

import pytest

from rp8 import matrix, paths
from rp8.engines import matrix as engine
from rp8.tables import trail_graph as graph, trail_sources as sources
from rp8.tables.trail import Link
from rp8.universe import cdg_genes

ARCHIVES = paths.PACKAGE.parent
REQUIRED = os.environ.get("CDG_REQUIRE_ARCHIVES") == "1"
THE_SCRIPT = ARCHIVES / "scripts" / "fetch_v8_trail.py"
THE_PINS = ARCHIVES / "scripts" / "v8_trail_pins.json"
needs_the_script = pytest.mark.skipif(not REQUIRED and not (THE_SCRIPT.is_file() and THE_PINS.is_file()), reason="the script that reads the graph lives beside the packages and is not here; set CDG_REQUIRE_ARCHIVES=1 in the whole repository to require this check")
TRAIL = paths.PACKAGE / "trail"
MANIFEST = TRAIL / "TRAIL_MANIFEST.json"


@pytest.fixture(scope="module")
def script():
    spec = importlib.util.spec_from_file_location("fetch_v8_trail", THE_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules["fetch_v8_trail"] = module
    spec.loader.exec_module(module)
    return module


def sha256(path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The files are the ones that were made, from the release that is named
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_files_of_the_trail_folder_are_the_ones_its_manifest_records_and_nothing_else_is_in_it():
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    listed = {entry["path"]: entry for entry in manifest["files"]}
    assert set(listed) == {path.name for path in TRAIL.iterdir() if path.name != MANIFEST.name}, "the folder holds a file the manifest does not list, or the manifest lists one that is not there"
    for name, entry in listed.items():
        assert (TRAIL / name).stat().st_size == entry["bytes"] and sha256(TRAIL / name) == entry["sha256"], f"{name} is not the file that was made"


def test_the_manifest_names_the_release_the_licence_the_day_and_the_commit_of_each_dataset():
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    for entry in manifest["files"]:
        origin = entry["origin"]
        assert origin["release"].startswith("Every Cure KG v") and origin["retrieved"] == "2026-12-09"
        assert "Creative Commons Attribution 4.0" in origin["licence"] and "licences of the sources it joins stay in force" in origin["licence"]
        assert set(origin["datasets"]) == {"kg-edges", "kg-nodes", "drug-list"} and all(re.fullmatch(r"[0-9a-f]{40}", commit) for commit in origin["datasets"].values())
        assert entry["made_by"] == "scripts/fetch_v8_trail.py" and re.fullmatch(r"[0-9a-f]{64}", origin["pins_sha256"]) and entry["role"]


@needs_the_script
def test_the_files_were_made_from_the_pins_the_script_holds_and_the_script_says_so(script):
    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    for entry in manifest["files"]:
        assert entry["origin"]["pins_sha256"] == sha256(THE_PINS), "the table was made from other pins than the ones the script holds"
    done = subprocess.run([sys.executable, "-I", str(THE_SCRIPT), "--check"], capture_output=True, text=True, cwd=ARCHIVES)
    assert done.returncode == 0 and "the files of trail/ are the ones recorded" in done.stdout, done.stdout + done.stderr


@needs_the_script
def test_a_changed_file_is_named_by_the_check_and_stops_it(script, tmp_path, monkeypatch, capsys):
    shutil.copytree(TRAIL, tmp_path / "trail")
    (tmp_path / "trail" / graph.LINKS_FILE.name).write_bytes(b"changed")
    monkeypatch.setattr(script, "TRAIL", tmp_path / "trail")
    assert script.check() == 1
    assert f"not the file that was made: trail/{graph.LINKS_FILE.name}" in capsys.readouterr().out


@needs_the_script
def test_a_table_that_is_changed_and_dropped_from_the_manifest_does_not_pass_the_check(script, tmp_path, monkeypatch, capsys):
    shutil.copytree(TRAIL, tmp_path / "trail")
    (tmp_path / "trail" / graph.LINKS_FILE.name).write_bytes(b"changed")
    manifest = json.loads((tmp_path / "trail" / MANIFEST.name).read_text(encoding="utf-8"))
    manifest["files"] = [entry for entry in manifest["files"] if entry["path"] != graph.LINKS_FILE.name]
    (tmp_path / "trail" / MANIFEST.name).write_text(json.dumps(manifest), encoding="utf-8")
    monkeypatch.setattr(script, "TRAIL", tmp_path / "trail")
    assert script.check() == 1
    assert "must record exactly" in capsys.readouterr().out


@needs_the_script
def test_a_manifest_that_lists_no_file_does_not_pass_the_check(script, tmp_path, monkeypatch, capsys):
    shutil.copytree(TRAIL, tmp_path / "trail")
    (tmp_path / "trail" / MANIFEST.name).write_text(json.dumps({"about": "nothing", "files": []}), encoding="utf-8")
    monkeypatch.setattr(script, "TRAIL", tmp_path / "trail")
    assert script.check() == 1
    assert "must record exactly" in capsys.readouterr().out


@needs_the_script
def test_a_summary_made_with_other_parameters_than_the_script_holds_does_not_pass_the_check(script, tmp_path, monkeypatch, capsys):
    shutil.copytree(TRAIL, tmp_path / "trail")
    monkeypatch.setattr(script, "TRAIL", tmp_path / "trail")
    assert script.check() == 0
    capsys.readouterr()
    monkeypatch.setattr(script, "KEPT_PER_SHAPE", script.KEPT_PER_SHAPE + 1)
    assert script.check() == 1
    assert "other parameters" in capsys.readouterr().out
    monkeypatch.undo()
    monkeypatch.setattr(script, "TRAIL", tmp_path / "trail")
    manifest = json.loads((tmp_path / "trail" / MANIFEST.name).read_text(encoding="utf-8"))
    manifest["files"][0]["origin"]["release"] = "another release"
    (tmp_path / "trail" / MANIFEST.name).write_text(json.dumps(manifest), encoding="utf-8")
    assert script.check() == 1
    assert "other pins" in capsys.readouterr().out


@needs_the_script
def test_the_pins_name_every_file_by_the_commit_that_holds_it_with_its_size_and_its_hash():
    pins = json.loads(THE_PINS.read_text(encoding="utf-8"))
    assert pins["release"].startswith("Every Cure KG v") and set(pins["datasets"]) == {"kg-edges", "kg-nodes", "drug-list"}
    names = [pin["name"] for pin in pins["files"]]
    assert len(names) == len(set(names)), "a file is pinned twice"
    kinds = Counter(re.sub(r"[-_]?(?:train-)?\d.*|\.parquet$", "", name) for name in names)
    assert set(kinds) == {"kg-edges", "kg-nodes", "drug_list"}, kinds
    for pin in pins["files"]:
        assert isinstance(pin["bytes"], int) and pin["bytes"] > 0 and re.fullmatch(r"[0-9a-f]{64}", pin["sha256"]), pin["name"]
        assert pin["url"].startswith("https://huggingface.co/datasets/everycure/") and "/resolve/" in pin["url"], pin["name"]
        assert any(commit in pin["url"] for commit in pins["datasets"].values()), f"{pin['name']} is not fetched by a commit"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the table says, and that every word of it is said in words
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def every_link():
    return [link for found in graph.links().values() for link in found]


def test_every_relation_every_source_and_every_agent_of_the_table_has_words_and_a_source_of_its_own():
    """A new release of the graph that brings one more relation, source or agent stops the build here and is never shown as a code."""
    for link in every_link():
        for predicate in (link.first_predicate, link.second_predicate):
            assert not predicate or predicate in graph.SAYS, f"no words for the relation {predicate}"
        for source in (link.first_source, link.second_source):
            assert not source or source in {key.removeprefix("graph:") for key in sources.SOURCES if key.startswith("graph:")}, f"no words for the source {source}"
            assert not source or sources.SOURCES[sources.graph_source(source)].name.endswith(sources.THROUGH_THE_GRAPH)
        for agent in (link.first_agent, link.second_agent):
            assert not agent or agent in graph.HOW_IT_WAS_MADE, f"no words for the agent {agent}"
        assert link.shape in graph.KINDS, f"no sentence for the kind of link {link.shape}"
    with pytest.raises(KeyError, match="the trails do not know"):
        sources.graph_source("infores:not-a-source")


def test_every_relation_that_a_step_says_has_a_short_word_for_its_arrow_and_two_relations_that_are_said_alike_are_drawn_alike(monkeypatch):
    words = graph.picture_words()
    assert set(words) == set(graph.SAYS.values()) and all(words[said] == graph.PICTURE_SAYS[relation] for relation, said in graph.SAYS.items())
    assert all(short and short == short.strip() and "\u2014" not in short for short in words.values())
    # a relation with no short word, or a short word that two sayings of one sentence disagree on, stops the build
    monkeypatch.setattr(graph, "PICTURE_SAYS", {key: value for key, value in graph.PICTURE_SAYS.items() if key != "regulates"})
    with pytest.raises(KeyError, match="regulates"):
        graph.picture_words()
    monkeypatch.setattr(graph, "PICTURE_SAYS", {**{relation: graph.PICTURE_SAYS.get(relation, "regulates") for relation in graph.SAYS}, "gene_associated_with_condition": "has a gene that is associated with it"})
    with pytest.raises(ValueError, match="two short forms"):
        graph.picture_words()


def test_the_kinds_of_link_are_the_same_in_the_order_the_sentences_the_summary_and_the_table():
    summary = graph.summary()
    assert set(graph.ORDER) == set(graph.KINDS) == set(summary["shapes"]) and len(graph.ORDER) == len(set(graph.ORDER))
    assert {link.shape for link in every_link()} <= set(graph.ORDER)
    assert graph.ORDER[0] == "contraindicated", "a warning comes first"
    assert {found["target"] for found in summary["shapes"].values()} <= set(graph.THINGS)


def test_the_table_keeps_the_best_links_of_each_kind_for_a_pair_and_says_how_many_there_were():
    parameters = graph.summary()["parameters"]
    for pair, found in graph.links().items():
        for shape in {link.shape for link in found}:
            of_a_kind = [link for link in found if link.shape == shape]
            assert [link.place for link in of_a_kind] == list(range(1, len(of_a_kind) + 1)) and len(of_a_kind) <= parameters["kept_per_shape"], (pair, shape)
            assert {link.how_many for link in of_a_kind} == {max(len(of_a_kind), of_a_kind[0].how_many)} and of_a_kind[0].how_many >= len(of_a_kind), (pair, shape)


def test_no_link_goes_through_a_node_with_too_many_records_or_stands_on_text_mining():
    parameters = graph.summary()["parameters"]
    refused = {source.removeprefix("infores:") for source in parameters["not_curated"]}
    for link in every_link():
        assert link.via_edges is None or link.via_edges <= parameters["most_edges_of_a_node"], (link.drug, link.target, link.via)
        assert not ({link.first_source, link.second_source} & refused), (link.drug, link.target)
        assert parameters["text_mining_agent"] not in (link.first_agent, link.second_agent), (link.drug, link.target)
        assert bool(link.via) == bool(link.second_predicate) == bool(link.second_source), "a link of one edge has no second edge, and a link of two has"


def test_the_summary_counts_the_pairs_that_have_a_link_of_each_kind_as_the_table_shows_them():
    """Counted on the nodes of the graph: two drugs of MATRIX that are one node of the graph are one pair there."""
    pairs = defaultdict(set)
    for link in every_link():
        pairs[link.shape].add((link.drug_node, link.target_node))
    for shape, found in graph.summary()["shapes"].items():
        assert len(pairs[shape]) == found["proposed_with_a_link"], shape
        assert 0 <= found["other_with_a_link"] <= found["other_pairs"] and 0 <= found["proposed_with_a_link"] <= found["proposed_pairs"], shape
    asked = graph.summary()["asked"]
    assert asked["genes"] == asked["genes_with_a_node"] == len(cdg_genes()), "every gene was searched for"
    assert asked["proposed_pairs_of_a_drug_and_a_disease"] == asked["of_a_drug_and_a_disease_with_a_node"], "a pair that has no node in the graph was not searched, and none may be said to have no link"
    assert asked["proposed_pairs_of_a_drug_and_a_gene"] == asked["of_a_drug_and_a_gene_with_a_node"]


def test_how_often_says_the_counts_and_what_they_come_to_in_words_a_reader_can_use(monkeypatch):
    def said(mine, others, pairs=1000, other_pairs=100_000):
        found = {"shapes": {"treats": {"target": "disease", "proposed_pairs": pairs, "proposed_with_a_link": mine, "other_pairs": other_pairs, "other_with_a_link": others}}}
        monkeypatch.setattr(graph, "summary", lambda: found)
        return graph.how_often("treats")

    assert said(50, 500) == "50 of the 1,000 pairs that MATRIX puts first have a link of this kind (5.0%), and 500 of the 100,000 other pairs of the same drugs and diseases do (0.5%): 10.0 times as often, much more than chance"
    assert said(20, 1000).endswith("2.0 times as often, somewhat more than chance")
    assert said(11, 1000).endswith("1.1 times as often, hardly more than chance, so a link of this kind says little")
    assert said(5, 1000).endswith("less often than for the other pairs, so a link of this kind says nothing in favour of a pair"), "a kind that is rarer for the proposed pairs is not read as a little more than chance"
    assert said(7, 0).endswith("no other pair has one")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A link reads from the drug onwards, and every step of it is a record with an address
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def a_link(**changes) -> graph.GraphLink:
    one = dict(drug="EC:1", target="MONDO:1", drug_node="CHEBI:1", target_node="MONDO:1", shape="treats", place=1, how_many=1, via="", via_name="", via_edges=None, first_predicate="treats", first_forward=True,
               first_source="drugcentral", first_agent="manual_agent", first_papers=(), second_predicate="", second_forward=False, second_source="", second_agent="", second_papers=())
    return graph.GraphLink(**{**one, **changes})


def test_a_link_of_one_edge_is_one_step_that_names_the_graph_the_source_and_the_edge_as_the_graph_writes_it(monkeypatch):
    monkeypatch.setattr(graph, "summary", lambda: {"shapes": {"treats": {"target": "disease", "proposed_pairs": 10, "proposed_with_a_link": 2, "other_pairs": 100, "other_with_a_link": 1}}})
    [step] = graph.branch_of(a_link(first_papers=("111", "222")), "Aspirin", "Some disease", 1, 1)
    assert (step.start, step.says, step.end, step.branch) == ("Aspirin", "is recorded as a treatment of", "Some disease", 1)
    assert step.source == "graph:drugcentral" and step.record == "CHEBI:1 treats MONDO:1" and step.url == sources.EVERY_CURE_GRAPH
    assert "curated by people; cites PubMed 111 and 222" in step.note and "1 link of this kind joins the two in the graph" in step.note and "1 links" not in step.note and step.note.endswith(".")


def test_a_contraindication_written_from_the_disease_is_read_as_the_drug_being_contraindicated_and_keeps_its_record():
    [step] = graph.branch_of(a_link(shape="contraindicated", first_predicate="contraindicated_in", first_forward=False, first_source="primekg", first_agent="not_provided", place=2), "Aspirin", "Some disease", 3, 2)
    assert (step.start, step.says, step.end) == ("Aspirin", "is recorded as contraindicated in", "Some disease")
    assert step.record == "MONDO:1 contraindicated_in CHEBI:1", "the record is the edge the way the graph writes it"
    assert step.note == "", "only the first link of a kind says what the kind is"


def two_edges(**changes) -> list[Link]:
    one = dict(shape="protein_disease", via="NCBIGene:7", via_name="PTCH1 protein, human", via_edges=4651, first_predicate="regulates", first_source="lincs", first_agent="data_analysis_pipeline",
               second_predicate="associated_with", second_forward=True, second_source="disgenet", second_agent="automated_agent")
    return graph.branch_of(a_link(**{**one, **changes}), "Aspirin", "Some disease", 1, 3)


def test_a_path_of_two_edges_goes_from_the_drug_by_the_node_between_to_the_disease_whichever_way_the_graph_writes_the_second_edge():
    first, second = two_edges()
    assert (first.start, first.says, first.end) == ("Aspirin", "is recorded as regulating", "PTCH1 protein"), "the ', human' of the graph's name for a protein is not said"
    assert (second.start, second.says, second.end) == ("PTCH1 protein", "is recorded as associated with", "Some disease"), "a relation with no direction of its own is read the way the path goes"
    assert second.record == "MONDO:1 associated_with NCBIGene:7", "and the record is the edge as it is written, here from the disease"
    assert first.source == "graph:lincs" and second.source == "graph:disgenet" and "PTCH1 protein has 4,651 records in the graph" in first.note and "calculated from measurements" in first.note
    assert second.note == "made by a program."


def test_a_relation_that_has_a_direction_is_read_as_the_graph_writes_it():
    first, second = two_edges(shape="feature", via_name="Arthralgia", first_predicate="treats", second_predicate="has_phenotype", second_forward=True, second_source="omim", second_agent="manual_agent", second_papers=("333",))
    assert (second.start, second.says, second.end) == ("Some disease", "is recorded as having the feature", "Arthralgia") and second.record == "MONDO:1 has_phenotype NCBIGene:7" and "cites PubMed 333" in second.note
    first, second = two_edges(shape="feature", second_predicate="manifestation_of", second_forward=False)
    assert (second.start, second.says, second.end) == ("PTCH1 protein", "is recorded as a feature of", "Some disease") and second.record == "NCBIGene:7 manifestation_of MONDO:1"
    first, second = two_edges(shape="related_disease", second_predicate="superclass_of", second_forward=True, second_source="primekg")
    assert (second.start, second.says, second.end) == ("Some disease", "is a broader group of diseases that includes", "PTCH1 protein")
    first, second = two_edges(shape="protein_gene", second_predicate="regulates", second_forward=False, second_source="lincs")
    assert (second.start, second.says, second.end) == ("PTCH1 protein", "is recorded as regulating", "Some disease")


def test_every_link_of_the_table_is_one_step_or_two_each_a_record_of_a_source_that_has_an_address():
    for pair, found in graph.links().items():
        for link in found:
            steps = graph.branch_of(link, "A drug", "A disease or a gene", 1, 1)
            assert len(steps) == (2 if link.via else 1), pair
            for step in steps:
                assert step.is_a_record and step.source in sources.SOURCES and step.url.startswith("https://") and step.record and step.branch == 1


def test_the_words_a_reader_reads_in_a_link_have_no_code_of_the_package_in_them():
    """The record is the edge as the graph writes it and is in the table, and the page does not carry it; every other word of a step is read."""
    saw = 0
    for pair, found in graph.links().items():
        for link in found:
            for step in graph.branch_of(link, "A drug", "A disease or a gene", 1, 1):
                for text in (step.start, step.says, step.end, step.note):
                    saw += 1
                    assert not re.search(r"\bHP:\d|\b[a-z]+_[a-z_]+\b|\b[A-Z]:\\|\u2014|\bnan\b|\bNone\b|\{|\}", text), (pair, text)
    assert saw > 1000


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The script looks for the links of the pairs the method proposes, and of no others
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@needs_the_script
def test_every_pair_the_method_proposes_for_a_cdg_gene_was_searched_for_a_link(script):
    """The thresholds of the script are those of the engine: a pair the engine would propose that the script did not look for would be said to have no link, which is not what was done."""
    searched = set(map(tuple, script.proposed_pairs()["disease_pairs"]))
    proposed = {(placing.drug_id, disease.disease_id) for gene in cdg_genes() for disease in matrix.diseases().get(gene, ()) for placing in matrix.placings().get(disease.disease_id, ())
                if engine.grade_of(placing) is not None and matrix.entries().get(placing.drug_id)}
    assert proposed and proposed <= searched
    assert (script.FIRST_TEN, script.FIRST_THIRTY, script.FIRST_TWENTIETH) == (engine.FIRST_TEN, engine.FIRST_THIRTY, engine.FIRST_TWENTIETH)


@needs_the_script
def test_the_tiers_of_the_sources_and_the_order_of_the_links_do_not_depend_on_the_spelling_of_a_source(script):
    assert script.order_of("infores:drugcentral") == script.order_of("drugcentral") == 0
    assert script.order_of("infores:lincs") == 2 == script.order_of("infores:a-source-nobody-has-ranked")
    assert script.order_of("primekg") == 1
    assert script.papers_of(["PMID:9", "PMID:1", "DOI:x", "PMID:5"]) == "PMID:1;PMID:5" and script.papers_of(None) == ""


@needs_the_script
def test_the_bytes_that_are_written_are_the_same_every_time(script):
    rows = [["EC:1", "MONDO:1"], ["EC:2", "G"]]
    assert script.gzip_deterministic(script.table_text(rows)) == script.gzip_deterministic(script.table_text(rows))
    assert script.table_text(rows).splitlines()[0].split(",") == list(script.COLUMNS) == list(graph.COLUMNS)
    assert script.sha256_bytes(b"") == hashlib.sha256(b"").hexdigest()
