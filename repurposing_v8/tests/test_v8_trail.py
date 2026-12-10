"""The trail behind a lead: what a step may be, what holds a trail to its lead, how a lead with several reasons becomes rows, and that every method and every shown lead has one.

The rules of a step and of the check are tried on made-up candidates of real catalogue items, with steps made up beside them, so that each rule fails for the one reason it is there for. The real leads are then held to the
same rules, method by method, in `test_v8_trail_builders.py` (and the tests of the builders that other tests own), and the table that is published is held to the leads in the last tests here.
"""
from __future__ import annotations

import re
import types
from dataclasses import replace

import pytest

from rp8 import library, nominate, paths
from rp8.candidates import Candidate, Nomination
from rp8.tables import build, trail, trail_sources as sources
from rp8.tables.trail import CannotTrace, Link

DRUG = library.DRUG
ITEM = sorted(library.items(DRUG))[0]
NAME = library.items(DRUG)[ITEM].name
OTHER_NAME = library.items(DRUG)[sorted(library.items(DRUG))[1]].name


def lead(**changes) -> Candidate:
    return Candidate(**{**dict(gene="TOYGENE", track=DRUG, item=ITEM, method="target", grade="M1", because="a reason that can be checked", via=""), **changes})


def own(start="The disease of TOYGENE", says="is taken to be", end="a loss of the protein's function", **more) -> Link:
    return Link(start=start, says=says, end=end, **more)


def record(start=NAME, says="is recorded as acting on", end="TOYGENE", **more) -> Link:
    return Link(**{**dict(start=start, says=says, end=end, source="chembl", record="CHEMBL25", url=sources.chembl("CHEMBL25")), **more})


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A step
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("changes, said", [
    ({"start": " "}, "no start"), ({"says": ""}, "no says"), ({"end": "\n"}, "no end"),
    ({"branch": -1}, "numbered from 0"),
    ({"source": "not-a-source", "record": "X", "url": "https://example.org"}, "is not a source of the trails"),
    ({"source": "chembl", "record": "", "url": "https://example.org"}, "names the record"),
    ({"source": "chembl", "record": "CHEMBL25", "url": ""}, "no address that opens it"),
    ({"source": "chembl", "record": "CHEMBL25", "url": "http://www.ebi.ac.uk/chembl"}, "no address that opens it"),
    ({"record": "CHEMBL25"}, "has no identifier or address"),
    ({"url": "https://example.org"}, "has no identifier or address"),
    ({"unlinked": True}, "says in its note what it is"),
    ({"unlinked": True, "note": "Used in patients"} | {"source": "chembl", "record": "CHEMBL25", "url": "https://example.org"}, "says in its note what it is"),
])
def test_a_step_that_is_malformed_cannot_be_made_and_says_what_is_wrong(changes, said):
    with pytest.raises(ValueError, match=said):
        Link(**{**dict(start="A", says="is joined to", end="B"), **changes})


def test_a_step_is_a_record_only_if_it_names_a_source_and_reads_as_its_three_words():
    step, mine = record(), own()
    assert step.is_a_record and not mine.is_a_record
    assert step.text == f"{NAME} is recorded as acting on TOYGENE" and mine.text == "The disease of TOYGENE is taken to be a loss of the protein's function"
    assert mine.branch == 0 and Link("A", "is joined to", "B", branch=2).branch == 2


def test_a_record_that_was_kept_with_no_address_is_neither_a_record_that_opens_nor_the_methods_own_step():
    kept = Link(start=NAME, says="is established for", end="TOYGENE, a gene of a toy disorder", unlinked=True, note="Worked in a laboratory model of this condition; no source was kept for this record")
    assert not kept.is_a_record and kept.unlinked
    assert (record().kind, kept.kind, own().kind) == (trail.A_RECORD, trail.AN_UNLINKED_RECORD, trail.THE_METHODS_OWN)
    assert len({trail.A_RECORD, trail.AN_UNLINKED_RECORD, trail.THE_METHODS_OWN}) == 3
    assert trail.check(lead(), (own(), kept)) == [], "a record with no address is a record, so a trail of it and the method's own steps is a trail that ends in something"
    assert trail.check(lead(), (own(), own(start=NAME, end="TOYGENE"))) == ["no step is a record"]


def test_every_source_of_the_registry_has_words_a_reader_reads_and_is_filed_under_its_own_key():
    for key, source in sources.SOURCES.items():
        assert source.key == key
        for text in (source.name, source.what):
            assert text and text == text.strip() and not re.search(r"\b[a-z]+_[a-z_]+\b|\bHP:\d|\u2014|\{|\}", text), key
        assert not source.what.endswith("."), f"{key}: the sentence is a phrase that a page puts after a name"
    assert {key.removeprefix("graph:") for key in sources.SOURCES if key.startswith("graph:")} == set(sources.THE_GRAPH_NAMES)
    assert all(not sources.SOURCES[key].has_a_page_for_each_record for key in sources.SOURCES if key.startswith("graph:")), "a record of the graph has no page of its own"


ADDRESSES = [
    (sources.chembl, ("CHEMBL25",), "https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL25", ("25", "chembl25", "CHEMBL25 ", "CHEMBL")),
    (sources.string_pair, ("PMM2", "PMM1"), "https://string-db.org/cgi/network?identifiers=PMM2%0DPMM1&species=9606", ("PMM 2", "")),
    (sources.omnipath, ("EGFR", "GRB2"), "https://omnipathdb.org/interactions?genesymbols=1&source=EGFR&target=GRB2", ("EGFR&x=1", "")),
    (sources.complex_portal, ("CPX-1234",), "https://www.ebi.ac.uk/complexportal/complex/CPX-1234", ("1234", "CPX-")),
    (sources.hgnc_group, ("1234",), "https://www.genenames.org/data/genegroup/#!/group/1234", ("HGNC:1234", "")),
    (sources.hgnc_symbol, ("PMM2",), "https://www.genenames.org/data/gene-symbol-report/#!/symbol/PMM2", ("PMM 2", "")),
    (sources.reactome, ("R-HSA-199991",), "https://reactome.org/content/detail/R-HSA-199991", ("R-MMU-1", "199991")),
    (sources.pubchem, ("2244",), "https://pubchem.ncbi.nlm.nih.gov/compound/2244", ("CID2244", "")),
    (sources.chebi, ("CHEBI:15422",), "https://www.ebi.ac.uk/chebi/CHEBI:15422", ("15422", "CHEBI:")),
    (sources.hpo, ("HP:0001250",), "https://monarchinitiative.org/HP:0001250", ("HP:1250", "0001250")),
    (sources.pubmed, ("123456",), "https://pubmed.ncbi.nlm.nih.gov/123456/", ("PMID:123456", "")),
    (sources.monarch, ("MONDO:0009104",), "https://monarchinitiative.org/MONDO:0009104", ("OMIM:1", "0009104")),
    (sources.uniprot, ("Q92871",), "https://www.uniprot.org/uniprotkb/Q92871/entry", ("q92871", "Q9287")),
    (sources.genereviews, ("NBK1116",), "https://www.ncbi.nlm.nih.gov/books/NBK1116/", ("1116", "NBK")),
]


@pytest.mark.parametrize("make, arguments, address, bad", ADDRESSES, ids=[make.__name__ for make, *_ in ADDRESSES])
def test_an_address_is_built_from_an_identifier_that_is_written_as_the_source_writes_it_and_from_no_other(make, arguments, address, bad):
    assert make(*arguments) == address
    assert Link("A", "is joined to", "B", source="chembl", record="x", url=address).url == address
    for wrong in bad:
        with pytest.raises(ValueError, match="is not"):
            make(*(wrong, *arguments[1:]))


def test_an_address_never_carries_a_space_a_quote_or_anything_that_ends_the_address_early():
    for make, arguments, address, _ in ADDRESSES:
        assert re.fullmatch(r"https://[A-Za-z0-9./:#!?&=%_@-]+", address), make.__name__
    for text in ("PMM2 PMM1", "PMM2'", "PMM2\"", "PMM2\n", "PMM2<", "PMM2#x"):
        with pytest.raises(ValueError, match="is not a gene symbol"):
            sources.omnipath(text, "GRB2")


def test_a_resource_with_no_page_for_one_record_has_the_address_of_the_resource():
    for address in (sources.EVERY_CURE_GRAPH, sources.MATRIX_SCORES, sources.HUMAN_GEM, sources.LINCS, sources.GEO, sources.ALLIANCE):
        assert re.fullmatch(r"https://[a-z0-9.-]+(/[A-Za-z0-9_./-]*)?", address), address


def test_a_source_that_the_graph_names_is_found_with_or_without_its_prefix_and_one_it_does_not_know_stops_the_build():
    assert sources.graph_source("infores:dgidb") == sources.graph_source("dgidb") == "graph:dgidb"
    assert sources.SOURCES[sources.graph_source("drugcentral")].name == f"DrugCentral{sources.THROUGH_THE_GRAPH}"
    with pytest.raises(KeyError, match="the trails do not know: 'infores:a-new-source'"):
        sources.graph_source("infores:a-new-source")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What holds a trail to its lead
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_trail_that_names_the_gene_the_item_and_a_record_agrees_with_its_lead():
    assert trail.check(lead(), (own(), record())) == []


def test_a_trail_with_no_step_is_refused():
    assert trail.check(lead(), ()) == ["a trail with no step"]
    # A gene is named by its own symbol, and not by the start of a longer one, so ALG1 is not found in a trail that only names ALG12.
    assert trail.check(lead(gene="ALG1"), (own(start="The disease of ALG12"), record(end="ALG12"))) == ["the gene ALG1 is not named in any step"]
    assert trail.check(lead(gene="ALG1"), (own(start="The disease of ALG1"), record(end="ALG12"))) == []
    assert trail.check(lead(gene="ALG1"), (own(start="The disease of (ALG1)"), record(end="ALG12"))) == []


def test_a_trail_of_another_gene_or_another_item_is_refused_even_if_it_is_well_formed():
    assert trail.check(lead(), (own(start="The disease of OTHER"), record(end="OTHER")))[0] == "the gene TOYGENE is not named in any step"
    assert trail.check(lead(), (own(), record(start=OTHER_NAME))) == [f"the item {NAME} is not named in any step"]


def test_the_name_of_the_gene_or_the_item_is_found_whatever_the_case_and_in_a_note():
    shouted = (own(start="The disease of toygene"), record(start=NAME.upper(), end="Toygene"))
    assert trail.check(lead(), shouted) == []
    noted = (own(), record(start="A drug", note=f"{NAME} is the one"))
    assert trail.check(lead(), noted) == []


def test_every_place_the_reasoning_went_through_must_be_named_unless_the_builder_says_it_is_not_read():
    steps = (own(), record(end="TOYGENE and PARTNER"))
    assert trail.check(lead(via="PARTNER"), steps) == []
    assert trail.check(lead(via="PARTNER, MIDDLE"), steps) == ["the reasoning went through MIDDLE, which no step names"]
    assert trail.check(lead(via="PARTNER, MIDDLE"), steps, via_is_named=False) == []
    assert trail.check(lead(via=" , "), steps) == [], "a via that is only a comma is no place"


def test_a_trail_that_is_only_the_methods_own_steps_is_refused_because_nobody_recorded_it():
    assert trail.check(lead(), (own(), own(start=f"{NAME} for TOYGENE"))) == ["no step is a record"]


def test_the_branches_are_numbered_from_zero_without_a_gap_and_each_branch_is_together():
    base = (own(), record())
    assert trail.check(lead(), (*base, record(branch=1), record(branch=2, start=NAME))) == []
    assert "the branches are [1, 2], and they are numbered from 0 without a gap" in trail.check(lead(), (record(branch=1), record(branch=2)))
    assert "the branches are [0, 2], and they are numbered from 0 without a gap" in trail.check(lead(), (*base, record(branch=2)))
    assert "the steps of a branch are not together, in the order of the branches" in trail.check(lead(), (own(), record(branch=1), record(branch=0)))


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# How a trail is made, and what a build does with one that cannot be
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def a_builder(monkeypatch, make, **more):
    module = types.SimpleNamespace(trace=make, **more)
    monkeypatch.setattr(trail, "builder", lambda method: module)


def test_a_trail_is_what_the_builder_of_the_method_returns_once_it_agrees_with_the_lead(monkeypatch):
    a_builder(monkeypatch, lambda candidate: [own(), record()])
    assert trail.trace(lead()) == (own(), record())


@pytest.mark.parametrize("error", [KeyError("gone"), ValueError("odd"), IndexError("short")])
def test_a_builder_that_fails_on_a_lead_stops_the_build_and_names_the_lead(monkeypatch, error):
    def fails(candidate):
        raise error
    a_builder(monkeypatch, fails)
    with pytest.raises(CannotTrace, match=rf"target M1: TOYGENE / {re.escape(ITEM)}: {type(error).__name__}"):
        trail.trace(lead())


def test_a_trail_that_disagrees_with_its_lead_stops_the_build_and_says_how(monkeypatch):
    a_builder(monkeypatch, lambda candidate: [own(start="The disease of OTHER"), record(end="OTHER")])
    with pytest.raises(CannotTrace, match="the gene TOYGENE is not named in any step"):
        trail.trace(lead())


def test_a_builder_may_say_that_what_its_method_writes_as_via_is_not_something_a_reader_reads(monkeypatch):
    a_builder(monkeypatch, lambda candidate: [own(), record()])
    with pytest.raises(CannotTrace, match="which no step names"):
        trail.trace(lead(via="SOMEWHERE"))
    a_builder(monkeypatch, lambda candidate: [own(), record()], VIA_IS_NAMED=False)
    assert trail.trace(lead(via="SOMEWHERE"))


def test_a_cannot_trace_from_a_builder_is_not_wrapped_again(monkeypatch):
    def refuses(candidate):
        raise CannotTrace("no record of this")
    a_builder(monkeypatch, refuses)
    with pytest.raises(CannotTrace, match="^no record of this$"):
        trail.trace(lead())


def test_a_method_with_no_builder_is_named_and_a_builder_that_cannot_be_imported_is_not_hidden(monkeypatch):
    with pytest.raises(CannotTrace, match="the method 'nonesuch' has no builder of trails"):
        trail.builder("nonesuch")
    import importlib

    def broken(name, package=None):
        raise ModuleNotFoundError("No module named 'a_library'", name="a_library")
    monkeypatch.setattr(importlib, "import_module", broken)
    with pytest.raises(ModuleNotFoundError, match="a_library"):
        trail.builder("target")


def test_every_method_of_the_package_has_a_builder_that_can_be_imported_and_traces():
    for module in nominate.METHODS:
        method = module.__name__.rsplit(".", 1)[-1]
        assert callable(trail.builder(method).trace), method


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# One trail for each reason of a lead, and the rows of the table
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_rows_of_a_lead_number_the_reasons_and_the_steps_of_each_branch_from_one():
    nomination = Nomination(lead(), "M1")
    reasons = (
        trail.Reason("target", "M1", (own(), record(), record(branch=1), record(branch=1, start=NAME, end="TOYGENE again"), record(branch=2))),
        trail.Reason("matrix", "X2", (record(says="is put first for"),)),
    )
    rows = trail.rows_of(nomination, reasons)
    assert all(tuple(row) == trail.COLUMNS for row in rows)
    assert [(row["reason"], row["branch"], row["step"]) for row in rows] == [(1, 0, 1), (1, 0, 2), (1, 1, 1), (1, 1, 2), (1, 2, 1), (2, 0, 1)]
    assert [row["is_a"] for row in rows[:2]] == [trail.THE_METHODS_OWN, trail.A_RECORD]
    first, second = rows[0], rows[1]
    assert (first["gene"], first["track"], first["name"], first["item"], first["method"], first["kind_of_lead"]) == ("TOYGENE", DRUG, NAME, ITEM, "target", "M1")
    assert (first["source"], first["record"], first["address"]) == ("", "", "") and second["source"] == sources.SOURCES["chembl"].name
    assert second["record"] == "CHEMBL25" and second["address"] == sources.chembl("CHEMBL25") and rows[-1]["method"] == "matrix" and rows[-1]["kind_of_lead"] == "X2"


def a_gene_with_a_lead_of_two_methods(monkeypatch, reasons_found, standing_also_by=("matrix/X2",)):
    one = lead(method="target", grade="M1")
    monkeypatch.setattr(nominate, "reasons_for", lambda gene: {(one.gene, one.track, one.item): reasons_found})
    return Nomination(Candidate(**{**one.__dict__, "also_by": standing_also_by}), "M1")


def a_lead_made_the_way_the_engine_makes_it(monkeypatch, found: list[Candidate]) -> Nomination:
    """The lead that `nominate` makes of these reasons (the same fold), with the reasons kept apart as `reasons_for` keeps them."""
    merged = nominate._merged(found)
    monkeypatch.setattr(nominate, "reasons_for", lambda gene: {(merged.gene, merged.track, merged.item): found})
    return Nomination(merged, merged.grade)


def test_the_reasons_of_a_lead_are_those_that_stand_and_come_in_the_order_the_sentence_gives_them(monkeypatch):
    first, second = lead(method="matrix", grade="X2", because="a graph reason"), lead(method="target", grade="M1", because="a target reason")
    nomination = a_lead_made_the_way_the_engine_makes_it(monkeypatch, [first, second])
    a_builder(monkeypatch, lambda candidate: [own(), record()])
    found = trail.reasons_of("TOYGENE", [nomination])
    [(key, reasons)] = found.items()
    assert key == ("TOYGENE", DRUG, ITEM)
    assert nomination.candidate.because.index("a target reason") < nomination.candidate.because.index("a graph reason"), "the most direct reason is the first of the sentence"
    assert [(reason.method, reason.grade) for reason in reasons] == [("target", "M1"), ("matrix", "X2")]


def test_with_three_reasons_the_trail_follows_the_sentence_and_not_a_sort_by_directness(monkeypatch):
    found = [lead(method="matrix", grade="X2", because="a graph reason"), lead(method="borrowed", grade="R3", because="a borrowed reason"), lead(method="phenotype", grade="F2", because="a phenotype reason")]
    nomination = a_lead_made_the_way_the_engine_makes_it(monkeypatch, found)
    said = nomination.candidate.because
    assert said.index("a graph reason") < said.index("a borrowed reason") < said.index("a phenotype reason")
    assert sorted(found, key=lambda reason: (nominate.how_direct(reason), reason.method)) != found, "a plain sort would put the phenotype reason before the borrowed one, which is the case this is for"
    a_builder(monkeypatch, lambda candidate: [own(), record()])
    [(_, reasons)] = trail.reasons_of("TOYGENE", [nomination]).items()
    assert [(reason.method, reason.grade) for reason in reasons] == [("matrix", "X2"), ("borrowed", "R3"), ("phenotype", "F2")]


def test_a_reason_that_a_method_gives_twice_in_the_same_words_is_one_reason_of_the_trail(monkeypatch):
    twin = lead(method="supply", grade="S2", because="a route through one metabolite")
    other = lead(method="supply", grade="S2", because="a route through another metabolite")
    nomination = a_lead_made_the_way_the_engine_makes_it(monkeypatch, [twin, twin, other])
    assert nomination.candidate.because.count("a route through one metabolite") == 2, "the sentence of the lead does repeat it"
    a_builder(monkeypatch, lambda candidate: [own(), record()])
    [(_, reasons)] = trail.reasons_of("TOYGENE", [nomination]).items()
    assert [(reason.method, reason.grade) for reason in reasons] == [("supply", "S2"), ("supply", "S2")]
    assert len(reasons) == 2, "two different routes are two reasons and the same route twice is one"


def test_a_reason_that_is_not_in_the_sentence_of_its_lead_stops_the_build(monkeypatch):
    found = [lead(method="matrix", grade="X2", because="a graph reason"), lead(method="target", grade="M1", because="a target reason")]
    merged = a_lead_made_the_way_the_engine_makes_it(monkeypatch, found).candidate
    nomination = Nomination(replace(merged, because="a sentence that holds neither"), merged.grade)
    a_builder(monkeypatch, lambda candidate: [own(), record()])
    with pytest.raises(CannotTrace, match="not each in the sentence"):
        trail.reasons_of("TOYGENE", [nomination])


def test_a_lead_that_stands_on_a_reason_that_cannot_be_found_stops_the_build(monkeypatch):
    nomination = a_gene_with_a_lead_of_two_methods(monkeypatch, [lead(method="target", grade="M1")])
    a_builder(monkeypatch, lambda candidate: [own(), record()])
    with pytest.raises(CannotTrace, match="the lead stands on"):
        trail.reasons_of("TOYGENE", [nomination])


def test_a_lead_that_a_rule_removed_has_no_trail(monkeypatch):
    nomination = a_gene_with_a_lead_of_two_methods(monkeypatch, [lead()], standing_also_by=())
    nomination.removed_because.append("a rule")
    assert not nomination.shown
    assert trail.reasons_of("TOYGENE", [nomination]) == {}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The published table is the trail of the leads that are published
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

needs_the_tables = pytest.mark.skipif(not (paths.PUBLIC / "tables" / "gene_summary.csv").is_file() or not paths.SCORED_MARKER.is_file(), reason="the tables have not been built in this tree")


@pytest.fixture(scope="module")
def published():
    leads = {(row["gene"], track, row["item"]): row for track, name in (("drug", "approved_drug_leads"), ("nutrient", "nutrient_leads")) for row in build.read_rows(name) if row["what_this_is"] == "lead"}
    return leads, build.read_rows("lead_trails")


@needs_the_tables
def test_every_published_lead_has_a_trail_and_every_trail_is_the_trail_of_a_published_lead(published):
    leads, steps = published
    assert leads and steps
    assert {(row["gene"], row["track"], row["item"]) for row in steps} == set(leads)
    assert all(tuple(row) == trail.COLUMNS for row in steps)


@needs_the_tables
def test_a_step_of_the_model_is_cited_by_one_form_of_the_code_and_no_code_of_the_model_is_in_the_words_of_a_step(published):
    """Human-GEM is cited by the code it gives a reaction or a compound without the `R_` or `M_` of its file format, whichever method cites it, and the table that can be downloaded is where the code is: the words of a step name the reaction."""
    _, steps = published
    cited = [row for row in steps if row["source"] == "Human-GEM"]
    assert len(cited) > 1_000
    assert [row["record"] for row in cited if not re.fullmatch(r"MAR\d{5}|MCX_\w+|MAM\d{5}[a-z]", row["record"])] == []
    in_words = [f"{row['gene']} / {row['item']}: {field}: {row[field]}" for row in steps for field in ("from", "says", "to", "note") if re.search(r"\b(?:R_)?MAR\d{5}\b|\b(?:M_)?MAM\d{5}[a-z]\b", row[field])]
    assert in_words == [], in_words[:5]


@needs_the_tables
def test_no_database_code_is_in_the_words_of_a_step_because_the_record_of_the_step_holds_it(published):
    """A reader reads the words, and the code of a compound, a drug or a target is in the record of the step, which is its own column and which the page shows only where the source has a page that opens it."""
    _, steps = published
    codes = re.compile(r"\bCHEMBL\d+\b|\bCHEBI:\d+\b|\bPubChem compound \d+\b|\bR-HSA-\d+\b|\bHP:\d+\b|\bMONDO:\d+\b")
    found = [f"{row['gene']} / {row['item']}: {field}: {row[field][:90]}" for row in steps for field in ("from", "says", "to", "note") if codes.search(row[field])]
    assert found == [], (len(found), found[:5])


@needs_the_tables
def test_the_steps_of_the_table_are_numbered_the_way_the_rows_are_made_and_every_reason_has_a_chain_of_its_own(published):
    leads, steps = published
    seen: dict[tuple, dict] = {}
    for row in steps:
        place = seen.setdefault((row["gene"], row["track"], row["item"], row["reason"]), {"branches": {}, "method": row["method"], "kind": row["kind_of_lead"]})
        place["branches"].setdefault(int(row["branch"]), []).append(int(row["step"]))
        assert (row["method"], row["kind_of_lead"]) == (place["method"], place["kind"]), "one reason is the reason of one method and one kind"
    reasons_of: dict[tuple, list[int]] = {}
    for (gene, track, item, reason), found in seen.items():
        reasons_of.setdefault((gene, track, item), []).append(int(reason))
        assert sorted(found["branches"]) == list(range(len(found["branches"]))), (gene, item, reason)
        assert all(order == list(range(1, len(order) + 1)) for order in found["branches"].values()), (gene, item, reason)
    for key, numbers in reasons_of.items():
        assert sorted(numbers) == list(range(1, len(numbers) + 1)), key
        # a method may give two reasons of one grade for one item (two routes, two metabolites), and each is a reason of the lead and has its trail; the very same reason twice is one reason, so there are
        # at least as many reasons as there are different methods and grades on the lead, which is the lead's own and the others it names (a method that repeats itself names its own grade among the others)
        assert len(numbers) >= len({f"{leads[key]['method']}/{leads[key]['kind_of_lead']}", *[piece for piece in leads[key]["also_proposed_by"].split(";") if piece]}), key


@needs_the_tables
def test_every_step_is_either_a_record_with_a_source_an_identifier_and_an_address_or_the_methods_own_with_none(published):
    _, steps = published
    names = {source.name for source in sources.SOURCES.values()}
    for row in steps:
        assert row["from"].strip() and row["says"].strip() and row["to"].strip(), row
        if row["is_a"] == trail.A_RECORD:
            assert row["source"] in names and row["record"] and row["address"].startswith("https://"), row
        else:
            assert row["is_a"] in (trail.THE_METHODS_OWN, trail.AN_UNLINKED_RECORD) and not (row["source"] or row["record"] or row["address"]), row
            assert row["is_a"] == trail.THE_METHODS_OWN or row["note"].strip(), f"a record with no address says in its note what it is: {row}"


@needs_the_tables
def test_the_reasons_of_a_lead_are_its_own_method_first_and_then_each_method_that_also_proposed_it(published):
    """The lead row names the method that is most direct and lists the others in `also_proposed_by`; the trail of the lead has a reason for each, in the order the lead sentence gives them.

    A method that gives two reasons of one grade for one item is one entry of `also_proposed_by` and two reasons.
    """
    leads, steps = published
    reasons: dict[tuple, dict[int, str]] = {}
    for row in steps:
        reasons.setdefault((row["gene"], row["track"], row["item"]), {})[int(row["reason"])] = f"{row['method']}/{row['kind_of_lead']}"
    for key, row in leads.items():
        also = [piece for piece in row["also_proposed_by"].split(";") if piece]
        found = [reasons[key][number] for number in sorted(reasons[key])]
        assert found[0] == f"{row['method']}/{row['kind_of_lead']}", key
        assert set(found) == {f"{row['method']}/{row['kind_of_lead']}", *also}, key
        assert len(found) >= len({f"{row['method']}/{row['kind_of_lead']}", *also}), key
