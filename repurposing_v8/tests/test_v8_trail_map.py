"""The map of the chemistry behind a lead: what a map is, how it is labelled, and that every map of the published tables shows only what the steps of its reason cite.

The first half is about the map on its own, on a small model that a test makes, so that every rule is seen to hold and to fail. The second half holds the published tables to it: each reason that walks through the metabolic
model has a map, each map is the one its steps describe, and nothing on a map is a code that a reader cannot read.
"""
from __future__ import annotations

import re
from collections import defaultdict
from types import SimpleNamespace

import pytest

from rp8 import humangem, paths
from rp8.tables import build, trail, trail_map, trail_sources as sources
from rp8.tables.trail_map import Arrow, Box, Map

# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A small model, so that each rule is seen on its own
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------


def reaction(name: str, genes: set[str], takes: set[str], makes: set[str], together: bool = False):
    """A reaction of the toy model. Its genes are alternatives (each runs it alone) unless they are `together`, the parts of one complex that is the one way of running it, as the model reads a rule."""
    ways = (frozenset(genes),) if together else tuple(frozenset({gene}) for gene in sorted(genes))
    return SimpleNamespace(name=name, genes=frozenset(genes), substrates=frozenset(takes), products=frozenset(makes), ways=ways, too_many_ways=False)


@pytest.fixture()
def small_model(monkeypatch):
    names = {"s_atp": "ATP", "s_h2o": "H2O", "s_glc": "glucose", "s_gln": "glutamine", "s_x": "compound X", "s_y": "compound Y", "s_z": "compound Z", "s_w": "compound W", "s_prot": "a_protein_pool",
             "s_long_a": "(alpha-D-mannosyl)8-beta-D-mannosyl-diacetylchitobiosyl-L-asparagine (protein)", "s_long_b": "glucosyl-(alpha-D-mannosyl)7-beta-D-mannosyl-diacetylchitobiosyl-L-asparagine, isoform B (protein)"}
    model = SimpleNamespace(
        metabolite_name=names,
        reactions={
            "R_ONE": reaction("one", {"AAA"}, {"s_x", "s_atp", "s_h2o"}, {"s_y"}),
            "R_MANY": reaction("many", {"B1", "B2", "B3", "B4", "B5", "ENSG00000000001", "ENSG00000000002"}, {"s_x"}, {"s_y"}),
            "R_ONLY_UNNAMED": reaction("only", {"ENSG00000000003", "ENSG00000000004"}, {"s_x"}, {"s_y"}),
            "R_COFACTORS": reaction("cofactors", {"CCC"}, {"s_atp", "s_h2o"}, {"s_atp"}),
            "R_CENTRAL": reaction("central", {"CCC"}, {"s_atp", "s_gln", "s_glc"}, {"s_h2o"}),
            "R_LONG": reaction("long", {"DDD"}, {"s_x", "s_y", "s_z", "s_w"}, {"s_prot"}),
            "R_TRANSPORT": reaction("transport of compound X (cytosol to Golgi apparatus)", {"GGG"}, {"s_x"}, {"s_x"}),
            "R_LONGNAMED": reaction("a_glycan_enzyme", {"HHH"}, {"s_long_a"}, {"s_long_b"}),
            "R_LONGNOCODE": reaction("LONGNOCODE", {"HHH"}, {"s_long_a"}, {"s_long_b"}),
            "R_NAMED": reaction("an_example_reaction", {"EEE", "FFF"}, set(), {"s_h2o"}),
            "R_NOCODE": reaction("NOCODE", {"EEE", "FFF"}, set(), set()),
            "R_COMPLEX": reaction("complex", {"P1", "P2", "P3", "P4", "P5"}, {"s_x"}, {"s_y"}, together=True),
            "R_PAIR": reaction("pair", {"Q1", "Q2"}, {"s_x"}, {"s_y"}, together=True),
        },
    )
    monkeypatch.setattr(trail_map.humangem, "read", lambda: model)
    return model


def a_lane(**changes):
    parts = {
        "side": trail_map.LEFT, "joins": Arrow(trail_map.BLOCKS, "blocks"),
        "boxes": (Box(trail_map.ENZYME, "AAA", "the enzyme the drug blocks"), Box(trail_map.COMPOUND, "compound X"), Box(trail_map.THE_GENES_PROTEIN, "GENE1", "this gene's enzyme")),
        "arrows": (Arrow(trail_map.REACTION_ARROW, "", trail_map.RIGHT, "ONE"), Arrow(trail_map.REACTION_ARROW, "B1, B2", trail_map.RIGHT, "TWO")),
    }
    return Map(**{**parts, **changes})


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What a map is
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_lane_has_two_boxes_or_more_and_an_arrow_between_every_two():
    assert a_lane().arrows and len(a_lane().arrows) == len(a_lane().boxes) - 1
    with pytest.raises(ValueError, match="an arrow between every two"):
        a_lane(arrows=a_lane().arrows[:1])
    with pytest.raises(ValueError, match="an arrow between every two"):
        a_lane(boxes=a_lane().boxes[:1], arrows=())


@pytest.mark.parametrize("make", [
    lambda: Box("a thing nobody drew", "x"),
    lambda: Box(trail_map.COMPOUND, "  "),
    lambda: Arrow("a line nobody drew"),
    lambda: Arrow(trail_map.REACTION_ARROW, "A", trail_map.RIGHT, ""),
    lambda: Arrow(trail_map.LINK, "a link", trail_map.RIGHT, "ONE"),
    lambda: Arrow(trail_map.LINK, ""),
    lambda: Arrow(trail_map.REACTION_ARROW, "", "up", "ONE"),
    lambda: a_lane(side="above"),
    lambda: a_lane(joins=Arrow(trail_map.REACTION_ARROW, "", trail_map.RIGHT, "ONE")),
])
def test_a_map_that_draws_what_nothing_can_draw_is_refused(make):
    """A kind nobody draws, a box with no name, an arrow that is a reaction and names none or names one and is not, a link with no words, and an item that joins by a reaction."""
    with pytest.raises(ValueError):
        make()


def test_the_vocabulary_of_the_map_is_what_the_page_draws():
    """Every kind of box and of arrow has a class on the page, so that none is drawn as nothing, and the page has a style for each class."""
    from rp8.pages import explorer, shell

    assert set(explorer.BOX_CLASS) == set(trail_map.BOXES) and set(explorer.ARROW_CLASS) == set(trail_map.ARROWS)
    plain = {explorer.BOX_CLASS[trail_map.COMPOUND], explorer.ARROW_CLASS[trail_map.REACTION_ARROW]}      # a compound is the box that every box is, and a reaction is the arrow that every arrow is
    assert len(set(explorer.BOX_CLASS.values())) == len(explorer.BOX_CLASS) and len(set(explorer.ARROW_CLASS.values())) == len(explorer.ARROW_CLASS), "two kinds that share a class cannot be told apart"
    for name in (*explorer.BOX_CLASS.values(), *explorer.ARROW_CLASS.values()):
        if name not in plain:
            assert re.search(rf"\.(?:gnode|gedge|gvert)\.{name}\b", shell.STYLE), f"the page has no style for {name}"


def test_a_map_is_named_by_what_it_draws_and_two_leads_that_draw_the_same_map_name_the_same_one():
    assert a_lane().name == a_lane().name and re.fullmatch(r"[0-9a-f]{10}", a_lane().name)
    assert a_lane(joins=Arrow(trail_map.BLOCKS, "stops")).name != a_lane().name
    assert a_lane(side=trail_map.RIGHT).name != a_lane().name
    assert a_lane(arrows=(Arrow(trail_map.REACTION_ARROW, "", trail_map.LEFT, "ONE"), a_lane().arrows[1])).name != a_lane().name


@pytest.mark.parametrize("side", [trail_map.LEFT, trail_map.RIGHT])
def test_the_rows_of_a_map_draw_the_same_map_again(side):
    picture = a_lane(side=side, joins=Arrow(trail_map.LINK, "raises"))
    rows = picture.rows()
    assert [tuple(row) for row in rows] == [trail_map.COLUMNS] * len(rows)
    assert {row["map"] for row in rows} == {picture.name} and [row["order"] for row in rows] == list(range(len(rows)))
    assert [row["piece"] for row in rows] == ["item", "box", "arrow", "box", "arrow", "box"]
    assert trail_map.Map.from_rows(list(reversed(rows))) == picture, "in whatever order the rows are read"


def test_the_item_joins_the_end_that_its_arrow_comes_from():
    """The item's row says which way its arrow goes, and that says which end it joins: an arrow that goes right comes from the left."""
    assert a_lane(side=trail_map.LEFT).rows()[0]["points"] == trail_map.RIGHT
    assert a_lane(side=trail_map.RIGHT).rows()[0]["points"] == trail_map.LEFT


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What is written on it
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_genes_on_an_arrow_are_the_first_few_and_how_many_more_there_are(small_model):
    assert trail_map.genes_on("R_ONE") == "AAA"
    assert trail_map.genes_on("R_MANY") == "B1, B2, B3 and 4 more", "five symbols and two numbers: three are written, and the other four are counted"
    assert trail_map.genes_on("R_ONE", {"AAA"}) == "", "the gene that the box beside the arrow names is not written again"
    assert trail_map.genes_on("R_MANY", {"B1", "B2", "B3", "B4"}) == "B5 and 2 more"


def test_the_genes_that_the_model_needs_together_are_written_as_all_of_them_and_never_as_alternatives(small_model):
    assert trail_map.genes_on("R_COMPLEX") == "all of P1, P2, P3 and 2 more", "five genes that are one complex: a list of names alone would read as five alternatives"
    assert trail_map.genes_on("R_PAIR") == "all of Q1, Q2"
    assert trail_map.genes_on("R_PAIR", {"Q1"}) == "Q2", "one gene left once the box beside the arrow names the other: nothing is said to be together with nothing"
    assert trail_map.genes_on("R_MANY") == "B1, B2, B3 and 4 more", "genes that each run the reaction alone are alternatives, and are not said to be all of"


def test_a_gene_that_the_model_labels_by_a_number_is_counted_and_never_written(small_model):
    assert "ENSG" not in trail_map.genes_on("R_MANY")
    assert trail_map.genes_on("R_ONLY_UNNAMED") == "2 genes"
    assert trail_map.genes_on("R_ONLY_UNNAMED", {"ENSG00000000003"}) == "a gene"


def test_the_compounds_of_a_reaction_leave_out_the_cofactors_and_say_how_many_more(small_model):
    assert trail_map.compounds_of("R_ONE", "substrates") == "compound X"
    assert trail_map.compounds_of("R_ONE", "products") == "compound Y"
    assert trail_map.compounds_of("R_LONG", "substrates") == "compound W + compound X + 2 more"
    assert trail_map.compounds_of("R_LONG", "substrates", {"compound X"}) == "compound W + compound Y + 1 more"
    assert trail_map.compounds_of("R_LONG", "products") == "a protein pool", "the model writes a space as an underscore in a few names"


def test_a_reaction_of_nothing_but_cofactors_is_drawn_with_the_central_metabolites_and_then_with_the_cofactors_and_never_with_nothing(small_model):
    assert trail_map.compounds_of("R_CENTRAL", "substrates") == "glucose + glutamine", "the cofactor is left out and the sugar and the amino acid, which say something, are not"
    assert trail_map.compounds_of("R_COFACTORS", "substrates") == "ATP + H2O"
    assert trail_map.compounds_of("R_ONE", "substrates", {"compound X"}) == "ATP + H2O", "where only cofactors are left, they are drawn"
    assert trail_map.compounds_of("R_ONE", "substrates", {"compound X", "ATP", "H2O"}) == ""


def test_a_stand_in_lane_names_the_reaction_by_what_it_takes_and_makes_or_by_the_name_the_model_gives_it(small_model):
    joins = Arrow(trail_map.LINK, "raises")
    first = trail_map.run_by_either("GENE1", "AAA", "ONE", joins, "may stand in for it")
    assert [box.kind for box in first.boxes] == [trail_map.ENZYME, trail_map.REACTION, trail_map.THE_GENES_PROTEIN]
    assert [box.text for box in first.boxes] == ["AAA", "compound X → compound Y", "GENE1"]
    assert [(arrow.text, arrow.points, arrow.record) for arrow in first.arrows] == [("can run", trail_map.RIGHT, "ONE"), ("can run", trail_map.LEFT, "ONE")], "both genes point into the one reaction"
    assert trail_map.run_by_either("GENE1", "EEE", "NAMED", joins, "x").boxes[1].text == "an example reaction", "a reaction that takes nothing a reader reads is drawn by the name the model gives it"
    assert trail_map.run_by_either("GENE1", "EEE", "NOCODE", joins, "x").boxes[1].text == "a reaction of the model", "and one that the model names by its own code, as nothing"
    assert trail_map.run_by_either("GENE1", "GGG", "TRANSPORT", joins, "x").boxes[1].text == "transport of compound X (cytosol to Golgi apparatus)", "a reaction that takes and makes the same compound only moves it, and is drawn by its name"
    assert trail_map.run_by_either("GENE1", "HHH", "LONGNAMED", joins, "x").boxes[1].text == "a glycan enzyme", "a reaction of names that are too long for a box is drawn by the name the model gives it"
    long_ones = trail_map.run_by_either("GENE1", "HHH", "LONGNOCODE", joins, "x").boxes[1].text
    assert long_ones.startswith("(alpha-D-mannosyl)8") and " \u2192 " in long_ones, "and by its compounds where the model gives it no name"
    with pytest.raises(ValueError, match="no reaction"):
        trail_map.run_by_either("GENE1", "EEE", "NOT_A_REACTION", joins, "x")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A map is held to the steps of its reason
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_map_that_shows_what_no_step_cites_is_a_fault():
    assert trail_map.check("GENE1", {"ONE", "TWO"}, a_lane()) == []
    assert "the reaction TWO is on an arrow and no step of the reason cites it" in trail_map.check("GENE1", {"ONE"}, a_lane())


def test_a_map_with_no_reaction_on_any_arrow_is_a_fault():
    nothing = a_lane(arrows=(Arrow(trail_map.LINK, "a link"), Arrow(trail_map.LINK, "another")))
    assert "no arrow is a reaction" in trail_map.check("GENE1", {"ONE"}, nothing)


def test_the_protein_of_the_gene_is_one_box_and_is_the_leads_gene():
    assert trail_map.check("OTHER", {"ONE", "TWO"}, a_lane()) == ["the protein of the gene is ['GENE1'] and the lead's gene is OTHER"]
    two = a_lane(boxes=(*a_lane().boxes[:2], Box(trail_map.THE_GENES_PROTEIN, "GENE1"), Box(trail_map.THE_GENES_PROTEIN, "GENE1")), arrows=(*a_lane().arrows, a_lane().arrows[0]))
    assert trail_map.check("GENE1", {"ONE", "TWO"}, two) != []
    none = a_lane(boxes=(Box(trail_map.ENZYME, "AAA"), Box(trail_map.COMPOUND, "X")), arrows=a_lane().arrows[:1])
    assert trail_map.check("GENE1", {"ONE"}, none) == ["the protein of the gene is [] and the lead's gene is GENE1"]


def test_a_builder_whose_map_is_not_what_its_steps_cite_stops_the_build(monkeypatch):
    """`trail.picture` calls the builder's function and holds what it returns to the steps, and a map that names a reaction no step cites is `CannotTrace`, as a trail that does not agree with its lead is."""
    link = trail.Link(start="GENE1", says="makes", end="X", source="human_gem", record="ONE", url="https://example.org/model")
    candidate = SimpleNamespace(method="no_such_method", grade="G1", gene="GENE1", item="x")
    module = SimpleNamespace(picture=lambda found, links: a_lane())
    monkeypatch.setattr(trail, "builder", lambda method: module)
    with pytest.raises(trail.CannotTrace, match="no step of the reason cites it"):
        trail.picture(candidate, (link,))
    module.picture = lambda found, links: a_lane(arrows=(Arrow(trail_map.REACTION_ARROW, "", trail_map.RIGHT, "ONE"), Arrow(trail_map.REACTION_ARROW, "", trail_map.RIGHT, "ONE")))
    assert trail.picture(candidate, (link,)) is not None
    module.picture = lambda found, links: None
    assert trail.picture(candidate, (link,)) is None, "a reason that does not walk through the model has no map"
    monkeypatch.setattr(trail, "builder", lambda method: SimpleNamespace())
    assert trail.picture(candidate, (link,)) is None, "and neither has a method whose builder draws none"
    module.picture = lambda found, links: (_ for _ in ()).throw(KeyError("a gene the model does not have"))
    monkeypatch.setattr(trail, "builder", lambda method: module)
    with pytest.raises(trail.CannotTrace, match="the map: KeyError"):
        trail.picture(candidate, (link,))


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The published tables
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

needs_the_tables = pytest.mark.skipif(not (paths.PUBLIC / "tables" / "metabolic_maps.csv").is_file() or not paths.SCORED_MARKER.is_file(), reason="the tables have not been built in this tree")
THE_MODEL = sources.SOURCES["human_gem"].name


@pytest.fixture(scope="module")
def published():
    steps = build.read_rows("lead_trails")
    pieces = defaultdict(list)
    for row in build.read_rows("metabolic_maps"):
        pieces[row["map"]].append(row)
    reasons = defaultdict(list)
    for row in steps:
        reasons[(row["gene"], row["track"], row["item"], row["reason"])].append(row)
    return steps, {name: trail_map.Map.from_rows(rows) for name, rows in pieces.items()}, pieces, reasons


@needs_the_tables
def test_every_map_that_a_reason_names_is_in_the_table_of_maps_and_every_map_of_the_table_is_named_by_a_reason(published):
    steps, maps, pieces, _ = published
    named = {row["map"] for row in steps if row["map"]}
    assert named and named == set(maps), "no map that nobody names, and no name that has no map"
    assert all(row["map"] == "" or re.fullmatch(r"[0-9a-f]{10}", row["map"]) for row in steps)


@needs_the_tables
def test_each_map_of_the_table_is_named_by_what_it_draws(published):
    _, maps, pieces, _ = published
    for name, picture in maps.items():
        assert picture.name == name
        assert [tuple(row) for row in pieces[name]] == [trail_map.COLUMNS] * len(pieces[name])
        again = [{key: str(value) for key, value in row.items()} for row in picture.rows()]
        assert again == sorted(pieces[name], key=lambda row: int(row["order"])), "the rows of the table are the rows of the map that they draw"


@needs_the_tables
def test_a_reason_names_its_map_on_every_step_and_a_reason_that_has_none_names_none_on_any(published):
    _, _, _, reasons = published
    for key, rows in reasons.items():
        assert len({row["map"] for row in rows}) == 1, key
    assert sum(1 for rows in reasons.values() if rows[0]["map"]) > 6000, "the methods that walk through the model have more than six thousand reasons between them"


@needs_the_tables
def test_every_map_shows_only_reactions_that_a_step_of_its_reason_cites_and_the_gene_of_its_lead(published):
    _, maps, _, reasons = published
    model = humangem.read()
    for key, rows in reasons.items():
        if not rows[0]["map"]:
            continue
        picture = maps[rows[0]["map"]]
        cited = {row["record"] for row in rows if row["source"] == THE_MODEL}
        assert trail_map.check(key[0], cited, picture) == [], key
        for arrow in picture.arrows:
            if arrow.record:
                assert f"R_{arrow.record}" in model.reactions, "and a reaction of the model, by the code the model gives it"


@needs_the_tables
def test_every_reason_that_cites_a_reaction_of_the_model_has_a_map_and_the_few_that_cite_a_compound_do_not(published):
    """A reason that cites a reaction of Human-GEM walks through the model, and is drawn. The ones that cite Human-GEM for a compound only (two genes that share a metabolite the model holds but ChEBI does not) cite no reaction, and so there is nothing to draw."""
    _, _, _, reasons = published
    model = humangem.read()
    for key, rows in reasons.items():
        reactions = [row["record"] for row in rows if row["source"] == THE_MODEL and f"R_{row['record']}" in model.reactions]
        assert bool(reactions) == bool(rows[0]["map"]), (key, rows[0]["method"], rows[0]["kind_of_lead"])


@needs_the_tables
def test_no_code_of_the_model_and_no_number_of_a_gene_is_written_on_a_map(published):
    _, maps, _, _ = published
    for picture in maps.values():
        for kind, text, note in ((box.kind, box.text, box.note) for box in picture.boxes):
            assert text.strip() and not re.search(r"\bMAR\d|MCX_|\bR_|\bM_|ENSG\d|\bMAM\d", text + " " + note), (kind, text)
        for arrow in (*picture.arrows, picture.joins):
            assert not re.search(r"ENSG\d|\bMAR\d|MCX_", arrow.text), arrow.text
        assert "\u2014" not in " ".join(box.text for box in picture.boxes), "no em dash"


@needs_the_tables
def test_a_lane_is_at_most_five_boxes_long_and_most_are_three(published):
    _, maps, _, _ = published
    lengths = [len(picture.boxes) for picture in maps.values()]
    assert 2 <= min(lengths) and max(lengths) <= 5
    assert sum(1 for length in lengths if length <= 3) > 0.9 * len(lengths), "the page is drawn for a lane that fits across it, and the longest lanes are the exception"


@needs_the_tables
def test_what_each_method_draws_is_what_its_steps_say(published):
    """The shape of the map of each method, held to the words of the steps of the same reason."""
    _, maps, _, reasons = published
    seen = defaultdict(int)
    for key, rows in reasons.items():
        if not rows[0]["map"]:
            continue
        picture, method, grade = maps[rows[0]["map"]], rows[0]["method"], rows[0]["kind_of_lead"]
        gene = key[0]
        kinds = [box.kind for box in picture.boxes]
        seen[method] += 1
        assert picture.boxes[kinds.index(trail_map.THE_GENES_PROTEIN)].text == gene
        if method == "upstream":
            assert picture.side == trail_map.LEFT and picture.joins.kind == trail_map.BLOCKS, "a drug blocks an enzyme, and joins from the left"
            assert picture.boxes[0].kind == trail_map.ENZYME and kinds[-1] == trail_map.THE_GENES_PROTEIN and kinds[1:-1] == [trail_map.COMPOUND] * (len(kinds) - 2)
            drug = [row for row in rows if row["says"] == "is recorded as lowering or blocking"][0]
            assert picture.boxes[0].text == drug["to"], "the enzyme that the drug is recorded as blocking is the first box"
            assert (len(picture.boxes) == 3) if grade in ("U1", "U3") else (4 <= len(picture.boxes) <= 5), "a lever that is one step from the gene, or a rival, is three boxes, and a chain is longer"
            assert (grade == "U3") == (picture.arrows[0].points == trail_map.LEFT), "a rival takes the compound up, so the arrow from the compound goes to it"
        elif method == "donor":
            assert picture.side == trail_map.LEFT and picture.joins == Arrow(trail_map.LINK, "raises") and kinds == [trail_map.COMPOUND, trail_map.THE_GENES_PROTEIN]
            assert picture.boxes[1].note == ("carries it" if grade == "D1" else "uses it")
        elif method == "bypass":
            assert picture.side == trail_map.RIGHT and picture.joins.kind == trail_map.LINK and picture.boxes[-1].kind in (trail_map.COMPOUND, trail_map.THE_GENES_PROTEIN)
            stopped = any("cannot run without the gene" in row["note"] for row in rows)
            assert any(arrow.kind == trail_map.STOPPED for arrow in picture.arrows) == (stopped and kinds[-1] == trail_map.COMPOUND)
        elif method == "lookalike":
            role = rows[0]["says"]
            assert picture.joins == Arrow(trail_map.LINK, "is a look-alike of")
            assert picture.side == (trail_map.RIGHT if role == "makes" else trail_map.LEFT), "the item looks like what the enzyme makes, which is at the end of the lane, or like what it acts on, which is at the start"
            assert picture.boxes[-1 if role == "makes" else 0].note == f"which the enzyme {role}"
        elif method in ("transcription", "borrowed"):
            assert kinds == [trail_map.ENZYME, trail_map.REACTION, trail_map.THE_GENES_PROTEIN] and picture.side == trail_map.LEFT
            assert picture.joins == (Arrow(trail_map.LINK, "raises") if method == "transcription" else Arrow(trail_map.LINK, "is established for"))
            assert [arrow.points for arrow in picture.arrows] == [trail_map.RIGHT, trail_map.LEFT]
        elif method == "supply":
            assert picture.side == trail_map.RIGHT and picture.joins == Arrow(trail_map.LINK, "can be given in its place")
        else:
            pytest.fail(f"a map for the method {method}, which no test knows")
    assert set(seen) == {"upstream", "donor", "bypass", "lookalike", "transcription", "borrowed", "supply"}, "every method that reads the model draws maps, and no other"


@needs_the_tables
def test_the_other_gene_of_a_stand_in_map_is_the_gene_the_steps_name(published):
    """A stand-in or a borrowed treatment: the step says which two genes can run the same reaction, and the map has them at its two ends."""
    _, maps, _, reasons = published
    checked = 0
    for key, rows in reasons.items():
        if rows[0]["map"] and rows[0]["method"] in ("transcription", "borrowed"):
            first = rows[0]
            assert first["source"] == "Human-GEM" and ("can run" in first["says"] or "both run the same reaction" in first["says"])
            picture = maps[first["map"]]
            assert first["from"] in (f"Either {key[0]} or {picture.boxes[0].text}", f"{key[0]} and {picture.boxes[0].text}"), first["from"]
            checked += 1
    assert checked > 5000


@needs_the_tables
def test_a_reaction_box_does_not_take_and_make_the_same_thing_and_is_not_a_line_of_chemical_names_where_the_model_gives_the_reaction_a_name(published):
    _, maps, _, _ = published
    model, boxes = humangem.read(), 0
    for picture in maps.values():
        for box, record in ((box, picture.arrows[0].record) for box in picture.boxes if box.kind == trail_map.REACTION):
            boxes += 1
            if " \u2192 " in box.text:
                left, right = box.text.split(" \u2192 ", 1)
                assert left != right, f"{box.text}: a reaction that takes and makes the same compounds is drawn by its name"
                assert len(box.text) <= trail_map.MOST_LETTERS or plain_name(model, record) in ("", record), f"{box.text}: too long for a box, and the model names the reaction"
            else:
                assert box.text == plain_name(model, record) or box.text == "a reaction of the model", box.text
    assert boxes > 100


def plain_name(model, record: str) -> str:
    return trail_map.plain(model.reactions[f"R_{record}"].name)
