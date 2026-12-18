"""Nothing is removed except by a rule that says so, and every rule says what it does and why.

Version 6 removed a candidate in five engines, a grouping module, a curation module and the table builder, and left no record of any of it.
The point of the register is that a removal can be found, counted and argued with. These tests hold it to that, and pin the cases where getting it wrong was seen to matter.
"""
from __future__ import annotations

import ast
import re

import pytest

from rp8 import library, nominate, paths, rules


def item(track: str, name: str) -> library.Item:
    found = [i for i in library.items(track).values() if i.name.lower() == name.lower()]
    assert len(found) == 1, f"{name}: {len(found)} items on the {track} track"
    return found[0]


def fired(decisions) -> set[str]:
    return {d.rule.id for d in decisions}


def test_every_rule_says_what_it_does_and_why():
    assert len(rules.RULES) == len(rules.BY_ID), "two rules share an id"
    for rule in rules.RULES:
        assert rule.does in (rules.REMOVES, rules.LOWERS, rules.MARKS), rule.id
        assert rule.track in (library.DRUG, library.NUTRIENT, rules.BOTH_TRACKS), rule.id
        assert len(rule.name) > 10 and len(rule.because) > 60, rule.id
        assert rule.id.split(".")[0] in ("harm", "artefact", "unobtainable", "caution", "note"), rule.id


def test_a_rule_that_only_removes_is_about_harm_an_artefact_or_not_being_obtainable():
    """The whole shape of the change: a candidate leaves the lists for one of three reasons, and no others."""
    for rule in rules.RULES:
        family = rule.id.split(".")[0]
        if rule.does == rules.REMOVES:
            assert family in ("harm", "artefact", "unobtainable"), f"{rule.id} removes a candidate for some other reason"
        else:
            assert family in ("caution", "note"), f"{rule.id} is in a family that removes"


def test_a_rule_written_after_seeing_a_known_treatment_says_so():
    """A rule written to produce an answer cannot also be evidence that the method found it."""
    confessed = {rule.id for rule in rules.RULES if rule.from_a_known_answer}
    assert confessed == {
        "harm.makes_the_block_worse",
        "harm.lowers_inositol_for_a_gpi_gene",
        "harm.blocks_a_pathway_the_gene_is_not_in",
        "artefact.leaving_group",
        "artefact.product_of_a_degrading_enzyme",
        "artefact.borrowed_record",
        "caution.builds_rather_than_breaks_down",
        "caution.metal_held_in_the_fold",
    }


@pytest.mark.parametrize("gene, track, name, because, expected", [
    # would deepen the very block the patient has
    ("DHDDS", library.DRUG, "ALENDRONIC ACID", "", "harm.makes_the_block_worse"),
    ("CAD", library.DRUG, "LEFLUNOMIDE", "", "harm.makes_the_block_worse"),
    ("SRD5A3", library.DRUG, "DUTASTERIDE", "inhibits SRD5A1, a steroid 5-alpha-reductase", "harm.makes_the_block_worse"),
    ("PIGA", library.DRUG, "LITHIUM CARBONATE", "", "harm.lowers_inositol_for_a_gpi_gene"),
    ("B3GLCT", library.DRUG, "MIGLUSTAT", "", "harm.blocks_a_pathway_the_gene_is_not_in"),
])
def test_a_lead_that_would_make_the_block_worse_is_removed(gene, track, name, because, expected):
    decisions = rules.judge(gene, item(track, name), because=because)
    assert expected in fired(decisions)
    assert expected in {d.rule.id for d in rules.removed_by(decisions)}


def test_the_sentence_a_method_would_show_is_read_as_well_as_the_name():
    """Dutasteride does not contain the word steroid; what it does is in the method's sentence, not in its name."""
    drug = item(library.DRUG, "DUTASTERIDE")
    assert not fired(rules.judge("SRD5A3", drug)), "nothing to go on without the sentence"
    assert "harm.makes_the_block_worse" in fired(rules.judge("SRD5A3", drug, because="inhibits SRD5A1, a steroid 5-alpha-reductase"))


def test_the_leads_that_are_known_to_work_survive_every_rule():
    """Mannose for MPI and galactose for PGM1 are published, and no rule may stand between them and the list."""
    for gene, name in (("MPI", "mannose"), ("PGM1", "galactose"), ("SLC35C1", "L-fucose"), ("CAD", "uridine")):
        found = [i for i in library.items(library.NUTRIENT).values() if i.name.lower() == name.lower()]
        if not found:
            continue
        assert not rules.removed_by(rules.judge(gene, found[0])), f"{name} for {gene} was removed"


def test_what_was_tried_and_did_not_work_is_removed():
    """A record names what somebody gave, which is not always one catalogue entry: it may be the thing under another name, or a whole class."""
    pairs = rules._avoid_pairs()
    assert len(pairs) == 44, len(pairs)
    for gene, key in sorted(pairs):
        track = library.DRUG if key in library.items(library.DRUG) else library.NUTRIENT
        decisions = rules.judge(gene, library.items(track)[key])
        assert "harm.already_tried_or_to_be_avoided" in {d.rule.id for d in rules.removed_by(decisions)}, (gene, key)


def test_a_safeguard_about_a_class_or_another_name_reaches_every_member():
    """Version 6 wrote three of these by hand in the table builder; here the class is spelled out once, where it can be read."""
    pairs = rules._avoid_pairs()
    alendronic = [i for i in library.items(library.DRUG).values() if i.name.lower().startswith("alendron")]
    assert alendronic and ("XYLT2", alendronic[0].key) in pairs, "a record about the bisphosphonates reaches alendronic acid"
    magnesium = [i for i in library.items(library.NUTRIENT).values() if library.base_name(i.name) == "magnesium"]
    assert magnesium and any(("MAGT1", i.key) in pairs for i in magnesium), "a record about magnesium reaches the magnesium salts"


def test_what_was_tried_but_is_not_a_catalogue_entry_is_kept_to_be_shown():
    """A gene therapy, an antibody or a diet cannot be proposed by a method that ranks these two catalogues, so no rule removes it, but a reader should still see it."""
    left = rules.avoid_without_an_item()
    assert len(left) == 11, [row["intervention"] for row in left]
    told = {row["intervention"] for row in left}
    assert "lactose-rich diet" in told and "intravenous mannose" in told


@pytest.mark.parametrize("name, rule_id", [
    ("CYCLOPHOSPHAMIDE", "harm.chemotherapy"),
    ("PACLITAXEL", "harm.chemotherapy"),
])
def test_chemotherapy_is_removed(name, rule_id):
    assert rule_id in {d.rule.id for d in rules.removed_by(rules.judge("PMM2", item(library.DRUG, name)))}


def test_a_serious_medicine_is_lowered_rather_than_removed():
    """Version 6 removed every targeted cancer medicine and every hormone, which took out its only suppressor lead among others."""
    for name in ("MIDOSTAURIN", "LEVOTHYROXINE"):
        found = [i for i in library.items(library.DRUG).values() if i.name.lower() == name.lower()]
        if not found:
            continue
        decisions = rules.judge("PMM2", found[0])
        assert not rules.removed_by(decisions), f"{name} was removed"
        assert rules.lowered_by(decisions), f"{name} was not lowered either"


def test_lowering_a_supply_is_only_lowered_for_a_gene_that_builds():
    drug = item(library.DRUG, "acarbose")
    assert not fired(rules.judge("ALDOB", drug, lowers_a_supply=True, builds_rather_than_breaks_down=False))
    assert "caution.builds_rather_than_breaks_down" in fired(rules.judge("PMM2", drug, lowers_a_supply=True, builds_rather_than_breaks_down=True))


def test_a_metal_held_in_the_fold_is_lowered_and_its_hazard_is_shown():
    zinc = item(library.NUTRIENT, "zinc atom")
    decisions = rules.judge("FKRP", zinc, metal_element="zinc")
    assert "caution.metal_held_in_the_fold" in {d.rule.id for d in rules.lowered_by(decisions)}
    assert "note.nutrient_hazard" in {d.rule.id for d in rules.marked_by(decisions)}
    assert not rules.removed_by(decisions), "a metal that is held in the fold is still shown, one grade down"


def test_the_register_can_be_written_out_as_a_table():
    rows = rules.register_rows()
    assert len(rows) == len(rules.RULES)
    assert set(rows[0]) == {"rule", "does", "track", "name", "because", "written_after_seeing_a_known_treatment"}
    assert all(row["written_after_seeing_a_known_treatment"] in ("yes", "no") for row in rows)


def test_nothing_in_the_package_tells_the_register_that_a_gene_builds_rather_than_breaks_down_so_that_rule_has_never_lowered_a_lead():
    """The rule works when it is told, which the test above shows. Nothing tells it: no call in the package passes `builds_rather_than_breaks_down`, and none passes a bundle of keywords that could hold it.

    So the register lists a rule that has not lowered a lead, and `RULES.md` says so beside it (`DORMANT_RULES` of the generator of that document). When something starts to pass the flag,
    this fails, and the rule is to be taken out of `DORMANT_RULES` and counted like the others. The method that would need it, `rp8/engines/upstream.py`, says in its description that it does not fire.
    """
    passed, bundled = [], []
    for path in sorted((paths.PACKAGE / "rp8").rglob("*.py")):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Call):
                passed += [path.name for keyword in node.keywords if keyword.arg == "builds_rather_than_breaks_down"]
                function = node.func.attr if isinstance(node.func, ast.Attribute) else getattr(node.func, "id", "")
                bundled += [path.name for keyword in node.keywords if keyword.arg is None and function == "judge"]
    assert not passed and not bundled, f"something passes what the rule needs: {sorted(set(passed + bundled))}"


def test_a_drug_that_is_also_a_nutrient_is_moved_to_the_nutrient_track_before_the_register_looks_at_it_so_the_note_that_says_so_has_never_been_applied():
    """The note works when it is asked: given the drug item itself, the register fires it. But the only caller of the register, `nominate._judged`, moves every such item to the nutrient track first, where the note is not written.

    So the register lists a note that has not been applied to a lead, and `RULES.md` says so beside it (`DORMANT_RULES` of the generator of that document).
    When something starts to judge a drug item that is also a nutrient on the drug track, this fails, and the rule is to be taken out of `DORMANT_RULES` and counted like the others.
    """
    cross = library.same_item_across_tracks()
    drugs = library.items(library.DRUG)
    assert cross and all(key in drugs for key in cross)
    assert all(library.one_track(library.DRUG, key)[0] == library.NUTRIENT for key in cross)
    asked = rules.judge("NO_SUCH_GENE", drugs[next(iter(cross))])
    assert "note.also_a_nutrient" in fired(asked), "the note works when the drug item itself is judged"
    callers = [path.name for path in sorted((paths.PACKAGE / "rp8").rglob("*.py")) if path.name != "rules.py" and re.search(r"\brules\.judge\(", path.read_text(encoding="utf-8"))]
    assert callers == ["nominate.py"], f"something else judges an item, and has to move it to one track first: {callers}"
    for gene in ("MPI", "PMM2"):
        found = nominate.nominate(gene)
        assert found, f"{gene} has no leads, so this checks nothing"
        assert all("note.also_a_nutrient" not in nomination.rules_fired for nomination in found)
