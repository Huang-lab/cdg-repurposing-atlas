"""The protocol says what the code does.

The protocol is written before the score and frozen with the code, so a constant that is changed in one and not in the other would be a registered rule that is not the rule that was run.
These tests read the protocol as text and hold every constant of the standard in it to the value the code has, and hold its form to the project's rules for a long document.
"""
from __future__ import annotations

import re
from collections import Counter

import pytest

from rp8 import inputs, library, paths
from rp8.benchmark import block_e, freeze, score, truth
from rp8.benchmark import estimators as est

PROTOCOL = (paths.PACKAGE / "PROTOCOL.md").read_text(encoding="utf-8")
WORDS = {3: "three", 5: "five", 7: "seven", 10: "ten"}


def sentences_of(text: str) -> list[tuple[int, str]]:
    """The lines that are prose: not headings, not table rows, not blank, and without the marker of a numbered list."""
    return [(number, re.sub(r"^\s*\d+\. ", "", line)) for number, line in enumerate(text.splitlines(), 1) if line.strip() and not line.startswith(("#", "|", "```"))]


def test_the_protocol_states_the_draws_the_seed_and_where_a_figure_is_too_few_to_tell():
    assert f"{est.DRAWS:,} draws, seed {est.SEED}" in PROTOCOL
    assert f"fewer than {est.ENOUGH_LEADS} leads, or from fewer than {est.ENOUGH_GROUPS} disease groups" in PROTOCOL


def test_the_protocol_states_how_many_leads_are_looked_at_and_how_many_slots_are_swapped():
    top, swapped = WORDS[est.TOP], WORDS[est.SLOT_SWAP_K]
    assert f"first {top} leads" in PROTOCOL and f"first {top} is compared" in PROTOCOL
    assert f"first {WORDS[est.TOP - est.SLOT_SWAP_K]} plus the method's first {swapped} leads" in PROTOCOL


def test_the_protocol_states_the_rule_of_three_and_the_power_of_the_smallest_gap():
    assert f"{est.NO_HIT_UPPER_BOUND:g} divided by the number of leads" in PROTOCOL and "rule of three" in PROTOCOL
    assert round(est.Z_ALPHA, 2) == 1.96 and round(est.Z_POWER, 2) == 0.84, "two-sided 5% and 80% power"
    assert "80% power at the 5% level" in PROTOCOL


def test_the_protocol_names_every_tier_and_every_label_in_the_words_the_code_uses():
    for tier in est.TIERS:
        assert f"**{tier}**" in PROTOCOL, tier
    for label in est.LABELS:
        assert f"**{label}**" in PROTOCOL, label


def test_the_protocol_states_the_floor_of_the_unopened_list_as_the_scorer_has_it():
    floor = score.FIRST_LOOK_FLOOR
    assert (floor["genes"], floor["groups"]) == (30, 20), "the floor the owner set on 8 December 2026"
    assert f"{floor['genes']} genes in at least {floor['groups']} disease groups" in PROTOCOL


def test_the_protocol_says_that_the_floor_was_set_after_the_size_of_the_list_was_known_and_what_the_plan_had_proposed():
    """The plan proposed 60 genes in 40 groups before anything was counted, and the rehearsal showed that neither track would reach it, so the floor was set again. That is said, and so is when."""
    assert "The plan of this release proposed 60 genes in 40 disease groups, before anything was counted." in PROTOCOL
    assert "The rehearsal then showed 34 genes in 25 disease groups on the drug track and 15 genes in 11 on the nutrient track, so that neither track would have reached it." in PROTOCOL
    assert "The owner then set the floor at 30 genes in 20 disease groups, on 8 December 2026." in PROTOCOL
    floor = score.FIRST_LOOK_FLOOR
    rehearsed = {"drug": (34, 25), "nutrient": (15, 11)}
    clears = {track: genes >= floor["genes"] and groups >= floor["groups"] for track, (genes, groups) in rehearsed.items()}
    assert clears == {"drug": True, "nutrient": False}, "the sentence below says which track clears the floor on the sizes of the rehearsal"
    assert "The rehearsal was run again after the matching of drug items to nutrient items was corrected (section 0), and the sizes are the same." in PROTOCOL
    assert "On the sizes of the rehearsal the drug track clears the floor and the nutrient track does not, so that if the list comes out the same size nothing on the nutrient track is called blind, and its counts are shown." in PROTOCOL
    assert "That is a choice made after the size was known and before any method was scored, and it is said here." in PROTOCOL
    assert "The floor was proposed in the plan of this release before anything was counted" not in PROTOCOL


def test_the_protocol_names_the_file_of_the_order_and_the_module_of_the_freeze():
    assert paths.KINDS_ORDER.relative_to(paths.PACKAGE).as_posix() in PROTOCOL
    assert freeze.__name__.replace("rp8.", "rp8/").replace(".", "/") + ".py" in PROTOCOL


def test_the_protocol_says_that_the_standard_was_written_after_version_7s_result_and_before_anything_here_was_scored():
    assert "written after version 7's result was known" in PROTOCOL
    assert "registered, in this document, before anything in version 8 was scored" in PROTOCOL


HEADINGS = {int(number): title for number, title in re.findall(r"^## (\d+)\. (.+)$", PROTOCOL, flags=re.MULTILINE)}
# What each reference to a section of the protocol is about, by a phrase of its sentence, and a word of the title of the section that says it.
WHAT_THE_REFERENCE_IS_ABOUT = {
    "read by the scorer and by the table builder alike": "ordered",
    "The label comes from the range of the lift": "range",
    "after the matching of drug items to nutrient items was corrected": "different",
}


def test_every_reference_to_a_section_of_the_protocol_goes_to_the_section_that_says_what_it_points_to():
    """The protocol cannot be corrected once it is frozen, so a reader who is sent to a section must find in it what they were sent for."""
    mentioned = [(int(number), line) for _, line in sentences_of(PROTOCOL) for number in re.findall(r"\(section (\d+)\)", line)]
    assert len(mentioned) == len(WHAT_THE_REFERENCE_IS_ABOUT), "a new reference to a section has to be added to this test, with what it is about"
    for number, line in mentioned:
        about = [word for phrase, word in WHAT_THE_REFERENCE_IS_ABOUT.items() if phrase in line]
        assert len(about) == 1, line[:80]
        assert number in HEADINGS and about[0] in HEADINGS[number].lower(), (number, HEADINGS.get(number), line[:80])


def test_the_protocol_says_that_the_scorer_waits_for_the_freeze_record_and_does_not_say_that_the_record_was_written_before_it_is():
    """The document is frozen with the methods, and what it says of the record cannot be a thing that has not happened when it is committed: it says what refuses, which is true then and after."""
    assert "the scorer refuses to take one until the freeze record, which holds the hash of this document, has been written" in PROTOCOL
    assert "the freeze record was written" not in PROTOCOL


def test_the_protocol_says_that_one_printout_of_the_rehearsal_went_further_than_counts_and_what_it_showed():
    """A pre-registration that said "only counts" of a rehearsal that once printed more would be a claim that is not true, so what was printed is said, and so is what was not."""
    assert "One printout of the last rehearsal went further, and that is said here" in PROTOCOL
    assert "which names the drug by its number in DrugCentral and the disease by its number in MeDIC" in PROTOCOL
    assert "No such number was looked up, no name of a gene, a drug or a disease was shown, and nothing in a rule or a method was chosen because of it." in PROTOCOL
    assert "No pair of a gene and a drug was printed, opened or read, by a person or by an agent." in PROTOCOL


def test_the_protocol_names_the_row_that_is_left_out_of_a_list_and_says_why_and_that_the_file_is_as_version_7_had_it():
    left_out = [identifier for rows in score.NOT_A_ROW.values() for identifier in rows]
    assert left_out, "a row is left out"
    for identifier in left_out:
        assert f"`{identifier}`" in PROTOCOL
    assert '`T5D_0007` (leucine for Diamond-Blackfan anaemia), has the word "and" in its gene cell, which is not a gene' in PROTOCOL
    assert "It is left out when the list is read, by its identifier, and the file is as version 7 had it." in PROTOCOL
    assert "Block D then has 24 genes and not 25, and no method is counted as missing a gene that was never one." in PROTOCOL
    assert "Version 7's published figures carry the row, and its known defects now say so." in PROTOCOL


def test_the_protocol_says_how_the_matching_of_drugs_to_nutrients_was_corrected_and_each_number_in_it_is_what_the_package_gives(version_7_matching, with_version_7_matching):
    was, now = version_7_matching(), library.same_item_across_tracks()
    changed = {key for key in set(was) | set(now) if was.get(key) != now.get(key)}
    unmatched = {key for key in changed if key not in now}
    assert (len(changed), len(unmatched), len(now) - (len(changed) - len(unmatched)), set(now) <= set(was)) == (18, 9, 131, True), "eighteen differ, nine of them are matched to nothing, 131 are as they were, none is new"
    lists = {name: score.LISTS[name] for name in ("development", "block_b", "block_c", "block_d")}

    def answers(track):
        return {(a.gene, a.item, a.block) for a in truth.build(lists, not_rows=score.NOT_A_ROW).treatments(track)}

    with with_version_7_matching():
        nutrients_before, drugs_before = answers(library.NUTRIENT), answers(library.DRUG)
    nutrients_after, drugs_after = answers(library.NUTRIENT), answers(library.DRUG)
    assert (len(nutrients_before), len(nutrients_after)) == (351, 332), "nineteen of the 351 nutrient answers are drug answers now"
    assert len(nutrients_before - nutrients_after) == len(drugs_after - drugs_before) == 19 and not nutrients_after - nutrients_before and not drugs_before - drugs_after
    named = Counter(library.items(library.DRUG)[item].name for _gene, item, _block in drugs_after - drugs_before)
    assert named == {"SODIUM BENZOATE": 18, "SODIUM CHLORIDE": 1}, "the nineteen answers are eighteen for sodium benzoate and one for sodium chloride"
    drugs, nutrients = library.items(library.DRUG), library.items(library.NUTRIENT)
    where = {drugs[key].name: nutrients[value].name for key, value in now.items()}
    assert [where[name] for name in ("sodium ascorbate", "sodium-ascorbate")] == ["sodium ascorbate"] * 2 and all(was[key] == now[key] for key in now if drugs[key].name in ("sodium ascorbate", "sodium-ascorbate"))
    assert [name for name in ("calcium atom", "calcium gluconate", "ascorbate", "sapropterin dihydrochloride", "testosterone", "dehydroepiandrosterone") if where[name] != name] == [], "six items are matched to themselves"
    assert sorted(drugs[key].name for key in changed if key in now and drugs[key].name not in where.values()) == ["CALCIUM ACETATE", "CALCIUM CARBONATE", "CALCIUM CHLORIDE"], "three salts of calcium are matched to the element"
    for sentence in (
        "A second defect of an answer key that version 7 carried is also corrected, and it is a deviation from version 7 that is said here.",
        "A drug that can also be eaten belongs to the nutrient track, and version 7 matched a drug to a nutrient by the name that is left once its salt words are taken off.",
        "Several nutrient items can share one such name, and version 7 took the last of them in the order of the keys, which is an accident of how the keys are written.",
        "It made ten sodium salts into the one nutrient `sodium succinate hexahydrate`, which is right for sodium succinate and wrong for the other nine, sodium benzoate among them.",
        "It made five items of calcium into `calcium citrate`, ascorbate into `sodium ascorbate`, sapropterin dihydrochloride into `sapropterin`, and testosterone and dehydroepiandrosterone into their sulfates.",
        "Version 8 matches a drug to the nutrient that is the same compound, which is the item spelled like it apart from the water it holds.",
        "When there is none it matches the nutrient that is its parent compound, which is the name itself: the free form, the element or the ion, and when there is neither it matches nothing.",
        "Eighteen drug items are matched differently: nine sodium salts that are matched to nothing and stay drugs, three salts of calcium that are matched to the element,"
        " and six items that are matched to themselves and not to another compound that shares their base name,"
        " which are the element calcium, calcium gluconate, ascorbate, sapropterin dihydrochloride, testosterone and dehydroepiandrosterone.",
        "The tenth sodium salt is sodium succinate, which is the compound that `sodium succinate hexahydrate` names, and it keeps its match.",
        "The two spellings of sodium ascorbate were matched to the nutrient `sodium ascorbate` by version 7 and are matched to it now.",
        "The other 131 matches are as version 7 had them, and no drug is matched that was not.",
        "Nineteen of the 351 nutrient answers of the four older lists were answers for a sodium salt, eighteen for sodium benzoate and one for sodium chloride, and they are drug answers now.",
        "Version 7's published figures carry the old matching, and its known defects now say so.",
    ):
        assert sentence in PROTOCOL, sentence


def test_the_protocol_has_the_sections_every_reader_looks_for():
    headings = [line for line in PROTOCOL.splitlines() if line.startswith("## ")]
    for needed in ("What is different from version 7", "What is being tested", "What is measured", "What it is compared with", "What is frozen, and when", "Amendments", "What this cannot tell anyone"):
        assert any(needed in heading for heading in headings), needed


def test_every_line_of_the_protocol_is_one_sentence_or_less():
    """Each full sentence on its own line, so that a change to one sentence shows as a change to one line."""
    crowded = [(number, line[:80]) for number, line in sentences_of(PROTOCOL) if re.search(r"[.!?][\")*]* +[A-Z]", line)]
    assert not crowded, crowded


def test_the_protocol_uses_the_plain_dash_and_not_the_long_one():
    assert "\u2014" not in PROTOCOL


@pytest.mark.parametrize("phrase", ["not blind", "possible leakage", "upper limit", "cannot be tested"])
def test_the_protocol_keeps_the_phrases_that_the_pages_and_the_cards_repeat(phrase):
    assert phrase in PROTOCOL


def listed(items, joiner: str) -> str:
    """A list as the protocol writes it: a, b and c."""
    items = list(items)
    return f"{', '.join(items[:-1])} {joiner} {items[-1]}"


def test_the_protocol_states_what_a_treatment_is_as_the_builder_has_it():
    assert f"an approval of {listed((f'the {name}' for name in block_e.APPROVED_BY), 'or')}" in PROTOCOL
    assert f"`{block_e.INDICATION}`" in PROTOCOL and f"`{block_e.TREATS.removeprefix('biolink:')}`" in PROTOCOL
    assert f"reliability of the pair {block_e.RELIABLE} and no flag" in PROTOCOL
    assert f"coded in {' or '.join(prefix.removesuffix(':') for prefix in block_e.DISEASE_PREFIXES)}, with the reliability" in PROTOCOL


def test_the_protocol_names_every_class_that_treats_a_symptom_and_no_other():
    assert f"an ATC class among {listed(block_e.SYMPTOMATIC_ATC, 'and')}" in PROTOCOL
    for code in re.findall(r"\b[A-Z]\d{2}\b", PROTOCOL.split("an ATC class among", 1)[1].split("\n", 1)[0]):
        assert code in block_e.SYMPTOMATIC_ATC, code


def test_the_protocol_states_the_associations_that_make_a_gene_causal_and_the_most_genes_a_disease_may_have():
    plain, loss, gain = block_e.CAUSAL_ASSOCIATIONS
    stem = plain.removesuffix(" in")
    assert loss == f"{stem} (loss of function) in" and gain == f"{stem} (gain of function) in"
    assert f'"{plain}"' in PROTOCOL and '"(loss of function)"' in PROTOCOL and '"(gain of function)"' in PROTOCOL
    assert f"more than {WORDS[block_e.MOST_GENES_IN_A_DISEASE]} causal genes" in PROTOCOL


def test_the_protocol_names_the_group_the_label_the_report_and_the_module_of_the_unopened_list():
    assert f"`{block_e.GROUP_PREFIX}`" in PROTOCOL and f"`{block_e.LABEL}`" in PROTOCOL and f"`{block_e.REPORT_NAME}`" in PROTOCOL
    assert block_e.__name__.replace("rp8.", "rp8/").replace(".", "/") + ".py" in PROTOCOL
    assert paths.BLOCK_E_SOURCES.relative_to(paths.PACKAGE).as_posix() + "/" in PROTOCOL


def test_the_protocol_names_the_release_of_every_source_the_unopened_list_is_made_from_in_the_sentence_that_names_the_source():
    prefix = paths.BLOCK_E_SOURCES.relative_to(paths.INPUTS).as_posix() + "/"
    pinned: dict[str, set[str]] = {}
    for entry in inputs.manifest()["files"]:
        if entry["path"].startswith(prefix):
            name = entry["upstream"]["source"].replace(",", " ").split()[0]
            pinned.setdefault(name, set()).update(re.findall(r"\d{4}-\d{2}-\d{2}|\d+\.\d+\.\d+|database version \d+", entry["upstream"]["release"]))
    assert set(pinned) == {"DrugCentral", "MeDIC", "Orphadata", "MONDO", "HGNC"}
    for name, pins in pinned.items():
        assert pins, name
        assert any(name in line and all(pin in line for pin in pins) for line in PROTOCOL.splitlines()), (name, sorted(pins))
