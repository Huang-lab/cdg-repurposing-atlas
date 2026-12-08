"""Genetic rescue: a drug is a lead for a gene when it acts on a gene that rescued the broken gene in a model organism, in the direction the experiment used.

The reasoning is checked on a world small enough to work out on paper, with the findings and the drug records replaced by a few made-up ones, so that every case is a sentence in this file: a loss
that rescued and the drug that lowers, a gain that rescued and the drug that raises, a suppression that does not say, a finding about a family, a general helper that rescues too much to say anything,
a drug that would make the loss worse. The real table and the real drug records are then held to the same rules by a second reading of the rules that shares no code with the method.
"""
from __future__ import annotations

import csv
import gzip

import pytest

from rp8 import library, paths, pharmacology as pharm, resources
from rp8 import rescue as reader
from rp8.engines import ADDED_IN_VERSION_8
from rp8.engines import rescue as engine


def finding(rescued: str, suppressor: str, kind: str = "synthetic rescue", organism: str = "Saccharomyces cerevisiae", publications: int = 1, fan_out: int = 1,
            pmids: tuple[str, ...] = ("100",), rescued_in: str = "RESC", suppressor_in: str = "SUPP", rows: int = 1) -> reader.Finding:
    return reader.Finding(rescued, suppressor, kind, organism, rescued_in, suppressor_in, publications, pmids, rows, fan_out)


@pytest.fixture
def world(made_up, monkeypatch):
    """GENE has a loss of function. SUPP has an inhibitor (A) and an activator (B) recorded against it. `world.add(finding)` records a finding."""
    table: dict[str, list[reader.Finding]] = {}
    monkeypatch.setattr(reader, "findings", lambda: {gene: tuple(rows) for gene, rows in sorted(table.items())})

    def clear() -> None:
        reader.rescued_by_each.cache_clear()
        engine.reachable_genes.cache_clear()

    clear()
    made_up.table = table
    made_up.add = lambda one: table.setdefault(one.rescued, []).append(one)
    made_up.letters = dict(zip("ABCD", made_up.items[:4]))
    made_up.drug("SUPP", made_up.letters["A"], "INHIBITOR")
    made_up.drug("SUPP", made_up.letters["B"], "ACTIVATOR")
    made_up.directions.update({"GENE": "LoF"})
    yield made_up
    clear()


def graded(gene: str = "GENE") -> dict[str, str]:
    """The grade of every lead for a gene, by item."""
    return {c.item: c.grade for c in engine.for_gene(gene)}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The reader
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("kind, done", [("synthetic rescue", reader.LOSS), ("dosage rescue", reader.GAIN), ("phenotypic suppression", reader.NOT_SAID), ("genetic suppression", reader.NOT_SAID)])
def test_what_was_done_to_the_suppressing_gene_is_read_from_the_kind_of_finding(kind, done):
    assert finding("G", "S", kind=kind).done == done


def test_the_findings_are_every_row_of_the_table_by_the_gene_that_was_rescued_in_the_order_of_the_table():
    with gzip.open(paths.NETWORKS / "genetic_rescue.csv.gz", "rt", encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    found = reader.findings()
    assert sum(len(v) for v in found.values()) == len(rows) and list(found) == sorted(found)
    assert [(f.suppressor, f.kind, f.organism) for g in found for f in found[g]] == [(r["suppressor_gene"], r["kind"], r["organism"]) for r in sorted(rows, key=lambda r: r["rescued_gene"])]
    sample = rows[1234]
    one = next(f for f in found[sample["rescued_gene"]] if (f.suppressor, f.kind, f.organism) == (sample["suppressor_gene"], sample["kind"], sample["organism"]))
    assert (one.publications, one.rows, one.fan_out, one.rescued_in_organism, one.suppressor_in_organism) == (
        int(sample["publications"]), int(sample["rows"]), int(sample["fan_out"]), sample["rescued_in_organism"], sample["suppressor_in_organism"])
    assert one.pmids == tuple(p for p in sample["pmids"].split(";") if p)


def test_a_suppressor_is_counted_once_for_each_gene_it_rescues_and_only_in_the_findings_the_method_accepts(world):
    for rescued in ("ONE", "TWO"):
        world.add(finding(rescued, "HELPER"))
        world.add(finding(rescued, "HELPER", kind="dosage rescue"))                  # the same gene again, by another kind of finding
    world.add(finding("THREE", "HELPER", fan_out=5))                                   # a finding about a family
    world.add(finding("ONE", "OTHER"))
    assert reader.rescued_by_each(4) == {"HELPER": 2, "OTHER": 1}
    assert reader.rescued_by_each(5) == {"HELPER": 3, "OTHER": 1}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Direction is judged where the experiment says what it did
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_loss_that_rescued_is_matched_with_the_drug_that_lowers_the_protein_and_not_with_the_one_that_raises_it(world):
    world.add(finding("GENE", "SUPP", kind="synthetic rescue"))
    assert graded() == {world.letters["A"]: "G1"}


def test_a_gain_that_rescued_is_matched_with_the_drug_that_raises_the_protein_and_not_with_the_one_that_lowers_it(world):
    world.add(finding("GENE", "SUPP", kind="dosage rescue"))
    assert graded() == {world.letters["B"]: "G1"}


@pytest.mark.parametrize("kind", ["phenotypic suppression", "genetic suppression"])
def test_a_suppression_that_does_not_say_gets_the_drug_either_way_as_the_last_grade(world, kind):
    world.add(finding("GENE", "SUPP", kind=kind))
    assert graded() == {world.letters["A"]: "G3", world.letters["B"]: "G3"}


@pytest.mark.parametrize("said, other_kind", [
    ("synthetic rescue", "phenotypic suppression"),
    ("dosage rescue", "genetic suppression"),
])
def test_a_suppression_that_does_not_say_is_not_used_where_another_finding_of_the_same_two_genes_says_what_was_done(world, said, other_kind):
    """The activator would work against a loss that rescued, and the inhibitor against a gain that rescued: the finding that does not say would offer exactly the drug that the one that does
    say argues against, as the last grade and beside the drug that fits."""
    fits = world.letters["A"] if said == "synthetic rescue" else world.letters["B"]
    world.add(finding("GENE", "SUPP", kind=said))
    world.add(finding("GENE", "SUPP", kind=other_kind, organism="Drosophila melanogaster"))
    assert graded() == {fits: "G1"}


def test_a_finding_about_a_family_does_not_say_for_the_pair_and_the_suppression_that_does_not_say_is_used(world):
    a, b = world.letters["A"], world.letters["B"]
    world.add(finding("GENE", "SUPP", kind="synthetic rescue", fan_out=5))              # a family: not used, so it says nothing about this pair
    world.add(finding("GENE", "SUPP", kind="phenotypic suppression"))
    assert graded() == {a: "G3", b: "G3"}


def test_the_finding_that_says_must_be_of_the_same_two_genes_to_take_the_place_of_the_one_that_does_not(world):
    a, b = world.letters["A"], world.letters["B"]
    world.add(finding("GENE", "SUPP", kind="phenotypic suppression"))
    world.add(finding("ELSE", "SUPP", kind="synthetic rescue"))                          # SUPP rescued another gene by a loss
    world.drug("OTHER", a, "INHIBITOR")
    world.add(finding("GENE", "OTHER", kind="synthetic rescue"))                         # and another suppressor rescued this one by a loss
    assert graded() == {a: "G1", b: "G3"}, "neither takes the place of the suppression of GENE by SUPP: the first is about another gene and the second about another suppressor"


def test_a_pair_that_was_a_loss_in_one_study_and_a_gain_in_another_offers_the_drug_either_way_at_the_grade_of_each_finding(world):
    a, b = world.letters["A"], world.letters["B"]
    world.add(finding("GENE", "SUPP", kind="synthetic rescue", fan_out=1))
    world.add(finding("GENE", "SUPP", kind="dosage rescue", fan_out=3))
    world.add(finding("GENE", "SUPP", kind="phenotypic suppression"))
    assert graded() == {a: "G1", b: "G2"}, "the loss gives the inhibitor, the gain the activator, and the finding that does not say adds nothing"


def test_a_drug_with_an_action_that_has_no_direction_is_not_a_lead_for_any_kind(world):
    world.drug("SUPP", world.letters["C"], "MODULATOR")
    for kind in ("synthetic rescue", "dosage rescue", "phenotypic suppression"):
        world.table.clear()
        world.add(finding("GENE", "SUPP", kind=kind))
        assert world.letters["C"] not in graded()


@pytest.mark.parametrize("direction", ["GoF", "mixed", "unresolved", None])
def test_only_a_loss_of_function_is_asked_and_a_gene_that_is_a_gain_or_not_recorded_gets_nothing(world, direction):
    world.add(finding("GENE", "SUPP"))
    world.add(finding("GENE", "SUPP", kind="phenotypic suppression"))
    if direction is None:
        world.directions.pop("GENE")
    else:
        world.directions["GENE"] = direction
    assert graded() == {}
    assert engine.for_gene("NOT-A-GENE") == []


def test_a_drug_that_works_the_wrong_way_on_the_genes_own_protein_is_not_offered_through_the_gene_that_rescued_it(world):
    a, b, c = world.letters["A"], world.letters["B"], world.letters["C"]
    world.drug("GENE", a, "INHIBITOR")           # lowers a protein that is already lost: it would make the disease worse
    world.drug("GENE", b, "ACTIVATOR")           # raises it: nothing wrong with that
    world.drug("SUPP", c, "INHIBITOR")
    world.drug("OTHER", a, "INHIBITOR")
    world.drug("OTHER", b, "ACTIVATOR")
    world.add(finding("GENE", "SUPP", kind="synthetic rescue"))
    world.add(finding("GENE", "OTHER", kind="phenotypic suppression"))
    assert graded() == {c: "G1", b: "G3"}, "the inhibitor that is wrong for the gene is offered through neither, and the activator is offered where the direction is not judged"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A finding about a family, and a gene that rescues too much
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("fan_out, grade", [(1, "G1"), (2, "G1"), (3, "G2"), (4, "G2"), (5, None), (60, None)])
def test_how_many_human_pairs_a_finding_made_sets_the_grade_and_a_finding_about_a_family_is_not_used(world, fan_out, grade):
    world.add(finding("GENE", "SUPP", fan_out=fan_out))
    assert graded() == ({world.letters["A"]: grade} if grade else {})


def test_a_suppression_that_does_not_say_is_the_last_grade_whatever_the_size_of_the_family(world):
    world.add(finding("GENE", "SUPP", kind="phenotypic suppression", fan_out=1))
    assert set(graded().values()) == {"G3"}


@pytest.mark.parametrize("rescued_in_all, used", [(engine.MOST_RESCUED, True), (engine.MOST_RESCUED + 1, False)])
def test_a_gene_that_rescues_more_than_thirty_genes_is_a_general_helper_and_says_nothing_about_one(world, rescued_in_all, used):
    world.add(finding("GENE", "SUPP"))
    for n in range(rescued_in_all - 1):
        world.add(finding(f"OTHER{n}", "SUPP"))
    assert (world.letters["A"] in graded()) is used
    assert engine.MOST_RESCUED == 30


def test_the_findings_about_families_are_not_counted_when_deciding_whether_a_gene_rescues_too_much(world):
    world.add(finding("GENE", "SUPP"))
    for n in range(engine.MOST_RESCUED - 1):
        world.add(finding(f"OTHER{n}", "SUPP"))
    for n in range(20):
        world.add(finding(f"FAMILY{n}", "SUPP", fan_out=10))
    assert graded() == {world.letters["A"]: "G1"}


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# One lead for a drug, and which one
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_drug_found_in_two_ways_is_one_lead_at_the_better_grade(world):
    a = world.letters["A"]
    world.drug("OTHER", a, "INHIBITOR")
    world.add(finding("GENE", "OTHER", kind="phenotypic suppression"))                   # the drug acts on another gene that suppressed it, where the direction is not said: G3
    world.add(finding("GENE", "SUPP", kind="synthetic rescue", fan_out=3))               # and on this one that was lost: G2 in one species
    assert {c.item: (c.grade, c.via) for c in engine.for_gene("GENE") if c.item == a} == {a: ("G2", "SUPP")}
    world.add(finding("GENE", "SUPP", kind="synthetic rescue", organism="Drosophila melanogaster", fan_out=1))    # and G1 in another
    assert {c.item: (c.grade, c.via) for c in engine.for_gene("GENE") if c.item == a} == {a: ("G1", "SUPP")}
    assert len([c for c in engine.for_gene("GENE") if c.item == a]) == 1


def drugs_of_their_own(world, *suppressors: str) -> dict[str, str]:
    """Each suppressor gets a drug of its own, recorded against it alone, so that the strengths of the leads can be compared with nothing else changing."""
    out = {}
    for n, suppressor in enumerate(suppressors):
        out[suppressor] = world.items[10 + n]
        world.drug(suppressor, out[suppressor], "INHIBITOR")
    return out


def test_more_publications_make_a_lead_stronger_up_to_three_and_not_beyond(world):
    drug = drugs_of_their_own(world, "T1", "T2", "T3", "T4")
    for suppressor, publications in (("T1", 1), ("T2", 2), ("T3", 3), ("T4", 9)):
        world.add(finding("GENE", suppressor, publications=publications))
    strength = {c.via: c.strength for c in engine.for_gene("GENE") if c.via in drug}
    assert strength["T1"] < strength["T2"] < strength["T3"] == strength["T4"]
    assert strength["T2"] / strength["T1"] == pytest.approx(2.0, abs=1e-4) and strength["T3"] / strength["T1"] == pytest.approx(3.0, abs=1e-4), "in proportion to the publications"


def test_a_finding_that_made_two_pairs_is_half_as_strong_as_one_that_made_one(world):
    drug = drugs_of_their_own(world, "ALONE", "PAIR")
    world.add(finding("GENE", "ALONE", publications=3, fan_out=1))
    world.add(finding("GENE", "PAIR", publications=3, fan_out=2))
    strength = {c.via: c.strength for c in engine.for_gene("GENE") if c.via in drug}
    assert {c.grade for c in engine.for_gene("GENE") if c.via in drug} == {"G1"}, "both are in the first grade, so only the strength tells them apart"
    assert strength["PAIR"] / strength["ALONE"] == pytest.approx(0.5, abs=1e-4)


@pytest.mark.parametrize("reverse", [False, True])
def test_a_drug_found_through_several_genes_is_shown_through_the_one_with_the_strongest_finding(world, reverse):
    a = world.letters["A"]
    steps = [("S1", 1), ("S2", 3), ("S3", 2)]
    for suppressor, publications in (reversed(steps) if reverse else steps):
        world.drug(suppressor, a, "INHIBITOR")
        world.add(finding("GENE", suppressor, publications=publications))
    leads = [c for c in engine.for_gene("GENE") if c.item == a]
    assert len(leads) == 1 and leads[0].via == "S2", "whatever order the findings come in"


def test_leads_of_equal_strength_come_in_the_order_of_their_items_whatever_order_they_were_found_in(world):
    low, high = sorted(world.items[10:12])
    world.drug("S1", high, "INHIBITOR")
    world.drug("S2", low, "INHIBITOR")
    world.add(finding("GENE", "S1"))
    world.add(finding("GENE", "S2"))
    assert [c.item for c in engine.for_gene("GENE")] == [low, high], "found the other way round, and shown in the order of the item"


def test_a_drug_recorded_against_fewer_proteins_comes_first_within_a_grade(world, monkeypatch):
    a, c = world.letters["A"], world.letters["C"]
    world.drug("SUPP", c, "INHIBITOR")
    world.how_many_targets.update({a: 1, c: 20})
    world.add(finding("GENE", "SUPP"))
    by_item = {x.item: x.strength for x in engine.for_gene("GENE")}
    assert by_item[a] > by_item[c]


def test_the_strongest_thirty_of_each_grade_are_kept_and_the_grades_are_cut_apart(world):
    first, third = world.items[10:50], world.items[50:80]               # forty drugs for a loss that rescued, thirty for a suppression that does not say
    for rank, item in enumerate(first):
        world.drug("LOSES", item, "INHIBITOR", specificity=round(1.0 - 0.01 * rank, 2))
    for rank, item in enumerate(third):
        world.drug("UNSAID", item, "INHIBITOR", specificity=round(1.0 - 0.01 * rank, 2))
    world.add(finding("GENE", "LOSES", kind="synthetic rescue"))
    world.add(finding("GENE", "UNSAID", kind="phenotypic suppression"))
    leads = engine.for_gene("GENE")
    of_first, of_third = [c for c in leads if c.grade == "G1"], [c for c in leads if c.grade == "G3"]
    assert engine.MOST_PER_GRADE == 30
    assert [c.item for c in of_first] == first[:30], "the strongest thirty of the forty, strongest first"
    assert [c.item for c in of_third] == third, "all thirty: the cut is for each grade and not for the gene"
    assert len(leads) == 60


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What a lead says
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_a_lead_says_the_drug_the_gene_it_acts_on_the_species_the_counterparts_and_the_publications(world):
    world.add(finding("GENE", "SUPP", kind="synthetic rescue", publications=2, pmids=("111", "222"), rescued_in="RESC1/RESC2", suppressor_in="SUPPA"))
    lead = engine.for_gene("GENE")[0]
    name = pharm.name(world.letters["A"])
    assert lead.because == (f"{name} is recorded as lowering or blocking SUPP (inhibitor of SUPP), and in Saccharomyces cerevisiae losing SUPPA (the counterpart of SUPP) rescued the defect of "
                            f"RESC1/RESC2 (the counterpart of GENE); reported in 2 publications (PubMed 111, 222)")
    assert (lead.gene, lead.track, lead.item, lead.method, lead.grade, lead.via) == ("GENE", library.DRUG, world.letters["A"], "rescue", "G1", "SUPP")


def test_a_gain_says_extra_and_a_suppression_says_it_does_not_know_and_that_the_direction_is_not_judged(world):
    world.add(finding("GENE", "SUPP", kind="dosage rescue", fan_out=1))
    gain = engine.for_gene("GENE")[0].because
    assert " extra SUPP (the counterpart of SUPP) rescued the defect of RESC" in gain and "direction is not judged" not in gain
    world.table.clear()
    world.add(finding("GENE", "SUPP", kind="phenotypic suppression"))
    unsaid = {c.item: c.because for c in engine.for_gene("GENE")}
    assert all("a change in SUPP" in text and "does not say whether it was a loss or a gain" in text and text.endswith("the direction is not judged, so this may help or harm") for text in unsaid.values())


def test_a_family_says_so_and_a_single_gene_does_not_and_a_single_publication_is_not_plural(world):
    world.add(finding("GENE", "SUPP", fan_out=3, publications=1, pmids=("5",)))
    text = engine.for_gene("GENE")[0].because
    assert "reported in 1 publication (PubMed 5)" in text and text.endswith("the same finding gives 3 pairs of human genes, so it does not say which pair did it")
    world.table.clear()
    world.add(finding("GENE", "SUPP", fan_out=1, pmids=()))
    text = engine.for_gene("GENE")[0].because
    assert "family" not in text and "pairs of human genes" not in text and text.endswith("reported in 1 publication"), "a publication with no PubMed number is counted and not numbered"


def test_a_finding_in_human_cells_names_no_counterpart(world):
    world.add(finding("GENE", "SUPP", organism="Homo sapiens", rescued_in="GENE", suppressor_in="SUPP"))
    text = engine.for_gene("GENE")[0].because
    assert "in human cells losing SUPP rescued the defect of GENE;" in text and "counterpart" not in text


def test_the_register_reads_what_the_drug_is_recorded_to_do_and_not_the_species_or_the_publications(world):
    world.add(finding("GENE", "SUPP", organism="Saccharomyces cerevisiae", rescued_in="SPECIESGENE", pmids=("987",)))
    lead = engine.for_gene("GENE")[0]
    assert lead.claim == f"{pharm.name(world.letters['A'])} is recorded as lowering or blocking SUPP (inhibitor of SUPP)"
    assert lead.read_by_the_register == lead.claim and lead.claim in lead.because
    assert not any(word in lead.claim for word in ("Saccharomyces", "SPECIESGENE", "987", "publication"))


def test_the_same_leads_come_in_the_same_order_whatever_order_the_findings_come_in(world):
    for item in world.items[10:20]:
        world.drug("SUPP", item, "INHIBITOR", specificity=0.5)
    findings = [finding("GENE", "SUPP", kind=kind, organism=organism, publications=n) for n, (kind, organism) in enumerate(
        [("synthetic rescue", "Saccharomyces cerevisiae"), ("phenotypic suppression", "Drosophila melanogaster"), ("synthetic rescue", "Caenorhabditis elegans")], start=1)]
    for one in findings:
        world.add(one)
    forward = engine.for_gene("GENE")
    world.table["GENE"].reverse()
    assert engine.for_gene("GENE") == forward and len(forward) > 10


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# What the method declares, and what it reaches
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_the_method_declares_its_grades_where_its_inputs_come_from_and_that_it_can_be_tested():
    assert engine.METHOD == "rescue" and engine.CAN_BE_TESTED is True and engine in ADDED_IN_VERSION_8
    assert engine.GRADES == ("G1", "G2", "G3") and set(engine.MEANING) == set(engine.GRADES)
    assert {resources.CHEMBL, resources.ALLIANCE, resources.UNIPROT} == set(engine.INPUT_RESOURCES)
    assert engine.LEARNED_ON.startswith("nothing") and engine.CANNOT


def test_the_method_says_all_the_values_it_was_given_and_they_are_the_ones_the_module_holds():
    said = engine.LEARNED_ON
    assert said.count("Five values were set") == 1 and "not by any answer list" in said
    for phrase in (f"at most {engine.SMALL_FAMILY} pairs of human genes", f"more than {engine.LARGEST_FAMILY} is about a family", f"rescues more than {engine.MOST_RESCUED} genes",
                   f"at most {engine.MOST_PER_GRADE} leads", "at least three methods made it"):
        assert phrase in said, phrase
    assert (engine.SMALL_FAMILY, engine.LARGEST_FAMILY, engine.MOST_RESCUED, engine.MOST_PER_GRADE) == (2, 4, 30, 30)


def test_a_gene_is_reached_when_it_has_a_lead_and_not_when_its_only_drugs_push_it_the_wrong_way(world):
    a = world.letters["A"]
    world.add(finding("GENE", "SUPP", kind="synthetic rescue"))
    world.directions["NOLEAD"] = "LoF"
    world.add(finding("NOLEAD", "SUPP", kind="dosage rescue"))
    world.drug("NOLEAD", world.letters["B"], "INHIBITOR")           # the one drug that raises SUPP is also recorded as lowering NOLEAD itself
    world.directions["NODRUG"] = "LoF"
    world.add(finding("NODRUG", "NOTARGET"))
    world.directions["GAIN"] = "GoF"
    world.add(finding("GAIN", "SUPP"))
    assert engine.reachable_genes() == frozenset({"GENE"}) and a in graded("GENE")
    assert world.table["NODRUG"] and engine.for_gene("NODRUG") == [] and engine.for_gene("NOLEAD") == []


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The real table and the real drug records, held to the rules by a second reading of them
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def test_reach_is_exact_on_the_real_data_and_only_a_loss_of_function_is_reached():
    reached = engine.reachable_genes()
    assert reached == frozenset(gene for gene in reader.findings() if engine.for_gene(gene))
    assert len(reached) > 100 and all(pharm.directions().get(gene) == "LoF" for gene in reached)


def test_every_lead_on_the_real_data_is_what_a_second_reading_of_the_rules_says_it_should_be():
    """The rules read a second time, from the table file and the drug records, with none of the method's code: what each gene should have at each grade, before the cut of thirty."""
    records, directions = pharm.records(), pharm.directions()
    with gzip.open(paths.NETWORKS / "genetic_rescue.csv.gz", "rt", encoding="utf-8", newline="") as handle:
        table = list(csv.DictReader(handle))
    rows_of: dict[str, list[dict]] = {}
    rescued_by: dict[str, set[str]] = {}
    for row in table:
        rows_of.setdefault(row["rescued_gene"], []).append(row)
        if int(row["fan_out"]) <= 4:
            rescued_by.setdefault(row["suppressor_gene"], set()).add(row["rescued_gene"])

    def expected(gene: str) -> dict[str, set[str]]:
        best: dict[str, str] = {}
        if directions.get(gene) != "LoF":
            return {}
        worse = {r.item for r in records.get(gene, ()) if r.lowers}
        usable = [row for row in rows_of.get(gene, ()) if int(row["fan_out"]) <= 4 and len(rescued_by[row["suppressor_gene"]]) <= 30]
        said = {row["suppressor_gene"] for row in usable if row["kind"] in ("synthetic rescue", "dosage rescue")}
        for row in usable:
            fan_out, kind, suppressor = int(row["fan_out"]), row["kind"], row["suppressor_gene"]
            if kind in ("phenotypic suppression", "genetic suppression") and suppressor in said:
                continue
            for record in records.get(suppressor, ()):
                if record.item in worse or (kind == "synthetic rescue" and not record.lowers) or (kind == "dosage rescue" and not record.raises):
                    continue
                grade = "G3" if kind in ("phenotypic suppression", "genetic suppression") else ("G1" if fan_out <= 2 else "G2")
                best[record.item] = min(grade, best.get(record.item, grade))
        return {grade: {item for item, g in best.items() if g == grade} for grade in ("G1", "G2", "G3")}

    reached, total = 0, 0
    for gene in sorted(reader.findings()):
        should, leads = expected(gene), engine.for_gene(gene)
        reached += bool(leads)
        for grade in ("G1", "G2", "G3"):
            got = [c.item for c in leads if c.grade == grade]
            assert len(got) == min(30, len(should.get(grade, ()))) and set(got) <= should.get(grade, set()), f"{gene} {grade}"
            total += len(got)
        for lead in leads:
            assert lead.method == "rescue" and lead.track == library.DRUG and lead.gene == gene and lead.via in rescued_by
    assert reached == len(engine.reachable_genes()) > 100 and total > 1000


def test_a_known_case_is_found_on_the_real_records():
    """In human cells the loss of JAK1 rescued the defect of ADAR (PubMed 30559422, from the table), so a drug that blocks JAK1 is a lead for ADAR at the first grade."""
    leads = {(c.item, c.via): c for c in engine.for_gene("ADAR")}
    jak1 = [c for (item, via), c in leads.items() if via == "JAK1"]
    assert jak1 and all(c.grade == "G1" and "in human cells losing JAK1 rescued the defect of ADAR" in c.because and "30559422" in c.because for c in jak1)
    assert any(pharm.name(c.item) == "ABROCITINIB" for c in jak1)
