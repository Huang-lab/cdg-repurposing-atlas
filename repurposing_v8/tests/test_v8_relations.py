"""Reading a gene rule properly, and grading a backup rather than deleting it.

Version 6 read the gene rule of a reaction by keeping only the rules whose outermost operator was `or`, and then treating every gene named in such a rule as an alternative to every other.
That lost every alternative nested inside a complex, and it turned the co-workers of a complex into each other's stand-ins.
Each case below is one of the two mistakes, or one of the pairs that has to keep coming out the way it did, so that neither mistake can come back unnoticed.
"""
from __future__ import annotations

import csv
import os
import subprocess
import sys

import pytest

from rp8 import humangem, paths, relations

MODEL = humangem.read()
OST = "R_MAR07285"            # the oligosaccharyltransferase, written as three ways of running one reaction
V_ATPASE = "R_MAR00080"       # the V-type ATPase, a large machine with interchangeable parts


def cdg_genes() -> list[str]:
    with open(paths.CDG_CATALOG / "gene_catalog.csv", newline="", encoding="utf-8") as handle:
        return [row["gene"] for row in csv.DictReader(handle)]


def test_an_alternative_nested_inside_a_complex_is_found():
    """The whole of the first mistake: in the oligosaccharyltransferase, swapping one subunit for another is visible only inside an `and`."""
    ways = {frozenset(way) for way in MODEL.reactions[OST].ways}
    assert len(ways) == 3, "the model gives three ways of running this reaction"
    assert MODEL.substitutable("TUSC3", "MAGT1"), "two ways differ by exactly this one subunit, so either can stand in for the other"
    assert relations.grade("TUSC3", "MAGT1").grade == "P1"


def test_co_workers_of_a_complex_are_not_each_others_stand_ins():
    """The whole of the second mistake: these two appear in every way of running the reaction, so neither replaces the other."""
    assert not MODEL.substitutable("DDOST", "RPN1")
    assert relations.grade("DDOST", "RPN1") is None
    assert relations.grade("EXT1", "EXT2") is None, "the two halves of one heparan sulfate polymerase"


def test_the_interchangeable_parts_of_a_large_machine_are_found():
    reaction = MODEL.reactions[V_ATPASE]
    assert len(reaction.genes) == 23 and len(reaction.ways) > 1
    for backup in ("ATP6V0A1", "ATP6V0A4", "TCIRG1"):
        assert relations.grade("ATP6V0A2", backup).grade == "P1", backup
    assert relations.grade("ATP6V1E1", "ATP6V1E2").grade == "P1"


@pytest.mark.parametrize("gene, backup", [
    ("POMT1", "POMT2"),      # one O-mannosyltransferase between them
    ("ALG13", "ALG14"),      # one UDP-GlcNAc transferase between them
    ("PIGF", "PIGO"),        # one ethanolamine phosphate transferase between them
    ("B4GALT1", "LALBA"),    # one lactose synthase between them
])
def test_a_pair_that_builds_one_enzyme_between_them_is_not_a_backup(gene, backup):
    """The metabolic model writes these as alternatives, which is wrong; the record of which proteins form one complex says so, and wins."""
    assert MODEL.substitutable(gene, backup), "the model does call these alternatives"
    assert relations.grade(gene, backup) is None
    assert relations.grade(backup, gene) is None


@pytest.mark.parametrize("gene, backup, expected", [
    ("STT3A", "STT3B", "P1"),        # the same enzyme activity, which the model does not show as a one-for-one swap
    ("PMM2", "PMM1", "P1"),
    ("GFPT1", "GFPT2", "P1"),
    ("SLC9A7", "SLC9A8", "P1"),
    ("SLC35D1", "SLC35D2", "P2"),    # close relatives, different cargo
    ("ALG3", "ALG9", "P3"),          # steps one after another, not alternatives
    ("ALG3", "ALG12", "P3"),
    ("CAD", "CPS1", "P3"),           # one of five activities, so not a stand-in
    ("TRAPPC11", "TRAPPC9", "P3"),
    ("EDEM3", "EDEM2", "P3"),
])
def test_a_backup_keeps_the_grade_its_evidence_earns(gene, backup, expected):
    found = relations.grade(gene, backup)
    assert found is not None, f"{gene} lost {backup} altogether"
    assert found.grade == expected, f"{gene} <- {backup}: {found.grade} ({found.because})"


def test_every_backup_says_why_in_words_a_reader_can_check():
    for gene in ("PMM2", "ATP6V0A2", "STT3A", "ALG3"):
        for found in relations.backups_for(gene):
            assert found.grade in relations.GRADES
            assert len(found.because) > 20 and found.because[0].islower(), found.because


def test_the_backups_of_the_cdg_genes_are_what_was_measured():
    """A count, so that a change to any rule above shows up here instead of quietly changing what is nominated."""
    best = {}
    pairs = 0
    for gene in cdg_genes():
        found = relations.backups_for(gene)
        pairs += len(found)
        if found:
            best[gene] = found[0].grade
    strong = sum(1 for grade in best.values() if grade in ("P1", "P2"))
    assert (len(best), strong, pairs) == (108, 71, 732), (len(best), strong, pairs)


def test_no_gene_rule_was_too_large_to_read():
    assert MODEL.rules_too_large == (), "a rule that cannot be multiplied out hides every alternative inside it"


def test_the_model_is_read_the_same_way_whatever_the_hash_seed():
    """A set that iterates in a different order would give a different example reaction or a different first backup, which is how a build stops being reproducible."""
    program = (
        "import sys; sys.path.insert(0, 'repurposing_v8');"
        "from rp8 import relations;"
        "print([(b.grade, b.backup) for b in relations.backups_for('ATP6V0A2')]);"
        "print(relations.grade('TUSC3', 'MAGT1').because)"
    )
    seen = set()
    for seed in ("0", "1"):
        done = subprocess.run([sys.executable, "-c", program], capture_output=True, text=True,
                              env={**os.environ, "PYTHONHASHSEED": seed}, cwd=paths.PACKAGE.parent)
        assert done.returncode == 0, done.stderr
        seen.add(done.stdout)
    assert len(seen) == 1, "the answer depends on the hash seed"
