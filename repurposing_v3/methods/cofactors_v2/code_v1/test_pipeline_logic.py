"""Tests of the extraction and hit-building glue on small synthetic UniProt entries.

The entries are invented; they exercise the rules (tiers, exclusivity, ubiquitous exception, transporter signs,
reduce-row listing of inhibitors) independently of any real gene or of the truth set.
Run:  .venv/bin/python -I -m pytest -q code/test_pipeline_logic.py
"""

from __future__ import annotations

import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import extract  # noqa: E402
from chebi import Chebi  # noqa: E402
from common import DATA  # noqa: E402
from resolver import ChemResolver  # noqa: E402

import build  # noqa: E402

RESTORE = "Restore pathway-specific function or a verified bypass/downstream consequence; direct inhibition of a deficient enzyme is not rescue"
REDUCE = "Reduce excess synthesis; do NOT activate the enzyme"
UNRES = "Unresolved; no pharmacological direction assigned from panel membership alone"


@pytest.fixture(scope="module")
def ctx():
    chebi = Chebi(DATA / "chebi" / "chebi_lite.obo.gz")
    return chebi, ChemResolver(chebi)


def ev(code, pmid="1", source="PubMed"):
    return [{"evidenceCode": code, "source": source, "id": pmid}]


def enzyme_entry():
    return {
        "primaryAccession": "ENZ01",
        "comments": [
            {
                "commentType": "COFACTOR",
                "cofactors": [
                    {
                        "name": "Mn(2+)",
                        "cofactorCrossReference": {"database": "ChEBI", "id": "CHEBI:29035"},
                        "evidences": ev("ECO:0000269"),
                    },
                    {
                        "name": "Mg(2+)",
                        "cofactorCrossReference": {"database": "ChEBI", "id": "CHEBI:18420"},
                        "evidences": ev("ECO:0000250", "P12345", "UniProtKB"),
                    },
                ],
            },
            {
                "commentType": "ACTIVITY REGULATION",
                "texts": [
                    {
                        "value": "Strongly stimulated by Co(2+). Inhibited by UDP-GlcNAc and swainsonine",
                        "evidences": ev("ECO:0000269", "2"),
                    }
                ],
            },
            {
                "commentType": "CATALYTIC ACTIVITY",
                "reaction": {
                    "name": "a + NADPH = b + NADP(+)",
                    "reactionCrossReferences": [
                        {"database": "ChEBI", "id": "CHEBI:57783"},
                        {"database": "ChEBI", "id": "CHEBI:58349"},
                    ],
                    "evidences": ev("ECO:0000269", "3"),
                },
            },
        ],
        "features": [
            {
                "type": "Binding site",
                "ligand": {"name": "Zn(2+)", "id": "ChEBI:CHEBI:29105", "note": "structural"},
                "evidences": ev("ECO:0007744", "1ABC", "PDB"),
                "location": {"start": {"value": 5}, "end": {"value": 5}},
            },
            {
                "type": "Binding site",
                "ligand": {"name": "UDP-N-acetyl-alpha-D-glucosamine", "id": "ChEBI:CHEBI:57705"},
                "evidences": ev("ECO:0000250", "P1", "UniProtKB"),
                "location": {"start": {"value": 9}, "end": {"value": 9}},
            },
        ],
        "keywords": [],
        "uniProtKBCrossReferences": [{"database": "GeneID", "id": "1"}],
    }


def transporter_entry():
    def rx(name, ids, code="ECO:0000305"):
        return {
            "commentType": "CATALYTIC ACTIVITY",
            "reaction": {
                "name": name,
                "reactionCrossReferences": [{"database": "ChEBI", "id": i} for i in ids],
                "evidences": ev(code, "9"),
            },
        }

    return {
        "primaryAccession": "TRN01",
        "comments": [
            rx(
                "Mn(2+)(out) + 2 hydrogencarbonate(out) = Mn(2+)(in) + 2 hydrogencarbonate(in)",
                ["CHEBI:29035", "CHEBI:17544"],
            ),
            rx("Zn(2+)(in) = Zn(2+)(out)", ["CHEBI:29105"], "ECO:0000269"),
            rx(
                "UDP-alpha-D-galactose(in) + UMP(out) = UDP-alpha-D-galactose(out) + UMP(in)",
                ["CHEBI:66914", "CHEBI:57865"],
                "ECO:0000269",
            ),
            rx("Ca(2+)(in) + n H(+)(out) = Ca(2+)(out) + n H(+)(in)", ["CHEBI:29108", "CHEBI:15378"]),
        ],
        "features": [],
        "keywords": [],
        "uniProtKBCrossReferences": [],
    }


def run(entry, compartment, direction, ctx):
    chebi, resolver = ctx
    acc = entry["primaryAccession"]
    records, info, _ = extract.uniprot_records({acc: entry}, resolver, chebi)
    cands = build.group_candidates(records, resolver)
    row = {
        "gene": "TST",
        "mechanism_label": "TST-CDG",
        "desired_therapeutic_direction": direction,
        "compartment": compartment,
    }
    hits = build.hits_for_row(row, cands[acc], resolver, "synthetic")
    return records, cands[acc], {h["intervention"].split(" (")[0]: h for h in hits}, info[acc]


def test_enzyme_candidates_and_tiers(ctx):
    _, cands, hits, info = run(enzyme_entry(), "Endoplasmic reticulum membrane", RESTORE, ctx)
    assert not info["transporter"]
    assert (
        cands["manganese"]["tier"] == 1 and cands["manganese"]["exclusive"] is False
    )  # two cofactors listed in the comment
    assert cands["CHEBI:18420"]["ubiquitous"]  # Mg(2+) is kept in the table...
    assert "magnesium(2+)" not in hits and "manganese" in hits  # ...and never becomes a hit
    assert cands["zinc"]["klass_relation"] == "stabilising_ligand"
    assert cands["cobalt"]["tier"] == 3 and hits["cobalt"]["direction_compatible"] == "yes"
    assert cands["vitamin_B3"]["tier"] == 4  # NADPH and NADP(+) as co-substrate cofactors
    assert hits["manganese"]["rank_within_gene"] == 1
    assert hits["manganese"]["direction_compatible"] == "yes"


def test_substrate_ligand_and_drug_inhibitor_are_not_candidates(ctx):
    _, cands, hits, _ = run(enzyme_entry(), "Endoplasmic reticulum membrane", RESTORE, ctx)
    assert not any(k.startswith("name:swainsonine") for k in cands)  # unresolved drug phrases never become candidates
    assert (
        "UDP-GlcNAc" not in hits and "UDP-N-acetyl-alpha-D-glucosamine" not in hits
    )  # inhibitor outside the families on a restore row


def test_reduce_row_lists_endogenous_inhibitor_and_flips_activators(ctx):
    _, _, hits, _ = run(enzyme_entry(), "Endoplasmic reticulum membrane", REDUCE, ctx)
    assert hits["UDP-GlcNAc"]["direction_compatible"] == "yes"
    assert hits["UDP-GlcNAc"]["intervention_class"] == "other"
    assert hits["manganese"]["direction_compatible"] == "no"
    assert hits["cobalt"]["direction_compatible"] == "no"


def test_unresolved_row_gives_only_unresolved(ctx):
    _, _, hits, _ = run(enzyme_entry(), "Endoplasmic reticulum membrane", UNRES, ctx)
    assert {h["direction_compatible"] for h in hits.values()} == {"unresolved"}


def test_ranking_is_direction_then_tier(ctx):
    _, _, hits, _ = run(enzyme_entry(), "Endoplasmic reticulum membrane", RESTORE, ctx)
    rank = {name: int(h["rank_within_gene"]) for name, h in hits.items()}
    assert rank["manganese"] == 1 and rank["cobalt"] == 2  # tier 1 then tier 3
    # zinc (structural binding) and vitamin B3 (co-substrate) are both tier 4 with one experimental record:
    # the explicit tie-break is the lower ChEBI number (17154 before 29105)
    assert rank["niacin or nicotinamide"] < rank["zinc"]


def test_transporter_at_plasma_membrane(ctx):
    records, cands, hits, info = run(transporter_entry(), "Cell membrane", RESTORE, ctx)
    assert info["transporter"]
    assert hits["manganese"]["direction_compatible"] == "yes"  # import: loss depletes
    assert hits["zinc"]["direction_compatible"] == "no"  # export: loss overloads, supply is wrong
    assert "calcium(2+)" not in hits  # ubiquitous ion exported: direction no, not listed
    assert hits["D-galactose"]["direction_compatible"] == "no"  # nucleotide sugar leaving the cell at a plasma membrane
    kinds = {r["kind"] for r in records}
    assert {"transported_substance", "precursor_of_transported"} <= kinds


def test_transporter_at_organelle_membrane(ctx):
    _, cands, hits, _ = run(transporter_entry(), "Golgi apparatus membrane", RESTORE, ctx)
    assert hits["zinc"]["direction_compatible"] == "yes"  # organelle import
    assert hits["manganese"]["direction_compatible"] == "unresolved"  # export from the organelle: ambiguous
    assert (
        hits["calcium(2+)"]["direction_compatible"] == "yes"
    )  # ubiquitous ion exception for a transporter of that ion
    assert hits["D-galactose"]["direction_compatible"] == "yes"
    assert hits["D-galactose"]["mechanism_class"] == "bypass_supplementation"
    assert cands["galactose"]["tier"] == 5
    # UMP is a counter-substrate nucleotide and never a candidate
    assert not any("uridine 5'-monophosphate" in k or k == "CHEBI:16695" for k in cands)


def test_exclusivity_of_transported_substances(ctx):
    _, cands, _, _ = run(transporter_entry(), "Golgi apparatus membrane", RESTORE, ctx)
    assert cands["zinc"]["exclusive"] is True  # only candidate of its reaction
    assert cands["manganese"]["exclusive"] is True  # hydrogencarbonate is ubiquitous, not a candidate
