"""Stage 1 tests: parsers, mappings, the new rules, and known-answer cases on the cached data.

Known-answer cases use genes whose cofactor biology is textbook and is not a truth row of the program
(TPK1, BTD, HLCS, ACOT8, COMT, PMM2 reaction direction).
No truth file is read.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

CODE = Path(__file__).resolve().parents[1] / "code"
sys.path.insert(0, str(CODE))

import layers  # noqa: E402
import vocab_v2 as V2  # noqa: E402
from chebi import Chebi  # noqa: E402
from common import DATA  # noqa: E402
from resolver import ChemResolver  # noqa: E402
from structure import min_distance_to_site, residues_near_site  # noqa: E402
from variants import merge_variants, parse_missense, read_humsavar  # noqa: E402

HAVE_DATA = (DATA / "uniprot" / "entries.json").exists() and (DATA / "rhea" / "rhea-reactions.txt.gz").exists()


# ---------------------------------------------------------------------------
# pure parsers and helpers
# ---------------------------------------------------------------------------
def test_parse_missense():
    assert parse_missense("p.Arg141His") == ("R", 141, "H")
    assert parse_missense("p.Arg141Ter") is None
    assert parse_missense("p.Arg141Arg") is None
    assert parse_missense("p.Arg141_Ile142del") is None


def test_read_humsavar_fixture(tmp_path):
    txt = (
        "Release:     2026_04 of 04-Nov-2026\n"
        "_________   __________ ___________ ______________ ________ ______________ _____________________\n"
        "PMM2        O15305     VAR_000001  p.Arg141His    LP/P     rs28936415     Congenital disorder of glycosylation 1A\n"
        "PMM2        O15305     VAR_000002  p.Phe119Leu    LB/B     rs1            -\n"
        "PMM2        O15305     VAR_000003  p.Arg141Ter    LP/P     rs2            CDG1A\n"
    )
    p = tmp_path / "h.txt"
    p.write_text(txt)
    out, rel = read_humsavar(p)
    assert rel.startswith("2026_04")
    assert [(v["ref"], v["pos"], v["alt"]) for v in out["O15305"]] == [("R", 141, "H")]


def test_merge_variants_tags_both_sources():
    a = {"X": [{"source": "humsavar", "id": "v1", "ref": "R", "pos": 5, "alt": "H", "disease": ""}]}
    b = {"X": [{"source": "clinvar", "id": "c1", "ref": "R", "pos": 5, "alt": "H", "disease": ""},
               {"source": "clinvar", "id": "c2", "ref": "G", "pos": 9, "alt": "D", "disease": ""}]}
    m = merge_variants(a, b)
    assert len(m["X"]) == 2
    assert m["X"][0]["source"] == "clinvar;humsavar"


def test_binom_sf():
    assert layers.binom_sf(0, 10, 0.1) == 1.0
    assert layers.binom_sf(1, 1, 0.25) == pytest.approx(0.25)
    assert layers.binom_sf(2, 2, 0.5) == pytest.approx(0.25)


def test_structure_distances():
    model = {
        1: {"aa3": "GLY", "xyz": np.array([[0.0, 0.0, 0.0]]), "plddt": 90.0},
        2: {"aa3": "GLY", "xyz": np.array([[4.0, 0.0, 0.0]]), "plddt": 90.0},
        3: {"aa3": "GLY", "xyz": np.array([[20.0, 0.0, 0.0]]), "plddt": 90.0},
    }
    assert min_distance_to_site(model, 1, {1}) == 0.0
    assert min_distance_to_site(model, 2, {1}) == pytest.approx(4.0)
    assert residues_near_site(model, {1}, 6.0) == {1, 2}


def test_split_terms_strips_stoichiometry():
    assert layers.split_terms("2 H(+) + n NADPH") == ["H(+)", "NADPH"]


def test_carrier_release_needs_name_inside_substrate():
    # names are compared after lower-casing; checked without ChEBI through a stub
    class Stub:
        name = {"CHEBI:1": "CoA"}
        alt: dict = {}
        links: dict = {}

        def canonical(self, x):
            return x

        def closure(self, x):
            return {x}

    assert layers._carrier_release("CHEBI:1", ["an acyl-coa"], Stub())
    assert not layers._carrier_release("CHEBI:1", ["l-methionine"], Stub())


# ---------------------------------------------------------------------------
# known-answer cases on cached data
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def ctx():
    if not HAVE_DATA:
        pytest.skip("cached UniProt or Rhea data missing")
    entries, _ = layers.load_entries()
    chebi = Chebi(DATA / "chebi" / "chebi_lite.obo.gz")
    fams, log = V2.families_v2(chebi, layers.seen_chebi_ids(entries))
    return {"entries": entries, "chebi": chebi, "resolver": ChemResolver(chebi, fams), "log": log}


def _pathway(ctx, acc):
    e = ctx["entries"][acc]
    rows, _ = layers.reaction_participants(acc, e, ctx["chebi"])
    return {(r["family"], r["route"]) for r in layers.pathway_records(acc, e, rows, [], ctx["resolver"])}


def test_family_expansion(ctx):
    r = ctx["resolver"]
    assert r.family_of("CHEBI:24875") == "iron"  # Fe cation
    assert r.family_of("CHEBI:49883") == "iron"  # [4Fe-4S] cluster
    assert r.family_of("CHEBI:60344") == "heme_iron"  # heme b
    assert r.family_of("CHEBI:59560") == "tetrahydrobiopterin"


def test_pmm2_physiological_direction(ctx):
    # UniProt gives no physiological direction for the PMM2 reaction, so the written orientation is kept
    # and flagged as_written (it is the reverse of physiology: a known limit of the as_written rows)
    rows, _ = layers.reaction_participants("O15305", ctx["entries"]["O15305"], ctx["chebi"])
    assert {r["direction_basis"] for r in rows} == {"as_written"}
    sides = {r["chebi"]: r["side"] for r in rows}
    assert sides.get("CHEBI:58409") == "substrate" and sides.get("CHEBI:58735") == "product"


def test_tpk1_activation(ctx):
    assert {("vitamin_B1", "reaction_activation"), ("vitamin_B1", "reaction_activation_as_written")} & _pathway(ctx, "Q9H3S4")


def test_btd_release(ctx):
    assert ("vitamin_B7", "reaction_synthesis_or_release_as_written") in _pathway(ctx, "P43251")


def test_hlcs_attachment(ctx):
    assert {("vitamin_B7", "reaction_attachment"), ("vitamin_B7", "reaction_attachment_as_written")} & _pathway(ctx, "P50747")


def test_acyl_coa_hydrolase_is_not_coa_pathway(ctx):
    got = _pathway(ctx, "O14734")  # ACOT8
    assert not any(f == "vitamin_B5" and route.startswith("reaction") for f, route in got)


def test_methyltransferase_is_not_sam_pathway(ctx):
    got = _pathway(ctx, "P21964")  # COMT
    assert not any(f == "sam" for f, _ in got)


def test_rhea_sides_not_by_sorted_id(ctx):
    # COMT 2-hydroxyestrone methylation: SAM (CHEBI:59789) must be a substrate, SAH a product
    rows, _ = layers.reaction_participants("P21964", ctx["entries"]["P21964"], ctx["chebi"])
    sub = {r["chebi"] for r in rows if r["side"] == "substrate"}
    prod = {r["chebi"] for r in rows if r["side"] == "product"}
    assert "CHEBI:59789" in sub and "CHEBI:57856" in prod


def test_stage1_outputs_have_no_truth_columns():
    out = Path(__file__).resolve().parents[1] / "results" / "stage1"
    if not (out / "layer_counts.json").exists():
        pytest.skip("stage 1 not run")
    counts = json.loads((out / "layer_counts.json").read_text())
    assert counts["universe_genes"] >= 198
    for f in ("cofactor_pathway.csv", "km_binding.csv"):
        head = (out / f).read_text().splitlines()[0]
        assert "label" not in head and "truth" not in head


if __name__ == "__main__":
    sys.exit(pytest.main([os.path.abspath(__file__), "-q"]))


def test_element_of_salts_and_atoms():
    assert V2.element_of("manganese atom") == "manganese"
    assert V2.element_of("manganese(II) sulfate monohydrate") == "manganese"
    assert V2.element_of("iron(III) citrate") == "iron"
    assert V2.element_of("sodium ascorbate") is None
    assert V2.element_of("potassium atom") == "potassium"
    assert V2.element_of("selenomethionine") is None


def test_pathway_text_parse():
    import score_v2

    m = score_v2._PW_FROM.match("L-citrulline from L-ornithine and carbamoyl phosphate: step 1/1")
    assert m.group("prod") == "L-citrulline"
    assert score_v2._split_names(m.group("sub")) == ["L-ornithine", "carbamoyl phosphate"]
    m2 = score_v2._PW_BIO.match("L-lysine degradation via saccharopine pathway")
    assert m2.group("x") == "L-lysine" and m2.group("kind") == "degradation"
