"""Unit tests for the protocol rules, vocabularies and parsers.

Run:  .venv/bin/python -I -m pytest -q code/test_rules.py
These tests never read the truth set.
"""

from __future__ import annotations

import csv
import gzip
import json
import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import rules  # noqa: E402
import vocab as V  # noqa: E402
from chebi import Chebi  # noqa: E402
from common import DATA, GENE_MAP, read_gene_map  # noqa: E402
from resolver import ChemResolver  # noqa: E402


@pytest.fixture(scope="session")
def chebi():
    return Chebi(DATA / "chebi" / "chebi_lite.obo.gz")


@pytest.fixture(scope="session")
def resolver(chebi):
    return ChemResolver(chebi)


@pytest.fixture(scope="session")
def uniprot():
    return json.loads((DATA / "uniprot" / "uniprot_entries.json").read_text(encoding="utf-8"))["entries"]


# ---------------------------------------------------------------- evidence and tiers
def test_eco_strength():
    assert rules.eco_strength(["ECO:0000269"]) == "experimental"
    assert rules.eco_strength(["ECO:0007744", "ECO:0000250"]) == "experimental"
    assert rules.eco_strength(["ECO:0000250"]) == "non_experimental"
    assert rules.eco_strength([]) == "non_experimental"
    assert rules.eco_label(["ECO:0000305"]) == "curator"
    assert rules.eco_label(["ECO:0000255", "ECO:0000305"]) == "similarity"


def test_tiers():
    t = rules.evidence_tier
    assert t(rules.KIND_COFACTOR, "experimental") == 1
    assert t(rules.KIND_COFACTOR, "non_experimental") == 2
    assert t(rules.KIND_TRANSPORTED, "experimental") == 1
    assert t(rules.KIND_ACTIVATOR, "experimental") == 3
    assert t(rules.KIND_ACTIVATOR, "non_experimental") == 3
    assert t(rules.KIND_BINDING, "experimental") == 4
    assert t(rules.KIND_PRECURSOR, "experimental") == 5
    assert t(rules.KIND_CTD_UP, "non_experimental") == 6
    with pytest.raises(ValueError):
        t("nonsense", "experimental")


def test_combine_signs_uses_best_tier():
    assert rules.combine_signs([{"tier": 1, "sign": 1}, {"tier": 6, "sign": -1}]) == 1
    assert rules.combine_signs([{"tier": 3, "sign": 1}, {"tier": 3, "sign": -1}]) == 0
    assert rules.combine_signs([]) == 0


# ---------------------------------------------------------------- direction
def test_direction_rows_of_the_gene_map():
    rows = read_gene_map()
    assert len(rows) == 209
    counts = {"restore": 0, "reduce": 0, "unresolved": 0}
    for r in rows:
        cls, _ = rules.row_direction_class(r["desired_therapeutic_direction"])
        counts[cls] += 1
    assert counts == {"restore": 193, "reduce": 1, "unresolved": 15}


def test_direction_compatible_matrix():
    f = rules.direction_compatible
    assert f(+1, "restore") == "yes"
    assert f(-1, "restore") == "no"
    assert f(+1, "reduce") == "no"
    assert f(-1, "reduce") == "yes"
    assert f(0, "restore") == "unresolved"
    assert f(+1, "unresolved") == "unresolved"


def test_direction_qualifiers():
    _, q = rules.row_direction_class(
        "Restore deficient pathway flux; substrate strategies require variant-specific evidence"
    )
    assert q == ["substrate_strategies_need_variant_evidence"]


# ---------------------------------------------------------------- transport
def test_parse_transport_import_and_export():
    o = rules.parse_transport("Zn(2+)(out) + 2 hydrogencarbonate(out) = Zn(2+)(in) + 2 hydrogencarbonate(in)")
    assert o == {"Zn(2+)": "toward_cytosol", "hydrogencarbonate": "toward_cytosol"}
    o = rules.parse_transport("Mn(2+)(in) + n H(+)(out) = Mn(2+)(out) + n H(+)(in)")
    assert o["Mn(2+)"] == "away_from_cytosol"
    assert o["H(+)"] == "toward_cytosol"
    o = rules.parse_transport("GMP(out) + GDP-beta-L-fucose(in) = GMP(in) + GDP-beta-L-fucose(out)")
    assert o["GDP-beta-L-fucose"] == "away_from_cytosol"
    assert o["GMP"] == "toward_cytosol"
    assert rules.parse_transport("ATP + H2O = ADP + phosphate") == {}
    o = rules.parse_transport("ATP + H2O + 4 H(+)(in) = ADP + phosphate + 5 H(+)(out)")
    assert o == {"H(+)": "away_from_cytosol"}


def test_every_transport_reaction_in_the_data_parses(uniprot):
    n = 0
    for e in uniprot.values():
        for c in e.get("comments", []):
            if c["commentType"] == "CATALYTIC ACTIVITY":
                name = c["reaction"]["name"]
                if "(in)" in name or "(out)" in name:
                    n += 1
                    assert rules.parse_transport(name), name
    assert n >= 40


def test_membrane_class_and_sign():
    assert rules.membrane_class("Cell membrane | Lysosome membrane | Apical cell membrane") == "plasma"
    assert rules.membrane_class("Golgi apparatus membrane") == "organelle"
    assert rules.membrane_class("Cytoplasm") == "unknown"
    assert rules.membrane_class("") == "unknown"
    ts = rules.transport_sign
    assert ts("toward_cytosol", "plasma") == +1
    assert ts("away_from_cytosol", "plasma") == -1
    assert ts("away_from_cytosol", "organelle") == +1
    assert ts("toward_cytosol", "organelle") == 0
    assert ts("ambiguous", "plasma") == 0
    assert ts("toward_cytosol", "unknown") == 0
    assert rules.merge_orientations(["toward_cytosol", "toward_cytosol"]) == "toward_cytosol"
    assert rules.merge_orientations(["toward_cytosol", "away_from_cytosol"]) == "ambiguous"


# ---------------------------------------------------------------- activity regulation parser
def _pairs(text):
    return [(r["polarity"], r["phrase"]) for r in rules.parse_activity_regulation(text)]


def test_activity_regulation_metals_and_polarity():
    t = "Slightly activated by Mg(2+) and inhibited by both Ca(+) and Mn(2+). EDTA ha no effect on activity in vitro"
    assert _pairs(t) == [("activator", "Mg(2+)"), ("inhibitor", "Ca(+)"), ("inhibitor", "Mn(2+)")]
    t = "Strongly stimulated by Co(2+) and less efficiently by Zn(2+), Mg(2+) and Mn(2+) (PubMed:1, PubMed:2). Inhibited by swainsonine"
    assert _pairs(t) == [
        ("activator", "Co(2+)"),
        ("activator", "Zn(2+)"),
        ("activator", "Mg(2+)"),
        ("activator", "Mn(2+)"),
        ("inhibitor", "swainsonine"),
    ]


def test_activity_regulation_activator_and_inhibitor_nouns():
    t = (
        "Allosterically regulated and controlled by phosphorylation. 5-phosphoribose 1-diphosphate (PRPP) is an "
        "activator while UMP and UTP are inhibitors of the CPSase reaction"
    )
    assert _pairs(t) == [("activator", "5-phosphoribose 1-diphosphate"), ("inhibitor", "UMP"), ("inhibitor", "UTP")]
    assert _pairs(
        "Glucose-1,6-bisphosphate enhances phosphorylation of the active site Ser-117, and thereby increases enzyme activity"
    ) == [("activator", "Glucose-1,6-bisphosphate")]
    assert _pairs("Subject to product inhibition by UDP") == [("inhibitor", "UDP")]


def test_activity_regulation_non_chemicals_are_dropped():
    assert _pairs("Catalytic activity is enhanced by complex formation with SELENOF") == []
    assert _pairs("Enzyme activity is stimulated by phosphorylation (PubMed:22538822)") == []
    assert _pairs("Inhibited by benzamil and quinine but not by amiloride") == [
        ("inhibitor", "benzamil"),
        ("inhibitor", "quinine"),
    ]
    assert _pairs(
        "Inhibited by 1-deoxynojirimycin (40% inhibition) and N,N-dimethyl-deoxynojirimycin (85% inhibition)"
    ) == [("inhibitor", "1-deoxynojirimycin"), ("inhibitor", "N,N-dimethyl-deoxynojirimycin")]


def test_resolve_phrase():
    assert rules.resolve_phrase("Mn(2+)")["chebi"] == "CHEBI:29035"
    assert rules.resolve_phrase("Ca(+)")["chebi"] == "CHEBI:29108"
    assert rules.resolve_phrase("phosphate")["alias_class"] == "ubiquitous"
    assert rules.resolve_phrase("swainsonine")["kind"] == "unresolved"
    assert rules.resolve_phrase("pyridoxine")["key"] == "vitamin_B6"


# ---------------------------------------------------------------- CTD
def test_ctd_record_filters():
    assert rules.ctd_record("Zinc results in increased expression of X mRNA", "increases^expression", "9606") == {
        "sign": 1,
        "object": "expression",
    }
    assert rules.ctd_record("Zinc results in decreased activity of X protein", "decreases^activity", "9606") == {
        "sign": -1,
        "object": "activity",
    }
    assert rules.ctd_record("Zinc results in increased expression of X mRNA", "increases^expression", "10090") is None
    assert (
        rules.ctd_record(
            "[Zinc co-treated with Y] results in increased expression of X mRNA", "increases^expression", "9606"
        )
        is None
    )
    assert (
        rules.ctd_record(
            "Zinc affects the reaction [Y results in increased expression of X]",
            "affects^reaction|increases^expression",
            "9606",
        )
        is None
    )
    assert rules.ctd_record("Zinc affects the expression of X", "affects^expression", "9606") is None


def test_ctd_family_index_against_the_ctd_vocabulary():
    idx = rules.CtdFamilyIndex()
    assert idx.family("Manganese", []) == "manganese"
    assert idx.family("manganese chloride", ["MESH:D002712", "MESH:D017895"]) == "manganese"
    assert idx.family("manganese carbonate", ["MESH:D008345"]) == "manganese"  # by name pattern
    assert idx.family("Zinc Acetate", ["MESH:D000099"]) == "zinc"
    assert idx.family("ferrous sulfate", ["MESH:D005296"]) == "iron"
    assert idx.family("cobaltous chloride", []) == "cobalt"
    assert idx.family("Cisplatin", []) is None
    assert idx.family("bisphenol A", []) is None
    assert idx.family("Pyridoxine", []) == "vitamin_B6"
    assert idx.family("Fucose", []) == "fucose"
    assert idx.family("Uridine", []) == "uridine"


def test_ctd_vocabulary_names_exist():
    names = set()
    with gzip.open(DATA / "ctd" / "CTD_chemicals.tsv.gz", "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("#"):
                names.add(line.split("\t", 1)[0].lower())
    missing = [(f["key"], n) for f in V.FAMILIES for n in f.get("ctd_names", []) if n.lower() not in names]
    assert missing == []


# ---------------------------------------------------------------- ranking
def test_rank_key_orders_direction_then_tier_then_evidence():
    k = rules.rank_key
    a = k("yes", 1, 2, 2, True, "CHEBI:29035", "manganese")
    b = k("yes", 2, 5, 3, True, "CHEBI:29105", "zinc")
    c = k("unresolved", 1, 9, 5, True, "CHEBI:1", "x")
    d = k("no", 1, 9, 5, True, "CHEBI:1", "x")
    assert a < b < c < d
    # ties inside a tier: more experimental records first, then more kinds, then exclusive, then ChEBI number
    assert k("yes", 1, 3, 1, False, "CHEBI:9", "a") < k("yes", 1, 2, 9, True, "CHEBI:1", "a")
    assert k("yes", 1, 2, 3, False, "CHEBI:9", "a") < k("yes", 1, 2, 2, True, "CHEBI:1", "a")
    assert k("yes", 1, 2, 2, True, "CHEBI:9", "a") < k("yes", 1, 2, 2, False, "CHEBI:1", "a")
    assert k("yes", 1, 2, 2, True, "CHEBI:1", "z") < k("yes", 1, 2, 2, True, "CHEBI:9", "a")
    assert k("yes", 1, 2, 2, True, None, "a") > k("yes", 1, 2, 2, True, "CHEBI:9", "a")


def test_score_is_monotone_in_the_first_key_components():
    s = rules.score_value
    assert s("yes", 1, 3) > s("yes", 2, 3) > s("unresolved", 1, 3) > s("no", 1, 3)
    assert s("yes", 1, 3) > s("yes", 1, 2)


# ---------------------------------------------------------------- vocabulary consistency
def test_family_keys_unique_and_ids_valid(chebi):
    keys = [f["key"] for f in V.FAMILIES]
    assert len(keys) == len(set(keys))
    for f in V.FAMILIES:
        assert f["rep"] in chebi.name, f["key"]
        for m in f["members"]:
            assert m in chebi.name, (f["key"], m)
        assert f["klass"] in (V.CLASS_VITAMIN, V.CLASS_TRACE_METAL, V.CLASS_OTHER)


def test_vocabulary_ids_valid(chebi):
    for d in (
        V.UBIQUITOUS_IONS,
        V.UBIQUITOUS_OTHER,
        V.NON_NUTRIENT_METALS,
        V.GENERIC_METALS,
        V.PRECURSORS,
        V.PRECURSOR_EXCLUDED,
    ):
        for k in d:
            assert chebi.canonical(k) in chebi.name, k
    for d in (V.ION_SYMBOLS, V.NAME_ALIASES):
        for v in d.values():
            assert chebi.canonical(v) in chebi.name, v
    for _, cid in V.REGULATOR_ALIASES.values():
        if cid:
            assert chebi.canonical(cid) in chebi.name, cid
    for key in V.PRECURSORS.values():
        assert key in {f["key"] for f in V.FAMILIES}


def test_resolver_maps_uniprot_forms(resolver):
    r = resolver.resolve
    assert r("CHEBI:57540")["family"] == "vitamin_B3"  # NAD(1-)
    assert r("CHEBI:58349")["family"] == "vitamin_B3"  # NADP(3-)
    assert r("CHEBI:597326")["family"] == "vitamin_B6"  # PLP(2-)
    assert r("CHEBI:57692")["family"] == "vitamin_B2"  # FAD(3-)
    assert r("CHEBI:57287")["family"] == "vitamin_B5"  # CoA(4-)
    assert r("CHEBI:29035")["family"] == "manganese"
    assert r("CHEBI:29035")["klass"] == V.CLASS_TRACE_METAL
    assert r("CHEBI:18420")["klass"] == V.CLASS_UBIQUITOUS and r("CHEBI:18420")["ion"]
    assert r("CHEBI:30616")["klass"] == V.CLASS_UBIQUITOUS  # ATP(4-)
    assert r("CHEBI:58223")["klass"] == V.CLASS_UBIQUITOUS  # UDP(3-)
    assert r("CHEBI:48775")["subclass"] == V.SUB_NON_NUTRIENT_METAL
    assert r("CHEBI:60240")["subclass"] == V.SUB_GENERIC_METAL
    assert r("CHEBI:66914")["subclass"] == V.SUB_UNCLASSIFIED  # UDP-galactose is a substrate, not a family
    assert r("CHEBI:28061")["family"] == "galactose"  # alpha-D-galactose through is_a


def test_precursor_family(resolver, chebi):
    assert rules.precursor_family("CHEBI:66914", chebi.closure("CHEBI:66914")) == "galactose"
    assert rules.precursor_family("CHEBI:57273", chebi.closure("CHEBI:57273")) == "fucose"
    assert rules.precursor_family("CHEBI:58885", chebi.closure("CHEBI:58885")) is None  # UDP-glucose excluded


def test_intervention_family_synonyms():
    f = rules.intervention_family
    assert f("L-fucose") == "fucose"
    assert f("manganese sulfate") == "manganese"
    assert f("Manganese (Mn2+)") == "manganese"
    assert f("pyridoxine (vitamin B6)") == "vitamin_B6"
    assert f("D-galactose") == "galactose"
    assert f("ribitol") == "ribitol"
    assert f("uridine") == "uridine"
    assert f("empagliflozin") is None
    assert f("epalrestat") is None


def test_gene_map_columns_are_restricted():
    row = read_gene_map()[0]
    assert set(row) == {
        "gene",
        "mechanism_label",
        "inheritance",
        "pathway_category",
        "uniprot_accession",
        "normal_protein_function",
        "compartment",
        "desired_therapeutic_direction",
    }
    with open(GENE_MAP, newline="", encoding="utf-8") as fh:
        assert len(list(csv.DictReader(fh))) == 209
