"""Donor loading: the classes are derived from two files of version 3, the disqualifications follow the protocol, and only transporters reach the main list.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import pandas as pd

V5 = Path(__file__).resolve().parents[1]
FOLDER = V5 / "methods" / "donor_augmentation_v5"
sys.path.insert(0, str(V5 / "shared"))
sys.path.insert(0, str(V5 / "methods" / "curation_v5"))
sys.path.insert(0, str(FOLDER))
import build_donor_pairs_v5 as donor  # noqa: E402
import io_v5  # noqa: E402


def pairs() -> pd.DataFrame:
    return pd.read_csv(FOLDER / "donor_pairs_v5.csv", dtype=str).fillna("")


def test_the_family_of_a_nucleotide_sugar_and_of_a_free_sugar_is_read_from_its_name():
    assert donor.nucleotide_sugar_family("UDP-alpha-D-galactose(2-)") == "galactose"
    assert donor.nucleotide_sugar_family("UDP-N-acetyl-alpha-D-galactosamine(2-)") == "n_acetylgalactosamine"
    assert donor.nucleotide_sugar_family("UDP-N-acetyl-alpha-D-glucosamine(2-)") == "n_acetylglucosamine"
    assert donor.nucleotide_sugar_family("GDP-beta-L-fucose(2-)") == "fucose" and donor.nucleotide_sugar_family("GDP-alpha-D-mannose(2-)") == "mannose"
    assert donor.nucleotide_sugar_family("CMP-N-acetyl-beta-neuraminate") == "sialic_acid" and donor.nucleotide_sugar_family("CDP-ribitol") == "ribitol"
    assert donor.nucleotide_sugar_family("alpha-D-galactose") == "" and donor.nucleotide_sugar_family("UDP(3-)") == ""
    assert donor.free_sugar_family("alpha-D-galactose 1-phosphate(2-)") == "galactose" and donor.free_sugar_family("beta-L-fucose") == "fucose"
    assert donor.free_sugar_family("N-acetyl-D-glucosamine") == "n_acetylglucosamine" and donor.free_sugar_family("UDP-alpha-D-galactose") == ""
    assert donor.free_sugar_family("a globoside Gb4Cer") == ""


def test_the_route_of_a_family_is_read_from_the_participants_of_a_reaction():
    rows = [
        ("GENEK", "alpha-D-galactose", "substrate", "R1"), ("GENEK", "alpha-D-galactose 1-phosphate(2-)", "product", "R1"),     # a kinase: on the route
        ("GENET", "UDP-alpha-D-galactose", "substrate", "R2"), ("GENET", "N-acetyl-D-glucosamine", "substrate", "R2"),            # a transferase with a neutral acceptor: not
        ("GENEH", "alpha-D-mannose", "product", "R3"), ("GENEH", "a glycan", "substrate", "R3"),                                # a glycosidase that releases a sugar: not
        ("GENEM", "alpha-D-mannose 1-phosphate(2-)", "both", "R4"),                                                            # a sugar phosphate: on the route
    ]
    frame = pd.DataFrame(rows, columns=["gene", "chebi_name", "side", "rhea"])
    route = donor.activation_route_families(frame)
    assert route["GENEK"] == {"galactose"} and route["GENEM"] == {"mannose"}
    assert "GENET" not in route and "GENEH" not in route
    assert route["GALE"] == {"galactose"}, "the epimerase of the Leloir route comes from the curated supplement"


def test_the_pairs_follow_the_protocol():
    d = pairs()
    assert set(d["class"]) == {"transporter", "transferase", "route_or_regulator_gene"}
    shown = d[d["shown_in_main_list"] == "True"]
    assert set(shown["class"]) == {"transporter"} and (shown["status"] == "candidate").all(), "only transporter donor loading reaches the main list"
    assert {("SLC35A2", "galactose"), ("SLC35C1", "6-deoxy-L-galactose")} <= set(zip(shown["gene"], shown["precursor"])), "the two known successes are candidates"
    avoid = d[d["status"] == "disqualified"]
    expected = {("GALT", "galactose"), ("GALK1", "galactose"), ("GALE", "galactose"), ("GALM", "galactose"), ("PMM2", "mannose"), ("GMPPB", "mannose"),
                ("GMPPA", "mannose"), ("FCSK", "6-deoxy-L-galactose")}
    assert expected <= set(zip(avoid["gene"], avoid["precursor"])), expected - set(zip(avoid["gene"], avoid["precursor"]))
    assert ("GMPPA", "regulator_of_donor_pathway") in set(zip(avoid["gene"], avoid["reasons"]))
    dominant = avoid[avoid["reasons"].str.contains("dominant_or_gain_of_function")]
    assert len(dominant) >= 3 and ((dominant["inheritance"] == "ad") | dominant["inheritance"].str.startswith("MONOALLELIC") | (dominant["gene"] == "GNE")).all()
    gfuse = d[d["gene"] == "GFUS"]
    assert (gfuse["status"] == "candidate").all() and "6-deoxy-L-galactose" in set(gfuse["precursor"]), "fucose stays open for GFUS because the salvage route bypasses it"
    assert (d.loc[d["status"] == "disqualified", "reasons"] != "").all() and (d.loc[d["status"] == "candidate", "reasons"] == "").all()
    assert 40 <= (d["class"] == "transferase").sum() <= 70, "about 50 pairs of transferases"


def test_a_note_of_version_3_travels_with_its_pair_and_the_summary_is_tied_to_the_inputs():
    d = pairs()
    note = d[(d["gene"] == "SLC35D1") & (d["precursor"] == "galactose")]["note"]
    assert (note.str.contains("weak substrate")).all() and len(note) >= 1
    assert d[(d["gene"] == "SLC35A2") & (d["precursor"] == "N-acetylglucosamine")]["note"].str.contains("Sources conflict").all()
    summary = json.loads((FOLDER / "run_summary.json").read_text(encoding="utf-8"))
    for name, digest in summary["inputs"].items():
        path = next(p for p in (donor.KINDS, donor.PARTICIPANTS, donor.FORMS, donor.UNIVERSE, donor.CDG_GENES, donor.LIB_NUTRIENT, donor.LIB_DRUG) if p.name == name)
        assert io_v5.sha256_file(path) == digest, f"{name} changed after the pairs were built"
    assert summary["shown_in_main_list"] == int((d["shown_in_main_list"] == "True").sum())
    without = " ".join(summary["classes_without_library_item"])
    assert "n_acetylgalactosamine" in without and "glucuronic_acid" in without and "glucose" in without, "families whose free sugar is no library item are reported, not dropped silently"
    assert summary["classes"] == {"transporter": 9, "transferase": 58}


def test_the_build_is_deterministic():
    frame, _ = donor.build()
    again, _ = donor.build()
    assert frame.equals(again)
    assert frame.to_csv(index=False, lineterminator="\n").encode("utf-8") == (FOLDER / "donor_pairs_v5.csv").read_bytes()
