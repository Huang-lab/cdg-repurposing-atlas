"""Known-answer tests of the chemistry helpers (standardisation, ionisation, properties, chemotype rules)."""
import pytest
from rdkit import Chem

import chemlib as C


def ion(smiles):
    return C.ionize_ph74(C.standardize(smiles))


def test_standardize_keeps_largest_fragment_and_neutralises():
    m = C.standardize("CC(=O)[O-].[Na+]")
    assert Chem.MolToSmiles(m) == "CC(=O)O"


def test_ionisation_states_of_common_groups():
    assert C.net_charge(ion("CC(=O)O")) == -1  # carboxylic acid
    assert C.net_charge(ion("CNC")) == 1  # secondary amine
    assert C.net_charge(ion("O=P(O)(O)OC")) == -2  # phosphate monoester
    assert C.net_charge(ion("CS(=O)(=O)O")) == -1  # sulfonic acid
    assert C.net_charge(ion("NC(N)=N")) == 1  # guanidine
    assert C.net_charge(ion("CN(C)C(=N)NC(=N)N")) == 1  # biguanide gets one charge only
    assert C.net_charge(ion("CC(N)=O")) == 0  # amide stays neutral
    assert C.net_charge(ion("Nc1ccccc1")) == 0  # aniline stays neutral
    assert C.net_charge(ion("CC(=NO)N")) == 0  # amidoxime is not basic


def test_glucose_bisphosphate_properties():
    g16 = "O=P(O)(O)OC[C@H]1O[C@H](OP(=O)(O)O)[C@H](O)[C@@H](O)[C@@H]1O"
    m = C.standardize(g16)
    p = C.properties(m, C.ionize_ph74(m))
    assert p["charge"] == -4
    assert p["hbd"] == 7
    assert p["mw"] == pytest.approx(340.0, abs=0.1)


def test_compound_viii_properties():
    m = C.standardize("O=C(Nc1cccc(Cl)c1)N(c1ccccn1)c1ccccn1")
    p = C.properties(m, C.ionize_ph74(m))
    assert p["charge"] == 0
    assert p["mw"] == pytest.approx(324.077, abs=0.01)
    assert p["hbd"] == 1


def test_glycomimetic_and_sugar_phosphate_rules():
    assert C.is_glycomimetic(C.standardize("OC[C@H]1NC[C@H](O)[C@@H](O)[C@H]1O"))  # iminosugar
    assert C.is_glycomimetic(C.standardize("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O"))  # glucose
    assert not C.is_glycomimetic(C.standardize("CC(=O)Oc1ccccc1C(=O)O"))
    assert C.is_sugar_phosphate(C.standardize("O=P(O)(O)OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O"))
    assert not C.is_sugar_phosphate(C.standardize("Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)O)[C@@H](O)[C@H]1O"))  # nucleotide
    assert C.is_pah_ligand_like(C.standardize("NCCc1ccc(O)c(O)c1"))  # dopamine


def test_conformers_are_reproducible():
    m = C.standardize("CCOC(=O)c1ccccc1")
    a, ea = C.embed_conformers(C.ionize_ph74(m), n_confs=4, seed=C.SEED)
    b, eb = C.embed_conformers(C.ionize_ph74(m), n_confs=4, seed=C.SEED)
    assert a.GetNumConformers() == b.GetNumConformers() >= 1
    assert ea == pytest.approx(eb)


def test_tanimoto_identity_and_range():
    f = C.ecfp4(C.standardize("c1ccccc1O"))
    assert C.tanimoto_matrix([f], [f])[0, 0] == pytest.approx(1.0)
    g = C.ecfp4(C.standardize("CCCCCC"))
    assert 0.0 <= C.tanimoto_matrix([f], [g])[0, 0] < 0.3
