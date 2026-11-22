"""Every active has provenance, and every quote occurs in the cached open text of its source."""
import os

import pandas as pd
import pytest

from build_actives import quote_in_source, ROOT

ACTIVES = pd.read_csv(os.path.join(ROOT, "benchmark", "actives.csv"), dtype=str)
EXTERNAL = pd.read_csv(os.path.join(ROOT, "benchmark", "external_actives.csv"), dtype=str)


def text_file_of_pmm2(row):
    pmid = row["source_pmid"]
    return {"35789514": "segovia2022.txt", "31454904": "PMC6747070.txt", "24498599": "PMC3893156.txt", "34859900": "briso2022.txt", "31636082": "PMC6899038.txt",
            "32222543": "vilas2020.txt", "": "EP3275863A1.txt"}[pmid if pmid != "nan" else ""]


@pytest.mark.parametrize("idx", range(len(ACTIVES)))
def test_pmm2_row_has_provenance_and_quote(idx):
    r = ACTIVES.iloc[idx].fillna("")
    assert r["source_doi"] and r["source_location"] and r["smiles_derivation"] and r["assay"]
    assert r["quote_verified_in_open_text"] == "yes"
    assert quote_in_source(r["quote"], text_file_of_pmm2(r))


@pytest.mark.parametrize("idx", range(len(EXTERNAL)))
def test_external_row_has_provenance_and_quote(idx):
    r = EXTERNAL.iloc[idx]
    assert r["source_pmid"] and r["source_doi"] and r["pdb_entry"] and r["pdb_ligand_code"]
    fname = f"abs_{r['source_pmid']}.txt"
    if r["source_pmid"] == "38559739":
        fname = "PMC10976572.txt"
    if r["source_pmid"] == "34885805":
        fname = "PMC8659197.txt"
    assert quote_in_source(r["quote"], fname)


def test_primary_counts_match_the_protocol():
    assert (ACTIVES.role == "pmm2_primary").sum() == 8
    assert (ACTIVES.role == "pmm2_secondary").sum() == 1
    assert (EXTERNAL.role == "external_primary").sum() == 18
    assert (EXTERNAL.role == "external_secondary").sum() == 2
    assert EXTERNAL.target.nunique() == 5


def test_smiles_parse_and_inchikeys_are_unique_within_primary_sets():
    from rdkit import Chem

    for smi in list(ACTIVES.smiles_standardized) + list(EXTERNAL.smiles_standardized):
        assert Chem.MolFromSmiles(smi) is not None
    prim = ACTIVES[ACTIVES.role == "pmm2_primary"]
    assert prim.inchikey.is_unique
