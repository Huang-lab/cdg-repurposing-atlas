"""Known-answer and integrity checks of the gene -> disease and drug -> library mappings."""
import csv
import os
import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
REPO = pathlib.Path(os.environ.get("REPURPOSING_ROOT", str(ROOT.parent.parent)))
WORK = ROOT / "work"


def read(path, delimiter=","):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter=delimiter))


@pytest.fixture(scope="module")
def gene_map():
    return read(WORK / "gene_disease_map.csv")


@pytest.fixture(scope="module")
def drug_map():
    return read(WORK / "drug_to_library.csv")


def test_orphadata_parse_counts():
    rows = read(WORK / "orphadata_gene_disease.tsv", "\t")
    assert len(rows) == 8503 and len({r["orpha_code"] for r in rows}) == 4245
    assert any(r["gene_symbol"] == "KIF7" and r["assoc_type"] == "Disease-causing germline mutation(s) in" for r in rows)


def test_known_answer_gene_to_disease(gene_map):
    def nodes(g):
        return {r["mondo_id"]: r["mondo_name"] for r in gene_map if r["hgnc_symbol"] == g and r["matrix_scored"] == "true"}
    assert "congenital disorder of glycosylation" in nodes("PMM2")["MONDO:0008907"].lower()
    assert "MONDO:0011257" in nodes("MPI")            # MPI-CDG
    assert "MONDO:0009288" in nodes("SLC37A4")        # glycogen storage disease Ib
    assert "MONDO:0009258" in nodes("GALT")           # classic galactosemia
    assert "MONDO:0009861" in nodes("PAH")            # phenylketonuria


def test_gene_map_integrity(gene_map):
    universe = {r["hgnc_symbol"] for r in read(REPO / "shared" / "library_v2" / "gene_universe.csv")}
    assert {r["hgnc_symbol"] for r in gene_map} <= universe
    keys = [(r["hgnc_symbol"], r["mondo_id"]) for r in gene_map]
    assert len(keys) == len(set(keys))
    assert all((int(r["n_ec_rows"]) > 0) == (r["matrix_scored"] == "true") for r in gene_map)
    attempted = {l.strip() for l in (ROOT / "results" / "universe_genes.txt").read_text().splitlines() if l.strip()}
    assert attempted == {r["hgnc_symbol"] for r in gene_map if r["matrix_scored"] == "true"}
    assert len(attempted) == 1687


def test_known_answer_drug_to_library(drug_map):
    def items(name):
        return {(r["library"], r["intervention_id"]): r["routes"] for r in drug_map if r["matrix_name"] == name}
    assert ("L_drug", "D:83") in items("Abacavir")
    assert ("L_drug", "D:3602") in items("Empagliflozin")
    assert items("Folic acid")[("L_nutr", "N:1003")].startswith("chebi_id")
    assert ("L_drug", "D:6526") in items("Miglustat") and ("L_drug", "D:5985") not in items("Miglustat")   # lucerastat is a different drug
    acarbose = [r for r in drug_map if r["matrix_name"] == "Acarbose"]
    assert acarbose and all(int(r["matrix_rows_scored"]) == 0 for r in acarbose)   # in the drug list but without any score


def test_connectivity_only_route_is_not_used(drug_map):
    assert all("conn" not in r["routes"] for r in drug_map)
    rejected = read(WORK / "drug_to_library_rejected_connectivity_only.csv")
    assert len(rejected) == 174
    assert any(r["matrix_name"] == "Doxorubicin" and r["library_name"] == "EPIRUBICIN" for r in rejected)
