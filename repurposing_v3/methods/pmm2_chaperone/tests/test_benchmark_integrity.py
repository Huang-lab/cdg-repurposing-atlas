"""Integrity of the frozen benchmark: decoys, clusters, receptors and hashes."""
import os
import subprocess
import sys

import numpy as np
import pandas as pd

import chemlib as C
from build_actives import ROOT

DEC = pd.read_csv(os.path.join(ROOT, "benchmark", "decoys.csv"), dtype={"decoy_rank": int})
ACT = pd.read_csv(os.path.join(ROOT, "benchmark", "actives.csv"), dtype=str)
EXT = pd.read_csv(os.path.join(ROOT, "benchmark", "external_actives.csv"), dtype=str)


def test_fifty_decoys_per_active():
    counts = DEC.groupby("active_id").size()
    assert (counts == 50).all()
    assert set(DEC.active_id) == set(ACT[ACT.role.isin(["pmm2_primary", "pmm2_secondary"])].active_id) | set(EXT.ext_id)


def test_decoys_are_unique_within_a_set_or_target():
    for (s, t), g in DEC.groupby(["benchmark_set", "target"]):
        assert g.inchikey.is_unique, (s, t)


def test_decoys_are_dissimilar_to_actives_and_not_actives():
    act_smiles = list(ACT[ACT.role.isin(["pmm2_primary", "pmm2_secondary"])].smiles_standardized)
    afp = [C.ecfp4(C.standardize(s)) for s in act_smiles]
    sub = DEC[DEC.benchmark_set == "pmm2"]
    dfp = [C.ecfp4(C.standardize(s)) for s in sub.smiles_standardized]
    sim = C.tanimoto_matrix(dfp, afp)
    assert sim.max() <= 0.35 + 1e-6
    keys = {k[:14] for k in ACT.inchikey}
    assert not any(k[:14] in keys for k in sub.inchikey)


def test_external_decoys_exclude_known_ligands_and_actives():
    keys = {k[:14] for k in EXT.inchikey}
    sub = DEC[DEC.benchmark_set == "external"]
    assert not any(k[:14] in keys for k in sub.inchikey)
    names = set(sub.decoy_name.str.lower())
    for banned in ("miglustat", "sapropterin", "belinostat", "duvoglustat", "castanospermine", "miglitol", "fosfructose"):
        assert banned not in names


def test_receptor_files_and_boxes():
    rec = pd.read_csv(os.path.join(ROOT, "benchmark", "structures", "receptors.csv"))
    assert set(rec.receptor) == {"PMM2_P1", "PMM2_P2", "GBA1", "GLA", "GAA", "HEXA", "PAH"}
    for _, r in rec.iterrows():
        p = os.path.join(ROOT, r["pdbqt"])
        assert os.path.getsize(p) > 10000
        coords = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(p) if l.startswith("ATOM")])
        center = np.array([r.center_x, r.center_y, r.center_z])
        half = float(str(r.box).split("x")[0]) / 2
        inside = (np.abs(coords - center) <= half).all(axis=1).sum()
        assert inside > 100  # many receptor atoms line the box
    assert rec.ignored_residues_far_from_pocket.all()


def test_all_external_actives_pass_the_orthosteric_filter():
    chk = pd.read_csv(os.path.join(ROOT, "benchmark", "structures", "external_site_check.csv"))
    assert chk.orthosteric_site_ok.all()
    assert len(chk) == len(EXT)


def test_clusters_cover_every_active():
    cl = pd.read_csv(os.path.join(ROOT, "benchmark", "clusters.csv"))
    assert set(cl.active_id) >= set(EXT.ext_id)
    assert cl[cl.role == "pmm2_primary"].cluster.nunique() == 2


def test_frozen_hashes_verify():
    res = subprocess.run([sys.executable, "-I", os.path.join(ROOT, "scripts", "freeze.py"), "verify"], capture_output=True, text=True)
    assert res.returncode == 0, res.stdout
