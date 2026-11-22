"""Known-answer docking case: the natural activator alpha-Glc-1,6-P2 redocked into the PMM2 site (slow; set RUN_SLOW=1)."""
import os
import re
import subprocess

import numpy as np
import pytest
from rdkit import Chem

from build_actives import ROOT

pytestmark = pytest.mark.skipif(os.environ.get("RUN_SLOW") != "1", reason="slow: runs one Vina job")


def test_g16_redocks_inside_the_pmm2_site(tmp_path):
    import chemlib as C
    from meeko import MoleculePreparation, PDBQTWriterLegacy

    mol = C.standardize("O=P(O)(O)OC[C@H]1O[C@H](OP(=O)(O)O)[C@H](O)[C@@H](O)[C@@H]1O")
    mh, energies = C.embed_conformers(C.ionize_ph74(mol), n_confs=4, seed=C.SEED)
    best = min(range(mh.GetNumConformers()), key=lambda i: energies[i])
    m = Chem.Mol(mh, confId=best) if False else Chem.Mol(mh)
    conf = mh.GetConformer(mh.GetConformers()[best].GetId())
    m.RemoveAllConformers()
    m.AddConformer(conf, assignId=True)
    text, ok, err = PDBQTWriterLegacy.write_string(MoleculePreparation().prepare(m)[0])
    assert ok
    lig = tmp_path / "g16.pdbqt"
    lig.write_text(text)
    rec_dir = os.path.join(ROOT, "benchmark", "structures", "PMM2_P1")
    out = tmp_path / "out.pdbqt"
    cmd = ["sandbox-exec", "-f", os.path.join(ROOT, "tools", "nonet.sb"), os.path.join(ROOT, "tools", "bin", "vina"), "--receptor", os.path.join(rec_dir, "receptor.pdbqt"), "--ligand", str(lig),
           "--config", os.path.join(rec_dir, "receptor.box.txt"), "--exhaustiveness", "8", "--num_modes", "1", "--seed", "20261119", "--cpu", "1", "--out", str(out)]
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    assert res.returncode == 0
    aff = float(re.search(r"^\s+1\s+(-?\d+\.\d+)\s", res.stdout, re.M).group(1))
    assert -12 < aff < -3
    xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in out.read_text().splitlines() if l.startswith(("ATOM", "HETATM"))])
    box = {k: float(v) for k, v in (l.split(" = ") for l in open(os.path.join(rec_dir, "receptor.box.txt")).read().splitlines())}
    center = np.array([box["center_x"], box["center_y"], box["center_z"]])
    assert np.linalg.norm(xyz.mean(axis=0) - center) < 11.0  # the pose lies inside the box
