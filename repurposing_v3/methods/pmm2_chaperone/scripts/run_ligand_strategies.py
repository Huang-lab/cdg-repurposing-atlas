#!/usr/bin/env python3
"""Ligand-based strategies S3 (USRCAT 3-D shape and pharmacophore) and S4 (FCFP4) for every benchmark group (PROTOCOL.md section 5).

Each group is one active plus its 50 decoys.
Reference actives, leave-cluster-out (LCO, primary): primary actives of the set that are not in the cluster of the group's active
(external set: primary actives of all targets).
Leave-one-out (LOO, reported only): all other primary actives.
A query and its decoys always share one reference set.
Output: results/ligand_scores.tsv with columns set, target, active_id, mol_id, is_active, strategy, score.
Usage: .venv/bin/python -I scripts/run_ligand_strategies.py
"""
import os
import sys

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdMolDescriptors

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chemlib as C  # noqa: E402
from prepare_ligands import mol_id_of  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CONFS = os.path.join(ROOT, "data", "derived", "ligands", "confs")


def usrcat_descriptors(mol_id):
    """(n_conformers, 60) array of USRCAT descriptors computed on heavy-atom conformers, or None."""
    path = os.path.join(CONFS, f"{mol_id}.sdf")
    if not os.path.exists(path):
        return None
    out = []
    for m in Chem.SDMolSupplier(path, removeHs=False):
        if m is None:
            continue
        mh = Chem.RemoveHs(m)
        if mh.GetNumAtoms() < 3:
            continue
        try:
            out.append(list(rdMolDescriptors.GetUSRCAT(mh)))
        except Exception:
            continue
    return np.array(out) if out else None


def usr_similarity(Dq, Dr):
    """Maximum over conformer pairs of 1 / (1 + sum |a - b| / 12), the RDKit GetUSRScore with default weights."""
    d = np.abs(Dq[:, None, :] - Dr[None, :, :]).sum(axis=2) / 12.0
    return float((1.0 / (1.0 + d)).max())


def main():
    act = pd.read_csv(os.path.join(ROOT, "benchmark", "actives.csv"), dtype=str)
    ext = pd.read_csv(os.path.join(ROOT, "benchmark", "external_actives.csv"), dtype=str)
    dec = pd.read_csv(os.path.join(ROOT, "benchmark", "decoys.csv"), dtype=str)
    cl = pd.read_csv(os.path.join(ROOT, "benchmark", "clusters.csv"), dtype=str).set_index("active_id")
    groups = []  # (set, target, active_id, role, smiles)
    for _, r in act[act.role.isin(["pmm2_primary", "pmm2_secondary"])].iterrows():
        groups.append(("pmm2", "PMM2", r["active_id"], r["role"], r["smiles_standardized"]))
    for _, r in ext.iterrows():
        groups.append(("external", r["target"], r["ext_id"], r["role"], r["smiles_standardized"]))
    smiles_of = {g[2]: g[4] for g in groups}
    primary = {"pmm2": [g[2] for g in groups if g[0] == "pmm2" and g[3] == "pmm2_primary"], "external": [g[2] for g in groups if g[0] == "external" and g[3] == "external_primary"]}

    # descriptors and fingerprints for every molecule used
    cache_d, cache_f = {}, {}

    def info(smi):
        mid = mol_id_of(smi)
        if mid not in cache_d:
            cache_d[mid] = usrcat_descriptors(mid)
            cache_f[mid] = C.fcfp4(C.standardize(smi))
        return mid

    rows = []
    for gset, target, aid, role, smi in groups:
        members = [(aid, smi, True)] + [(f"{aid}_d{int(r['decoy_rank'])}", r["smiles_standardized"], False) for _, r in dec[dec.active_id == aid].iterrows()]
        cluster = cl.loc[aid, "cluster"]
        refs = {
            "lco": [x for x in primary[gset] if cl.loc[x, "cluster"] != cluster],
            "loo": [x for x in primary[gset] if x != aid],
        }
        for variant, ref_ids in refs.items():
            ref_info = [info(smiles_of[x]) for x in ref_ids]
            for cid, qsmi, is_act in members:
                qm = info(qsmi)
                s2d = max((DataStructs.TanimotoSimilarity(cache_f[qm], cache_f[r]) for r in ref_info), default=0.0)
                s3d = 0.0
                if cache_d[qm] is not None:
                    s3d = max((usr_similarity(cache_d[qm], cache_d[r]) for r in ref_info if cache_d[r] is not None), default=0.0)
                for strat, val in (("lig3d_" + variant, s3d), ("lig2d_" + variant, s2d)):
                    rows.append((gset, target, aid, qm, is_act, strat, val, len(ref_ids)))
    out = pd.DataFrame(rows, columns=["set", "target", "active_id", "mol_id", "is_active", "strategy", "score", "n_references"])
    out.to_csv(os.path.join(ROOT, "results", "ligand_scores.tsv"), sep="\t", index=False)
    print("rows:", len(out), "| groups:", len(groups), "| molecules with descriptors:", sum(v is not None for v in cache_d.values()), "of", len(cache_d))
    print(out.groupby(["set", "strategy"]).n_references.agg(["min", "max"]))


if __name__ == "__main__":
    main()
