#!/usr/bin/env python3
"""Prepare the 3-D conformers of every benchmark molecule (PROTOCOL.md section 3).

For each unique standardised structure: pH 7.4 ionisation, ETKDGv3 conformers (up to 20, seed 20261119, pruning RMS 0.5 A), MMFF94 minimisation.
Output: data/derived/ligands/bench_molecules.csv and data/derived/ligands/confs/<mol_id>.sdf (explicit hydrogens, one record per conformer,
property `energy` and `conf_index`).
Usage: .venv/bin/python -I scripts/prepare_ligands.py [--set bench|library] [--workers 5]
"""
import argparse
import hashlib
import multiprocessing as mp
import os
import sys

import pandas as pd
from rdkit import Chem

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chemlib as C  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "data", "derived", "ligands")


def mol_id_of(smiles):
    return hashlib.sha1(smiles.encode()).hexdigest()[:12]


def collect_bench():
    """All structures that appear in the benchmark files, with the roles they play."""
    rows = []
    a = pd.read_csv(os.path.join(ROOT, "benchmark", "actives.csv"), dtype=str)
    for _, r in a.iterrows():
        rows.append((r["smiles_standardized"], "pmm2_active", r["active_id"], r["role"]))
    k = pd.read_csv(os.path.join(ROOT, "benchmark", "known_inactives.csv"), dtype=str)
    for _, r in k.iterrows():
        rows.append((r["smiles_standardized"], "pmm2_known_inactive", r["inactive_id"], "known_inactive"))
    e = pd.read_csv(os.path.join(ROOT, "benchmark", "external_actives.csv"), dtype=str)
    for _, r in e.iterrows():
        rows.append((r["smiles_standardized"], "external_active", r["ext_id"], r["role"]))
    d = pd.read_csv(os.path.join(ROOT, "benchmark", "decoys.csv"), dtype=str)
    for _, r in d.iterrows():
        rows.append((r["smiles_standardized"], "decoy", r["decoy_name"], r["benchmark_set"]))
    df = pd.DataFrame(rows, columns=["smiles_standardized", "kind", "label", "role"])
    return df


def work(args):
    mol_id, smiles = args
    path = os.path.join(OUT, "confs", f"{mol_id}.sdf")
    if os.path.exists(path):
        return mol_id, "cached", None
    mol = C.standardize(smiles)
    if mol is None:
        return mol_id, "standardise_failed", None
    ion = C.ionize_ph74(mol)
    mh, energies = C.embed_conformers(ion, n_confs=20, seed=C.SEED, prune_rms=0.5)
    if mh is None or mh.GetNumConformers() == 0:
        return mol_id, "embed_failed", None
    w = Chem.SDWriter(path)
    for i, conf in enumerate(mh.GetConformers()):
        mh.SetProp("energy", f"{energies[i] if i < len(energies) else float('nan'):.4f}")
        mh.SetProp("conf_index", str(i))
        mh.SetProp("mol_id", mol_id)
        mh.SetProp("smiles_ionized", Chem.MolToSmiles(ion))
        w.write(mh, confId=conf.GetId())
    w.close()
    return mol_id, "ok", mh.GetNumConformers()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="bench")
    ap.add_argument("--workers", type=int, default=5)
    args = ap.parse_args()
    os.makedirs(os.path.join(OUT, "confs"), exist_ok=True)
    if args.set == "bench":
        df = collect_bench()
        # indirect modulators too large for the descriptive docking are listed but flagged
    else:
        lib = pd.read_csv(os.path.join(ROOT, "benchmark", "decoy_pool.csv"), dtype=str)
        df = pd.DataFrame({"smiles_standardized": lib["smiles_standardized"], "kind": "library", "label": lib["pert_iname"], "role": "library"})
    df["mol_id"] = df.smiles_standardized.map(mol_id_of)
    uniq = df.drop_duplicates("mol_id")[["mol_id", "smiles_standardized"]]
    print("unique structures:", len(uniq))
    with mp.Pool(args.workers) as pool:
        res = []
        for i, r in enumerate(pool.imap_unordered(work, [(m, s) for m, s in uniq.itertuples(index=False)], chunksize=4)):
            res.append(r)
            if (i + 1) % 200 == 0:
                print(i + 1, "done", flush=True)
    status = pd.DataFrame(res, columns=["mol_id", "status", "n_confs"])
    out = df.merge(status, on="mol_id", how="left")
    out.to_csv(os.path.join(OUT, f"{args.set}_molecules.csv"), index=False)
    print(status.status.value_counts().to_dict())


if __name__ == "__main__":
    main()
