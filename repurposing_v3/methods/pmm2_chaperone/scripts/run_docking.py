#!/usr/bin/env python3
"""Run the pre-registered AutoDock Vina docking jobs (PROTOCOL.md sections 3 to 5).

One job = one (receptor, molecule) pair.
Ligand: lowest MMFF energy among the first 10 stored conformers of the pH 7.4 form, prepared with Meeko 0.8.0 defaults.
Vina 1.2.7 (source build), exhaustiveness 8, one mode, seed 20261119, one CPU per job, run under a sandbox that denies network access.
Results are appended to results/docking_scores.tsv and the run is resumable.
Usage: .venv/bin/python -I scripts/run_docking.py --workers 3 [--set bench|library] [--only RECEPTOR[,RECEPTOR]]
"""
import argparse
import multiprocessing as mp
import os
import re
import subprocess
import sys
import time

import pandas as pd
from rdkit import Chem

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from meeko import MoleculePreparation, PDBQTWriterLegacy  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
VINA = os.path.join(ROOT, "tools", "bin", "vina")
SANDBOX = os.path.join(ROOT, "tools", "nonet.sb")
CONFS = os.path.join(ROOT, "data", "derived", "ligands", "confs")
TMP = os.path.join(ROOT, "tmp", "dock")
SEED = 20261119
TIMEOUT = 900
EXTERNAL_TARGETS = ["GBA1", "GLA", "GAA", "HEXA", "PAH"]
SKIP_DESCRIPTIVE = {"suramin", "theasinensin A (2',2'-bisepigallocatechin digallate)"}  # too large and flexible for the descriptive docking


def best_conformer(mol_id, n_first=10):
    path = os.path.join(CONFS, f"{mol_id}.sdf")
    if not os.path.exists(path):
        return None
    sup = Chem.SDMolSupplier(path, removeHs=False)
    best, best_e = None, None
    for i, m in enumerate(sup):
        if m is None or i >= n_first:
            if i >= n_first:
                break
            continue
        try:
            e = float(m.GetProp("energy"))
        except Exception:
            e = float("inf")
        if e != e:
            e = float("inf")
        if best is None or e < best_e:
            best, best_e = m, e
    return best


def run_job(job):
    receptor, mol_id, rec_pdbqt, box, keep_pose = job[:5]
    t0 = time.time()
    work = os.path.join(TMP, receptor)
    os.makedirs(work, exist_ok=True)
    lig = os.path.join(work, f"{mol_id}.pdbqt")
    out = os.path.join(work, f"{mol_id}_out.pdbqt")
    status, aff, torsdof = "ok", float("nan"), -1
    try:
        mol = best_conformer(mol_id)
        if mol is None:
            return (receptor, mol_id, "no_conformer", aff, -1, round(time.time() - t0, 1))
        prep = MoleculePreparation()
        setups = prep.prepare(mol)
        text, ok, err = PDBQTWriterLegacy.write_string(setups[0])
        if not ok:
            return (receptor, mol_id, "meeko_failed", aff, -1, round(time.time() - t0, 1))
        with open(lig, "w") as fh:
            fh.write(text)
        m = re.search(r"TORSDOF (\d+)", text)
        torsdof = int(m.group(1)) if m else -1
        cmd = ["sandbox-exec", "-f", SANDBOX, VINA, "--receptor", rec_pdbqt, "--ligand", lig, "--config", box, "--exhaustiveness", "8", "--num_modes", "1",
               "--seed", str(SEED), "--cpu", "1", "--out", out]
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=TIMEOUT)
        mm = re.search(r"^\s+1\s+(-?\d+\.\d+)\s", res.stdout, re.M)
        if res.returncode != 0 or mm is None:
            status = "vina_failed"
        else:
            aff = float(mm.group(1))
    except subprocess.TimeoutExpired:
        status = "timeout"
    except Exception as exc:  # noqa: BLE001
        status = "error:" + type(exc).__name__
    finally:
        for p in (lig,) + (() if keep_pose else (out,)):
            if os.path.exists(p):
                os.remove(p)
    return (receptor, mol_id, status, aff, torsdof, round(time.time() - t0, 1))


def build_jobs():
    mols = pd.read_csv(os.path.join(ROOT, "data", "derived", "ligands", "bench_molecules.csv"), dtype=str)
    mid = dict(zip(mols.smiles_standardized, mols.mol_id))
    rec = pd.read_csv(os.path.join(ROOT, "benchmark", "structures", "receptors.csv"), dtype=str).set_index("receptor")
    act = pd.read_csv(os.path.join(ROOT, "benchmark", "actives.csv"), dtype=str)
    ext = pd.read_csv(os.path.join(ROOT, "benchmark", "external_actives.csv"), dtype=str)
    dec = pd.read_csv(os.path.join(ROOT, "benchmark", "decoys.csv"), dtype=str)
    kin = pd.read_csv(os.path.join(ROOT, "benchmark", "known_inactives.csv"), dtype=str)
    jobs = []
    rank_of = {}
    for _, r in dec.iterrows():
        rank_of[(r["benchmark_set"] + ("PMM2" if r["benchmark_set"] == "pmm2" else r["target"]), r["smiles_standardized"])] = int(r["decoy_rank"])

    def level_of(receptor, smi, keep):
        """Priority level of a job. Level 0: actives and the 5 closest decoys; then decoy ranks 6-10, 11-20, 21-30, 31-40, 41-50.

        The order is fixed before any docking score was inspected, so that a run stopped at any moment holds a balanced nested subset of the 50 decoys.
        """
        key = ("pmm2PMM2" if receptor.startswith("PMM2") else "external" + receptor, smi)
        rank = rank_of.get(key)
        if rank is None:
            return 0 if keep and key not in rank_of else 1
        edges = [5, 10, 20, 30, 40, 50]
        return next(i for i, e in enumerate(edges) if rank <= e)

    def add(receptor, smiles_list, pose_for_actives):
        for smi, keep in smiles_list:
            jobs.append((receptor, mid[smi], rec.loc[receptor, "pdbqt"], os.path.join(os.path.dirname(rec.loc[receptor, "pdbqt"]), "receptor.box.txt"), keep, level_of(receptor, smi, keep)))

    # PMM2: primary and secondary actives, their decoys, indirect modulators and known inactives (descriptive)
    pm = act[act.role.isin(["pmm2_primary", "pmm2_secondary"])]
    pm_smiles = [(s, True) for s in pm.smiles_standardized]
    pm_smiles += [(s, False) for s in dec[dec.benchmark_set == "pmm2"].smiles_standardized]
    desc = act[~act.role.isin(["pmm2_primary", "pmm2_secondary"]) & ~act.name.isin(SKIP_DESCRIPTIVE)]
    pm_smiles += [(s, True) for s in desc.smiles_standardized]
    pm_smiles += [(s, True) for s in kin.smiles_standardized]
    seen = set()
    for receptor in ("PMM2_P1",):
        add(receptor, [(s, k) for s, k in pm_smiles if (receptor, s) not in seen and not seen.add((receptor, s))], True)
    for tgt in EXTERNAL_TARGETS:
        g = ext[ext.target == tgt]
        sm = [(s, True) for s in g.smiles_standardized]
        sm += [(s, False) for s in dec[(dec.benchmark_set == "external") & (dec.target == tgt)].smiles_standardized]
        seen_t = set()
        add(tgt, [(s, k) for s, k in sm if s not in seen_t and not seen_t.add(s)], True)
    seen2 = set()
    add("PMM2_P2", [(s, k) for s, k in pm_smiles if s not in seen2 and not seen2.add(s)], True)
    def phase(j):
        """Queue order (fixed before any docking score of an active was inspected, see DEVIATIONS D11).

        0: PMM2 site docking to decoy depth 20 (the PMM2 half of the gate); 1: external docking to depth 10; 2: PMM2 site docking to depth 50;
        3: external to depth 30; 4: PMM2 interface docking (descriptive) to depth 10; 5: external to depth 50; 6: PMM2 interface docking to depth 50.
        """
        receptor, lvl = j[0], j[5]
        if receptor == "PMM2_P1":
            return 0 if lvl <= 2 else 2
        if receptor == "PMM2_P2":
            return 4 if lvl <= 1 else 6
        return 1 if lvl <= 1 else (3 if lvl <= 3 else 5)

    jobs.sort(key=lambda j: (phase(j), j[5], j[0]))
    return jobs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--only", default="")
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()
    jobs = build_jobs()
    if args.only:
        keep = set(args.only.split(","))
        jobs = [j for j in jobs if j[0] in keep]
    out_path = os.path.join(ROOT, "results", "docking_scores.tsv")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    done = set()
    if os.path.exists(out_path):
        d = pd.read_csv(out_path, sep="\t", dtype=str)
        done = set(zip(d.receptor, d.mol_id))
    todo = [j for j in jobs if (j[0], j[1]) not in done]
    if args.limit:
        todo = todo[: args.limit]
    print(f"jobs total {len(jobs)}, done {len(done)}, to run {len(todo)}", flush=True)
    new = not os.path.exists(out_path)
    with open(out_path, "a") as fh, mp.Pool(args.workers) as pool:
        if new:
            fh.write("receptor\tmol_id\tstatus\taffinity\ttorsdof\tseconds\n")
        for k, r in enumerate(pool.imap_unordered(run_job, todo, chunksize=1), start=1):
            fh.write("\t".join(str(x) for x in r) + "\n")
            fh.flush()
            if k % 50 == 0:
                print(k, "jobs done", time.strftime("%H:%M:%S"), flush=True)


if __name__ == "__main__":
    main()
