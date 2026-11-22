#!/usr/bin/env python3
"""Build property-matched decoys (50 per active) from approved and clinical-stage drugs.

Pool: Broad Drug Repurposing Hub (release 2020-03-24), clinical phase Launched, Phase 1, Phase 2, Phase 3 and the combined phases.
(shared/library_v2/L_drug.csv did not exist when this was run, so the brief's fallback is used.)
Matching properties: exact molecular weight, Crippen logP, H-bond donors, H-bond acceptors, rotatable bonds, net charge at about pH 7.4.
Constraints: ECFP4 Tanimoto <= 0.35 to every active of the set (primary, secondary and indirect PMM2 modulators for PMM2), no known PMM2 modulator,
decoys unique within a set.
Outputs: benchmark/decoys.csv, benchmark/decoy_pool.csv, benchmark/decoy_matching_report.csv
Run from the task directory: .venv/bin/python -I scripts/build_decoys.py
"""
import os
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chemlib as C  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw", "broad_repurposing_hub")
N_DECOYS = 50
SIM_MAX = 0.35
PHASES = {"Launched", "Phase 1", "Phase 2", "Phase 3", "Phase 1/Phase 2", "Phase 2/Phase 3"}
TOL = {"mw": 25.0, "logp": 0.7, "hbd": 1.0, "hba": 1.2, "rotb": 1.5, "charge": 0.5}
ALLOWED = set("H C N O S P F Cl Br I".split())
# Hexose phosphates drawn as open-chain ketoses are not caught by the ring-based rule; they are plausible PMM2 ligands and are never decoys.
MANUAL_PMM2_EXCLUDE = {"fosfructose"}


def load_pool():
    drugs = pd.read_csv(os.path.join(RAW, "repurposing_drugs_20200324.txt"), sep="\t", comment="!", dtype=str, encoding="latin-1")
    samples = pd.read_csv(os.path.join(RAW, "repurposing_samples_20200324.txt"), sep="\t", comment="!", dtype=str, encoding="latin-1")
    drugs = drugs[drugs.clinical_phase.isin(PHASES)].copy()
    samples = samples[samples.smiles.notna() & samples.pert_iname.isin(drugs.pert_iname)].copy()
    samples["slen"] = samples.smiles.str.len()
    samples = samples.sort_values(["pert_iname", "qc_incompatible", "slen"]).groupby("pert_iname", as_index=False).first()
    pool = drugs.merge(samples[["pert_iname", "smiles", "InChIKey", "pubchem_cid", "broad_id"]], on="pert_iname", how="inner")
    rows = []
    for _, r in pool.iterrows():
        mol = C.standardize(r["smiles"])
        if mol is None:
            continue
        elems = {a.GetSymbol() for a in mol.GetAtoms()}
        if not elems <= ALLOWED:
            continue
        ha = mol.GetNumHeavyAtoms()
        if ha < 6 or ha > 80:
            continue
        ion = C.ionize_ph74(mol)
        p = C.properties(mol, ion)
        rows.append({"pert_iname": r["pert_iname"], "clinical_phase": r["clinical_phase"], "hub_broad_id": r["broad_id"], "pubchem_cid": r["pubchem_cid"],
                     "smiles_standardized": C.canonical_smiles(mol), "tautomer_key": C.tautomer_key(mol), "inchikey": C.inchikey(mol),
                     "is_glycomimetic": C.is_glycomimetic(mol), "is_sugar_phosphate": C.is_sugar_phosphate(mol), "is_pah_ligand_like": C.is_pah_ligand_like(mol), **p})
    df = pd.DataFrame(rows)
    df = df.drop_duplicates("tautomer_key").reset_index(drop=True)
    df["ik14"] = df.inchikey.str[:14]
    return df


def known_modulator_keys():
    keys, names = set(), set()
    a = pd.read_csv(os.path.join(ROOT, "benchmark", "actives.csv"), dtype=str)
    for _, r in a.iterrows():
        keys.add(r["inchikey"][:14])
        names.add(re.sub(r"[^a-z0-9]", "", r["name"].lower().split("(")[0]))
    i = pd.read_csv(os.path.join(ROOT, "benchmark", "known_inactives.csv"), dtype=str)
    keys |= {k[:14] for k in i["inchikey"]}
    e = pd.read_csv(os.path.join(ROOT, "benchmark", "external_actives.csv"), dtype=str)
    ext_keys = {k[:14] for k in e["inchikey"]}
    return keys, names, ext_keys


def known_target_ligand_keys(acc):
    """InChIKey first blocks of every non-trivial ligand in the RCSB entries of a target (plausible binders are never decoys)."""
    skip = {"GOL", "EDO", "SO4", "PO4", "NAG", "BMA", "MAN", "FUC", "NA", "CL", "CA", "ZN", "MG", "K", "ACT", "PEG", "PGE", "PG4", "FMT", "TRS", "MES", "DMS", "BGC", "GLC", "IOD", "BR",
            "CIT", "EPE", "BOG", "NO3", "MPD", "NDG", "BU3", "PGO", "1PE", "P6G", "CAC", "IMD", "TAR", "SCN", "EOH", "ACE", "FLC", "HEZ", "GLY", "CO", "MN", "CU", "NI", "CD", "FE", "FE2",
            "SIA", "GAL", "A2G", "NGA", "XYP", "FUL", "BEN", "TLA", "ACY", "OGA", "NH4", "BCT", "AZI", "2PE", "TAM", "BTB", "B3P", "GAI", "BAQ", "GLN"}
    df = pd.read_csv(os.path.join(ROOT, "data", "derived", f"rcsb_ligands_{acc}.tsv"), sep="\t", dtype=str)
    df = df[~df.comp_id.isin(skip) & df.inchikey.notna()]
    return {k[:14] for k in df.inchikey}


def select_decoys(actives, pool, fps_pool, exclude_idx, sim_fps_extra=()):
    """actives: DataFrame with smiles_standardized and properties; returns dict active_id -> list of (pool index, distance)."""
    act_mols = [C.standardize(s) for s in actives.smiles_standardized]
    act_fps = [C.ecfp4(m) for m in act_mols] + list(sim_fps_extra)
    sim = C.tanimoto_matrix(fps_pool, act_fps)  # pool x actives
    max_sim = sim.max(axis=1)
    ok = (max_sim <= SIM_MAX) & ~np.isin(np.arange(len(pool)), list(exclude_idx))
    P = pool[["mw", "logp", "hbd", "hba", "rotb", "charge"]].to_numpy(float)
    tol = np.array([TOL[k] for k in ["mw", "logp", "hbd", "hba", "rotb", "charge"]])
    # scarcity order
    dist = {}
    n_ok = {}
    for aid, row in actives.iterrows():
        a = np.array([row[k] for k in ["mw", "logp", "hbd", "hba", "rotb", "charge"]], float)
        d = np.sqrt((((P - a) / tol) ** 2).sum(axis=1))
        d[~ok] = np.inf
        dist[aid] = d
        n_ok[aid] = int((d < 6.0).sum())
    order = sorted(actives.index, key=lambda i: (n_ok[i], i))
    used = set()
    chosen = {}
    for aid in order:
        d = dist[aid].copy()
        d[list(used)] = np.inf if used else d[list(used)]
        idx = np.argsort(d)[:N_DECOYS]
        idx = [int(i) for i in idx if np.isfinite(d[i])]
        chosen[aid] = [(i, float(dist[aid][i])) for i in idx]
        used |= set(idx)
    return chosen, max_sim, n_ok


def main():
    pool = load_pool()
    print("pool size:", len(pool), "| phases:", pool.clinical_phase.value_counts().to_dict())
    keys, names, ext_keys = known_modulator_keys()
    name_hit = pool.pert_iname.str.lower().str.replace(r"[^a-z0-9]", "", regex=True).isin(names)
    excl_pmm2 = set(np.where(pool.ik14.isin(keys) | name_hit | pool.is_sugar_phosphate | pool.pert_iname.isin(MANUAL_PMM2_EXCLUDE))[0])
    excl_ext = set(np.where(pool.ik14.isin(ext_keys))[0])
    ACC = {"GBA1": "P04062", "GLA": "P06280", "GAA": "P10253", "HEXA": "P06865", "PAH": "P00439"}
    excl_target = {}
    for tgt, acc in ACC.items():
        known = pool.ik14.isin(known_target_ligand_keys(acc))
        chem = pool.is_pah_ligand_like if tgt == "PAH" else pool.is_glycomimetic
        excl_target[tgt] = excl_ext | set(np.where(known | chem)[0])
    print("pool compounds removed as known PMM2 modulators:", sorted(pool.loc[list(excl_pmm2), "pert_iname"].tolist()))
    print("pool compounds that are external actives:", sorted(pool.loc[list(excl_ext), "pert_iname"].tolist()))
    print("pool flags: glycomimetic", int(pool.is_glycomimetic.sum()), "| sugar phosphate", int(pool.is_sugar_phosphate.sum()), "| PAH-ligand-like", int(pool.is_pah_ligand_like.sum()))
    print("PMM2 exclusion (sugar phosphates etc.):", sorted(pool.loc[pool.is_sugar_phosphate, "pert_iname"].tolist()))
    pool.to_csv(os.path.join(ROOT, "benchmark", "decoy_pool.csv"), index=False)
    fps_pool = [C.ecfp4(C.standardize(s)) for s in pool.smiles_standardized]

    out_rows, report = [], []

    # ---------------------------------------------------------------- PMM2: decoys for primary and secondary actives; similarity filter against every PMM2 modulator
    act = pd.read_csv(os.path.join(ROOT, "benchmark", "actives.csv"), dtype=str)
    sel = act[act.role.isin(["pmm2_primary", "pmm2_secondary"])].copy().reset_index(drop=True)
    props = []
    for s in sel.smiles_standardized:
        m = C.standardize(s)
        props.append(C.properties(m, C.ionize_ph74(m)))
    sel = pd.concat([sel, pd.DataFrame(props)], axis=1)
    extra = [C.ecfp4(C.standardize(s)) for s in act[~act.role.isin(["pmm2_primary", "pmm2_secondary"])].smiles_standardized]
    chosen, max_sim, n_ok = select_decoys(sel, pool, fps_pool, excl_pmm2, sim_fps_extra=extra)
    for i, row in sel.iterrows():
        for rank, (j, d) in enumerate(chosen[i], start=1):
            p = pool.iloc[j]
            out_rows.append({"benchmark_set": "pmm2", "target": "PMM2", "active_id": row["active_id"], "decoy_rank": rank, "decoy_name": p["pert_iname"], "clinical_phase": p["clinical_phase"],
                             "smiles_standardized": p["smiles_standardized"], "inchikey": p["inchikey"], "match_distance": round(d, 3),
                             "max_tanimoto_to_actives": round(float(max_sim[j]), 3), **{k: p[k] for k in ["mw", "logp", "hbd", "hba", "rotb", "charge"]}})
        dec = pool.iloc[[j for j, _ in chosen[i]]]
        report.append({"benchmark_set": "pmm2", "active_id": row["active_id"], "n_candidates_within_6_units": n_ok[i], "n_decoys": len(dec),
                       **{f"active_{k}": round(float(row[k]), 2) for k in ["mw", "logp", "hbd", "hba", "rotb", "charge"]},
                       **{f"decoy_mean_{k}": round(float(dec[k].mean()), 2) for k in ["mw", "logp", "hbd", "hba", "rotb", "charge"]},
                       "decoy_charge_equal_fraction": round(float((dec.charge == row["charge"]).mean()), 2)})

    # ---------------------------------------------------------------- external: per target
    ext = pd.read_csv(os.path.join(ROOT, "benchmark", "external_actives.csv"), dtype=str)
    props = []
    for s in ext.smiles_standardized:
        m = C.standardize(s)
        props.append(C.properties(m, C.ionize_ph74(m)))
    ext = pd.concat([ext, pd.DataFrame(props)], axis=1)
    all_ext_fps = [C.ecfp4(C.standardize(s)) for s in ext.smiles_standardized]
    for target, grp in ext.groupby("target"):
        grp = grp.copy()
        # decoys must be dissimilar to every external active of any target (not only their own)
        chosen, max_sim, n_ok = select_decoys(grp.reset_index(drop=True), pool, fps_pool, excl_target[target], sim_fps_extra=all_ext_fps)
        grp = grp.reset_index(drop=True)
        for i, row in grp.iterrows():
            for rank, (j, d) in enumerate(chosen[i], start=1):
                p = pool.iloc[j]
                out_rows.append({"benchmark_set": "external", "target": target, "active_id": row["ext_id"], "decoy_rank": rank, "decoy_name": p["pert_iname"], "clinical_phase": p["clinical_phase"],
                                 "smiles_standardized": p["smiles_standardized"], "inchikey": p["inchikey"], "match_distance": round(d, 3),
                                 "max_tanimoto_to_actives": round(float(max_sim[j]), 3), **{k: p[k] for k in ["mw", "logp", "hbd", "hba", "rotb", "charge"]}})
            dec = pool.iloc[[j for j, _ in chosen[i]]]
            report.append({"benchmark_set": "external", "active_id": row["ext_id"], "n_candidates_within_6_units": n_ok[i], "n_decoys": len(dec),
                           **{f"active_{k}": round(float(row[k]), 2) for k in ["mw", "logp", "hbd", "hba", "rotb", "charge"]},
                           **{f"decoy_mean_{k}": round(float(dec[k].mean()), 2) for k in ["mw", "logp", "hbd", "hba", "rotb", "charge"]},
                           "decoy_charge_equal_fraction": round(float((dec.charge == row["charge"]).mean()), 2)})
    pd.DataFrame(out_rows).to_csv(os.path.join(ROOT, "benchmark", "decoys.csv"), index=False)
    rep = pd.DataFrame(report)
    rep.to_csv(os.path.join(ROOT, "benchmark", "decoy_matching_report.csv"), index=False)
    print("decoys:", len(out_rows))
    pd.set_option("display.width", 250)
    print(rep[["benchmark_set", "active_id", "n_candidates_within_6_units", "n_decoys", "active_mw", "decoy_mean_mw", "active_logp", "decoy_mean_logp", "active_hbd", "decoy_mean_hbd", "active_charge", "decoy_mean_charge", "decoy_charge_equal_fraction"]].to_string(index=False))


if __name__ == "__main__":
    main()
