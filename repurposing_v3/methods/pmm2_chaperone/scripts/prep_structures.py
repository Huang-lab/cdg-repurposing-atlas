#!/usr/bin/env python3
"""Structural inputs: PMM2 variant map, PMM2 pockets, receptors for docking, orthosteric-site check of the external actives.

Outputs (all under benchmark/structures/):
  pmm2_variant_map.csv, pmm2_pockets.csv, receptors.csv, <receptor>/receptor.pdbqt + box + prepared PDB,
  external_site_check.csv, alphafold_vs_crystal.csv
Run from the task directory: .venv/bin/python -I scripts/prep_structures.py
Receptors, reference ligands and box sizes are fixed in PROTOCOL.md section 4 (decided from structure only).
"""
import csv
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import structlib as S  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
OUT = os.path.join(ROOT, "benchmark", "structures")
os.makedirs(OUT, exist_ok=True)


def pdb_path(entry):
    for base in ("pdb_pmm2", "pdb_external"):
        for ext in ("pdb", "cif"):
            p = os.path.join(RAW, base, f"{entry}.{ext}")
            if os.path.exists(p):
                return p
    raise FileNotFoundError(entry)


# receptor name -> (entry, chains kept, reference entry, reference ligand code, box size, metals, note)
RECEPTORS = {
    "PMM2_P1": ("7O0C", ("A",), "7O4G", "G16", (22, 22, 22), ("MG",), "wild type apo dimer, subunit A (closed-like); site = Glc-1,6-P2 site"),
    "PMM2_P2": ("7O0C", ("A", "B"), None, None, (20, 20, 20), ("MG",), "wild type apo dimer; site = F119/I120/Cl- patch at the cap-cap interface"),
    "GBA1": ("6TN1", ("A",), "6YUT", "K35", (22, 22, 22), (), "unliganded recombinant GBA, 0.98 A; the eight Mg2+ ions of the entry are crystallisation ions (one sits in the active site) and are not kept"),
    "GLA": ("3HG2", ("A",), "6IBT", "H9T", (22, 22, 22), (), "alpha-Gal A with empty active site"),
    "GAA": ("5NN3", ("A",), "7P2Z", "YTW", (22, 22, 22), (), "unbound rhGAA"),
    "HEXA": ("2GJX", ("A",), "2GK1", "NGT", (22, 22, 22), (), "unbound Hex A alpha subunit"),
    "PAH": ("1J8T", ("A",), "3PAH", "XDE", (22, 22, 22), ("FE", "FE2"), "catalytic domain Fe(II), no ligand"),
}


def reference_center(name, entry, chains, ref_entry, ref_code):
    """Pocket centre: the reference ligand mapped into the receptor frame by superposing the matched residues that line it (5 A).

    For PMM2_P2 (no ligand) the centre is the midpoint of the F119 CZ atoms of chains A and B.
    """
    st = S.read_structure(pdb_path(entry))
    rec_chain = S.main_chain(st, chains[0])
    if ref_entry is None:
        pts = []
        for cn in ("A", "B"):
            for ch in st[0]:
                if ch.name == cn:
                    for r in ch:
                        if r.seqid.num == 119:
                            for a in r:
                                if a.name == "CZ":
                                    pts.append([a.pos.x, a.pos.y, a.pos.z])
        return st, rec_chain, np.mean(pts, axis=0), "midpoint of F119 CZ (chain A, chain B)", None
    ref = S.read_structure(pdb_path(ref_entry))
    res = S.local_superposition_center(ref, ref_code, st, rec_chain)
    assert res is not None, (name, ref_entry, ref_code)
    cen, moved, info = res
    score, lin, matched, ref_chain = S.best_lining(ref, ref_code, st, rec_chain)
    how = (f"centroid of {ref_code} (entry {ref_entry}, chain {info['ref_ligand_chain']}) mapped onto {entry} chain {rec_chain} by C-alpha superposition of "
           f"{info['pairs']} matched residues lining the ligand within 5 A (local RMSD {info['rmsd']:.2f} A)")
    return st, rec_chain, cen, how, lin


REF_LINING = {}


def main():
    # ------------------------------------------------------------------ receptors
    rows = []
    for name, (entry, chains, ref_entry, ref_code, box, metals, note) in RECEPTORS.items():
        st, rec_chain, center, how, ref_lining = reference_center(name, entry, chains, ref_entry, ref_code)
        chains = (rec_chain,) + tuple(c for c in chains[1:])
        REF_LINING[name] = ref_lining
        out_dir = os.path.join(OUT, name)
        res = S.prepare_receptor(name, st, chains, center, box, out_dir, metals=metals)
        # residues removed by Meeko must be far from the pocket
        ignored = res["ignored"]
        far_ok = True
        if ignored:
            bad = []
            for item in ignored[0].replace("'", "").split(","):
                item = item.strip()
                if ":" not in item:
                    continue
                cn, num = item.split(":")
                for ch in st[0]:
                    if ch.name == cn:
                        for r in ch:
                            if str(r.seqid.num) == num:
                                xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r])
                                bad.append(float(np.linalg.norm(xyz - center, axis=1).min()))
            far_ok = all(d > 15 for d in bad) if bad else True
        rows.append({"receptor": name, "entry": entry, "chains": "".join(chains), "center_x": round(center[0], 3), "center_y": round(center[1], 3), "center_z": round(center[2], 3),
                     "box": "x".join(str(b) for b in box), "center_definition": how, "metals_kept": ",".join(metals), "residues_ignored_by_meeko": ignored[0] if ignored else "",
                     "ignored_residues_far_from_pocket": far_ok, "pdbqt": os.path.relpath(res["pdbqt"], ROOT), "note": note})
        print(name, entry, center.round(2), "ignored:", ignored, far_ok)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "receptors.csv"), index=False)

    # ------------------------------------------------------------------ orthosteric-site check of the external actives
    rec = {r["receptor"]: r for r in rows}
    ext = pd.read_csv(os.path.join(ROOT, "benchmark", "external_actives.csv"), dtype=str)
    out = []
    for _, r in ext.iterrows():
        target = r["target"]
        rr = rec[target]
        rst = S.read_structure(pdb_path(rr["entry"]))
        rchain = rr["chains"][0] if rr["chains"][0] in S.amino_chain_sizes(rst) else S.main_chain(rst, "A")
        st = S.read_structure(pdb_path(r["pdb_entry"]))
        best = S.best_lining(st, r["pdb_ligand_code"], rst, rchain)
        if best is None:
            out.append({"ext_id": r["ext_id"], "target": target, "pdb_entry": r["pdb_entry"], "ligand": r["pdb_ligand_code"], "overlap_with_reference_site": np.nan, "orthosteric_site_ok": False, "note": "ligand not found"})
            continue
        score, lin, matched, chain = best
        ref_lin = REF_LINING[target]
        a = {k for k in lin}
        b = {k for k in ref_lin}
        inter = len(a & b)
        coef = inter / max(1, min(len(a), len(b)))
        out.append({"ext_id": r["ext_id"], "target": target, "pdb_entry": r["pdb_entry"], "ligand": r["pdb_ligand_code"], "ligand_chain": chain,
                    "n_lining": len(a), "n_reference_lining": len(b), "n_shared": inter, "overlap_coefficient": round(coef, 2),
                    "orthosteric_site_ok": bool(coef >= 0.5), "note": ""})
    df = pd.DataFrame(out)
    df.to_csv(os.path.join(OUT, "external_site_check.csv"), index=False)
    print(df[["ext_id", "pdb_entry", "ligand", "n_lining", "n_shared", "overlap_coefficient", "orthosteric_site_ok"]].to_string(index=False))


if __name__ == "__main__":
    main()
