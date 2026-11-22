#!/usr/bin/env python3
"""Map PMM2 pathogenic variants onto the crystal structures and describe the docking pockets.

Inputs: UniProt O15305 natural variants (data/raw/uniprot/O15305.json), PDB 7O0C (apo wild type) and 7O4G (Glc-1,6-P2 soaked), AlphaFold model v6.
Outputs: benchmark/structures/pmm2_variant_map.csv, pmm2_pockets.csv, alphafold_vs_crystal.csv
Literature annotations (Segovia-Falquina 2022, Table 1 and Table 2) are typed in below with the page of the open text they come from.
Run from the task directory: .venv/bin/python -I scripts/pmm2_variant_map.py
"""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import structlib as S  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "benchmark", "structures")
THREE = {"A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS", "E": "GLU", "Q": "GLN", "G": "GLY", "H": "HIS", "I": "ILE", "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
         "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL"}

# Segovia-Falquina 2022, Table 1 (proposed damaging effect) and Table 2 (delta Tm in C versus wild type; residual activity of pure protein, % of wild type).
SEGOVIA = {
    "T18S": ("core", "keeps the H-bond with the beta1-alpha1 loop that coordinates the catalytic Mg2+; loses hydrophobic contacts", -2.92, 99.36),
    "Y64C": ("core", "leaves a void in the hydrophobic core and sets a polar group there", -7.16, 8.06),
    "D65G": ("core", "loss of electrostatic network between secondary elements; no protein expressed", None, None),
    "N216D": ("core", "Asn contacts the water of the catalytic Mg2+; negative charge interferes with phosphate transfer", 2.09, 2.94),
    "T226S": ("core", "coordinates the structural Mg2+", -5.04, 55.6),
    "V231M": ("core", "hydrophobic core; steric hindrance by Met; aggregates", -6.0, 18.44),
    "T237K": ("core", "H-bond with the Mg2+-coordinating loop; Lys causes steric hindrance; no protein expressed", None, None),
    "Y102C": ("cap", "hydrophobic contacts between helices alpha4 and alpha6", -2.26, 43.3),
    "Y106F": ("cap", "hydrophobic contacts, phenolic oxygen exposed", -5.58, 38.5),
    "V129M": ("cap", "faces the hydrophobic cap interior; may affect Asn128-substrate interaction", -4.69, 46.28),
    "E139K": ("cap", "N-capping of helix alpha5", -4.68, 7.35),
    "I153T": ("cap", "hydrophobic cap interior", -7.28, 8.37),
    "V158A": ("cap", "hydrophobic cap interior; void", -5.58, 63.84),
    "F183S": ("cap", "may interact with the core domain upon subunit closure", -3.78, 2.07),
    "E93A": ("dimer interface", "salt bridge with Arg116 across the dimer interface", -7.98, 3.6),
    "A108V": ("dimer interface", "helix alpha4 projects to the other subunit; steric hindrance", -5.19, 36.86),
    "P113L": ("dimer interface", "sharp turn between alpha4 and beta6 elements of dimerisation", -8.39, 19.2),
    "F119L": ("dimer interface", "central in the dimerisation interface; coordinates the Cl- ion; hydrophobic contacts", -10.75, 4.95),
    "I120T": ("dimer interface", "central in the dimerisation interface; binds the Cl- ion; no protein expressed", None, None),
}
# compound VIII effect at 200 uM (Segovia-Falquina 2022, Results 3.5)
CVIII = {"E93A": "about +10 C", "Y102C": "about +10 C", "F119L": "+11.1 C (39.57 -> 50.68 C)", "Y106F": "Tm similar to or above wild type", "F115L(mouse)": "+3.77 to +4.06 C"}
MAX_PRINT = None


def residue_atoms(st, chain, num):
    for ch in st[0]:
        if ch.name == chain:
            for r in ch:
                if r.seqid.num == num and r.name in S.MAX_ASA:
                    return [np.array([a.pos.x, a.pos.y, a.pos.z]) for a in r if a.element.name != "H"], r.name
    return [], None


def main():
    d = json.load(open(os.path.join(ROOT, "data", "raw", "uniprot", "O15305.json")))
    uni = []
    for f in d["features"]:
        if f["type"] == "Natural variant" and f["location"]["start"]["value"] == f["location"]["end"]["value"]:
            ab = f.get("alternativeSequence", {})
            if ab.get("alternativeSequences"):
                uni.append((f["location"]["start"]["value"], ab["originalSequence"], ab["alternativeSequences"][0], f.get("description", "")))
    apo = S.read_structure(os.path.join(ROOT, "data", "raw", "pdb_pmm2", "7O0C.pdb"))
    holo = S.read_structure(os.path.join(ROOT, "data", "raw", "pdb_pmm2", "7O4G.pdb"))
    # solvent accessibility in the dimer and in each isolated subunit (7O0C, apo)
    dimer = S.chain_residue_sasa(apo, ("A", "B"), ("A", "B"))
    mono = {cn: S.chain_residue_sasa(apo, (cn,), (cn,)) for cn in ("A", "B")}
    g16 = S.ligand_atoms(holo, "A", "G16")
    mg = {}
    for cn in ("A", "B"):
        mg[cn] = [np.array([a.pos.x, a.pos.y, a.pos.z]) for ch in apo[0] if ch.name == cn for r in ch if r.name == "MG" for a in r]
    cl = [np.array([a.pos.x, a.pos.y, a.pos.z]) for ch in apo[0] for r in ch if r.name == "CL" for a in r]
    rows = []
    seen = set()
    entries = [(n, w, m, desc) for n, w, m, desc in uni] + [(int(k[1:-1]), k[0], k[-1], "Segovia-Falquina 2022") for k in SEGOVIA if not k.startswith("F115")]
    for num, wt, mut, desc in entries:
        key = f"{wt}{num}{mut}"
        if key in seen:
            continue
        seen.add(key)
        rec = {"variant": key, "position": num, "wild_type": wt, "mutant": mut, "uniprot_or_source": desc[:80]}
        sa_a = dimer.get(("A", num, THREE[wt]))
        sa_b = dimer.get(("B", num, THREE[wt]))
        m_a = mono["A"].get(("A", num, THREE[wt]))
        m_b = mono["B"].get(("B", num, THREE[wt]))
        mx = S.MAX_ASA[THREE[wt]]
        if sa_a is None:
            rec["note"] = "residue not in 7O0C chain A"
            rows.append(rec)
            continue
        rec["rel_sasa_dimer_A"] = round(sa_a / mx, 2)
        rec["rel_sasa_dimer_B"] = round(sa_b / mx, 2)
        rec["delta_sasa_dimerisation_A2"] = round((m_a - sa_a + m_b - sa_b) / 2, 1)
        rec["interface_residue"] = bool(rec["delta_sasa_dimerisation_A2"] > 10)
        atoms, _ = residue_atoms(apo, "A", num)
        atoms = np.array(atoms)
        rec["domain_residue_ranges"] = "cap" if 86 <= num <= 185 else "core"
        rec["min_dist_to_G16_A"] = round(float(np.linalg.norm(atoms[:, None, :] - g16[None, :, :], axis=2).min()), 1) if len(g16) else None
        rec["lines_G16_site_5A"] = bool(rec["min_dist_to_G16_A"] is not None and rec["min_dist_to_G16_A"] <= 5.0)
        rec["min_dist_to_Mg_A"] = round(float(min(np.linalg.norm(atoms - m, axis=1).min() for m in mg["A"])), 1) if mg["A"] else None
        rec["min_dist_to_Cl"] = round(float(min(np.linalg.norm(atoms - c, axis=1).min() for c in cl)), 1) if cl else None
        sv = SEGOVIA.get(f"{wt}{num}{mut}")
        if sv:
            rec["segovia_domain"], rec["segovia_proposed_effect"], rec["segovia_dTm_C"], rec["segovia_residual_activity_pct"] = sv
        rec["compound_VIII_effect_200uM"] = CVIII.get(f"{wt}{num}{mut}", "")
        rows.append(rec)
    df = pd.DataFrame(rows).sort_values("position")
    df.to_csv(os.path.join(OUT, "pmm2_variant_map.csv"), index=False)
    pd.set_option("display.width", 250)
    key = df[df.variant.isin(["F119L", "R141H", "D65Y", "V231M", "P113L", "T237M", "V129M", "E139K", "R123Q", "I120T", "E93A", "N216I", "F183S", "R162W", "C241S", "V44A"])]
    print(key[["variant", "rel_sasa_dimer_A", "delta_sasa_dimerisation_A2", "interface_residue", "min_dist_to_G16_A", "min_dist_to_Mg_A", "min_dist_to_Cl", "segovia_domain"]].to_string(index=False))

    # pockets of the apo dimer (strict thresholds)
    pockets = S.detect_pockets(apo, chains=("A", "B"), include_metals=("MG",), min_clear=3.2, bur_cut=0.62, min_points=15)
    prow = []
    for i, p in enumerate(pockets):
        prow.append({"pocket": i, "volume_A3": round(p["volume_A3"], 0), "mean_buriedness": round(p["mean_buriedness"], 2), "centroid_x": round(p["centroid"][0], 1), "centroid_y": round(p["centroid"][1], 1),
                     "centroid_z": round(p["centroid"][2], 1), "n_lining": len(p["lining"]), "lining_chain_A": p["residues_per_chain"].get("A", 0), "lining_chain_B": p["residues_per_chain"].get("B", 0),
                     "lining_residues": " ".join(f"{c}:{r}{n}" for n, r, c in p["lining"][:60])})
    pd.DataFrame(prow).to_csv(os.path.join(OUT, "pmm2_pockets.csv"), index=False)
    print(pd.DataFrame(prow)[["pocket", "volume_A3", "mean_buriedness", "centroid_x", "centroid_y", "centroid_z", "lining_chain_A", "lining_chain_B"]].to_string(index=False))

    # AlphaFold model versus crystal: C-alpha RMSD of core and cap after separate superposition, and mean pLDDT at variant positions
    af = S.read_structure(os.path.join(ROOT, "data", "raw", "alphafold", "AF-O15305-F1-model_v6.pdb"))
    afca = S.chain_ca(af, "A")
    plddt = {}
    for ch in af[0]:
        for r in ch:
            for a in r:
                if a.name == "CA":
                    plddt[r.seqid.num] = a.b_iso
    rows = []
    for label, ref, chain in (("7O0C chain A (apo, closed-like)", apo, "A"), ("7O0C chain B (apo, open-like)", apo, "B"), ("7O4G chain A (Glc-1,6-P2)", holo, "A")):
        cr = S.chain_ca(ref, chain)
        for dom, rng in (("core", list(range(5, 82)) + list(range(189, 247))), ("cap", list(range(86, 186)))):
            common = [n for n in rng if n in afca and n in cr]
            P = np.array([afca[n][1] for n in common])
            Q = np.array([cr[n][1] for n in common])
            R, t, rmsd = S.kabsch(P, Q)
            rows.append({"crystal": label, "domain": dom, "n_ca": len(common), "ca_rmsd_A": round(rmsd, 2)})
    df_af = pd.DataFrame(rows)
    df_af["mean_pLDDT_all"] = round(float(np.mean(list(plddt.values()))), 1)
    df_af.to_csv(os.path.join(OUT, "alphafold_vs_crystal.csv"), index=False)
    print(df_af.to_string(index=False))


if __name__ == "__main__":
    main()
