"""Minimal reader of AlphaFold DB models (PDB format) and residue-to-site distances.

AlphaFold models carry no ligands, so the distance used is the minimum heavy-atom distance
between a variant residue and any annotated binding residue of the ligand.
The B-factor column of an AlphaFold model holds pLDDT.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np


def read_model(path: Path) -> dict[int, dict]:
    """residue number -> {'aa3': str, 'xyz': ndarray (n, 3), 'plddt': float} for chain A heavy atoms."""
    res: dict[int, dict] = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            element = line[76:78].strip() or line[12:16].strip()[0]
            if element == "H":
                continue
            num = int(line[22:26])
            x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
            d = res.setdefault(num, {"aa3": line[17:20], "xyz": [], "plddt": float(line[60:66])})
            d["xyz"].append((x, y, z))
    for d in res.values():
        d["xyz"] = np.asarray(d["xyz"], dtype=float)
    return res


def min_distance_to_site(model: dict[int, dict], residue: int, site: set[int]) -> float | None:
    """Minimum heavy-atom distance (angstrom) from residue to the closest residue of site (0 if inside)."""
    if residue in site:
        return 0.0
    if residue not in model:
        return None
    a = model[residue]["xyz"]
    best = None
    for s in site:
        if s not in model:
            continue
        b = model[s]["xyz"]
        d = float(np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)).min())
        best = d if best is None else min(best, d)
    return best


def residues_near_site(model: dict[int, dict], site: set[int], cutoff: float) -> set[int]:
    """All residues of the model within cutoff of the site (including the site residues)."""
    out = set(s for s in site if s in model)
    site_xyz = [model[s]["xyz"] for s in site if s in model]
    if not site_xyz:
        return out
    sx = np.vstack(site_xyz)
    for num, d in model.items():
        if num in out:
            continue
        dist = np.sqrt(((d["xyz"][:, None, :] - sx[None, :, :]) ** 2).sum(-1)).min()
        if dist <= cutoff:
            out.add(num)
    return out
