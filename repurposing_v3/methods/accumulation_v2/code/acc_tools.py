"""Small helpers shared by exploration and the screen."""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))


def sym_gpr(system, j):
    return re.sub(r"ENSG\d+", lambda m: system["sym_of"].get(m.group(0), m.group(0)), system["rxn_gpr"][j])


def rxn_str(system, j, with_flux=None):
    S = system["S"].tocsc()
    idx = S.indices[S.indptr[j]:S.indptr[j + 1]]
    val = S.data[S.indptr[j]:S.indptr[j + 1]]
    lhs, rhs = [], []
    for i, c in zip(idx, val):
        nm = f"{system['met_name'][i]}[{system['met_comp'][i]}]"
        t = nm if abs(abs(c) - 1) < 1e-9 else f"{abs(c):g} {nm}"
        (lhs if c < 0 else rhs).append(t)
    lb, ub = system["lb"][j], system["ub"][j]
    arrow = "<=>" if lb < 0 < ub else ("-->" if ub > 0 else "<--")
    s = f"{' + '.join(lhs)} {arrow} {' + '.join(rhs)}"
    extra = f"  v={with_flux:.4g}" if with_flux is not None else ""
    return f"{system['rxn_ids'][j]} [{system['rxn_subsystem'][j]}] {s} (GPR: {sym_gpr(system, j)}){extra}"


def met_reactions(system, mi):
    S = system["S"].tocsr()
    return S.indices[S.indptr[mi]:S.indptr[mi + 1]], S.data[S.indptr[mi]:S.indptr[mi + 1]]


def find_mets(system, pattern, comp=None):
    pat = re.compile(pattern, re.I)
    return [i for i, nm in enumerate(system["met_name"]) if pat.search(nm) and (comp is None or system["met_comp"][i] == comp)]
