"""Lightweight LP system of the frozen extended model (arrays only), plus annotations for the accumulation module.

The cobra model (build/cdgx_primary.pkl, sha256 in data/model/EXTENSION_FROZEN.json) is read once; everything the
accumulation screen needs is frozen into plain numpy / scipy arrays and dictionaries (build/acc_system.pkl) so that worker
processes start in seconds and no cobra object is needed in the loops.

K_SINK extra zero columns are appended to S: the temporary sink columns of the accumulation test (one candidate each).
"""
from __future__ import annotations

import csv
import hashlib
import pickle
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import protocol_v2 as P2  # noqa: E402

BUILD = ROOT / "build"
DATA = ROOT / "data"
SHARED = ROOT.parent / "shared"
PICKLE_IN = BUILD / "cdgx_primary.pkl"
SYSTEM_PKL = BUILD / "acc_system.pkl"
K_SINK = 48


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _gene_symbols():
    ens2sym = {}
    for r in csv.DictReader(open(DATA / "humangem_v2.1.1" / "genes.tsv", encoding="utf-8"), delimiter="\t"):
        ens2sym[r["genes"]] = r["geneSymbols"]
    # the frozen universe (HGNC current symbols, for example GBA1) takes precedence over the model's own symbol
    uni = {}
    with open(SHARED / "library_v2" / "gene_universe.csv", newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["ensembl_gene_id"]:
                uni[r["ensembl_gene_id"]] = r["hgnc_symbol"]
    return ens2sym, uni


def build():
    model = pickle.load(open(PICKLE_IN, "rb"))
    P2.apply_medium_cobra(model, None)
    rxns = list(model.reactions)
    mets = list(model.metabolites)
    midx = {m.id: i for i, m in enumerate(mets)}
    ridx = {r.id: j for j, r in enumerate(rxns)}
    rows, cols, vals = [], [], []
    for j, r in enumerate(rxns):
        for m, c in r.metabolites.items():
            rows.append(midx[m.id]); cols.append(j); vals.append(float(c))
    n = len(rxns)
    S = sp.csc_matrix((vals, (rows, cols)), shape=(len(mets), n + K_SINK))     # last K_SINK columns = temporary sinks
    lb = np.append(np.array([r.lower_bound for r in rxns], float), np.zeros(K_SINK))
    ub = np.append(np.array([r.upper_bound for r in rxns], float), np.zeros(K_SINK))
    ens2sym, uni = _gene_symbols()
    gene_strict, gene_gprko = {}, {}
    for g in model.genes:
        gene_strict[g.id] = sorted(ridx[r.id] for r in g.reactions)
        gene_gprko[g.id] = sorted(ridx[r.id] for r in g.reactions if not r.gpr.eval(knockouts={g.id}))
    sym_of = {g.id: (uni.get(g.id) or ens2sym.get(g.id) or g.id) for g in model.genes}
    exch = {}                                  # extracellular metabolite id -> exchange column
    for j, r in enumerate(rxns):
        if len(r.metabolites) == 1:
            m = list(r.metabolites)[0]
            if m.compartment == "e" and r.id != "MAR10024":
                exch[m.id] = j
    system = dict(
        S=S, lb=lb, ub=ub, n=n, k_sink=K_SINK,
        rxn_ids=[r.id for r in rxns], rxn_name=[r.name for r in rxns], rxn_subsystem=[r.subsystem for r in rxns],
        rxn_gpr=[r.gene_reaction_rule for r in rxns], rxn_genes=[tuple(sorted(g.id for g in r.genes)) for r in rxns],
        met_ids=[m.id for m in mets], met_name=[m.name for m in mets], met_comp=[m.compartment for m in mets],
        met_formula=[m.formula or "" for m in mets],
        ridx=ridx, midx=midx, biomass_col=ridx[P2.BIOMASS_RXN],
        gene_strict=gene_strict, gene_gprko=gene_gprko, sym_of=sym_of,
        sym2ens={v: k for k, v in sym_of.items()}, exch_col=exch,
        medium={k: v for k, v in P2.MEDIUM.items()},
        model_sha256=sha256(PICKLE_IN),
    )
    return system


def get_system(rebuild=False):
    if SYSTEM_PKL.exists() and not rebuild:
        return pickle.load(open(SYSTEM_PKL, "rb"))
    s = build()
    with open(SYSTEM_PKL, "wb") as f:
        pickle.dump(s, f, protocol=pickle.HIGHEST_PROTOCOL)
    return s


if __name__ == "__main__":
    import time
    t = time.time()
    s = get_system(rebuild=True)
    print("built", s["S"].shape, "genes", len(s["gene_strict"]), "exchanges", len(s["exch_col"]), f"{time.time()-t:.0f}s")
