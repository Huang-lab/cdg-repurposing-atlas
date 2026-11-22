"""LP system for the extended model (cdgx): medium, objective columns, gene-reaction maps, HiGHS wrapper reuse.

Unlike the first program's hgem_core.build_system, no unlabelled gap-fill is added here: every uptake route of
the extended model comes from extension/patch.tsv with a route class.
"""
from __future__ import annotations

import pickle
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
sys.path.insert(0, str(ROOT / "code"))
import protocol_v2 as P2      # noqa: E402
from hgem_core import LPModel  # noqa: E402,F401  (re-exported)


def load_model(tag="primary"):
    if tag == "raw":
        return pickle.load(open(BUILD / "humangem_raw.pkl", "rb"))
    return pickle.load(open(BUILD / f"cdgx_{tag}.pkl", "rb"))


def build_system(model, medium=None, objectives=None):
    """Arrays for HiGHS: S, lb, ub plus one demand column per metabolite objective.

    objectives: list of (oid, target, class); target is a metabolite id or "RXN:<reaction id>".
    """
    from cobra import Reaction
    model = model.copy()
    P2.apply_medium_cobra(model, medium)
    if objectives is None:
        objectives, _ = P2.objective_list(model)
    obj_rxn = {}
    for oid, target, _cls in objectives:
        if target.startswith("RXN:"):
            obj_rxn[oid] = target[4:]
            continue
        rid = "DM_" + oid
        rx = Reaction(rid)
        rx.add_metabolites({model.metabolites.get_by_id(target): -1.0})
        rx.bounds = (0.0, 1000.0)
        model.add_reactions([rx])
        obj_rxn[oid] = rid
    rxns = list(model.reactions)
    mets = list(model.metabolites)
    midx = {m.id: i for i, m in enumerate(mets)}
    ridx = {r.id: j for j, r in enumerate(rxns)}
    rows, cols, vals = [], [], []
    for j, r in enumerate(rxns):
        for m, c in r.metabolites.items():
            rows.append(midx[m.id]); cols.append(j); vals.append(float(c))
    S = sp.csc_matrix((vals, (rows, cols)), shape=(len(mets), len(rxns)))
    lb = np.array([r.lower_bound for r in rxns], float)
    ub = np.array([r.upper_bound for r in rxns], float)
    gene_rxn_strict, gene_rxn_gprko = {}, {}
    for g in model.genes:
        gene_rxn_strict[g.id] = sorted(ridx[r.id] for r in g.reactions)
        gene_rxn_gprko[g.id] = sorted(ridx[r.id] for r in g.reactions if not r.gpr.eval(knockouts={g.id}))
    exch = {}
    for r in rxns:
        if len(r.metabolites) == 1:
            m = list(r.metabolites)[0]
            if m.compartment == "e" and r.id != "MAR10024":
                exch[m.id] = ridx[r.id]
    return dict(S=S, lb=lb, ub=ub, ridx=ridx, midx=midx, rxn_ids=[r.id for r in rxns], met_ids=[m.id for m in mets],
                objectives=objectives, obj_col={oid: ridx[r] for oid, r in obj_rxn.items()},
                biomass_col=ridx[P2.BIOMASS_RXN], gene_rxn_strict=gene_rxn_strict, gene_rxn_gprko=gene_rxn_gprko,
                exchange_col=exch, met_name={m.id: m.name for m in mets})
