"""Core utilities: load Human-GEM, build the constrained LP system, HiGHS wrapper, pFBA.

Design notes
------------
* The model is read with COBRApy (SBML).  Demand reactions for the glycosylation
  precursors are added as extra reactions, the medium is applied to the exchange
  reactions, and the result is frozen into plain numpy / scipy arrays
  ("system") so that worker processes can rebuild a HiGHS LP quickly.
* All LPs are solved with HiGHS (highspy) using the dual simplex with presolve
  off, so a basis is kept between consecutive solves (warm starts).
* Gene identity in Human-GEM is the Ensembl gene id (ENSG...).  HGNC symbols are
  mapped through the CDG universe file (ensembl_gene_id) and, as a fallback,
  through the model's genes.tsv (geneSymbols).
"""
from __future__ import annotations

import csv
import hashlib
import pickle
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
import scipy.sparse as sp

import protocol as P

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "humangem_v2.1.1"
BUILD = ROOT / "build"
RESULTS = ROOT / "results"
SHARED = ROOT.parent / "shared"

SBML = DATA / "Human-GEM.xml"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ----------------------------------------------------------------------------
# Loading
# ----------------------------------------------------------------------------
def load_cobra_model():
    """Read Human-GEM SBML (cached as a pickle keyed on the SBML checksum)."""
    BUILD.mkdir(exist_ok=True)
    cache = BUILD / "humangem_raw.pkl"
    key = BUILD / "humangem_raw.pkl.sha256"
    xml_sha = sha256(SBML)
    if xml_sha != P.MODEL_SBML_SHA256:
        raise RuntimeError(f"Human-GEM SBML checksum mismatch: {xml_sha}")
    if cache.exists() and key.exists() and key.read_text().strip() == xml_sha:
        with open(cache, "rb") as f:
            return pickle.load(f)
    from cobra.io import read_sbml_model
    model = read_sbml_model(str(SBML))
    with open(cache, "wb") as f:
        pickle.dump(model, f)
    key.write_text(xml_sha)
    return model


def read_tsv(path: Path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def gene_annotations():
    """Ensembl id -> row of genes.tsv"""
    return {r["genes"]: r for r in read_tsv(DATA / "genes.tsv")}


def metabolite_annotations():
    return {r["mets"]: r for r in read_tsv(DATA / "metabolites.tsv")}


# ----------------------------------------------------------------------------
# System construction
# ----------------------------------------------------------------------------
def _exchange_reactions(model):
    return [r for r in model.reactions if len(r.metabolites) == 1 and
            list(r.metabolites)[0].compartment == "e" and r.id != "MAR10024"]


def build_system():
    """Return a dict with the constrained LP system and annotations."""
    from cobra import Reaction

    model = load_cobra_model()
    # --- add demand reactions -------------------------------------------------
    demand_ids = {}
    for oid, met_id, _comment in P.OBJECTIVES:
        met = model.metabolites.get_by_id(met_id)
        rid = "DM_" + oid
        rxn = Reaction(rid)
        rxn.name = f"Demand {oid}"
        rxn.lower_bound, rxn.upper_bound = 0.0, 1000.0
        rxn.add_metabolites({met: -1.0})
        rxn.subsystem = "Added demand (this study)"
        model.add_reactions([rxn])
        demand_ids[oid] = rid

    # --- uptake-route audit (amendment A2) --------------------------------------
    import annotate as A
    gapfilled = {}
    medium_names = {n.lower() for n in P.MEDIUM}
    for r in [x for x in model.reactions if len(x.metabolites) == 1 and list(x.metabolites)[0].compartment == "e"
              and x.id != "MAR10024"]:
        met_e = list(r.metabolites)[0]
        if met_e.name.lower() in medium_names:
            continue
        mi = dict(id=met_e.id, name=met_e.name, formula=met_e.formula or "")
        cat, icls, needs, _ = A.categorize(mi)
        if cat not in P.GAPFILL_CATEGORIES or needs:
            continue
        # does any non-exchange reaction connect this extracellular metabolite to a cell-internal metabolite of the same name?
        has_transport = any(
            len(x.metabolites) > 1 and any(m2.name == met_e.name and m2.compartment != "e" for m2 in x.metabolites)
            for x in met_e.reactions)
        if has_transport:
            continue
        try:
            met_c = model.metabolites.get_by_id(met_e.id[:-1] + "c")
        except KeyError:
            continue
        if met_c.name != met_e.name:
            continue
        rid = "UPT_" + met_e.id[:-1]
        rx = Reaction(rid)
        rx.name = f"Gap-filled passive uptake of {met_e.name} (this study)"
        rx.lower_bound, rx.upper_bound = 0.0, 1000.0
        rx.add_metabolites({met_e: -1.0, met_c: 1.0})
        rx.subsystem = "Added uptake (this study)"
        model.add_reactions([rx])
        gapfilled[r.id] = rid

    rxns = list(model.reactions)
    mets = list(model.metabolites)
    midx = {m.id: i for i, m in enumerate(mets)}
    ridx = {r.id: j for j, r in enumerate(rxns)}
    rows, cols, vals = [], [], []
    for j, r in enumerate(rxns):
        for met, c in r.metabolites.items():
            rows.append(midx[met.id]); cols.append(j); vals.append(float(c))
    S = sp.csc_matrix((vals, (rows, cols)), shape=(len(mets), len(rxns)))
    lb = np.array([r.lower_bound for r in rxns], float)
    ub = np.array([r.upper_bound for r in rxns], float)

    # --- exchange maps and medium ---------------------------------------------
    ex_reactions = _exchange_reactions(model)
    ex_cols = {}
    ex_by_name = defaultdict(list)
    for r in ex_reactions:
        met = list(r.metabolites)[0]
        ex_by_name[met.name.lower()].append(ridx[r.id])
        ex_cols[r.id] = ridx[r.id]
    for r in ex_reactions:                      # uptake closed, secretion open
        lb[ridx[r.id]] = 0.0
        ub[ridx[r.id]] = 1000.0
    medium_cols = {}
    for name, cap in P.MEDIUM.items():
        cands = ex_by_name.get(name.lower(), [])
        if len(cands) != 1:
            raise RuntimeError(f"medium component {name!r}: {len(cands)} exchange reactions")
        j = cands[0]
        lb[j] = -float(cap)
        medium_cols[name] = j
    # biomass exchange: keep closed to uptake, open to secretion
    for rid in ("MAR10024",):
        j = ridx[rid]
        lb[j], ub[j] = 0.0, 1000.0

    # --- genes ------------------------------------------------------------------
    gene_rxn_strict = {}
    gene_rxn_gprko = {}
    for g in model.genes:
        gene_rxn_strict[g.id] = sorted(ridx[r.id] for r in g.reactions)
        # GPR-aware knockout: reactions that stop functioning when this gene alone is deleted
        gene_rxn_gprko[g.id] = sorted(ridx[r.id] for r in g.reactions
                                      if not r.gpr.eval(knockouts={g.id}))
    rxn_genes = [tuple(sorted(g.id for g in r.genes)) for r in rxns]

    # --- metabolite / reaction annotation -----------------------------------------
    mann = metabolite_annotations()
    met_info = []
    for m in mets:
        a = mann.get(m.id, {})
        met_info.append(dict(id=m.id, name=m.name, comp=m.compartment, formula=m.formula or "",
                             chebi=a.get("metChEBIID", ""), kegg=a.get("metKEGGID", ""),
                             hmdb=a.get("metHMDBID", ""), pubchem=a.get("metPubChemID", ""),
                             smiles=a.get("metSmiles", "")))
    rxn_info = []
    for r in rxns:
        rxn_info.append(dict(id=r.id, name=r.name, subsystem=r.subsystem, gpr=r.gene_reaction_rule,
                             lb0=r.lower_bound, ub0=r.upper_bound))

    system = dict(
        rxn_ids=[r.id for r in rxns], met_ids=[m.id for m in mets],
        S=S, lb=lb, ub=ub, ridx=ridx, midx=midx,
        biomass_col=ridx[P.BIOMASS_RXN],
        demand_cols={oid: ridx[rid] for oid, rid in demand_ids.items()},
        exchange_cols=ex_cols, exchange_by_name={k: v for k, v in ex_by_name.items()},
        medium_cols=medium_cols,
        gene_rxn_strict=gene_rxn_strict, gene_rxn_gprko=gene_rxn_gprko, rxn_genes=rxn_genes,
        met_info=met_info, rxn_info=rxn_info,
        model_version=P.MODEL_TAG,
        gapfill_uptake={ex: rid for ex, rid in gapfilled.items()},
    )
    return system


def get_system(rebuild=False):
    BUILD.mkdir(exist_ok=True)
    cache = BUILD / "system.pkl"
    if cache.exists() and not rebuild:
        with open(cache, "rb") as f:
            return pickle.load(f)
    system = build_system()
    with open(cache, "wb") as f:
        pickle.dump(system, f, protocol=pickle.HIGHEST_PROTOCOL)
    return system


# ----------------------------------------------------------------------------
# HiGHS wrapper
# ----------------------------------------------------------------------------
class LPModel:
    """Mass-balance LP  S v = 0,  lb <= v <= ub,  maximise one flux.

    Built either from the system dict or from explicit arrays (used for the pooled residual-activity
    states, which carry extra auxiliary columns and rows).  Column indices below n_orig refer to
    the original reactions in both cases.
    """

    def __init__(self, system=None, tol=1e-9, S=None, lb=None, ub=None, row_lo=None, row_hi=None, n_orig=None):
        import highspy
        self.highspy = highspy
        if system is not None:
            S, lb, ub = system["S"], system["lb"], system["ub"]
        self.n = S.shape[1]
        self.m = S.shape[0]
        self.n_orig = n_orig if n_orig is not None else self.n
        self.base_lb = np.asarray(lb, float).copy()
        self.base_ub = np.asarray(ub, float).copy()
        self.lb = self.base_lb.copy()
        self.ub = self.base_ub.copy()
        if row_lo is None:
            row_lo = np.zeros(self.m)
            row_hi = np.zeros(self.m)
        S = sp.csc_matrix(S)
        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("presolve", "off")
        h.setOptionValue("solver", "simplex")
        h.setOptionValue("simplex_strategy", 1)
        h.setOptionValue("threads", 1)
        h.setOptionValue("primal_feasibility_tolerance", tol)
        h.setOptionValue("dual_feasibility_tolerance", tol)
        lp = highspy.HighsLp()
        lp.num_col_, lp.num_row_ = self.n, self.m
        lp.col_cost_ = np.zeros(self.n)
        lp.col_lower_ = self.lb.copy()
        lp.col_upper_ = self.ub.copy()
        lp.row_lower_ = np.asarray(row_lo, float)
        lp.row_upper_ = np.asarray(row_hi, float)
        lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_ = S.indptr.astype(np.int32)
        lp.a_matrix_.index_ = S.indices.astype(np.int32)
        lp.a_matrix_.value_ = S.data.astype(float)
        lp.sense_ = highspy.ObjSense.kMaximize
        h.passModel(lp)
        self.h = h
        self.obj_col = None
        self.obj_sign = 1.0
        self.OPT = highspy.HighsModelStatus.kOptimal

    # --- bounds ----------------------------------------------------------------
    def set_bounds(self, j, lo, hi):
        self.h.changeColBounds(int(j), float(lo), float(hi))
        self.lb[j], self.ub[j] = lo, hi

    def reset(self, cols):
        for j in cols:
            self.set_bounds(j, self.base_lb[j], self.base_ub[j])

    def reset_all(self):
        idx = np.nonzero((self.lb != self.base_lb) | (self.ub != self.base_ub))[0]
        self.reset(idx)

    # --- objective ----------------------------------------------------------------
    def set_objective(self, j, sign=1.0):
        if self.obj_col is not None:
            self.h.changeColCost(int(self.obj_col), 0.0)
        self.h.changeColCost(int(j), float(sign))
        self.obj_col, self.obj_sign = int(j), float(sign)

    # --- solving -----------------------------------------------------------------
    def solve(self):
        """Return (ok, objective value in flux units of the objective column)."""
        self.h.run()
        st = self.h.getModelStatus()
        if st != self.OPT:
            return False, 0.0
        val = self.h.getInfo().objective_function_value * self.obj_sign
        return True, val

    def maximize(self, j):
        self.set_objective(j, +1.0)
        return self.solve()

    def minimize(self, j):
        self.set_objective(j, -1.0)
        ok, v = self.solve()
        return ok, v

    def flux(self):
        return np.array(self.h.getSolution().col_value)


# ----------------------------------------------------------------------------
# Pooled residual-activity state
# ----------------------------------------------------------------------------
def pooled_residual_lp(system, cols, rho, v_ref, tol=None):
    """LP in which the gene's reactions share a pooled capacity:

        sum_{r in R} |v_r|  <=  rho * sum_{r in R} |v_ref_r|

    where R = all reactions annotated to the gene and v_ref is the wild-type (pFBA) reference flux
    under the objective.  This keeps parallel reactions catalysed by the same enzyme (for example the
    GTP and GDP versions of GMPPB, or the two UGP2 reactions) from jointly exceeding the residual
    activity.  |v| is linear for irreversible reactions and uses an auxiliary variable a >= |v| for
    reversible ones.  Returns (LPModel, T) or (None, 0.0) when the gene's reactions carry no
    reference flux (no effect on this objective).
    """
    import protocol as P
    tol = P.FLUX_TOL if tol is None else tol
    S = system["S"]
    n, m = S.shape[1], S.shape[0]
    lb, ub = system["lb"], system["ub"]
    T = float(sum(abs(v_ref[c]) for c in cols))
    if T <= tol:
        return None, 0.0
    rev = [c for c in cols if lb[c] < 0 < ub[c]]
    pos = [c for c in cols if lb[c] >= 0 and ub[c] > 0]
    neg = [c for c in cols if ub[c] <= 0 and lb[c] < 0]
    k = len(rev)
    # pooled row over original columns + aux columns
    prow = np.zeros(n + k)
    for c in pos:
        prow[c] = 1.0
    for c in neg:
        prow[c] = -1.0
    prow[n:] = 1.0
    pooled = sp.csr_matrix(prow.reshape(1, -1))
    blocks_top = sp.hstack([S, sp.csc_matrix((m, k))], format="csr")
    rows = [blocks_top, pooled]
    if k:
        sel = sp.csr_matrix((np.ones(k), (np.arange(k), np.array(rev))), shape=(k, n))
        eye = sp.identity(k, format="csr")
        rows.append(sp.hstack([-sel, eye], format="csr"))   # a - v >= 0
        rows.append(sp.hstack([sel, eye], format="csr"))    # a + v >= 0
    A = sp.vstack(rows, format="csc")
    row_lo = np.concatenate([np.zeros(m), [-np.inf], np.zeros(2 * k)])
    row_hi = np.concatenate([np.zeros(m), [rho * T], np.full(2 * k, np.inf)])
    row_lo[m] = -1e30
    row_hi[m + 1:] = 1e30
    lbx = np.concatenate([lb, np.zeros(k)])
    ubx = np.concatenate([ub, np.full(k, 2000.0)])
    lp = LPModel(S=A, lb=lbx, ub=ubx, row_lo=row_lo, row_hi=row_hi, n_orig=n)
    return lp, T


# ----------------------------------------------------------------------------
# pFBA (minimise total |flux| at a fixed objective level)
# ----------------------------------------------------------------------------
def pfba_reference(system, lb, ub, obj_col, obj_lb, tol=1e-9):
    """Parsimonious solution with flux[obj_col] >= obj_lb.  Returns flux vector or None."""
    import highspy
    S = system["S"]
    n, m = S.shape[1], S.shape[0]
    lb = lb.copy(); ub = ub.copy()
    lb[obj_col] = max(lb[obj_col], obj_lb)
    rev = np.nonzero((lb < 0) & (ub > 0))[0]
    k = len(rev)
    # columns: v (n), a (k) with a_j >= |v_j| for reversible j
    # rows: m mass balances, then 2k:  a - v >= 0 ; a + v >= 0
    A_top = sp.hstack([S, sp.csc_matrix((m, k))])
    ar = sp.csc_matrix((np.ones(k), (np.arange(k), rev)), shape=(k, n))     # selects v_j
    eye = sp.identity(k, format="csc")
    A_r1 = sp.hstack([-ar, eye])    # a - v >= 0
    A_r2 = sp.hstack([ar, eye])     # a + v >= 0
    A = sp.vstack([A_top, A_r1, A_r2], format="csc")
    cost = np.zeros(n + k)
    irr = (lb >= 0)
    neg = (ub <= 0) & (lb < 0)
    cost[:n][irr] = 1.0
    cost[:n][neg] = -1.0
    cost[n:] = 1.0
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("primal_feasibility_tolerance", tol)
    h.setOptionValue("dual_feasibility_tolerance", tol)
    lp = highspy.HighsLp()
    lp.num_col_, lp.num_row_ = n + k, m + 2 * k
    lp.col_cost_ = cost
    lp.col_lower_ = np.concatenate([lb, np.zeros(k)])
    lp.col_upper_ = np.concatenate([ub, np.full(k, 2000.0)])
    lp.row_lower_ = np.concatenate([np.zeros(m), np.zeros(2 * k)])
    lp.row_upper_ = np.concatenate([np.zeros(m), np.full(2 * k, highspy.kHighsInf)])
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = A.indptr.astype(np.int32)
    lp.a_matrix_.index_ = A.indices.astype(np.int32)
    lp.a_matrix_.value_ = A.data.astype(float)
    lp.sense_ = highspy.ObjSense.kMinimize
    h.passModel(lp)
    h.run()
    if h.getModelStatus() != highspy.HighsModelStatus.kOptimal:
        return None
    return np.array(h.getSolution().col_value)[:n]


# ----------------------------------------------------------------------------
# Gene mapping
# ----------------------------------------------------------------------------
def map_cdg_genes(system):
    """Map the 198 CDG genes to Human-GEM gene ids.

    Returns list of dicts: gene, ensembl_universe, ensembl_model, map_method, symbol_model
    """
    universe = read_tsv_csv(SHARED / "cdg_gene_universe_v2.csv")
    gann = gene_annotations()
    sym2ens = defaultdict(list)
    for ens, row in gann.items():
        if row["geneSymbols"]:
            sym2ens[row["geneSymbols"]].append(ens)
    alias2ens = defaultdict(list)
    for ens, row in gann.items():
        for a in (row.get("geneAliases") or "").split(";"):
            if a:
                alias2ens[a].append(ens)
    model_genes = set(system["gene_rxn_strict"])
    out = []
    for u in universe:
        sym, ens = u["gene"], u["ensembl_gene_id"]
        method, ens_model = "none", ""
        if ens in model_genes:
            method, ens_model = "ensembl_id", ens
        elif sym in sym2ens and any(e in model_genes for e in sym2ens[sym]):
            ens_model = [e for e in sym2ens[sym] if e in model_genes][0]
            method = "symbol_fallback"
        # no alias / previous-symbol fallback: an alias can belong to another gene (the first run mapped PRKCSH to
        # PLD1 through the alias "PLD1"); only the Ensembl id and the exact approved symbol are accepted
        out.append(dict(gene=sym, ensembl_universe=ens, ensembl_model=ens_model, map_method=method,
                        symbol_model=gann[ens_model]["geneSymbols"] if ens_model else ""))
    return out


def read_tsv_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def sym_gpr(gpr: str, gann) -> str:
    return re.sub(r"ENSG\d+", lambda mo: (gann.get(mo.group(0), {}).get("geneSymbols") or mo.group(0)), gpr)
