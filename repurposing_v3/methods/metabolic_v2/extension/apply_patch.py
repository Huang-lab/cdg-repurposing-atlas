"""Apply extension/patch.tsv to Human-GEM v2.1.1 and write the extended model.

Usage:
  .venv/bin/python -I extension/apply_patch.py                       # default build: groups a,b,c,d (+ variants)
  .venv/bin/python -I extension/apply_patch.py --groups a,b --no-gapfilled --tag test --no-sbml

Default outputs (all in build/):
  Human-GEM_cdgx.xml            groups a, b, c, d, gap-filled routes on (primary extended model)
  Human-GEM_cdgx_cofactor.xml   groups a to e (cofactor coupling switch on)
  cdgx_<tag>.pkl                COBRApy pickles of every built variant (fast loading)
  cdgx_reaction_annotations.tsv route class, confidence, group and patch id of every added or changed reaction
  extension/apply_report.json   counts, skipped rows, derived formulas, coupling deliverability
Switches: --groups (subset of abcde), --no-gapfilled (drops every row with route_class gapfilled_unknown).
"""
from __future__ import annotations

import argparse
import csv
import json
import pickle
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXT = ROOT / "extension"
BUILD = ROOT / "build"
sys.path.insert(0, str(ROOT / "code"))

ELEM = re.compile(r"([A-Z][a-z]?)(\d*)")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def fparse(f):
    d = defaultdict(int)
    for el, n in ELEM.findall(f or ""):
        d[el] += int(n) if n else 1
    return d


def fformat(d):
    order = ["C", "H"] + sorted(k for k in d if k not in ("C", "H"))
    s = ""
    for k in order:
        v = d.get(k, 0)
        if v < 0:
            raise ValueError(f"negative element count {k}{v}")
        if v:
            s += k + (str(v) if v != 1 else "")
    return s


def parse_equation(eq):
    if "<=>" in eq:
        lhs, rhs, rev = *eq.split("<=>"), True
    elif "=>" in eq:
        lhs, rhs, rev = *eq.split("=>"), False
    else:
        raise ValueError(eq)

    def side(s, sign):
        out = {}
        for tok in [t.strip() for t in s.split(" + ") if t.strip()]:
            parts = tok.split()
            coef, mid = (float(parts[0]), parts[1]) if len(parts) == 2 else (1.0, parts[0])
            out[mid] = out.get(mid, 0.0) + sign * coef
        return out
    st = side(lhs, -1.0)
    for k, v in side(rhs, 1.0).items():
        st[k] = st.get(k, 0.0) + v
    return st, rev


def load_rows():
    with open(EXT / "patch.tsv", newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def gene_map():
    with open(EXT / "gene_ids.tsv", newline="", encoding="utf-8") as f:
        return {r["symbol"]: r["ensembl_gene_id"] for r in csv.DictReader(f, delimiter="\t")}


def sym_to_ens(gpr, gm):
    if not gpr:
        return ""
    return re.sub(r"[A-Za-z0-9][A-Za-z0-9\-\.]*", lambda mo: mo.group(0) if mo.group(0) in ("and", "or") else gm[mo.group(0)], gpr)


def build(groups="abcd", gapfilled=True, check_coupling=True, medium=None):
    """Return (cobra model, report dict)."""
    from cobra import Metabolite, Reaction
    model = pickle.load(open(BUILD / "humangem_raw.pkl", "rb"))
    rows = [r for r in load_rows() if r["group"] in groups]
    if not gapfilled:
        rows = [r for r in rows if r["route_class"] != "gapfilled_unknown"]
    gm = gene_map()
    rep = dict(groups=groups, gapfilled=gapfilled, applied=defaultdict(int), skipped=[], derived_formulas={},
               coupling={})
    ann = []

    # ---- metabolites (formula BALANCE resolved after reactions exist) --------------------------------------
    pending_balance = {}
    for r in rows:
        if r["type"] != "metabolite":
            continue
        if r["id"] in model.metabolites:
            rep["skipped"].append((r["id"], "metabolite exists"))
            continue
        m = Metabolite(r["id"], name=r["met_name"], compartment=r["compartment"])
        if r["formula"].startswith("BALANCE:"):
            pending_balance[r["id"]] = r["formula"].split(":", 1)[1]
            m.formula, m.charge = "", 0
        else:
            m.formula, m.charge = r["formula"], int(r["charge"] or 0)
        m.annotation = {"chebi": r["chebi"]} if r["chebi"] else {}
        m.notes = {"cdgx_patch_id": r["id"], "cdgx_group": r["group"]}
        model.add_metabolites([m])
        rep["applied"]["metabolite"] += 1

    # ---- reactions, transports, exchanges ----------------------------------------------------------------
    for r in rows:
        if r["type"] not in ("reaction", "transport", "exchange"):
            continue
        st, rev = parse_equation(r["equation"])
        missing = [k for k in st if k not in model.metabolites]
        if missing:
            rep["skipped"].append((r["id"], f"missing species {missing}"))
            continue
        if r["id"] in model.reactions:
            rep["skipped"].append((r["id"], "reaction exists"))
            continue
        rx = Reaction(r["id"], name=r["met_name"] or r["id"])
        rx.add_metabolites({model.metabolites.get_by_id(k): v for k, v in st.items()})
        lb = float(r["lb"]) if r["lb"] else (-1000.0 if rev else 0.0)
        ub = float(r["ub"]) if r["ub"] else 1000.0
        model.add_reactions([rx])
        rx.bounds = (lb, ub)
        rx.gene_reaction_rule = sym_to_ens(r["gpr"], gm)
        rx.subsystem = f"CDGX extension ({r['group']})"
        rx.notes = {k: r[k] for k in ("id", "group", "type", "route_class", "confidence", "rule", "rhea", "uniprot") if r[k]}
        if r["rhea"]:
            rx.annotation = {"rhea": r["rhea"].replace("RHEA:", "").split(";")[0]}
        ann.append(dict(reaction=r["id"], patch_id=r["id"], type=r["type"], group=r["group"], route_class=r["route_class"],
                        confidence=r["confidence"], rule=r["rule"], gpr=r["gpr"]))
        rep["applied"][r["type"]] += 1

    # ---- derived formulas ----------------------------------------------------------------------------------
    for _ in range(100):
        progress = False
        for mid, rid in list(pending_balance.items()):
            rx = model.reactions.get_by_id(rid)
            target = model.metabolites.get_by_id(mid)
            if target not in rx.metabolites:
                # compartment copy of a species that the named reaction balances (same base id)
                twin = [m for m in rx.metabolites if m.id[:-1] == mid[:-1]]
                if not twin or twin[0].id in pending_balance:
                    continue
                target.formula, target.charge = twin[0].formula, twin[0].charge
                rep["derived_formulas"][mid] = f"{target.formula} ({target.charge:+d}) copied from {twin[0].id}"
                del pending_balance[mid]
                progress = True
                continue
            others = {m: c for m, c in rx.metabolites.items() if m.id != mid}
            if any(m.id in pending_balance for m in others):
                continue
            target = model.metabolites.get_by_id(mid)
            coef = rx.metabolites[target]
            tot = defaultdict(int)
            chg = 0
            for m, c in others.items():
                for el, n in fparse(m.formula).items():
                    tot[el] += c * n
                chg += c * (m.charge or 0)
            f = {el: int(round(-v / coef)) for el, v in tot.items() if int(round(-v / coef)) != 0}
            target.formula = fformat(f)
            target.charge = int(round(-chg / coef))
            rep["derived_formulas"][mid] = f"{target.formula} ({target.charge:+d}) from {rid}"
            del pending_balance[mid]
            progress = True
        if not progress:
            break
    if pending_balance:
        raise RuntimeError(f"unresolved BALANCE formulas: {pending_balance}")

    # ---- GPR and bounds corrections --------------------------------------------------------------------------
    for r in rows:
        if r["type"] == "gpr_fix":
            if r["target"] not in model.reactions:
                rep["skipped"].append((r["id"], "target reaction missing"))
                continue
            rx = model.reactions.get_by_id(r["target"])
            old = rx.gene_reaction_rule
            rx.gene_reaction_rule = sym_to_ens(r["gpr"], gm)
            rx.notes = dict(rx.notes or {}, cdgx_gpr_fix=r["id"], cdgx_old_gpr=old)
            ann.append(dict(reaction=r["target"], patch_id=r["id"], type="gpr_fix", group=r["group"],
                            route_class=r["route_class"], confidence=r["confidence"], rule=r["rule"], gpr=r["gpr"]))
            rep["applied"]["gpr_fix"] += 1
        elif r["type"] == "bounds_fix":
            rx = model.reactions.get_by_id(r["target"])
            rx.bounds = (float(r["lb"]), float(r["ub"]))
            ann.append(dict(reaction=r["target"], patch_id=r["id"], type="bounds_fix", group=r["group"], route_class="",
                            confidence=r["confidence"], rule=r["rule"], gpr=""))
            rep["applied"]["bounds_fix"] += 1
    # remove genes left without reactions (GPR rewrites)
    orphan = [g for g in model.genes if not g.reactions]
    if orphan:
        from cobra.manipulation import remove_genes
        remove_genes(model, orphan, remove_reactions=False)
    rep["orphan_genes_removed"] = len(orphan)

    # ---- cofactor coupling (group e) -------------------------------------------------------------------------
    cpl = [r for r in rows if r["type"] == "cofactor_coupling"]
    if cpl:
        species = sorted({r["equation"].split()[1] for r in cpl})
        deliverable = {}
        if check_coupling:
            deliverable = coupling_deliverability(model, species, medium)
        else:
            deliverable = {s: True for s in species}
        rep["coupling"]["species"] = deliverable
        n_ok, n_drop = 0, 0
        for r in cpl:
            eps, mid = r["equation"].split()
            if not deliverable.get(mid):
                n_drop += 1
                continue
            rx = model.reactions.get_by_id(r["target"])
            rx.add_metabolites({model.metabolites.get_by_id(mid): -float(eps)})
            rx.notes = dict(rx.notes or {}, cdgx_cofactor=mid)
            ann.append(dict(reaction=r["target"], patch_id=r["id"], type="cofactor_coupling", group="e", route_class="",
                            confidence=r["confidence"], rule=r["rule"], gpr=""))
            n_ok += 1
        rep["coupling"]["applied"] = n_ok
        rep["coupling"]["dropped_not_deliverable"] = n_drop
    rep["applied"] = dict(rep["applied"])
    rep["n_reactions"], rep["n_metabolites"], rep["n_genes"] = len(model.reactions), len(model.metabolites), len(model.genes)
    model.id = "HumanGEM_cdgx"
    return model, rep, ann


def coupling_deliverability(model, species, medium=None):
    """A coupled cofactor is deliverable if a demand for it can carry flux in the reference medium."""
    import highspy  # noqa: F401  (solver availability)
    import protocol_v2 as P2
    from cobra import Reaction
    out = {}
    with model as m:
        P2.apply_medium_cobra(m, medium)
        m.solver = "glpk"
        for s in species:
            met = m.metabolites.get_by_id(s)
            with m:
                dm = Reaction("DM_check_" + s)
                dm.add_metabolites({met: -1.0})
                m.add_reactions([dm])
                m.objective = dm
                v = m.slim_optimize(error_value=0.0)
                out[s] = bool(v > 1e-9)
    return out


def write_outputs(model, rep, ann, tag, sbml):
    import cobra
    BUILD.mkdir(exist_ok=True)
    with open(BUILD / f"cdgx_{tag}.pkl", "wb") as f:
        pickle.dump(model, f, protocol=pickle.HIGHEST_PROTOCOL)
    if sbml:
        cobra.io.write_sbml_model(model, str(BUILD / sbml))
    with open(BUILD / f"cdgx_{tag}_reaction_annotations.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["reaction", "patch_id", "type", "group", "route_class", "confidence", "rule", "gpr"],
                           delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(ann)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--groups", default=None)
    ap.add_argument("--no-gapfilled", action="store_true")
    ap.add_argument("--tag", default=None)
    ap.add_argument("--no-sbml", action="store_true")
    a = ap.parse_args()
    reports = {}
    if a.groups is None:
        variants = [("primary", "abcd", True, "Human-GEM_cdgx.xml"),
                    ("cofactor", "abcde", True, "Human-GEM_cdgx_cofactor.xml"),
                    ("primary_nogap", "abcd", False, None),
                    ("cofactor_nogap", "abcde", False, None)]
    else:
        variants = [(a.tag or f"g{a.groups}{'_nogap' if a.no_gapfilled else ''}", a.groups, not a.no_gapfilled,
                     None if a.no_sbml else f"Human-GEM_cdgx_{a.tag or a.groups}.xml")]
    for tag, groups, gap, sbml in variants:
        t = time.time()
        model, rep, ann = build(groups, gap)
        write_outputs(model, rep, ann, tag, sbml)
        rep["tag"], rep["sbml"] = tag, sbml
        reports[tag] = rep
        log(f"{tag}: groups {groups} gapfilled {gap}: {rep['n_reactions']} reactions, {rep['n_metabolites']} metabolites, "
            f"{rep['n_genes']} genes; applied {rep['applied']}; skipped {len(rep['skipped'])}; coupling {rep['coupling'].get('applied', 0)} "
            f"({time.time()-t:.0f}s)")
    out = EXT / ("apply_report.json" if a.groups is None else f"apply_report_{list(reports)[0]}.json")
    with open(out, "w") as f:
        json.dump(reports, f, indent=1, default=str)


if __name__ == "__main__":
    main()
