"""Human-GEM metabolic tasks (RAVEN task-list format) evaluated as feasibility problems.

Semantics follow RAVEN checkTasks: every exchange reaction is closed; each task opens its own inputs (IN,
default bounds 0 to 1000), outputs (OUT, default 0 to 1000; ALLMETSIN[e] opens an output for every
extracellular species), adds its EQU reaction (default bounds 0 to 1000 for '=>' and -1000 to 1000 for '<=>')
and applies CHANGED RXN bounds.  A task passes when feasibility equals the expectation (SHOULD FAIL column).
With cofactor coupling (group e), extra free inputs of the coupled cofactors or their vitamin precursors are
opened in every task (COFACTOR_INPUTS), so that "cofactor available" is the wild-type condition.
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TASK_FILE = ROOT / "data" / "humangem_v2.1.1" / "metabolicTasks_Essential.txt"
COFACTOR_INPUTS = ["Mn2+[e]", "zinc[e]", "Fe2+[e]", "Cu2+[e]", "Mg2+[e]", "Ca2+[e]", "riboflavin[e]", "pyridoxine[e]",
                   "thiamin[e]"]


def parse_tasks(path=TASK_FILE):
    tasks = []
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.reader(f, delimiter="\t"))
    cur = None
    for r in rows[1:]:
        r = (r + [""] * 20)[:20]
        if r[0].startswith("#"):
            continue
        typ, desc, fail = r[1].strip(), r[2].strip(), r[3].strip()
        if desc:
            cur = dict(type=typ, desc=desc, should_fail=fail.lower() in ("1", "true", "yes"), ins=[], outs=[], equ=[],
                       changed=[])
            tasks.append(cur)
        if cur is None:
            continue
        for col, lbc, ubc, key in ((4, 5, 6, "ins"), (7, 8, 9, "outs")):
            if r[col].strip():
                lb = float(r[lbc]) if r[lbc].strip() else 0.0
                ub = float(r[ubc]) if r[ubc].strip() else 1000.0
                for m in r[col].split(";"):
                    if m.strip():
                        cur[key].append((m.strip(), lb, ub))
        if r[10].strip():
            rev = "<=>" in r[10]
            lb = float(r[11]) if r[11].strip() else (-1000.0 if rev else 0.0)
            ub = float(r[12]) if r[12].strip() else 1000.0
            cur["equ"].append((r[10].strip(), lb, ub))
        if r[13].strip():
            lb = float(r[14]) if r[14].strip() else -1000.0
            ub = float(r[15]) if r[15].strip() else 1000.0
            for x in r[13].split(";"):
                cur["changed"].append((x.strip(), lb, ub))
    return tasks


def _met_lookup(model):
    d = {}
    for m in model.metabolites:
        d.setdefault(f"{m.name}[{m.compartment}]", m)
    return d


def run_tasks(model, tasks=None, cofactor_inputs=False):
    from cobra import Reaction
    tasks = parse_tasks() if tasks is None else tasks
    look = _met_lookup(model)
    out = []
    with model as base:
        for r in base.reactions:
            if len(r.metabolites) == 1 and list(r.metabolites)[0].compartment == "e":
                r.bounds = (0.0, 0.0)
        base.solver = "glpk"
        for i, t in enumerate(tasks):
            with base as m:
                missing = []
                ins = list(t["ins"]) + ([(x, 0.0, 1000.0) for x in COFACTOR_INPUTS] if cofactor_inputs else [])
                for k, (name, lb, ub) in enumerate(ins):
                    if name not in look:
                        if not (cofactor_inputs and name in COFACTOR_INPUTS):
                            missing.append(name)
                        continue
                    rx = Reaction(f"TIN_{k}")
                    rx.add_metabolites({look[name]: 1.0})
                    m.add_reactions([rx]); rx.bounds = (lb, ub)
                for k, (name, lb, ub) in enumerate(t["outs"]):
                    if name == "ALLMETSIN[e]":
                        for j, mm in enumerate([x for x in m.metabolites if x.compartment == "e"]):
                            rx = Reaction(f"TALL_{j}")
                            rx.add_metabolites({mm: -1.0})
                            m.add_reactions([rx]); rx.bounds = (0.0, 1000.0)
                        continue
                    if name not in look:
                        missing.append(name)
                        continue
                    rx = Reaction(f"TOUT_{k}")
                    rx.add_metabolites({look[name]: -1.0})
                    m.add_reactions([rx]); rx.bounds = (lb, ub)
                for k, (eq, lb, ub) in enumerate(t["equ"]):
                    lhs, rhs = re.split(r"<=>|=>", eq)
                    st = {}
                    for side, sg in ((lhs, -1.0), (rhs, 1.0)):
                        for tok in [x.strip() for x in side.split(" + ") if x.strip()]:
                            mm = re.match(r"^([\d\.]+) (.*)$", tok)
                            c, nm = (float(mm.group(1)), mm.group(2)) if mm else (1.0, tok)
                            if nm not in look:
                                missing.append(nm)
                                continue
                            st[look[nm]] = st.get(look[nm], 0.0) + sg * c
                    rx = Reaction(f"TEQU_{k}")
                    rx.add_metabolites(st)
                    m.add_reactions([rx]); rx.bounds = (lb, ub)
                for rid, lb, ub in t["changed"]:
                    if rid in m.reactions:
                        m.reactions.get_by_id(rid).bounds = (lb, ub)
                m.objective = 0
                m.objective = m.reactions[0]
                m.objective_direction = "max"
                m.reactions[0].objective_coefficient = 0.0
                sol = m.slim_optimize(error_value=float("nan"))
                feasible = sol == sol      # not NaN
                ok = feasible != t["should_fail"]
                out.append(dict(idx=i, type=t["type"], desc=t["desc"], should_fail=t["should_fail"], feasible=feasible,
                                passed=ok, missing=";".join(sorted(set(missing)))))
    return out


if __name__ == "__main__":
    sys.path.insert(0, str(ROOT / "code"))
    import cdgx_core as X
    for tag in sys.argv[1:]:
        res = run_tasks(X.load_model(tag), cofactor_inputs=tag.startswith("cofactor"))
        print(tag, "passed", sum(r["passed"] for r in res), "of", len(res))
        for r in res:
            if not r["passed"]:
                print("   FAIL", r["desc"], r["missing"])
