"""Map the frozen nutrient library (shared/library_v2/L_nutr.csv) to exchange species of the extended model.

Rules, in order (no truth file is read):
 1. ChEBI id of the library item equals a Human-GEM metChEBIID (or the ChEBI of a new cdgx species) of a species
    that has an extracellular exchange in the model.
 2. Equivalence groups (shared/library_v2/equivalence.csv; metal salts, hydrates, anomers): a member inherits the
    mapping of any other member of its group.
 3. Normalised name equality (HTML tags removed, stereo prefixes and punctuation dropped) with an exchange species.
Output: build/library_map.csv (intervention_id, name, exchange_species, exchange_rxn, rule).
"""
from __future__ import annotations

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LIB = ROOT.parent / "shared" / "library_v2"
sys.path.insert(0, str(ROOT / "code"))


def compact(n):
    n = re.sub(r"<[^>]+>", "", n).lower().strip()
    n = re.sub(r"(alpha-|beta-)?\b[dl]-", "", n)
    n = re.sub(r"\b(alpha|beta|aldehydo)-", "", n)
    return re.sub(r"[\s\-,'()]", "", n)


def run(model):
    exch = {}
    for r in model.reactions:
        if len(r.metabolites) == 1:
            m = list(r.metabolites)[0]
            if m.compartment == "e" and r.id != "MAR10024":
                exch[m.id] = r.id
    chebi2met = defaultdict(set)
    with open(ROOT / "data" / "humangem_v2.1.1" / "metabolites.tsv", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            for c in (r["metChEBIID"] or "").split(";"):
                if c.strip() and r["metsNoComp"] + "e" in exch:
                    chebi2met[c.strip()].add(r["metsNoComp"] + "e")
    name2met = defaultdict(set)
    for mid in exch:
        m = model.metabolites.get_by_id(mid)
        name2met[compact(m.name)].add(mid)
        ch = (m.annotation or {}).get("chebi")
        if isinstance(ch, str) and ch and mid.startswith("MCX_"):
            chebi2met[ch].add(mid)
    lib = list(csv.DictReader(open(LIB / "L_nutr.csv", newline="", encoding="utf-8")))
    groups = defaultdict(set)
    gid_of = {}
    for r in csv.DictReader(open(LIB / "equivalence.csv", newline="", encoding="utf-8")):
        groups[r["group_id"]].add(r["intervention_id"])
        gid_of[r["intervention_id"]] = r["group_id"]
    out = {}
    for r in lib:
        c = chebi2met.get(r["chebi_id"], set())
        if len(c) == 1:
            out[r["intervention_id"]] = (next(iter(c)), "chebi")
    for r in lib:
        iid = r["intervention_id"]
        if iid in out or iid not in gid_of:
            continue
        for other in groups[gid_of[iid]]:
            if other in out and out[other][1] in ("chebi", "name"):
                out[iid] = (out[other][0], "equivalence_group")
                break
    for r in lib:
        iid = r["intervention_id"]
        if iid in out:
            continue
        c = name2met.get(compact(r["name"]), set())
        if len(c) == 1:
            out[iid] = (next(iter(c)), "name")
    # metal groups: the group maps to the free-ion exchange species of that element (salts and hydrates deliver the ion)
    elem = {"manganese": "Mn", "iron": "Fe", "zinc": "Zn", "copper": "Cu", "magnesium": "Mg", "calcium": "Ca",
            "selenium": "Se", "cobalt": "Co", "molybdenum": "Mo", "chromium": "Cr", "iodine": "I", "potassium": "K",
            "sodium": "Na", "lithium": "Li"}
    ion = {}
    for mid in exch:
        f = model.metabolites.get_by_id(mid).formula or ""
        if re.fullmatch(r"[A-Z][a-z]?", f):
            ion.setdefault(f, []).append(mid)
    gname = {}
    for r in csv.DictReader(open(LIB / "equivalence.csv", newline="", encoding="utf-8")):
        if r["rule"] == "metal":
            gname[r["group_id"]] = r["group_name"]
    for r in lib:
        iid = r["intervention_id"]
        if iid in out or gid_of.get(iid) not in gname:
            continue
        el = elem.get(gname[gid_of[iid]].lower())
        cands = sorted(ion.get(el, []))
        if len(cands) >= 1:
            out[iid] = (cands[0], "metal_group_ion")
    # second pass of the group rule (members mapped by name)
    for r in lib:
        iid = r["intervention_id"]
        if iid in out or iid not in gid_of:
            continue
        for other in groups[gid_of[iid]]:
            if other in out:
                out[iid] = (out[other][0], "equivalence_group")
                break
    rows = []
    for r in lib:
        iid = r["intervention_id"]
        mid, rule = out.get(iid, ("", "unmapped"))
        rows.append(dict(intervention_id=iid, name=re.sub(r"<[^>]+>", "", r["name"]), exchange_species=mid,
                         exchange_rxn=exch.get(mid, ""), rule=rule))
    return rows


if __name__ == "__main__":
    import cdgx_core as X
    rows = run(X.load_model(sys.argv[1] if len(sys.argv) > 1 else "primary"))
    with open(ROOT / "build" / "library_map.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    from collections import Counter
    print(Counter(r["rule"] for r in rows), "distinct species", len({r["exchange_species"] for r in rows if r["exchange_species"]}))
