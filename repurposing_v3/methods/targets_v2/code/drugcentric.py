"""Drug-centric profiles: for a compound name, what protein targets and actions do Open Targets (ChEMBL-derived MoA)
and DGIdb record? Used to (a) test the earlier 16 direct-target agents and (b) test whether each truth-set
intervention is visible to a target-based method at all."""
from __future__ import annotations

import re

import fetch
import protocol as P
from common import DGIDB_URL, chunks, graphql, log

DG_DRUG_Q = """query($names:[String!]){ drugs(names:$names, first:100){ pageInfo{hasNextPage}
  nodes{ name conceptId approved interactions{ gene{ name } interactionTypes{ type directionality } sources{ sourceDbName } } } } }"""


_SALT = re.compile(r"\b(HYDROCHLORIDE|SODIUM|DISODIUM|POTASSIUM|CALCIUM|ACETATE|TARTRATE|SULFATE|SULPHATE|MESYLATE|MALEATE|PHOSPHATE|CITRATE|"
                   r"CARBONATE|CHLORIDE|FUMARATE|SUCCINATE|ANHYDROUS|HYDRATE|ACID)\b")


def _salt_free(s: str) -> str:
    return re.sub(r"\s+", " ", _SALT.sub(" ", _norm(s))).strip()


def _norm(s: str) -> str:
    return re.sub(r"[^A-Z0-9]+", " ", (s or "").upper()).strip()


def profiles(name_groups: dict[str, list[str]]) -> dict[str, dict]:
    """name_groups: {label: [name variants]}. Returns {label: profile}."""
    all_names = sorted({n for v in name_groups.values() for n in v})
    mapped = fetch.ot_map_drug_names(all_names)
    ot_ids = sorted({h["id"] for n in all_names for h in mapped.get(n, [])})
    ot_drugs = fetch.ot_drugs_many(ot_ids) if ot_ids else {}
    # DGIdb (exact, case-insensitive name match client-side; the API also returns fuzzy neighbours)
    dg_nodes = {}
    for b in chunks(all_names, 20):
        d = graphql("dgidb", DGIDB_URL, DG_DRUG_Q, {"names": b})
        if d["data"]["drugs"]["pageInfo"]["hasNextPage"]:
            log("WARNING: DGIdb drug page overflow; some neighbours not listed (exact matches are returned first)")
        for n in d["data"]["drugs"]["nodes"]:
            dg_nodes.setdefault(_norm(n["name"]), []).append(n)
    out = {}
    for label, names in name_groups.items():
        prof = {"label": label, "names": names, "ot_ids": [], "ot_names": [], "ot_targets": {}, "ot_max_stage": "unknown",
                "dgidb_names": [], "dgidb_targets": {}, "indications": []}
        use_all = []
        for n in names:  # exact (or salt-free) matches across ALL name variants first
            use_all += [h for h in mapped.get(n, []) if _norm(h["name"]) == _norm(n) or _salt_free(h["name"]) == _salt_free(n)]
        if not use_all:  # single flagged fuzzy fallback (never all neighbours)
            for n in names:
                if mapped.get(n):
                    use_all = mapped[n][:1]
                    prof["fuzzy_matches"] = [f"{n}->{mapped[n][0]['name']}"]
                    break
        for n in names:
            for h in use_all:
                if h["id"] in prof["ot_ids"]:
                    continue
                d = ot_drugs.get(h["id"])
                if not d:
                    continue
                prof["ot_ids"].append(h["id"])
                prof["ot_names"].append(d["name"])
                prof["ot_max_stage"] = P.max_stage(prof["ot_max_stage"], P.stage_from_ot(d.get("maximumClinicalStage")))
                for m in (d.get("mechanismsOfAction") or {}).get("rows", []):
                    for t in m["targets"]:
                        prof["ot_targets"].setdefault(t["approvedSymbol"], set()).add(m["actionType"])
                prof["indications"] += [x["disease"]["name"] for x in (d.get("indications") or {}).get("rows", [])[:5] if x.get("disease")]
            for node in dg_nodes.get(_norm(n), []):
                if node["name"] in prof["dgidb_names"]:
                    continue
                prof["dgidb_names"].append(node["name"])
                for i in node["interactions"]:
                    tys = {f"{t['type']}/{t['directionality']}" for t in i["interactionTypes"]} or {"untyped"}
                    prof["dgidb_targets"].setdefault(i["gene"]["name"], set()).update(tys)
        out[label] = prof
    return out


def all_targets(prof: dict) -> set[str]:
    return set(prof["ot_targets"]) | set(prof["dgidb_targets"])
