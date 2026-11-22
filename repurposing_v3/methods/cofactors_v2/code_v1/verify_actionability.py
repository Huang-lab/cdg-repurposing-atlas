"""Stage 6b (optional): check approved-drug status of the supplement forms in a public registry.

Only drug names are sent (to the public Open Targets Platform GraphQL API, no credentials, generic User-Agent).
Approval is read from `maximumClinicalStage == APPROVAL`.
Dietary-supplement and food-grade status and the safety flags have no machine-readable public registry that
was queried, so they stay curated and unverified.
This step only fills the table columns `approved_drug_form` and `actionability_basis`; it never changes a tier,
a rank or a direction.

Usage:
    .venv/bin/python -I code/verify_actionability.py fetch    # queries and caches responses in data/opentargets/
    .venv/bin/python -I code/verify_actionability.py merge    # writes results/actionability_registry_check.csv and updates the table
"""

from __future__ import annotations

import csv
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import vocab as V  # noqa: E402
from common import DATA, RESULTS, ROOT, log_download, new_session, sha256_bytes, utc_now, write_csv  # noqa: E402

URL = "https://api.platform.opentargets.org/api/v4/graphql"
CACHE = DATA / "opentargets"

QUERIES = {
    "vitamin_B1": ["thiamine", "thiamine hydrochloride"],
    "vitamin_B2": ["riboflavin"],
    "vitamin_B3": ["niacin", "niacinamide", "nicotinamide"],
    "vitamin_B5": ["pantothenic acid", "calcium pantothenate"],
    "vitamin_B6": ["pyridoxine", "pyridoxal phosphate"],
    "vitamin_B7": ["biotin"],
    "vitamin_B9": ["folic acid", "leucovorin"],
    "vitamin_B12": ["cyanocobalamin", "hydroxocobalamin"],
    "vitamin_C": ["ascorbic acid"],
    "vitamin_A": ["retinol", "vitamin a", "retinyl palmitate"],
    "vitamin_D": ["cholecalciferol", "calcitriol"],
    "vitamin_E": ["tocopherol", "alpha-tocopherol", "tocopherol acetate"],
    "vitamin_K": ["phytonadione"],
    "coenzyme_Q10": ["ubidecarenone"],
    "lipoic_acid": ["thioctic acid"],
    "heme_iron": ["hemin"],
    "sam": ["ademetionine"],
    "manganese": ["manganese chloride", "manganese sulfate", "manganese"],
    "zinc": ["zinc sulfate", "zinc acetate"],
    "copper": ["cupric chloride", "cupric sulfate", "copper sulfate"],
    "iron": ["ferrous sulfate", "ferrous fumarate"],
    "cobalt": ["cobalt chloride", "cobaltous chloride"],
    "molybdenum": ["sodium molybdate"],
    "selenium": ["sodium selenite", "selenious acid"],
    "sulfate": ["sodium sulfate"],
    "mannose": ["mannose", "d-mannose"],
    "galactose": ["galactose", "d-galactose"],
    "fucose": ["fucose", "l-fucose"],
    "glucose": ["glucose", "dextrose", "d-glucose"],
    "fructose": ["fructose"],
    "ribose": ["ribose", "d-ribose"],
    "xylose": ["xylose"],
    "n_acetylglucosamine": ["acetylglucosamine", "n-acetylglucosamine", "n-acetyl-d-glucosamine"],
    "n_acetylgalactosamine": ["acetylgalactosamine", "n-acetylgalactosamine"],
    "sialic_acid": ["acetylneuraminic acid", "n-acetylneuraminic acid", "sialic acid"],
    "glucosamine": ["glucosamine"],
    "glucuronic_acid": ["glucuronic acid", "d-glucuronic acid"],
    "ribitol": ["ribitol"],
    "myo_inositol": ["inositol"],
    "uridine": ["uridine", "uridine triacetate"],
    "cytidine": ["cytidine"],
    "adenosine": ["adenosine"],
    "guanosine": ["guanosine"],
    "thymidine": ["thymidine"],
    "inosine": ["inosine"],
}


def gql(session, key: str, query: str):
    path = CACHE / f"{key}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    CACHE.mkdir(parents=True, exist_ok=True)
    resp = session.post(URL, json={"query": query}, timeout=60)
    body = resp.content
    log_download(
        {
            "url": URL,
            "request_key": key,
            "status": resp.status_code,
            "bytes": len(body),
            "sha256": sha256_bytes(body),
            "fetched_utc": utc_now(),
            "dest": str(path.relative_to(ROOT)),
        }
    )
    if resp.status_code != 200:
        raise RuntimeError(f"Open Targets HTTP {resp.status_code} for {key}")
    path.write_bytes(body)
    time.sleep(0.15)
    return json.loads(body)


def safe(q: str) -> str:
    return "".join(c if c.isalnum() else "_" for c in q)


def lookup(session, query: str) -> dict:
    # the query text only contains letters, digits, spaces and hyphens (checked by safe())
    gql_query = (
        "{ search(queryString: " + json.dumps(query) + ', entityNames: ["drug"], page: {index: 0, size: 15}) '
        "{ hits { id name } } }"
    )
    s = gql(session, f"search15_{safe(query)}", gql_query)
    hits = s["data"]["search"]["hits"]
    q = query.lower()
    # exact name only: a prefix match picks the wrong molecule (for example mannose 6-phosphate for mannose)
    pick = next((h for h in hits if h["name"].lower() == q), None)
    if not pick:
        return {"query": query, "matched_name": "", "chembl_id": "", "stage": "", "approved": "not found"}
    drug_query = "{ drug(chemblId: " + json.dumps(pick["id"]) + ") { id name maximumClinicalStage } }"
    d = gql(session, f"drug_{pick['id']}", drug_query)
    stage = (d["data"]["drug"] or {}).get("maximumClinicalStage") or ""
    return {
        "query": query,
        "matched_name": pick["name"],
        "chembl_id": pick["id"],
        "stage": stage,
        "approved": "yes" if stage == "APPROVAL" else "no",
    }


def version(session) -> str:
    d = gql(session, "meta", "{ meta { apiVersion { x y z } dataVersion { year month } } }")["data"]["meta"]
    return f"Open Targets Platform {d['dataVersion']['year']}.{d['dataVersion']['month']} (API {d['apiVersion']['x']}.{d['apiVersion']['y']}.{d['apiVersion']['z']})"


def fetch() -> None:
    session = new_session()
    for fam, qs in QUERIES.items():
        for q in qs:
            r = lookup(session, q)
            print(fam, r)


def merge() -> None:
    session = new_session()
    ver = version(session)
    rows = []
    by_family: dict[str, list[dict]] = {}
    for fam, qs in QUERIES.items():
        for q in qs:
            r = {"family": fam, **lookup(session, q), "registry": ver}
            rows.append(r)
            by_family.setdefault(fam, []).append(r)
    write_csv(RESULTS / "actionability_registry_check.csv", rows, list(rows[0].keys()))
    curated = {f["key"]: f["approved_form"] for f in V.FAMILIES}
    new_value = {}
    for fam, rs in by_family.items():
        ok = [r for r in rs if r["approved"] == "yes"]
        found = [r for r in rs if r["approved"] != "not found"]
        if ok:
            new_value[fam] = (
                "yes (" + ver.split(" (")[0] + ": " + ", ".join(sorted({r["matched_name"].lower() for r in ok})) + ")"
            )
        elif found:
            new_value[fam] = (
                "no ("
                + ver.split(" (")[0]
                + ": highest stage "
                + ", ".join(sorted({r["stage"] or "none" for r in found}))
                + ")"
            )
        else:
            new_value[fam] = "not assessed (not found in " + ver.split(" (")[0] + ")"
    with open(RESULTS / "gene_cofactor_table.csv", newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh)
        cols = rd.fieldnames
        trows = list(rd)
    for r in trows:
        fam = r["family"]
        if fam in new_value:
            r["approved_drug_form"] = new_value[fam]
            registry_said = not new_value[fam].startswith("not assessed")
            r["actionability_basis"] = (
                "approved form: registry_verified"
                if registry_said
                else "approved form: not assessed (no exact registry match)"
            ) + "; supplement status and safety flag: curated_unverified"
    write_csv(RESULTS / "gene_cofactor_table.csv", trows, cols)
    disagree = [
        (f, curated[f], new_value[f])
        for f in new_value
        if curated[f] in ("yes", "no")
        and not new_value[f].startswith("not assessed")
        and new_value[f].split(" ")[0] != curated[f]
    ]
    unverified = sorted(f for f in new_value if new_value[f].startswith("not assessed"))
    print("families with no exact registry match (approved form not assessed):", unverified)
    print("registry version:", ver)
    print("curated value disagrees with the registry for:", disagree)


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] not in ("fetch", "merge"):
        print(__doc__)
        sys.exit(2)
    {"fetch": fetch, "merge": merge}[sys.argv[1]]()
