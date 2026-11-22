"""MATRIX arm, step 2: map the Every Cure drug list to the frozen libraries L_drug and L_nutr by identifier and by name (no label is read).

Routes (all are independent routes to the same molecule; a library item matched by any route receives the MATRIX drug):
  chebi_id        : the MATRIX translator id is CHEBI:n and equals the ChEBI id of a library item (L_nutr has a chebi_id column);
  inchikey        : MATRIX translator CHEBI:n -> ChEBI standard InChIKey (ChEBI flat file structures.tsv.gz) equals the full InChIKey of a library item;
  (inchikey_conn  : equality of the first InChIKey block only, i.e. one skeleton with any stereochemistry; NOT USED, see DEVIATIONS.md D3:
                    it joins distinct drugs such as doxorubicin and epirubicin, dextromethorphan and levomethorphan, mannitol and galactitol;
                    the 174 matches that rest on it alone are written to work/drug_to_library_rejected_connectivity_only.csv)
  name            : the normalised name, a synonym, or an `aggregated_with` entry of the MATRIX drug equals the normalised library name
                    (lower case, accents removed, every run of non-alphanumerics one space, HTML tags removed; a leading stereo descriptor
                    D, L, DL, alpha-D, beta-D, alpha-L, beta-L is stripped as a second attempt; no fuzzy matching).
Outputs (work/): drug_to_library.csv (one row per MATRIX drug, library item and route), drug_mapping_summary.json
Run: python -I code/map_drugs.py
"""
from __future__ import annotations

import collections
import csv
import json
import os
import pathlib
import re
import unicodedata

import duckdb
import polars as pl

ROOT = pathlib.Path(__file__).resolve().parent.parent
REPO = pathlib.Path(os.environ.get("REPURPOSING_ROOT", str(ROOT.parent.parent)))   # .../repurposing
SHARED = REPO / "shared" / "library_v2"
KG = REPO / "kg_controls" / "data"
WORK = ROOT / "work"

STEREO = re.compile(r"^(?:alpha d|beta d|alpha l|beta l|dl|d|l)\s+")
TAGS = re.compile(r"</?[A-Za-z]+>")


def norm(s) -> str:
    if s is None:
        return ""
    s = unicodedata.normalize("NFKD", TAGS.sub("", str(s)))
    s = "".join(ch for ch in s if not unicodedata.combining(ch))
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def strip_stereo(n: str) -> str:
    return STEREO.sub("", n)


def load_library(name: str):
    rows = list(csv.DictReader(open(SHARED / f"{name}.csv", newline="", encoding="utf-8")))
    idx = {"rows": rows, "by_name": collections.defaultdict(list), "by_key": collections.defaultdict(list),
           "by_conn": collections.defaultdict(list), "by_chebi": collections.defaultdict(list)}
    for r in rows:
        iid = r["intervention_id"]
        n = norm(r["name"])
        if n:
            idx["by_name"][n].append(iid)
            s = strip_stereo(n)
            if s != n:
                idx["by_name"][s].append(iid)
        if r.get("inchikey"):
            idx["by_key"][r["inchikey"]].append(iid)
        if r.get("inchikey_connectivity"):
            idx["by_conn"][r["inchikey_connectivity"]].append(iid)
        if r.get("chebi_id"):
            idx["by_chebi"][r["chebi_id"]].append(iid)
    idx["name_of"] = {r["intervention_id"]: r["name"] for r in rows}
    return idx


def chebi_inchikeys(path: pathlib.Path) -> dict[str, set[str]]:
    con = duckdb.connect()
    con.execute("PRAGMA threads=2")
    con.execute("PRAGMA memory_limit='3GB'")
    q = (f"select compound_id, standard_inchi_key from read_csv('{path}', delim='\\t', header=true, quote='\"', escape='\"', "
         f"all_varchar=true, compression='gzip', parallel=false, strict_mode=false) where standard_inchi_key is not null and standard_inchi_key <> ''")
    out: dict[str, set[str]] = collections.defaultdict(set)
    for cid, key in con.execute(q).fetchall():
        out[f"CHEBI:{cid}"].add(key)
    return out


def main() -> None:
    dl = pl.read_parquet(KG / "matrix_lists" / "drug_list.parquet")
    ds = pl.read_parquet(KG / "derived" / "drug_stats.parquet")
    n_dis = {r["source_ec_id"]: r["n_diseases"] for r in ds.iter_rows(named=True)}
    libs = {"L_drug": load_library("L_drug"), "L_nutr": load_library("L_nutr")}
    keys = chebi_inchikeys(ROOT / "data" / "chebi" / "structures.tsv.gz")

    out_rows = []
    rejected = []
    per_drug = {}
    n_active = 0
    for r in dl.iter_rows(named=True):
        if r["deleted"]:
            continue
        n_active += 1
        ec = r["id"]
        names = [r["name"]] + list(r["synonyms"] or []) + list(r["aggregated_with"] or [])
        nn = {norm(x) for x in names if x}
        nn |= {strip_stereo(x) for x in nn}
        nn.discard("")
        tid = r["translator_id"] or ""
        chebi = tid if tid.startswith("CHEBI:") else ""
        ikeys = keys.get(chebi, set()) if chebi else set()
        iconn = {k.split("-")[0] for k in ikeys}
        found = {}   # (library, id) -> set(routes)
        for lib, idx in libs.items():
            if chebi:
                for iid in idx["by_chebi"].get(chebi, []):
                    found.setdefault((lib, iid), set()).add("chebi_id")
            for k in ikeys:
                for iid in idx["by_key"].get(k, []):
                    found.setdefault((lib, iid), set()).add("inchikey")
            for k in iconn:
                for iid in idx["by_conn"].get(k, []):
                    found.setdefault((lib, iid), set()).add("inchikey_conn")
            for n in nn:
                for iid in idx["by_name"].get(n, []):
                    found.setdefault((lib, iid), set()).add("name")
        per_drug[ec] = {"name": r["name"], "chebi": chebi, "has_inchikey": bool(ikeys), "n_diseases": n_dis.get(ec, 0), "libs": []}
        for (lib, iid), routes in sorted(found.items(), key=lambda kv: (kv[0][0], int(kv[0][1].split(":")[1]))):
            if routes == {"inchikey_conn"}:
                rejected.append({"matrix_ec_id": ec, "matrix_name": r["name"], "library": lib, "intervention_id": iid, "library_name": libs[lib]["name_of"][iid]})
                continue
            routes = routes - {"inchikey_conn"}
            out_rows.append({"matrix_ec_id": ec, "matrix_name": r["name"], "matrix_translator_id": tid, "library": lib, "intervention_id": iid,
                             "library_name": libs[lib]["name_of"][iid], "routes": "+".join(sorted(routes)),
                             "matrix_rows_scored": n_dis.get(ec, 0)})
    for x in out_rows:
        per_drug[x["matrix_ec_id"]]["libs"] = sorted(set(per_drug[x["matrix_ec_id"]]["libs"]) | {x["library"]})
    WORK.mkdir(exist_ok=True)
    with open(WORK / "drug_to_library_rejected_connectivity_only.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["matrix_ec_id", "matrix_name", "library", "intervention_id", "library_name"])
        w.writeheader()
        w.writerows(rejected)
    with open(WORK / "drug_to_library.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)

    def count_drugs(lib, scored_only=False):
        return len({d for d, v in per_drug.items() if lib in v["libs"] and (v["n_diseases"] > 0 or not scored_only)})

    summary = {
        "matrix_drug_list_rows": dl.height, "matrix_drugs_not_deleted": n_active,
        "matrix_drugs_with_scores": sum(1 for v in per_drug.values() if v["n_diseases"] > 0),
        "matrix_drugs_with_chebi_translator_id": sum(1 for v in per_drug.values() if v["chebi"]),
        "matrix_drugs_with_chebi_inchikey": sum(1 for v in per_drug.values() if v["has_inchikey"]),
        "matrix_drugs_mapped_to_L_drug": count_drugs("L_drug"), "matrix_drugs_mapped_to_L_drug_with_scores": count_drugs("L_drug", True),
        "matrix_drugs_mapped_to_L_nutr": count_drugs("L_nutr"), "matrix_drugs_mapped_to_L_nutr_with_scores": count_drugs("L_nutr", True),
        "matrix_drugs_mapped_to_neither": sum(1 for v in per_drug.values() if not v["libs"]),
        "matrix_drugs_with_scores_mapped_to_neither": sum(1 for v in per_drug.values() if not v["libs"] and v["n_diseases"] > 0),
        "library_items_with_a_matrix_drug": {lib: len({x["intervention_id"] for x in out_rows if x["library"] == lib}) for lib in libs},
        "library_items_with_a_scored_matrix_drug": {lib: len({x["intervention_id"] for x in out_rows if x["library"] == lib and x["matrix_rows_scored"] > 0}) for lib in libs},
        "library_sizes": {lib: len(idx["rows"]) for lib, idx in libs.items()},
        "route_counts_rows": dict(collections.Counter(x["routes"] for x in out_rows)),
        "connectivity_only_matches_not_used": len(rejected),
        "library_items_matched_by_several_matrix_drugs": {lib: sum(1 for k, v in collections.Counter(x["intervention_id"] for x in out_rows if x["library"] == lib).items() if v > 1) for lib in libs},
        "unscored_matrix_drugs_mapped_examples": sorted({v["name"] for v in per_drug.values() if v["libs"] and v["n_diseases"] == 0})[:40],
        "scored_matrix_drugs_mapped_to_neither_examples": sorted({v["name"] for v in per_drug.values() if not v["libs"] and v["n_diseases"] > 0})[:60],
    }
    (WORK / "drug_mapping_summary.json").write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
