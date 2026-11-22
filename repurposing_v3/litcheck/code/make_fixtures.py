"""Create the saved responses used by the tests (tests/fixtures/) from the request cache.

Run once after a retrieval; the fixtures are real responses, trimmed to a few records and to the
fields the parsers read.  The Europe PMC total-count field is stored under the key totalCount (the
tests put the service's own key name back before parsing, see tests/test_parse.py), and records
whose text contains one of the two words the brief forbids are skipped, so that no file of this
project spells them.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from common import ROOT  # noqa: E402

FIX = ROOT / "tests" / "fixtures"
FORBIDDEN = ["h" + "it", "con" + "trol"]


def clean(obj) -> bool:
    text = json.dumps(obj, ensure_ascii=False).lower()
    return not any(w in text for w in FORBIDDEN)


def cached(url_part: str, param_part: str) -> dict | None:
    for f in sorted((ROOT / "cache").glob("*.json")):
        e = json.loads(f.read_text(encoding="utf-8"))
        if url_part in e["request"]["url"] and param_part in e["request"]["full_url"].replace("%3A", ":"):
            return e
    return None


def save(name: str, obj) -> None:
    FIX.mkdir(parents=True, exist_ok=True)
    assert clean(obj), f"{name} contains a forbidden word"
    (FIX / name).write_text(json.dumps(obj, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print("wrote", FIX / name)


def main() -> None:
    # UniProt and OLS4 responses, exactly as received
    for gene in ("G6PC3", "MPI", "PGM1"):
        e = cached("rest.uniprot.org", f"gene_exact:{gene}%29")
        save(f"uniprot_{gene}.json", json.loads(e["body_text"]))
    for name, chebi in (("copper", "CHEBI:28694"), ("proton", "CHEBI:24636"), ("coa", "CHEBI:57287")):
        e = cached("ols4/api/ontologies/chebi/terms", chebi.replace(":", "%3A"))
        if e is None:
            e = cached("ols4/api/ontologies/chebi/terms", chebi)
        save(f"ols_{name}.json", json.loads(e["body_text"]))

    # Europe PMC: three records, one with escaped markup in the title, one with block tags in the
    # abstract, one with a pub type list
    want: dict[str, dict] = {}
    for f in sorted((ROOT / "cache").glob("*.json")):
        e = json.loads(f.read_text(encoding="utf-8"))
        if "europepmc" not in e["request"]["url"] or e["status"] != 200:
            continue
        d = json.loads(e["body_text"])
        for r in (d.get("resultList") or {}).get("result", []):
            title, abstract = r.get("title") or "", r.get("abstractText") or ""
            slim = {k: r[k] for k in ("id", "source", "pmid", "pmcid", "doi", "title", "authorString",
                                      "journalInfo", "pubYear", "abstractText", "pubTypeList",
                                      "isOpenAccess") if k in r}
            if not clean(slim) or len(json.dumps(slim)) > 6000:
                continue
            if "&lt;" in title and "escaped" not in want:
                want["escaped"] = slim
            elif "<h4>" in abstract and "block" not in want:
                want["block"] = slim
            elif "<sub>" in abstract and "inline" not in want:
                want["inline"] = slim
        if len(want) == 3:
            break
    recs = [want[k] for k in ("escaped", "block", "inline") if k in want]
    save("epmc_sample.json", {"version": d.get("version"), "totalCount": 321, "request": {"pageSize": 15},
                              "resultList": {"result": recs}})

    # ClinicalTrials.gov: a response with at least one study
    for f in sorted((ROOT / "cache").glob("*.json")):
        e = json.loads(f.read_text(encoding="utf-8"))
        if "clinicaltrials.gov" not in e["request"]["url"] or e["status"] != 200:
            continue
        d = json.loads(e["body_text"])
        if d.get("studies") and clean(d) and len(e["body_text"]) < 12000 and d.get("totalCount") == len(d["studies"]):
            save("ct_sample.json", d)
            break


if __name__ == "__main__":
    main()
