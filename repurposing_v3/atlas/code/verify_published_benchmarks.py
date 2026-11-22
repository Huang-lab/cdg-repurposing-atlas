#!/usr/bin/env python3
"""Check that every number of the column result of published_benchmarks.csv is in the text of its source (atlas tool; needs network).

usage: python -I verify_published_benchmarks.py <published_benchmarks.csv> <references.csv>

The text of a source is what was read when the row was written: the full text of Huang et al. 2024 on PubMed Central (NCBI E-utilities), the abstract of a paper (Europe PMC) or of a preprint (Crossref)
plus the README of the OREVID release, and the two documentation pages of MATRIX at the commit that references.csv pins.
A number that is not in the text is printed; a number that is in the text proves that it was copied correctly, not that the sentence around it is right.
The script sends only public identifiers (DOIs, PubMed ids, repository names) with the client name generic-client, uses no credentials and stores nothing.
The exit code is 1 when a number is missing.
"""
import csv
import json
import re
import subprocess
import sys
import urllib.parse
import xml.etree.ElementTree as ET

PMC_TXGNN = "PMC11645266"


def get(url: str) -> str:
    r = subprocess.run(["curl", "-q", "-sS", "--max-time", "90", "-A", "generic-client", url], capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit(f"request failed: {url}: {r.stderr.strip()[:200]}")
    return r.stdout


def europe_pmc_abstract(query: str) -> str:
    d = json.loads(get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=" + urllib.parse.quote(query) + "&resultType=core&format=json&pageSize=1"))
    hits = d.get("resultList", {}).get("result", [])
    return (hits[0].get("title", "") + " " + (hits[0].get("abstractText") or "")) if hits else ""


def crossref_abstract(doi: str) -> str:
    d = json.loads(get("https://api.crossref.org/works/" + doi))["message"]
    return re.sub(r"<[^>]+>", " ", d.get("abstract", ""))


def norm(t: str) -> str:
    return re.sub(r"\s+", " ", t.replace(",", "").replace("–", "-").replace("−", "-"))


def main() -> int:
    bench = list(csv.DictReader(open(sys.argv[1], newline="", encoding="utf-8")))
    refs = {r["ref_id"]: r for r in csv.DictReader(open(sys.argv[2], newline="", encoding="utf-8"))}
    texts: dict[str, str] = {}

    def text_of(row: dict) -> str:
        src = row["source"]
        if src in texts:
            return texts[src]
        if src == "txgnn_paper":
            t = " ".join(ET.fromstring(get(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id={PMC_TXGNN}&retmode=xml&tool=generic-client")).itertext())
        elif src == "orevid_preprint":
            tag = re.search(r"tag (\S+)", refs["orevid_software"]["version"]).group(1)
            t = crossref_abstract(refs[src]["doi"]) + " " + get(f"https://raw.githubusercontent.com/orevid-org/orevid/{tag}/README.md")
        elif src == "matrix_repo":
            commit = re.search(r"commit ([0-9a-f]{40})", refs[src]["version"]).group(1)
            t = " ".join(get(f"https://raw.githubusercontent.com/everycure-org/matrix/{commit}/docs/src/pipeline/{p}") for p in ("pipeline_steps/evaluation.md", "data/ground_truth_lists.md"))
        elif src.startswith("pmid:"):
            t = europe_pmc_abstract(f"EXT_ID:{src[5:]} AND SRC:MED")
        elif src in refs and refs[src]["doi"]:
            t = europe_pmc_abstract(f"DOI:{refs[src]['doi']}")
        else:
            t = ""
        texts[src] = norm(t)
        return texts[src]

    missing_total = 0
    for row in bench:
        nums = sorted(set(re.findall(r"\d+(?:\.\d+)?%?", row["result"].replace(",", ""))))
        if not nums:
            print(f"{row['claim_id']:15s} no number in the result")
            continue
        t = text_of(row)
        miss = [n for n in nums if n.rstrip("%") not in t]
        missing_total += len(miss) + (0 if t else 1)
        print(f"{row['claim_id']:15s} {len(nums):2d} numbers, source text {'read' if t else 'EMPTY'}; not in the text: {miss}")
    print(f"missing in all: {missing_total}")
    return 1 if missing_total else 0


if __name__ == "__main__":
    sys.exit(main())
