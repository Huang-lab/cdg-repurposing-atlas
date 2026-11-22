"""Read, check and describe the reference tables of the atlas (atlas tool).

The tables live in atlas/inputs/sources:
  references.csv   the curated list of methods, databases, datasets and gene-list sources (one row per source)
  literature.csv   the papers and trials behind the leads (one row per paper), resolved through PubMed, Crossref, Europe PMC and ClinicalTrials.gov
  checks.csv       the result of the link and title checks of both tables (written by verify_references.py and fetch_literature.py)
This module has no network code.
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

GROUPS = [
    ("method", "Methods and models"),
    ("data", "Data resources"),
    ("omics", "Public omics datasets"),
    ("genes", "Gene list and disease classification"),
    ("known", "Evidence behind known treatments"),
]
KINDS = ("article", "preprint", "proceedings", "database", "repository", "software", "dataset", "guideline", "web")
# where a source is used: the method keys of the Other methods tab and the parts of the programme
USED_IN = {
    "ranker": "nutrient ranker", "maps": "pathway maps", "truth": "sealed-test labels", "d1": "drug ranker D1", "d2": "drug ranker D2", "targets": "target matcher", "matrix": "MATRIX",
    "accumulation": "accumulation module", "flux": "flux bypass", "l1000": "L1000 signatures", "orevid": "OREVID", "reversal": "expression reversal", "txgnn": "TxGNN", "litcheck": "blinded literature check",
    "validation": "bench validation plan", "omics": "omics datasets", "slc35a2": "SLC35A2 review", "genes": "gene list", "atlas": "atlas build",
    "pmm2": "PMM2 chaperone screen", "glm101": "GLM101 proteome check",
    "confidence": "Confidence tab",
}
METHOD_KEYS = ("d2", "d1", "targets", "matrix", "accumulation", "flux", "l1000", "orevid", "reversal")
LIT_GROUPS = [
    ("shortlist", "Prior art checked for the shortlist pairs"),
    ("lit", "Mechanism-level prior art found by the blinded literature check"),
    ("validation", "Sources of the bench validation plan"),
    ("truth", "Sources of the 33-row CDG truth set"),
    ("slc35a2", "SLC35A2 review"),
    ("patch", "Rows of the flux model extension that cite papers"),
    ("methods", "Papers cited in the evidence notes of the Other methods tab"),
    ("benchmarks", "Published benchmarks of the methods"),
    ("deck", "Other papers named in the deck"),
    ("notes", "Papers named in the notes of this registry"),
]
REF_COLUMNS = ["ref_id", "group", "kind", "short", "authors", "year", "title", "venue", "doi", "pmid", "url", "version", "license", "used_for", "used_in", "note"]
LIT_COLUMNS = ["key", "pmid", "pmcid", "doi", "title", "authors", "year", "journal", "kind", "groups", "linked_to", "url", "status", "checked_utc", "notes"]
CHECK_COLUMNS = ["ref_id", "check", "target", "status", "detail", "checked_utc"]
# how a paper is tied to a shortlist pair: the column of the shortlist that names it (literature_ids.csv, column source) decides
ROLE_OF_SOURCE = {"shortlist:pmids": "l", "shortlist:nct_ids": "l", "shortlist:one_line_summary": "s", "shortlist:contra_evidence": "c", "shortlist:caveats": "n", "shortlist:source_note": "n"}
ROLE_LABEL = {"c": "contrary evidence", "s": "cited in the summary", "l": "listed, not cited in the summary", "n": "named in the notes only"}
ROLE_PRIORITY = "csln"
EM_DASH = chr(0x2014)


def read_csv(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def split_tags(s: str) -> list[str]:
    return [t.strip() for t in (s or "").split(";") if t.strip()]


def pair_roles(lit: list[dict], ids: list[dict]) -> dict[str, dict[str, str]]:
    """For each paper key and shortlist pair that names it, the role of the paper for the pair: c contrary evidence, s cited in the pair's summary, l listed but not cited in the summary, n named in the notes only."""
    idx: dict[str, str] = {}
    for x in lit:
        idx[x["key"]] = x["key"]
        for f in ("pmid", "pmcid"):
            if x[f]:
                idx[x[f]] = x["key"]
        if x["doi"]:
            idx[x["doi"].lower()] = x["key"]
    codes: dict[str, dict[str, set]] = {}
    for r in ids:
        code = ROLE_OF_SOURCE.get(r["source"])
        if not code:
            continue
        k = idx.get(r["id"].lower() if r["id_type"] == "doi" else r["id"])
        if k is None:
            raise ValueError(f"an identifier of literature_ids.csv has no paper in literature.csv: {r['id']}")
        for pair in split_tags(r["linked_to"]):
            if re.fullmatch(r"P\d\d", pair):
                codes.setdefault(k, {}).setdefault(pair, set()).add(code)
    return {k: {pair: next(c for c in ROLE_PRIORITY if c in cs) for pair, cs in d.items()} for k, d in codes.items()}


def link_status(ref_id: str, checks: list[dict]) -> str:
    """'ok' when every check of the source passed, 'blocked' when a site refuses scripted access but nothing failed, otherwise 'fail' or 'unchecked'."""
    st = [c["status"] for c in checks if c["ref_id"] == ref_id]
    if not st:
        return "unchecked"
    if "fail" in st:
        return "fail"
    if "blocked" in st:
        return "blocked"
    return "warn" if "warn" in st else "ok"


def validate(refs: list[dict], lit: list[dict], checks: list[dict], cautions: list[dict] | None = None) -> list[str]:
    """Return the problems of the tables (an empty list means they are consistent)."""
    bad: list[str] = []
    for c in cautions or []:
        if c["key"] not in {x["key"] for x in lit}:
            bad.append(f"caution for an unknown paper {c['key']}")
        if not c["caution"].strip() or EM_DASH in c["caution"]:
            bad.append(f"caution of {c['key']} is empty or has an em dash")
    gset = {g for g, _ in GROUPS}
    seen: set[str] = set()
    for r in refs:
        i = r["ref_id"]
        if not re.fullmatch(r"[a-z][a-z0-9_]*", i):
            bad.append(f"ref_id {i!r} is not snake_case")
        if i in seen:
            bad.append(f"duplicate ref_id {i}")
        seen.add(i)
        if r["group"] not in gset:
            bad.append(f"{i}: group {r['group']!r}")
        if r["kind"] not in KINDS:
            bad.append(f"{i}: kind {r['kind']!r}")
        for col in ("short", "title", "url", "used_for", "used_in"):
            if not r[col].strip():
                bad.append(f"{i}: empty {col}")
        if not r["url"].startswith("https://"):
            bad.append(f"{i}: url is not https")
        if r["doi"] and not re.fullmatch(r"10\.\d{4,9}/\S+", r["doi"]):
            bad.append(f"{i}: doi {r['doi']!r}")
        if r["pmid"] and not re.fullmatch(r"\d{1,9}", r["pmid"]):
            bad.append(f"{i}: pmid {r['pmid']!r}")
        if r["year"] and not re.fullmatch(r"(19|20)\d\d", r["year"]):
            bad.append(f"{i}: year {r['year']!r}")
        for t in split_tags(r["used_in"]):
            if t not in USED_IN:
                bad.append(f"{i}: used_in tag {t!r}")
        for col, v in r.items():
            if v and (EM_DASH in v or re.search(r"\bnan\b", v)):
                bad.append(f"{i}: column {col} has an em dash or the word nan")
        if link_status(i, checks) in ("fail", "unchecked", "warn"):
            bad.append(f"{i}: link check is {link_status(i, checks)}")
    for c in checks:
        if c["ref_id"] not in seen and not c["ref_id"].startswith("lit:"):
            bad.append(f"check for unknown source {c['ref_id']}")
    lseen: set[str] = set()
    lgroups = {g for g, _ in LIT_GROUPS}
    for x in lit:
        k = x["key"]
        if k in lseen:
            bad.append(f"duplicate literature key {k}")
        lseen.add(k)
        if x["status"] != "ok":
            bad.append(f"literature {k}: status {x['status']}")
        if not x["title"].strip() or not x["url"].startswith("https://"):
            bad.append(f"literature {k}: title or url missing")
        for g in split_tags(x["groups"]):
            if g not in lgroups:
                bad.append(f"literature {k}: group {g!r}")
        for col, v in x.items():
            if v and (EM_DASH in v or re.fullmatch(r"nan", v.strip())):
                bad.append(f"literature {k}: column {col} has an em dash or nan")
    return bad
