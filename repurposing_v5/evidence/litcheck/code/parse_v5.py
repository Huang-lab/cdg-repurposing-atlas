"""Parsers for the PubMed E-utilities and ClinicalTrials.gov (API v2) responses of the harvest.

Adapted from `repurposing_v3/litcheck/code/parse.py` (copied, never imported): the Europe PMC parser is gone (Europe PMC is not used in this step),
the ClinicalTrials.gov parser keeps the earlier fields and adds the completion date and the listed reference PMIDs, and a PubMed XML parser is new.
Pure functions of the response text.
Response bodies are untrusted: they are parsed as data and nothing in them is ever executed, followed or used to build another request.
"""
from __future__ import annotations

import html
import json
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field

# Markup comes both as raw tags and as escaped tags (for example "&lt;i&gt;"), so entities are unescaped first and the tags removed afterwards.
# Block level tags separate words (a blank is inserted); inline tags (sub, sup, i, b, em ...) are removed without a blank so that 'Glc<sub>3</sub>Man'
# reads 'Glc3Man' and a tag inside a word does not split it.  Only tags with known names are removed, so a text such as 'P < 0.05' stays intact.
_BLOCK_NAMES = r"(?:p|h[1-6]|br|div|li|ul|ol|title|sec|abstract|label|caption|tr|td|th|table|blockquote|hr)"
_INLINE_NAMES = (r"(?:i|b|u|s|em|strong|sub|sup|small|big|span|a|sc|italic|bold|inf|abbr|code|tt|font|"
                 r"strike|ins|del|cite|q|xref|ext-link|named-content|monospace|underline|roman|"
                 r"sans-serif|styled-content|math|mml:[a-z]+|svg|img)")
_BLOCK_TAG_RE = re.compile(r"</?" + _BLOCK_NAMES + r"(?:\s[^<>]*)?/?>", re.IGNORECASE)
_INLINE_TAG_RE = re.compile(r"</?" + _INLINE_NAMES + r"(?:\s[^<>]*)?/?>", re.IGNORECASE)
_BLANKS_RE = re.compile(r"\s+")
_YEAR_RE = re.compile(r"(?<!\d)(1[5-9]\d\d|20\d\d)(?!\d)")


class ParseError(ValueError):
    """The response is not the expected shape."""


def clean_markup(text: str | None) -> str:
    """Plain text of a title or abstract: entities unescaped, block tags become a blank, inline tags vanish, blanks collapsed."""
    if not text:
        return ""
    out = html.unescape(text)
    out = _BLOCK_TAG_RE.sub(" ", out)
    out = _INLINE_TAG_RE.sub("", out)
    return _BLANKS_RE.sub(" ", out).strip()


def year_of(text: str | None) -> str:
    """The first four-digit year in a date text such as '2019 Jan-Feb' or '2022-11-10'; empty when there is none."""
    m = _YEAR_RE.search(text or "")
    return m.group(1) if m else ""


# ---------------------------------------------------------------------------------------------
# PubMed esearch (JSON)
# ---------------------------------------------------------------------------------------------
@dataclass
class Esearch:
    count: int
    ids: list[str]
    translation: str = ""
    warnings: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)


def parse_esearch(text: str) -> Esearch:
    """The total number of hits, the ids in the order returned, and what PubMed says about the query it understood."""
    try:
        d = json.loads(text)
    except json.JSONDecodeError as exc:
        raise ParseError(f"not JSON: {exc}") from exc
    res = d.get("esearchresult") if isinstance(d, dict) else None
    if not isinstance(res, dict) or "count" not in res or not isinstance(res.get("idlist"), list):
        raise ParseError("no esearchresult with a count and an id list")
    if res.get("ERROR"):
        raise ParseError(f"esearch error: {str(res['ERROR'])[:200]}")
    try:
        count = int(res["count"])
    except (TypeError, ValueError) as exc:
        raise ParseError("the count is not a number") from exc
    warnings: list[str] = []
    for key, value in (res.get("warninglist") or {}).items():
        warnings += [f"{key}: {v}" for v in (value if isinstance(value, list) else [value])]
    errors: list[str] = []
    for key, value in (res.get("errorlist") or {}).items():
        errors += [f"{key}: {v}" for v in (value if isinstance(value, list) else [value])]
    return Esearch(count=count, ids=[str(i) for i in res["idlist"]], translation=str(res.get("querytranslation") or ""),
                   warnings=warnings, errors=errors)


def is_valid_esearch(text: str) -> bool:
    try:
        parse_esearch(text)
        return True
    except ParseError:
        return False


# ---------------------------------------------------------------------------------------------
# PubMed efetch (XML)
# ---------------------------------------------------------------------------------------------
def _flat(node: ET.Element | None) -> str:
    """Text of an element with inline markup removed and blanks collapsed ('Glc<sub>3</sub>Man' reads 'Glc3Man')."""
    if node is None:
        return ""
    return clean_markup("".join(node.itertext()))


def _abstract(node: ET.Element | None) -> str:
    """The abstract as one text: each section is 'LABEL: text' when it has a label, sections are joined by a blank."""
    if node is None:
        return ""
    parts = []
    for section in node.findall("AbstractText"):
        body = _flat(section)
        if not body:
            continue
        label = (section.get("Label") or "").strip()
        parts.append(f"{label}: {body}" if label and label.upper() not in ("UNLABELLED", "UNASSIGNED") else body)
    return " ".join(parts)


def _id_of(parent: ET.Element | None, kind: str) -> str:
    if parent is None:
        return ""
    for node in parent.findall("ArticleId"):
        if node.get("IdType") == kind and (node.text or "").strip():
            return node.text.strip()
    return ""


def _article(node: ET.Element) -> dict:
    mc = node.find("MedlineCitation")
    art = mc.find("Article") if mc is not None else None
    if mc is None or art is None:
        raise ParseError("a PubmedArticle without MedlineCitation/Article")
    pmid = _flat(mc.find("PMID"))
    if not pmid:
        raise ParseError("a PubmedArticle without a PMID")
    pubdate = art.find("Journal/JournalIssue/PubDate")
    year = ""
    if pubdate is not None:
        year = year_of(_flat(pubdate.find("Year"))) or year_of(_flat(pubdate.find("MedlineDate")))
    if not year:
        year = year_of(_flat(art.find("ArticleDate/Year")))
    ids = node.find("PubmedData/ArticleIdList")
    doi = _id_of(ids, "doi")
    if not doi:
        for loc in art.findall("ELocationID"):
            if loc.get("EIdType") == "doi" and (loc.text or "").strip():
                doi = loc.text.strip()
                break
    abstract = _abstract(art.find("Abstract"))
    return {
        "source": "pubmed", "kind": "article", "id": pmid, "pmid": pmid, "pmcid": _id_of(ids, "pmc"), "doi": doi, "year": year,
        "journal": _flat(art.find("Journal/Title")) or _flat(art.find("Journal/ISOAbbreviation")),
        "title": _flat(art.find("ArticleTitle")), "abstract": abstract, "has_abstract": bool(abstract),
        "pub_types": [t for t in (_flat(p) for p in art.findall("PublicationTypeList/PublicationType")) if t],
    }


def _book(node: ET.Element) -> dict:
    bd = node.find("BookDocument")
    if bd is None:
        raise ParseError("a PubmedBookArticle without BookDocument")
    pmid = _flat(bd.find("PMID"))
    if not pmid:
        raise ParseError("a PubmedBookArticle without a PMID")
    abstract = _abstract(bd.find("Abstract"))
    ids = bd.find("ArticleIdList")
    return {
        "source": "pubmed", "kind": "book", "id": pmid, "pmid": pmid, "pmcid": _id_of(ids, "pmc"), "doi": _id_of(ids, "doi"),
        "year": year_of(_flat(bd.find("Book/PubDate/Year")) or _flat(bd.find("Book/PubDate/MedlineDate"))),
        "journal": _flat(bd.find("Book/BookTitle")),
        "title": _flat(bd.find("ArticleTitle")) or _flat(bd.find("Book/BookTitle")), "abstract": abstract, "has_abstract": bool(abstract),
        "pub_types": [t for t in (_flat(p) for p in bd.findall("PublicationType")) if t],
    }


def parse_pubmed_xml(text: str) -> list[dict]:
    """The records of an efetch answer, in the order of the answer (journal articles and book chapters)."""
    if "<!ENTITY" in text:
        raise ParseError("the response declares XML entities, which this parser never expands")
    try:
        root = ET.fromstring(text)
    except ET.ParseError as exc:
        raise ParseError(f"not XML: {exc}") from exc
    if root.tag != "PubmedArticleSet":
        raise ParseError(f"unexpected root element {root.tag!r}")
    records = []
    for node in root:
        if node.tag == "PubmedArticle":
            records.append(_article(node))
        elif node.tag == "PubmedBookArticle":
            records.append(_book(node))
    return records


def is_valid_pubmed_xml(text: str) -> bool:
    try:
        parse_pubmed_xml(text)
        return True
    except ParseError:
        return False


# ---------------------------------------------------------------------------------------------
# ClinicalTrials.gov API v2 (JSON)
# ---------------------------------------------------------------------------------------------
def normalize_study(s: dict) -> dict:
    ps = s.get("protocolSection") or {}
    idm = ps.get("identificationModule") or {}
    st = ps.get("statusModule") or {}
    des = ps.get("designModule") or {}
    desc = ps.get("descriptionModule") or {}
    ivs = (ps.get("armsInterventionsModule") or {}).get("interventions") or []
    refs = (ps.get("referencesModule") or {}).get("references") or []
    start = (st.get("startDateStruct") or {}).get("date") or ""
    summary = clean_markup(desc.get("briefSummary"))
    return {
        "source": "clinicaltrials",
        "id": idm.get("nctId") or "",
        "nct_id": idm.get("nctId") or "",
        "title": clean_markup(idm.get("briefTitle")),
        "official_title": clean_markup(idm.get("officialTitle")),
        "overall_status": st.get("overallStatus") or "",
        "why_stopped": clean_markup(st.get("whyStopped")),
        "start_date": start,
        "completion_date": (st.get("completionDateStruct") or {}).get("date") or "",
        "year": year_of(start),
        "conditions": [clean_markup(c) for c in ((ps.get("conditionsModule") or {}).get("conditions") or [])],
        "interventions": [{"type": i.get("type") or "", "name": clean_markup(i.get("name"))} for i in ivs],
        "has_results": bool(s.get("hasResults", False)),
        "phases": list(des.get("phases") or []),
        "study_type": des.get("studyType") or "",
        "abstract": summary,
        "has_abstract": bool(summary),
        "reference_pmids": [str(r["pmid"]) for r in refs if isinstance(r, dict) and r.get("pmid")],
    }


def parse_ct_response(text: str) -> tuple[int | None, list[dict]]:
    """(total number of matching studies, normalized studies in the order returned)."""
    try:
        d = json.loads(text)
    except json.JSONDecodeError as exc:
        raise ParseError(f"not JSON: {exc}") from exc
    if not isinstance(d, dict) or "studies" not in d:
        raise ParseError("no studies list in the response")
    total = d.get("totalCount")
    studies = [normalize_study(s) for s in (d["studies"] or [])]
    return (total if isinstance(total, int) else None), studies


def is_valid_ct(text: str) -> bool:
    try:
        parse_ct_response(text)
        return True
    except ParseError:
        return False
