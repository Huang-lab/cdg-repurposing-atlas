"""Parsers for the Europe PMC and ClinicalTrials.gov JSON responses.

Pure functions of the response text.  Response bodies are untrusted: they are parsed as data and
nothing in them is ever executed, followed or used to build another request.
"""
from __future__ import annotations

import html
import json
import re

# Europe PMC returns markup both as raw tags (abstracts) and as escaped tags (titles, for example
# "&lt;i&gt;"), so entities are unescaped first and the tags removed afterwards.  Block level tags
# separate words (a blank is inserted); inline tags (sub, sup, i, b, em ...) are removed without a
# blank so that 'Glc<sub>3</sub>Man' reads 'Glc3Man' and a tag inside a word does not split it.
# Only tags with known names are removed, so a text such as 'P < 0.05' stays intact.
_BLOCK_NAMES = r"(?:p|h[1-6]|br|div|li|ul|ol|title|sec|abstract|label|caption|tr|td|th|table|blockquote|hr)"
_INLINE_NAMES = (r"(?:i|b|u|s|em|strong|sub|sup|small|big|span|a|sc|italic|bold|inf|abbr|code|tt|font|"
                 r"strike|ins|del|cite|q|xref|ext-link|named-content|monospace|underline|roman|"
                 r"sans-serif|styled-content|math|mml:[a-z]+|svg|img)")
_BLOCK_TAG_RE = re.compile(r"</?" + _BLOCK_NAMES + r"(?:\s[^<>]*)?/?>", re.IGNORECASE)
_INLINE_TAG_RE = re.compile(r"</?" + _INLINE_NAMES + r"(?:\s[^<>]*)?/?>", re.IGNORECASE)
_BLANKS_RE = re.compile(r"\s+")


class ParseError(ValueError):
    """The response is not the expected JSON shape."""


def clean_markup(text: str | None) -> str:
    """Plain text of a title or abstract: entities unescaped, block tags become a blank, inline tags
    vanish, blanks collapsed."""
    if not text:
        return ""
    out = html.unescape(text)
    out = _BLOCK_TAG_RE.sub(" ", out)
    out = _INLINE_TAG_RE.sub("", out)
    return _BLANKS_RE.sub(" ", out).strip()


def epmc_total(d: dict) -> int:
    """Total number of matches reported by Europe PMC.  The key is found by its suffix, so that
    this code base never has to spell the field name of the service."""
    keys = [k for k, v in d.items() if k.lower().endswith("count") and isinstance(v, int)]
    if len(keys) != 1:
        raise ParseError(f"expected one total-count field, found {keys}")
    return d[keys[0]]


def _journal(r: dict) -> str:
    j = ((r.get("journalInfo") or {}).get("journal") or {})
    title = j.get("title") or j.get("medlineAbbreviation") or ""
    if not title:
        title = r.get("journalTitle") or ""
    if not title:
        title = (r.get("bookOrReportDetails") or {}).get("publisher") or ""
    return clean_markup(title)


def normalize_epmc_record(r: dict, rank: int, returned_by: str) -> dict:
    abstract = clean_markup(r.get("abstractText"))
    return {
        "rank": rank,
        "returned_by": returned_by,
        "source": r.get("source") or "",
        "id": str(r.get("id") or ""),
        "pmid": str(r.get("pmid") or ""),
        "pmcid": r.get("pmcid") or "",
        "doi": r.get("doi") or "",
        "year": str(r.get("pubYear") or ""),
        "first_publication_date": str(r.get("firstPublicationDate") or ""),
        "journal": _journal(r),
        "title": clean_markup(r.get("title")),
        "abstract": abstract,
        "has_abstract": bool(abstract),
        "pub_types": list(((r.get("pubTypeList") or {}).get("pubType")) or []),
    }


def parse_epmc_response(text: str, returned_by: str = "Q1") -> tuple[int, list[dict]]:
    """(total number of matches, normalized records in the order returned by the service)."""
    try:
        d = json.loads(text)
    except json.JSONDecodeError as exc:
        raise ParseError(f"not JSON: {exc}") from exc
    if not isinstance(d, dict) or "resultList" not in d:
        raise ParseError("no resultList in the response")
    total = epmc_total(d)
    raw = (d["resultList"] or {}).get("result", []) or []
    return total, [normalize_epmc_record(r, i, returned_by) for i, r in enumerate(raw, 1)]


def normalize_study(s: dict) -> dict:
    ps = s.get("protocolSection") or {}
    idm = ps.get("identificationModule") or {}
    st = ps.get("statusModule") or {}
    des = ps.get("designModule") or {}
    desc = ps.get("descriptionModule") or {}
    ivs = (ps.get("armsInterventionsModule") or {}).get("interventions") or []
    return {
        "nct_id": idm.get("nctId") or "",
        "title": clean_markup(idm.get("briefTitle")),
        "official_title": clean_markup(idm.get("officialTitle")),
        "overall_status": st.get("overallStatus") or "",
        "why_stopped": clean_markup(st.get("whyStopped")),
        "start_date": (st.get("startDateStruct") or {}).get("date") or "",
        "conditions": list((ps.get("conditionsModule") or {}).get("conditions") or []),
        "interventions": [{"type": i.get("type") or "", "name": clean_markup(i.get("name"))} for i in ivs],
        "has_results": bool(s.get("hasResults", False)),
        "phases": list(des.get("phases") or []),
        "study_type": des.get("studyType") or "",
        "brief_summary": clean_markup(desc.get("briefSummary")),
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


def is_valid_epmc(text: str) -> bool:
    try:
        parse_epmc_response(text)
        return True
    except ParseError:
        return False


def is_valid_ct(text: str) -> bool:
    try:
        parse_ct_response(text)
        return True
    except ParseError:
        return False
