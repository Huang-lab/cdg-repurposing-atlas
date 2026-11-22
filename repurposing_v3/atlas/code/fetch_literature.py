"""Resolve and check the literature identifiers of the CDG atlas and deck against the live services (atlas tool, run by the owner of the build tree; needs network).

usage: python -I fetch_literature.py <literature_ids.csv> <literature.csv> [--cache DIR] [--offline]

--cache DIR keeps every response (default: cdg_literature_cache in the user's cache folder, ~/.cache or $XDG_CACHE_HOME, never inside the package); --offline fails instead of asking the network.
The cache folder is made for the current user only (mode 700); a folder that another user owns or that others can write to is refused.
Every cached response carries the SHA-256 of its body and the URL it answers, and an entry that does not match is fetched again.
The output file is written into a folder that must already exist.

Input: the output of collect_literature_ids.py (id_type, id, source, linked_to, context, expect_title, expect_doi).
Output: one row per paper with the columns key, pmid, pmcid, doi, title, authors, year, journal, kind, groups, linked_to, url, status, checked_utc, notes.

Services (public, no credentials, User-Agent generic-client, at most 2 requests per second per host, only public identifiers are sent):
  NCBI E-utilities       esummary and efetch of PubMed records (title, authors, year, journal, abstract, retraction and erratum links), esearch of a DOI ([AID]), esummary of PMC records
  Crossref               every DOI of the papers (title, authors, year, journal, type, and the update links with retractions and corrections)
  Europe PMC REST        preprint ids PPR...
  ClinicalTrials.gov     study records NCT... (API v2)

status:
  ok          the record exists and every check that the source table allows has passed (or none applied)
  notfound    no service knows the identifier
  mismatch    every link of the paper failed its check: the title differs from the one the source table gives, or no term of the linked context (gene, intervention, disease) occurs in title or abstract
  retracted   PubMed or Crossref (publisher notices and the Retraction Watch database) flags the paper as retracted, or the record is the retraction notice; a correction or an expression of concern is only noted in `notes`
A paper that fails for some of its links and passes for others stays ok, and `notes` names the failing links (do not show the paper under them).

key is the strongest identifier: the PMID, else the DOI, else the PPR id, else the NCT id.
Rows are sorted by key type (pmid, pmcid, doi, ppr, nct) and then by key.
checked_utc is the time of the response of the primary record; every response is cached in --cache, so a rerun from the cache gives the same bytes.
"""
from __future__ import annotations

import csv
import difflib
import hashlib
import html
import io
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

UA = "generic-client"
MIN_GAP = 0.5  # seconds between two requests to the same host
GROUP_ORDER = ["shortlist", "validation", "lit", "truth", "slc35a2", "patch", "methods", "benchmarks", "deck", "notes"]
COLS = ["key", "pmid", "pmcid", "doi", "title", "authors", "year", "journal", "kind", "groups", "linked_to", "url", "status", "checked_utc", "notes"]
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


# ---------------------------------------------------------------- http with cache and rate limit
def private_dir(path: Path) -> Path:
    """Make a folder for this user only (mode 700) and refuse one that another user owns or that others can write to."""
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True, mode=0o700)
    st = path.stat()
    if hasattr(os, "getuid") and (st.st_uid != os.getuid() or st.st_mode & 0o022):
        raise SystemExit(f"the cache folder {path} must belong to you and must not be writable by others (chmod 700)")
    return path


def default_cache() -> Path:
    return Path(os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache") / "cdg_literature_cache"


class Http:
    def __init__(self, cache: Path, offline: bool) -> None:
        self.cache, self.offline = private_dir(cache), offline
        self.last: dict[str, float] = {}
        self.n_net = 0

    def get(self, url: str) -> tuple[int, str, str]:
        """(status, body, utc of the response); a 404 is a result, other failures are retried and then raised."""
        h = hashlib.sha256(url.encode("utf-8")).hexdigest()
        body_p, meta_p = self.cache / (h + ".body"), self.cache / (h + ".meta")
        if body_p.exists() and meta_p.exists():
            try:
                meta = json.loads(meta_p.read_text(encoding="utf-8"))
                body = body_p.read_text(encoding="utf-8")
                if meta["url"] == url and meta["sha256"] == hashlib.sha256(body.encode("utf-8")).hexdigest():
                    return meta["status"], body, meta["utc"]
            except (ValueError, KeyError, OSError):
                pass   # a damaged or foreign entry is not used
        if self.offline:
            raise RuntimeError(f"offline and not cached: {url}")
        host = urllib.parse.urlsplit(url).netloc
        for attempt in range(5):
            wait = MIN_GAP - (time.monotonic() - self.last.get(host, 0.0))
            if wait > 0:
                time.sleep(wait)
            self.last[host] = time.monotonic()
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json, application/xml, text/xml;q=0.9, */*;q=0.5"})
            try:
                with urllib.request.urlopen(req, timeout=60) as resp:
                    status, body = resp.status, resp.read().decode("utf-8", errors="replace")
            except urllib.error.HTTPError as e:
                status, body = e.code, e.read().decode("utf-8", errors="replace")
                if status in (429, 500, 502, 503, 504):
                    time.sleep(2.0 * (attempt + 1))
                    continue
            except (urllib.error.URLError, TimeoutError, ConnectionError):
                time.sleep(2.0 * (attempt + 1))
                continue
            self.n_net += 1
            utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
            body_p.write_text(body, encoding="utf-8")
            meta_p.write_text(json.dumps({"url": url, "status": status, "utc": utc, "sha256": hashlib.sha256(body.encode("utf-8")).hexdigest()}), encoding="utf-8")
            return status, body, utc
        raise RuntimeError(f"giving up on {url}")


def q(params: dict) -> str:
    return urllib.parse.urlencode(sorted(params.items()), quote_via=urllib.parse.quote)


# ---------------------------------------------------------------- text helpers
def plain(s: str) -> str:
    """Strip markup and entities, collapse white space, no em dash."""
    s = html.unescape(re.sub(r"<[^>]+>", "", s or ""))
    s = s.replace(chr(0x2014), " - ")
    return " ".join(s.split())


def tidy_title(s: str) -> str:
    s = plain(s)
    return s[:-1] if s.endswith(".") and not s.endswith("..") else s


def norm_words(s: str) -> str:
    return " ".join(re.sub(r"[^a-z0-9]+", " ", html.unescape(re.sub(r"<[^>]+>", " ", s or "")).lower()).split())


def title_sim(a: str, b: str) -> float:
    a, b = norm_words(a), norm_words(b)
    if not a or not b:
        return 0.0
    if a == b:
        return 1.0
    r = difflib.SequenceMatcher(None, a, b).ratio()
    short, long_ = (a, b) if len(a) <= len(b) else (b, a)
    if long_.startswith(short) and len(short) >= 0.6 * len(long_):
        r = max(r, 0.9)
    return r


def term_hit(text: str, term: str) -> bool:
    t = norm_words(term)
    if not t:
        return False
    n = len(t.replace(" ", ""))
    if n >= 8:  # long terms also match inside a word (butyrate in phenylbutyrate)
        return t in text
    if n >= 6:  # a word that starts with the term (mannose in mannosylation)
        return re.search(r"(?<![a-z0-9])" + re.escape(t), text) is not None
    return (" " + t + " ") in (" " + text + " ")


def context_tier(ctx: str, text: str) -> str:
    """strong (gene and intervention), medium (gene, or intervention with the disease), weak (one of intervention or disease), none."""
    text = norm_words(text)
    groups: dict[str, list[str]] = {}
    for part in ctx.split("|"):
        if "=" in part:
            k, v = part.split("=", 1)
            groups[k] = [t for t in v.split(";") if t]
    hit = {k: any(term_hit(text, t) for t in ts) for k, ts in groups.items()}
    g, i, d = hit.get("G", False), hit.get("I", False), hit.get("D", False)
    if g and i:
        return "strong"
    if g or (i and d):
        return "medium"
    if i or d:
        return "weak"
    return "none"


def author_list(names: list[str]) -> str:
    names = [n for n in (plain(x) for x in names) if n]
    return ", ".join(names[:3]) + (", et al." if len(names) > 3 else "")


def year_of(s: str) -> str:
    m = re.search(r"(19|20)\d{2}", s or "")
    return m.group(0) if m else ""


def nat_key(s: str) -> list:
    return [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)]


# ---------------------------------------------------------------- services
def pubmed_summaries(http: Http, pmids: list[str]) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for k in range(0, len(pmids), 150):
        chunk = pmids[k:k + 150]
        url = EUTILS + "esummary.fcgi?" + q({"db": "pubmed", "id": ",".join(chunk), "retmode": "json", "tool": "generic-client"})
        status, body, utc = http.get(url)
        if status != 200:
            raise RuntimeError(f"esummary {status}")
        res = json.loads(body)["result"]
        for u in res.get("uids", []):
            r = res[u]
            if r.get("error"):
                continue
            r["_utc"] = utc
            out[u] = r
    return out


def pubmed_details(http: Http, pmids: list[str]) -> dict[str, dict]:
    """Abstract, publication types and links to retractions and errata from efetch."""
    out: dict[str, dict] = {}
    for k in range(0, len(pmids), 100):
        chunk = pmids[k:k + 100]
        url = EUTILS + "efetch.fcgi?" + q({"db": "pubmed", "id": ",".join(chunk), "retmode": "xml", "tool": "generic-client"})
        status, body, _ = http.get(url)
        if status != 200:
            raise RuntimeError(f"efetch {status}")
        root = ET.fromstring(body)
        for art in root.findall("PubmedArticle"):
            pm = (art.findtext("MedlineCitation/PMID") or "").strip()
            title = "".join(art.find("MedlineCitation/Article/ArticleTitle").itertext()) if art.find("MedlineCitation/Article/ArticleTitle") is not None else ""
            abstract = " ".join("".join(a.itertext()) for a in art.findall("MedlineCitation/Article/Abstract/AbstractText"))
            ptypes = [(p.text or "").strip() for p in art.findall("MedlineCitation/Article/PublicationTypeList/PublicationType")]
            links = [(c.get("RefType", ""), (c.findtext("PMID") or "").strip() or plain(c.findtext("RefSource") or "")) for c in art.findall("MedlineCitation/CommentsCorrectionsList/CommentsCorrections")]
            out[pm] = {"title": title, "abstract": abstract, "ptypes": ptypes, "links": links}
        for bk in root.findall("PubmedBookArticle"):  # GeneReviews chapters and other book records
            pm = (bk.findtext("BookDocument/PMID") or "").strip()
            t = bk.find("BookDocument/ArticleTitle")
            names = []
            for au in bk.findall("BookDocument/AuthorList/Author"):
                ln, ini = (au.findtext("LastName") or "").strip(), (au.findtext("Initials") or "").strip()
                names.append((ln + " " + ini).strip() if ln else (au.findtext("CollectiveName") or "").strip())
            bt = bk.find("BookDocument/Book/BookTitle")
            publisher = (bk.findtext("BookDocument/Book/Publisher/PublisherName") or "").strip()
            year = (bk.findtext("BookDocument/ContributionDate/Year") or bk.findtext("BookDocument/Book/PubDate/Year") or "").strip()
            out[pm] = {"title": "".join(t.itertext()) if t is not None else "", "abstract": " ".join("".join(a.itertext()) for a in bk.findall("BookDocument/Abstract/AbstractText")), "ptypes": [], "links": [], "book": plain("".join(bt.itertext())) if bt is not None else "", "publisher": publisher, "year": year, "authors": names}
    return out


def esearch_doi(http: Http, doi: str) -> list[str]:
    url = EUTILS + "esearch.fcgi?" + q({"db": "pubmed", "term": f'"{doi}"[AID]', "retmode": "json", "tool": "generic-client"})
    status, body, _ = http.get(url)
    if status != 200:
        raise RuntimeError(f"esearch {status}")
    return json.loads(body)["esearchresult"].get("idlist", [])


def pmc_to_pmid(http: Http, pmcids: list[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    nums = [p[3:] for p in pmcids]
    for k in range(0, len(nums), 100):
        url = EUTILS + "esummary.fcgi?" + q({"db": "pmc", "id": ",".join(nums[k:k + 100]), "retmode": "json", "tool": "generic-client"})
        status, body, _ = http.get(url)
        if status != 200:
            continue
        res = json.loads(body)["result"]
        for u in res.get("uids", []):
            for a in res[u].get("articleids", []):
                if a.get("idtype") == "pmid" and a.get("value"):
                    out["PMC" + u] = a["value"]
    return out


def pmc_record(http: Http, pmcid: str) -> dict | None:
    """Metadata of a PMC article that has no PubMed record (conference abstracts and similar)."""
    url = EUTILS + "esummary.fcgi?" + q({"db": "pmc", "id": pmcid[3:], "retmode": "json", "tool": "generic-client"})
    status, body, utc = http.get(url)
    if status != 200:
        return None
    res = json.loads(body).get("result", {})
    r = res.get(pmcid[3:])
    if not r or r.get("error"):
        return None
    doi = next((a["value"] for a in r.get("articleids", []) if a.get("idtype") == "doi"), "")
    return {"title": tidy_title(r.get("title", "")), "authors": author_list([a.get("name", "") for a in r.get("authors", [])]), "year": year_of(r.get("pubdate", "")), "journal": plain(r.get("fulljournalname") or r.get("source", "")), "kind": "article", "doi": doi, "_utc": utc}


def crossref(http: Http, doi: str) -> dict | None:
    status, body, utc = http.get("https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="/()"))
    if status != 200:
        return None
    m = json.loads(body)["message"]
    names = []
    for a in m.get("author", []) or []:
        fam, giv = a.get("family", ""), a.get("given", "")
        names.append((fam + " " + "".join(w[0] for w in re.split(r"[\s.-]+", giv) if w)).strip() if fam else a.get("name", ""))
    date = (m.get("issued") or m.get("published") or m.get("created") or {}).get("date-parts", [[None]])[0]
    journal = (m.get("container-title") or [m.get("publisher", "")])[0] or m.get("publisher", "")
    updates = sorted({(u.get("type", ""), u.get("DOI", ""), u.get("label", "")) for u in (m.get("updated-by") or [])})
    return {"title": tidy_title((m.get("title") or [""])[0]), "authors": author_list(names), "year": str(date[0]) if date and date[0] else "", "journal": plain(journal),
            "kind": "preprint" if m.get("type") == "posted-content" else "article", "doi": m.get("DOI", doi), "_utc": utc, "_updates": updates}


def crossref_flags(rr: dict | None) -> tuple[bool, list[str]]:
    """(retracted, notes) from the update links of a Crossref record (publisher notices and the Retraction Watch database)."""
    if not rr:
        return False, []
    retracted, notes = False, []
    for typ, udoi, label in rr.get("_updates", []):
        if typ in ("retraction", "withdrawal", "removal"):
            retracted = True
        notes.append(f"Crossref lists a {(label or typ).lower()} ({udoi})")
    return retracted, notes


def doi_agency(http: Http, doi: str) -> str:
    """Registration agency of a DOI that Crossref does not know (doi.org/doiRA), or 'DOI does not exist'."""
    status, body, _ = http.get("https://doi.org/doiRA/" + urllib.parse.quote(doi, safe="/()"))
    try:
        d = json.loads(body)[0]
    except (ValueError, IndexError, KeyError):
        return ""
    return d.get("RA") or d.get("status", "")


def europepmc_ppr(http: Http, ppr: str) -> dict | None:
    url = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + q({"query": f"EXT_ID:{ppr} AND SRC:PPR", "format": "json", "resultType": "core"})
    status, body, utc = http.get(url)
    if status != 200:
        return None
    res = json.loads(body).get("resultList", {}).get("result", [])
    if not res:
        return None
    r = res[0]
    names = [n.strip() for n in re.split(r",\s*", (r.get("authorString") or "").rstrip(".")) if n.strip()]
    return {"title": re.sub(r"\b([A-Za-z]) -(?=[A-Za-z])", r"\1-", tidy_title(r.get("title", ""))), "authors": author_list(names), "year": str(r.get("pubYear") or year_of(r.get("firstPublicationDate", ""))), "journal": plain((r.get("bookOrReportDetails") or {}).get("publisher", "") or "preprint"), "kind": "preprint", "doi": r.get("doi", ""), "_utc": utc, "_text": plain(r.get("abstractText", ""))}


def ctgov(http: Http, nct: str) -> dict | None:
    fields = "protocolSection.identificationModule,protocolSection.statusModule,protocolSection.sponsorCollaboratorsModule.leadSponsor,protocolSection.descriptionModule,protocolSection.conditionsModule,protocolSection.armsInterventionsModule"
    status, body, utc = http.get(f"https://clinicaltrials.gov/api/v2/studies/{nct}?" + q({"fields": fields}))
    if status != 200:
        return None
    p = json.loads(body).get("protocolSection", {})
    ident = p.get("identificationModule", {})
    start = (p.get("statusModule", {}).get("startDateStruct") or {}).get("date", "")
    desc = p.get("descriptionModule") or {}
    cond = p.get("conditionsModule") or {}
    arms = p.get("armsInterventionsModule") or {}
    text = " ".join([ident.get("briefTitle", ""), ident.get("officialTitle", ""), desc.get("briefSummary", ""), " ".join(cond.get("conditions", [])), " ".join(cond.get("keywords", [])), " ".join(i.get("name", "") for i in arms.get("interventions", []))])
    return {"title": tidy_title(ident.get("briefTitle") or ident.get("officialTitle", "")), "authors": plain(((p.get("sponsorCollaboratorsModule") or {}).get("leadSponsor") or {}).get("name", "")), "year": year_of(start), "journal": "ClinicalTrials.gov", "kind": "trial", "doi": "", "_utc": utc, "_status": (p.get("statusModule") or {}).get("overallStatus", ""), "_text": plain(text)}


# ---------------------------------------------------------------- main
def main() -> None:
    args = sys.argv[1:]
    offline = "--offline" in args
    if offline:
        args.remove("--offline")
    cache = None
    if "--cache" in args:
        k = args.index("--cache")
        cache = Path(args[k + 1])
        del args[k:k + 2]
    if len(args) != 2:
        raise SystemExit(__doc__)
    ids_p, out_p = Path(args[0]), Path(args[1])
    http = Http(cache or default_cache(), offline)
    rows = list(csv.DictReader(ids_p.open(encoding="utf-8", newline="")))
    for r in rows:
        r["id_l"] = r["id"].lower() if r["id_type"] in ("doi", "pmcid", "ppr", "nct") else r["id"]

    pmids = {r["id"] for r in rows if r["id_type"] == "pmid"}
    pmcids = sorted({r["id"].upper() for r in rows if r["id_type"] == "pmcid"})
    dois = sorted({r["id_l"] for r in rows if r["id_type"] == "doi"})
    pprs = sorted({r["id"].upper() for r in rows if r["id_type"] == "ppr"})
    ncts = sorted({r["id"].upper() for r in rows if r["id_type"] == "nct"})

    pmc_map = pmc_to_pmid(http, pmcids) if pmcids else {}
    pmids |= set(pmc_map.values())
    pm = pubmed_summaries(http, sorted(pmids, key=int))

    def doi_of(rec: dict) -> str:
        for a in rec.get("articleids", []):
            if a.get("idtype") == "doi":
                return a.get("value", "")
        m = re.search(r"10\.\d{4,9}/\S+", rec.get("elocationid", ""))
        return m.group(0) if m else ""

    doi2pmid: dict[str, str] = {}
    for u, rec in pm.items():
        d = doi_of(rec).lower()
        if d:
            doi2pmid.setdefault(d, u)
    ambiguous: dict[str, list[str]] = {}
    for d in dois:
        if d in doi2pmid:
            continue
        ids = esearch_doi(http, d)
        if len(ids) == 1:
            doi2pmid[d] = ids[0]
        elif len(ids) > 1:
            ambiguous[d] = ids
    extra = sorted({v for v in doi2pmid.values() if v not in pm}, key=int)
    if extra:
        pm.update(pubmed_summaries(http, extra))
    det = pubmed_details(http, sorted(pm, key=int))
    pmc_recs = {p: pmc_record(http, p) for p in pmcids if p not in pmc_map}
    ppr_rec = {p: europepmc_ppr(http, p) for p in pprs}
    nct_rec = {n: ctgov(http, n) for n in ncts}
    other_dois = {rr["doi"].lower() for rr in list(pmc_recs.values()) + list(ppr_rec.values()) if rr and rr["doi"]}
    all_dois = sorted(set(dois) | {doi_of(rec).lower() for rec in pm.values() if doi_of(rec)} | other_dois)
    cr = {d: crossref(http, d) for d in all_dois}
    agency = {d: doi_agency(http, d) for d in all_dois if cr[d] is None}

    # ---- paper key of every id row
    def key_of(r: dict) -> str:
        t, i = r["id_type"], r["id_l"]
        if t == "pmid":
            return r["id"]
        if t == "pmcid":
            return pmc_map.get(i.upper(), i.upper())
        if t == "doi":
            return doi2pmid.get(i, i)
        return r["id"].upper()

    papers: dict[str, dict] = {}
    for r in rows:
        k = key_of(r)
        p = papers.setdefault(k, {"rows": [], "pmcid": "", "groups": set(), "linked": set()})
        p["rows"].append(r)
        p["groups"].add(r["source"].split(":")[0])
        p["linked"].add(r["linked_to"])
        if r["id_type"] == "pmcid":
            p["pmcid"] = r["id"].upper()

    # a source that gives a PMID and a DOI for the same entry must resolve both to the same paper
    entry_keys: dict[tuple, set] = {}
    for r in rows:
        if r["source"].startswith("validation"):
            entry_keys.setdefault((r["source"], r["linked_to"]), set()).add(key_of(r))
    split_entries = {e: ks for e, ks in entry_keys.items() if len(ks) > 1}
    entry_agree = {e for e, ks in entry_keys.items() if len(ks) == 1}

    out_rows = []
    for k, p in papers.items():
        notes: list[str] = []
        rec: dict = {}
        status = "ok"
        utc = ""
        text_for_context = ""
        if k.isdigit():
            if k not in pm:
                status = "notfound"
                notes.append("PubMed has no record with this PMID")
            else:
                s, d = pm[k], det.get(k, {})
                names = [a.get("name", "") for a in s.get("authors", [])]
                title = tidy_title(d.get("title") or s.get("title", ""))
                ptypes = d.get("ptypes") or s.get("pubtype", [])
                pmc = next((a["value"] for a in s.get("articleids", []) if a.get("idtype") == "pmc"), "")
                rec = {"pmid": k, "pmcid": pmc if pmc.startswith("PMC") else p["pmcid"], "doi": doi_of(s), "title": title, "authors": author_list(names), "year": year_of(s.get("pubdate", "")) or year_of(s.get("epubdate", "")) or year_of(s.get("sortpubdate", "")), "journal": plain(s.get("fulljournalname") or s.get("source", "")), "kind": "preprint" if "Preprint" in ptypes else "article", "url": f"https://pubmed.ncbi.nlm.nih.gov/{k}/"}
                if d.get("book"):  # a book chapter (GeneReviews): the chapter authors, its contribution year and the book title
                    rec["authors"] = author_list(d["authors"]) or rec["authors"]
                    rec["year"] = d.get("year") or rec["year"]
                    rec["journal"] = d["book"] + (f" ({d['publisher']})" if d.get("publisher") else "")
                utc = s["_utc"]
                text_for_context = title + " " + d.get("abstract", "")
                links = d.get("links", []) or [(x.get("reftype", ""), str(x.get("pmid", ""))) for x in s.get("references", [])]
                for rt, rp in links:
                    n = norm_words(rt)
                    if n in ("retraction in", "retractionin", "partial retraction in", "partialretractionin") or "Retracted Publication" in ptypes:
                        status = "retracted"
                        if (n.startswith("retraction") or n.startswith("partial")) and f"retraction notice PMID {rp}" not in notes:
                            notes.append(f"retraction notice PMID {rp}")
                    elif n.replace(" ", "") in ("erratumin", "correctedandrepublishedin", "expressionofconcernin"):
                        notes.append(f"{rt} PMID {rp}")
                if "Retracted Publication" in ptypes:
                    status = "retracted"
                if "Retraction of Publication" in ptypes or re.match(r"(?i)^(retraction|retracted)[: ]", title):
                    status = "retracted"
                    notes.append("this record is a retraction notice")
                if "Published Erratum" in ptypes:
                    notes.append("this record is an erratum notice")
                cr_retracted, cr_notes = crossref_flags(cr.get(rec["doi"].lower())) if rec["doi"] else (False, [])
                if cr_retracted:
                    status = "retracted"
                notes += cr_notes
        elif k.upper().startswith("PPR"):
            rr = ppr_rec.get(k.upper())
            if not rr:
                status = "notfound"
                notes.append("Europe PMC has no preprint with this id")
            else:
                rec = {"pmid": "", "pmcid": "", "doi": rr["doi"], "title": rr["title"], "authors": rr["authors"], "year": rr["year"], "journal": rr["journal"], "kind": "preprint", "url": f"https://europepmc.org/article/PPR/{k.upper()}"}
                utc, text_for_context = rr["_utc"], rr["title"] + " " + rr.get("_text", "")
                cr_retracted, cr_notes = crossref_flags(cr.get(rr["doi"].lower())) if rr["doi"] else (False, [])
                if cr_retracted:
                    status = "retracted"
                notes += cr_notes
                notes.append("preprint (retractions were checked through Crossref only)")
        elif k.upper().startswith("NCT"):
            rr = nct_rec.get(k.upper())
            if not rr:
                status = "notfound"
                notes.append("ClinicalTrials.gov has no study with this id")
            else:
                rec = {"pmid": "", "pmcid": "", "doi": "", "title": rr["title"], "authors": rr["authors"], "year": rr["year"], "journal": rr["journal"], "kind": "trial", "url": f"https://clinicaltrials.gov/study/{k.upper()}"}
                utc, text_for_context = rr["_utc"], rr["title"] + " " + rr.get("_text", "")
                if rr.get("_status"):
                    notes.append(f"registry status {rr['_status'].lower().replace('_', ' ')}")
        elif k.upper().startswith("PMC"):
            rr = pmc_recs.get(k.upper())
            if not rr:
                status = "notfound"
                notes.append("PMC has no article with this id")
            else:
                rec = {"pmid": "", "pmcid": k.upper(), "doi": rr["doi"], "title": rr["title"], "authors": rr["authors"], "year": rr["year"], "journal": rr["journal"], "kind": rr["kind"], "url": f"https://pmc.ncbi.nlm.nih.gov/articles/{k.upper()}/"}
                utc, text_for_context = rr["_utc"], rr["title"]
                cr_retracted, cr_notes = crossref_flags(cr.get(rr["doi"].lower())) if rr["doi"] else (False, [])
                if cr_retracted:
                    status = "retracted"
                notes += cr_notes
                notes.append("PMC record without a PubMed id (retractions were checked through Crossref only)")
        else:  # a DOI that PubMed does not index
            rr = cr.get(k.lower())
            if not rr:
                status = "notfound"
                notes.append("Crossref and PubMed do not know this DOI")
            else:
                rec = {"pmid": "", "pmcid": "", "doi": rr["doi"], "title": rr["title"], "authors": rr["authors"], "year": rr["year"], "journal": rr["journal"], "kind": rr["kind"], "url": "https://doi.org/" + rr["doi"]}
                utc, text_for_context = rr["_utc"], rr["title"]
                cr_retracted, cr_notes = crossref_flags(rr)
                if cr_retracted:
                    status = "retracted"
                notes += cr_notes
                notes.append("not indexed in PubMed (retractions were checked through Crossref and the Retraction Watch links only)")

        # ---- link checks
        if status != "notfound":
            results = []
            retrieved_titles = [rec.get("title", "")]
            for d in {r["id_l"] for r in p["rows"] if r["id_type"] == "doi"}:
                if cr.get(d) and cr[d]["title"]:
                    retrieved_titles.append(cr[d]["title"])
            for r in p["rows"]:
                link = r["linked_to"]
                if r["id_type"] == "doi" and cr.get(r["id_l"]) is None:
                    results.append((link, "info", f"{link}: DOI {r['id']} is not known to Crossref (the PubMed record exists)"))
                if r["expect_title"]:
                    best = max(title_sim(r["expect_title"], t) for t in retrieved_titles if t)
                    if best >= 0.85:
                        results.append((link, "pass", ""))
                    elif (r["source"], link) in entry_agree:  # PMID and DOI of the table agree, so the table only abbreviates the title
                        results.append((link, "info", f"{link}: the table abbreviates the title (similarity {best:.2f}); PMID and DOI agree"))
                    else:
                        results.append((link, "fail", f"{link}: title differs from the source table (similarity {best:.2f}; table says '{plain(r['expect_title'])[:90]}')"))
                if r["expect_doi"] and rec.get("doi") and r["expect_doi"].strip().lower() != rec["doi"].lower():
                    results.append((link, "fail", f"{link}: DOI differs (source table {r['expect_doi'].strip()}, record {rec['doi']})"))
                if r["context"]:
                    tier = context_tier(r["context"], text_for_context)
                    if tier == "none":
                        results.append((link, "fail", f"{link}: no gene, intervention or disease term of the pair occurs in title or abstract"))
                    elif tier == "weak":
                        results.append((link, "weak", f"{link}: weak link (intervention or disease term only)"))
                    else:
                        results.append((link, "pass", ""))
            fails = sorted({(x[0], x[2]) for x in results if x[1] == "fail"}, key=lambda z: nat_key(z[0]))
            failing_links = {f[0] for f in fails}
            good_links = {x[0] for x in results if x[1] in ("pass", "weak")} - failing_links
            if failing_links and not good_links and status == "ok":
                status = "mismatch"
            notes += [f[1] for f in fails]
            notes += sorted({x[2] for x in results if x[1] in ("weak", "info") and x[0] not in failing_links}, key=nat_key)
        d_rec = rec.get("doi", "").lower()
        if d_rec and cr.get(d_rec) is None and d_rec in agency:
            if agency[d_rec] == "DOI does not exist":
                notes.append(f"the DOI {rec['doi']} that the record lists is not registered, so link the record and not the DOI")
                rec["doi"] = ""
            else:
                notes.append(f"the DOI is registered with {agency[d_rec] or 'another agency'}, not with Crossref")
        out_rows.append((k, rec, status, utc, p, notes))

    final = []
    for k, rec, status, utc, p, notes in out_rows:
        for (src, link), ks in split_entries.items():
            if k in ks:
                notes.append(f"{link}: the PMID and the DOI of the source table resolve to different papers ({', '.join(sorted(ks))})")
                if status == "ok":
                    status = "mismatch"
        for d in sorted(ambiguous):
            if d in {r["id_l"] for r in p["rows"] if r["id_type"] == "doi"}:
                notes.append(f"DOI {d} matches several PubMed records: {', '.join(ambiguous[d])}")
        doi = rec.get("doi", "")
        if not doi:
            dd = sorted({r["id"] for r in p["rows"] if r["id_type"] == "doi"})
            doi = dd[0].lower() if dd else ""
        groups = [g for g in GROUP_ORDER if g in p["groups"]] + sorted(g for g in p["groups"] if g not in GROUP_ORDER)
        if len(groups) > 1 and "notes" in groups:
            groups.remove("notes")   # a paper that another group already lists is not listed a second time because a note names it
        final.append({"key": k, "pmid": rec.get("pmid", ""), "pmcid": rec.get("pmcid", ""), "doi": doi, "title": rec.get("title", ""), "authors": rec.get("authors", ""), "year": rec.get("year", ""),
                      "journal": rec.get("journal", ""), "kind": rec.get("kind", ""), "groups": ";".join(groups), "linked_to": ";".join(sorted(p["linked"], key=nat_key)), "url": rec.get("url", ""),
                      "status": status, "checked_utc": utc, "notes": " | ".join(dict.fromkeys(n for n in notes if n))})

    by_title: dict[str, list[str]] = {}
    for r in final:
        if r["title"]:
            by_title.setdefault(norm_words(r["title"]), []).append(r["key"])
    for r in final:
        same = [k for k in by_title.get(norm_words(r["title"]), []) if k != r["key"]]
        if same:
            r["notes"] = (r["notes"] + " | " if r["notes"] else "") + "same title as " + ", ".join(same) + " (preprint and published version of one work, or a duplicate)"

    def sort_key(r: dict) -> tuple:
        k = r["key"]
        if k.isdigit():
            return (0, int(k), "")
        if k.upper().startswith("PMC"):
            return (1, 0, k)
        if k.upper().startswith("PPR"):
            return (3, 0, k)
        if k.upper().startswith("NCT"):
            return (4, 0, k)
        return (2, 0, k.lower())

    final.sort(key=sort_key)
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(COLS)
    for r in final:
        w.writerow([r[c] for c in COLS])
    if not out_p.parent.is_dir():
        raise SystemExit(f"the folder of the output file does not exist: {out_p.parent}")
    out_p.write_text(buf.getvalue(), encoding="utf-8")
    counts: dict[str, int] = {}
    for r in final:
        counts[r["status"]] = counts.get(r["status"], 0) + 1
    print(json.dumps({"id_rows": len(rows), "papers": len(final), "status": counts, "network_requests": http.n_net}, sort_keys=True))


if __name__ == "__main__":
    main()
