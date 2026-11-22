#!/usr/bin/env python3
"""Check the links of the curated reference registry (atlas tool; needs network).

usage: python -I verify_references.py <references.csv> <checks.csv> [--cache DIR] [--only ID,ID,...] [--workers N]

It reads inputs/sources/references.csv and writes one row per check to checks.csv
(columns ref_id, check, target, status, detail, checked_utc; sorted by ref_id and check).

Checks (a row only gets the checks that its columns call for):
  doi        Crossref works API, then the DataCite API when Crossref has no record.
             Title similarity must be at least 0.85 and the year within 1 of the registry year.
             The first author's family name must appear in the registry authors (otherwise warn).
  pmid       NCBI E-utilities esummary: title similarity at least 0.85, year within 1, DOI equal when both are known.
  url        A DOI link is checked through the DOI Handle API (it needs no publisher page).
             Every other link is fetched with GET and the User-Agent generic-client; redirects are followed.
             2xx is ok. 404, 410, a DNS failure and a refused connection are fail.
             A 3xx answer without a Location header, and a 401, 403, 429 or 503 answer from a known gate or with a bot-challenge page, are blocked (the observed code is written in the detail).
  repo       github.com/<owner>/<repo>: the repository exists (GitHub API); the license named in the registry equals the one GitHub reports (otherwise warn).
             huggingface.co/datasets/<owner>/<name>: the dataset exists (Hugging Face API).
  version    A tag ("tag v1.3.0") or a commit ("commit <40 hex>") named in the version column exists in the GitHub repository or Hugging Face dataset.
  accession  A GEO series or PRIDE project in the url exists and its title matches the registry title.
Status values: ok, warn (needs a human look), fail (the link or the identifier is wrong), blocked (the site answers scripts with a gate, so the link could not be read by a script).

The script sends only public identifiers (DOIs, PMIDs, accession numbers, repository names) with the client string generic-client, uses no credentials,
and keeps to at most about two requests per second per host.
--cache DIR stores every response (delete it to check live again); without it nothing is stored.
The cache folder is made for the current user only (mode 700); a folder that another user owns or that others can write to is refused, and a cached response whose SHA-256 does not match is fetched again.
The exit code is 0 even when a check fails; the builder and the tests decide what to do with the result.
"""
import argparse
import concurrent.futures
import csv
import difflib
import hashlib
import json
import os
import re
import shutil
import ssl
import subprocess
import sys
import threading
import time
import unicodedata
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

UA = "generic-client"
TIMEOUT = 40
MIN_INTERVAL = 0.55
TITLE_MIN = 0.85
KNOWN_GATES = {"omim.org", "europepmc.org", "rhea-db.org", "preprints.org", "ctdbase.org", "drugrepocentral.scienceopen.com", "clue.io"}
CHALLENGE = ("just a moment", "cf-chl", "cloudflare", "captcha", "enable javascript", "attention required", "access denied", "verify you are a human", "altcha", "bot verification")
COLUMNS = ["ref_id", "check", "target", "status", "detail", "checked_utc"]


def now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def clean(s):
    return re.sub(r"\s+", " ", str(s).replace("—", "-")).strip()


def norm(s):
    s = re.sub(r"<[^>]+>", " ", s or "")
    s = unicodedata.normalize("NFKD", s)
    s = "".join(c for c in s if not unicodedata.combining(c))
    s = s.lower().replace("&", " and ")
    return " ".join(re.findall(r"[a-z0-9]+", s))


def similarity(a, b):
    a, b = norm(a), norm(b)
    if not a or not b:
        return 0.0
    ratio = difflib.SequenceMatcher(None, a, b).ratio()
    ta, tb = set(a.split()), set(b.split())
    return max(ratio, len(ta & tb) / len(ta | tb))


def host_of(url):
    h = urllib.parse.urlsplit(url).netloc.lower()
    return h[4:] if h.startswith("www.") else h


class Http:
    """GET with a per-host pause, one or two retries on a busy server and an optional response cache."""

    def __init__(self, cache_dir=None):
        self.cache = Path(cache_dir) if cache_dir else None
        if self.cache:
            self.cache.mkdir(parents=True, exist_ok=True, mode=0o700)
            st = self.cache.stat()
            if hasattr(os, "getuid") and (st.st_uid != os.getuid() or st.st_mode & 0o022):
                raise SystemExit(f"the cache folder {self.cache} must belong to you and must not be writable by others (chmod 700)")
        self._guard = threading.Lock()
        self._host_locks = {}
        self._last = {}

    def _lock(self, host):
        with self._guard:
            return self._host_locks.setdefault(host, threading.Lock())

    @staticmethod
    def _curl(url, accept, max_read):
        """Fallback for a server whose certificate chain Python cannot verify (an incomplete chain that the system tools repair): read the page with curl."""
        exe = shutil.which("curl")
        if not exe:
            return None
        try:
            p = subprocess.run([exe, "-q", "-sS", "-m", str(TIMEOUT), "-L", "-A", UA, "-H", f"Accept: {accept or '*/*'}", "-o", "-", "-w", "\n%{http_code}\n%{url_effective}", url], capture_output=True, timeout=TIMEOUT + 10)
        except (subprocess.TimeoutExpired, OSError):
            return None
        if p.returncode != 0:
            return None
        body, _, tail = p.stdout.rpartition(b"\n")
        body, _, code = body.rpartition(b"\n")
        try:
            status = int(code)
        except ValueError:
            return None
        return {"status": status, "headers": {}, "final_url": tail.decode("utf-8", "replace") or url, "body": body[:max_read].decode("utf-8", "replace"), "error": None, "via": "curl"}

    @staticmethod
    def _once(url, accept, max_read):
        req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": accept or "*/*"})
        try:
            with urllib.request.urlopen(req, timeout=TIMEOUT) as r:
                body = r.read(max_read)
                return {"status": r.status, "headers": {k.lower(): v for k, v in r.headers.items()}, "final_url": r.geturl(), "body": body.decode("utf-8", "replace"), "error": None}
        except urllib.error.HTTPError as e:
            try:
                body = e.read(200000).decode("utf-8", "replace")
            except Exception:
                body = ""
            return {"status": e.code, "headers": {k.lower(): v for k, v in (e.headers.items() if e.headers else [])}, "final_url": e.geturl() or url, "body": body, "error": None}
        except urllib.error.URLError as e:
            if isinstance(getattr(e, "reason", None), ssl.SSLCertVerificationError):
                res = Http._curl(url, accept, max_read)
                if res:
                    return res
            return {"status": 0, "headers": {}, "final_url": url, "body": "", "error": f"{type(e).__name__}: {e}"}
        except Exception as e:  # DNS failure, refused connection, timeout
            return {"status": 0, "headers": {}, "final_url": url, "body": "", "error": f"{type(e).__name__}: {e}"}

    def get(self, url, accept=None, max_read=1_500_000):
        path = None
        if self.cache:
            path = self.cache / (hashlib.sha256(f"{url}|{accept or ''}".encode()).hexdigest()[:40] + ".json")
            if path.exists():
                try:
                    hit = json.loads(path.read_text(encoding="utf-8"))
                    if hit.get("sha256") == hashlib.sha256(hit["body"].encode("utf-8")).hexdigest():
                        return {k: v for k, v in hit.items() if k != "sha256"}
                except (ValueError, KeyError, AttributeError, OSError):
                    pass   # a damaged or foreign entry is not used
        host = host_of(url)
        res = None
        for attempt in range(3):
            with self._lock(host):
                wait = MIN_INTERVAL - (time.monotonic() - self._last.get(host, 0.0))
                if wait > 0:
                    time.sleep(wait)
                res = self._once(url, accept, max_read)
                self._last[host] = time.monotonic()
            busy = res["status"] in (429, 500, 502, 503, 504) or (res["error"] and "Name or service" not in res["error"] and "nodename" not in res["error"])
            if busy and attempt < 2:
                time.sleep(4 * (attempt + 1))
                continue
            break
        if path is not None:
            path.write_text(json.dumps({**res, "sha256": hashlib.sha256(res["body"].encode("utf-8")).hexdigest()}), encoding="utf-8")
        return res

    def json(self, url):
        res = self.get(url, accept="application/json")
        data = None
        if res["status"] == 200:
            try:
                data = json.loads(res["body"])
            except ValueError:
                data = None
        return res, data


# ---------------------------------------------------------------- checks

def first_family_ok(authors, family):
    return not family or norm(family) in norm(authors)


def check_doi(row, http):
    doi = row["doi"]
    out = []
    res, data = http.json("https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="/:()-._~"))
    title = year = family = src = None
    if data and data.get("message"):
        m = data["message"]
        src = "Crossref"
        title = (m.get("title") or [""])[0]
        for key in ("issued", "published", "published-print", "published-online"):
            parts = ((m.get(key) or {}).get("date-parts") or [[None]])[0]
            if parts and parts[0]:
                year = int(parts[0])
                break
        au = (m.get("author") or [{}])[0]
        family = au.get("family") or au.get("name") or ""
    elif res["status"] == 404:
        res2, data2 = http.json("https://api.datacite.org/dois/" + urllib.parse.quote(doi, safe="/:()-._~"))
        attrs = ((data2 or {}).get("data") or {}).get("attributes") or {}
        if attrs.get("titles"):
            src = "DataCite"
            title = attrs["titles"][0].get("title", "")
            year = attrs.get("publicationYear")
            year = int(year) if year else None
            cr = (attrs.get("creators") or [{}])[0]
            family = cr.get("familyName") or (cr.get("name") or "").split(",")[0]
        else:
            return [("doi", doi, "fail", f"no record at Crossref (HTTP 404) or DataCite (HTTP {res2['status']})")]
    else:
        return [("doi", doi, "warn", f"Crossref answered HTTP {res['status']} {res['error'] or ''}".strip())]
    sim = similarity(row["title"], title)
    problems = []
    if sim < TITLE_MIN:
        problems.append(f"title similarity {sim:.2f} below {TITLE_MIN}")
    try:
        ry = int(row["year"]) if row["year"] else None
    except ValueError:
        ry = None
    if ry and year and abs(ry - year) > 1:
        problems.append(f"year {ry} against {year}")
    status = "fail" if any("title" in p for p in problems) else ("warn" if problems else "ok")
    if status == "ok" and not first_family_ok(row["authors"], family):
        status = "warn"
        problems.append(f"first author {family} not in the registry authors")
    detail = f"{src}: {clean(title)[:150]} ({year}); " + ("; ".join(problems) if problems else f"title similarity {sim:.2f}")
    out.append(("doi", doi, status, detail))
    return out


def check_pmid(row, http):
    pmid = row["pmid"]
    res, data = http.json(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id={pmid}&retmode=json")
    rec = ((data or {}).get("result") or {}).get(pmid)
    if not rec or rec.get("error"):
        return [("pmid", pmid, "fail" if res["status"] == 200 else "warn", f"PubMed answered HTTP {res['status']} without a record for PMID {pmid}")]
    title = rec.get("title", "")
    sim = similarity(row["title"], title)
    ym = re.search(r"(19|20)\d{2}", rec.get("pubdate", "") or rec.get("epubdate", ""))
    year = int(ym.group(0)) if ym else None
    problems = []
    if sim < TITLE_MIN:
        problems.append(f"title similarity {sim:.2f} below {TITLE_MIN}")
    try:
        ry = int(row["year"]) if row["year"] else None
    except ValueError:
        ry = None
    if ry and year and abs(ry - year) > 1:
        problems.append(f"year {ry} against {year}")
    pdoi = next((a["value"] for a in rec.get("articleids", []) if a.get("idtype") == "doi"), "")
    if row["doi"] and pdoi and row["doi"].lower() != pdoi.lower():
        problems.append(f"PubMed lists doi {pdoi}")
    status = "fail" if any("title" in p for p in problems) else ("warn" if problems else "ok")
    if status == "ok":
        fam = ((rec.get("authors") or [{}])[0].get("name") or "").rsplit(" ", 1)[0]
        if not first_family_ok(row["authors"], fam):
            status = "warn"
            problems.append(f"first author {fam} not in the registry authors")
    detail = f"PubMed: {clean(title)[:150]} ({year}); " + ("; ".join(problems) if problems else f"title similarity {sim:.2f}")
    return [("pmid", pmid, status, detail)]


def classify_page(url, res):
    """Status and detail of an ordinary page fetch."""
    st = res["status"]
    h = res["headers"]
    body = res["body"][:6000].lower()
    gate = host_of(url) in KNOWN_GATES or host_of(res["final_url"]) in KNOWN_GATES or any(m in body for m in CHALLENGE)
    if res["error"]:
        err = res["error"]
        if any(k in err for k in ("Name or service", "nodename", "getaddrinfo", "Connection refused")):
            return "fail", f"no connection: {err[:120]}"
        return "warn", f"no answer: {err[:120]}"
    where = "" if host_of(res["final_url"]) == host_of(url) else f" (final host {host_of(res['final_url'])})"
    if 200 <= st < 300:
        via = "; read with curl because Python could not verify the server's TLS certificate chain" if res.get("via") == "curl" else ""
        return "ok", f"HTTP {st}{where}{via}"
    if 300 <= st < 400:
        if not h.get("location"):
            return "blocked", f"HTTP {st} without a Location header (the site does not serve scripted requests)"
        return "warn", f"HTTP {st} not followed to the end"
    if st in (401, 403, 429, 503):
        if gate:
            return "blocked", f"HTTP {st} (the site refuses scripted requests{where})"
        return "warn", f"HTTP {st} without a recognised gate page{where}"
    if st in (404, 410):
        return "fail", f"HTTP {st}{where}"
    return "warn", f"HTTP {st}{where}"


def check_url(row, http):
    url = row["url"]
    m = re.match(r"https://doi\.org/(10\.\S+)$", url)
    if m:
        res, data = http.json("https://doi.org/api/handles/" + urllib.parse.quote(m.group(1), safe="/:()-._~"))
        if data and data.get("responseCode") == 1:
            target = next((v["data"]["value"] for v in data.get("values", []) if v.get("type") == "URL"), "")
            return [("url", url, "ok", f"DOI handle resolves to {host_of(target) or 'a registered target'} (the publisher page itself was not fetched)")]
        if res["status"] == 404 or (data and data.get("responseCode") == 100):
            return [("url", url, "fail", "DOI handle not found (HTTP 404)")]
        return [("url", url, "warn", f"DOI handle API answered HTTP {res['status']}")]
    res = http.get(url, max_read=65536)
    status, detail = classify_page(url, res)
    return [("url", url, status, detail)]


def github_parts(url):
    m = re.match(r"https://github\.com/([^/]+)/([^/#?]+)", url)
    return (m.group(1), m.group(2)) if m else (None, None)


SPDX = {"apache20": "apache2.0", "cc by 4.0": "cc-by-4.0", "ccby4.0": "cc-by-4.0"}


def lic_norm(s):
    s = (s or "").lower().replace("_", "-").strip()
    s = s.replace("license ", "").replace(" license", "")
    return SPDX.get(s, s).replace(" ", "-")


def check_repo_and_version(row, http):
    url, version, out = row["url"], row["version"], []
    owner, repo = github_parts(url)
    if owner:
        res, data = http.json(f"https://api.github.com/repos/{owner}/{repo}")
        if not data:
            st = "fail" if res["status"] == 404 else "warn"
            return [("repo", f"{owner}/{repo}", st, f"GitHub API answered HTTP {res['status']}")]
        spdx = (data.get("license") or {}).get("spdx_id") or "none"
        problems = []
        if row["license"] and lic_norm(row["license"]).split(";")[0].split(",")[0] not in lic_norm(spdx) and lic_norm(spdx) not in lic_norm(row["license"]):
            problems.append(f"registry license {row['license']} against GitHub {spdx}")
        note = f"repository exists; GitHub license {spdx}" + ("; archived" if data.get("archived") else "")
        out.append(("repo", f"{owner}/{repo}", "warn" if problems else "ok", note + ("; " + "; ".join(problems) if problems else "")))
        for tag in re.findall(r"\btag\s+([\w.\-]+)", version):
            r2 = http.get(f"https://api.github.com/repos/{owner}/{repo}/git/ref/tags/{tag}", accept="application/json", max_read=20000)
            out.append(("version", f"{owner}/{repo} tag {tag}", "ok" if r2["status"] == 200 else ("fail" if r2["status"] in (404, 422) else "warn"), f"GitHub tag lookup HTTP {r2['status']}"))
        for sha in re.findall(r"\bcommit\s+([0-9a-f]{40})\b", version):
            r2 = http.get(f"https://api.github.com/repos/{owner}/{repo}/commits/{sha}", accept="application/json", max_read=20000)
            out.append(("version", f"{owner}/{repo} commit {sha[:12]}", "ok" if r2["status"] == 200 else ("fail" if r2["status"] in (404, 422) else "warn"), f"GitHub commit lookup HTTP {r2['status']}"))
        return out
    hm = re.match(r"https://huggingface\.co/(?:datasets/)?([^/]+)(?:/([^/#?]+))?", url)
    if hm:
        org, name = hm.group(1), hm.group(2)
        if url.startswith("https://huggingface.co/datasets/") and name:
            pairs = [(name, sha) for sha in re.findall(r"\bcommit\s+([0-9a-f]{40})\b", version)]
            names = [name]
        else:  # an organisation page: the version column names "<dataset> commit <sha>" pairs
            pairs = re.findall(r"([\w.\-]+)\s+commit\s+([0-9a-f]{40})\b", version)
            names = [p[0] for p in pairs]
        for n in names:
            res, data = http.json(f"https://huggingface.co/api/datasets/{org}/{n}")
            out.append(("repo", f"{org}/{n}", "ok" if data else ("fail" if res["status"] == 404 else "warn"), f"Hugging Face dataset API HTTP {res['status']}" + (f"; head {data.get('sha', '')[:12]}, last modified {data.get('lastModified', '')[:10]}" if data else "")))
        for n, sha in pairs:
            r2 = http.get(f"https://huggingface.co/api/datasets/{org}/{n}/revision/{sha}", accept="application/json", max_read=20000)
            out.append(("version", f"{org}/{n} commit {sha[:12]}", "ok" if r2["status"] == 200 else ("fail" if r2["status"] in (404, 422) else "warn"), f"Hugging Face revision lookup HTTP {r2['status']}"))
    return out


def check_accession(row, http):
    url = row["url"]
    g = re.search(r"acc=(GSE\d+)", url)
    p = re.search(r"/projects/(PXD\d+)", url)
    if g:
        acc = g.group(1)
        res = http.get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=brief")
        title = re.search(r"^!Series_title\s*=\s*(.*)$", res["body"], re.M)
        got = re.search(r"^!Series_geo_accession\s*=\s*(\S+)", res["body"], re.M)
        if res["status"] != 200 or not got or got.group(1) != acc:
            return [("accession", acc, "fail" if res["status"] == 200 else "warn", f"GEO text record HTTP {res['status']}, accession not confirmed")]
        sim = similarity(row["title"], title.group(1) if title else "")
        return [("accession", acc, "ok" if sim >= TITLE_MIN else "fail", f"GEO series exists; title similarity {sim:.2f}: {clean(title.group(1))[:110] if title else ''}")]
    if p:
        acc = p.group(1)
        res, data = http.json(f"https://www.ebi.ac.uk/pride/ws/archive/v2/projects/{acc}")
        if not data or data.get("accession") != acc:
            return [("accession", acc, "fail" if res["status"] == 404 else "warn", f"PRIDE API HTTP {res['status']}, accession not confirmed")]
        sim = similarity(row["title"], data.get("title", ""))
        return [("accession", acc, "ok" if sim >= TITLE_MIN else "fail", f"PRIDE project exists; title similarity {sim:.2f}: {clean(data.get('title', ''))[:110]}")]
    return []


def run_row(row, http):
    results = []
    if row["doi"]:
        results += check_doi(row, http)
    if row["pmid"]:
        results += check_pmid(row, http)
    if row["url"]:
        results += check_url(row, http)
        results += check_repo_and_version(row, http)
        if row["kind"] == "dataset":
            results += check_accession(row, http)
    doi_ok = any(r[0] == "doi" and r[2] == "ok" for r in results)
    fixed = []
    for check, target, status, detail in results:
        if check == "url" and status == "blocked" and doi_ok:
            detail += "; the doi check passed (Crossref or DataCite)"
        fixed.append((row["ref_id"], check, target, status, clean(detail), now()))
    if not fixed:
        fixed.append((row["ref_id"], "url", row["url"], "warn", "the row has no doi, pmid or url to check", now()))
    return fixed


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("references")
    ap.add_argument("checks")
    ap.add_argument("--cache")
    ap.add_argument("--only", help="comma-separated ref_ids; the other rows of an existing checks file are kept")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(argv)
    with open(a.references, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    only = set(a.only.split(",")) if a.only else None
    todo = [r for r in rows if not only or r["ref_id"] in only]
    http = Http(a.cache)
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.workers) as ex:
        done = list(ex.map(lambda r: run_row(r, http), todo))
    new = [x for part in done for x in part]
    keep = []
    if only and Path(a.checks).exists():
        with open(a.checks, newline="", encoding="utf-8") as f:
            keep = [tuple(r[c] for c in COLUMNS) for r in csv.DictReader(f) if r["ref_id"] not in only and any(x["ref_id"] == r["ref_id"] for x in rows)]
    allrows = sorted(keep + new, key=lambda r: (r[0], r[1], r[2]))
    with open(a.checks, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(COLUMNS)
        w.writerows(allrows)
    counts = {s: sum(1 for r in allrows if r[3] == s) for s in ("ok", "warn", "fail", "blocked")}
    print(f"verify_references: {len({r[0] for r in allrows})} rows, {len(allrows)} checks: " + ", ".join(f"{k}={v}" for k, v in counts.items()))
    for r in allrows:
        if r[3] in ("fail", "warn", "blocked") and (not only or r[0] in only):
            print(f"  {r[3]:7s} {r[0]} {r[1]}: {r[4][:200]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
