"""Shared infrastructure: paths, cached HTTP client, logging.

Design goals
- Every outside request goes through `cached_request`, which stores the raw parsed response on disk
  keyed by a hash of (method, url, params, body). A rerun with CDG_OFFLINE=1 reads only from the cache
  and raises CacheMiss on anything missing, so the whole pipeline is reproducible offline.
- Only public identifiers are ever sent (UniProt accessions, Ensembl IDs, gene symbols, ChEMBL IDs).
  The User-Agent is the generic string 'generic-client'. No credentials are used anywhere.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
import pathlib
import random
import threading
import time

import requests

ROOT = pathlib.Path(__file__).resolve().parent.parent  # .../repurposing/targets
CACHE = ROOT / "cache"
DATA = ROOT / "data"
RESULTS = ROOT / "results"
LOGS = ROOT / "logs"
SHARED = ROOT.parent / "shared"
UA = "generic-client"

# Mutable run state. offline: never touch the network (cache only). Analysis stages switch this on so they
# never block on a slow service and can report precisely which cached pieces are missing.
STATE = {"offline": os.environ.get("CDG_OFFLINE", "0") == "1", "cache_only_sources": set()}


def set_offline(flag: bool) -> None:
    STATE["offline"] = bool(flag)


def set_cache_only(sources) -> None:
    """Treat the listed sources (e.g. {'chembl'}) as cache-only while the others may use the network."""
    STATE["cache_only_sources"] = set(sources)

for _p in (CACHE, DATA, RESULTS, LOGS):
    _p.mkdir(parents=True, exist_ok=True)

_LOG_LOCK = threading.Lock()


def log(msg: str) -> None:
    line = f"{_dt.datetime.now(_dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')} {msg}"
    with _LOG_LOCK:
        print(line, flush=True)
        with open(LOGS / "run.log", "a") as fh:
            fh.write(line + "\n")


class CacheMiss(RuntimeError):
    """Raised in offline mode when a response is not in the cache."""


class ApiError(RuntimeError):
    """Raised on a non-retryable API failure (bad query, schema change)."""


# Conservative per-host concurrency (the EBI ChEMBL service is slow and intermittently returns 500).
_LIMITS = {"chembl": 2, "ot": 4, "dgidb": 3, "uniprot": 4, "omnipath": 2, "signor": 1, "pubchem": 2, "pharos": 4, "misc": 2}
_SEMS = {k: threading.Semaphore(v) for k, v in _LIMITS.items()}


def _key(method: str, url: str, params, body) -> str:
    blob = json.dumps([method, url, params, body], sort_keys=True, default=str)
    return hashlib.sha256(blob.encode()).hexdigest()


def cache_path(source: str, key: str) -> pathlib.Path:
    return CACHE / source / key[:2] / f"{key}.json"


def cached_request(
    source: str,
    method: str,
    url: str,
    params: dict | None = None,
    body: dict | None = None,
    expect: str = "json",
    retries: int | None = None,
    timeout: int = 150,
    validate=None,
    headers: dict | None = None,
    ok_404: bool = False,
):
    """Return the parsed response (json) or text, using the on-disk cache.

    expect: 'json' or 'text'. `validate(data)` may raise ValueError to force a retry
    (used for HTML error pages served with HTTP 200, partial responses, etc.).
    """
    key = _key(method, url, params, body)
    path = cache_path(source, key)
    if path.exists():
        env = json.loads(path.read_text())
        return env["data"]
    if retries is None:
        retries = 24 if source == "chembl" else 8  # the EBI ChEMBL service is intermittently unavailable
    cap = 150 if source == "chembl" else 90
    if STATE["offline"] or source in STATE["cache_only_sources"]:
        raise CacheMiss(f"offline: no cached response for {source} {method} {url} {params} {str(body)[:120]}")

    hdrs = {"User-Agent": UA}
    if headers:
        hdrs.update(headers)
    sem = _SEMS.get(source, _SEMS["misc"])
    last_err = None
    for attempt in range(1, retries + 1):
        t0 = time.time()
        try:
            with sem:
                if method == "GET":
                    r = requests.get(url, params=params, headers=hdrs, timeout=timeout)
                else:
                    r = requests.post(url, params=params, json=body, headers=hdrs, timeout=timeout)
            elapsed = time.time() - t0
            if r.status_code in (429, 500, 502, 503, 504):
                raise ValueError(f"HTTP {r.status_code}")
            if r.status_code == 404 and ok_404:
                data = {"__http_404__": True}
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(json.dumps({"meta": {"source": source, "method": method, "url": url, "params": params, "body": body,
                                                     "fetched_utc": _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                                                     "http_status": 404}, "data": data}))
                return data
            if r.status_code == 404 and source == "chembl":
                # ChEMBL answers 404 for a non-existent resource name: permanent, do not retry.
                raise ApiError(f"HTTP 404 for {url} {params}")
            if r.status_code >= 400:
                raise ApiError(f"HTTP {r.status_code} for {url} {params}: {r.text[:300]}")
            if expect == "json":
                try:
                    data = r.json()
                except Exception as exc:  # HTML error page with HTTP 200, truncated body, etc.
                    raise ValueError(f"non-JSON body ({exc})")
            else:
                data = r.text
            if validate is not None:
                validate(data)
            meta = {
                "source": source,
                "method": method,
                "url": url,
                "params": params,
                "body": body,
                "fetched_utc": _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "http_status": r.status_code,
                "elapsed_s": round(elapsed, 2),
                "resp_headers": {k: v for k, v in r.headers.items() if k.lower().startswith(("x-uniprot", "x-total", "link", "date"))},
                "attempts": attempt,
            }
            path.parent.mkdir(parents=True, exist_ok=True)
            tmp = path.with_suffix(".tmp")
            tmp.write_text(json.dumps({"meta": meta, "data": data}))
            tmp.replace(path)
            return data
        except ApiError:
            raise
        except Exception as exc:  # network errors, 5xx, bad body: retry with backoff
            last_err = exc
            wait = min(cap, 3 * (2 ** (attempt - 1))) * (0.7 + 0.6 * random.random())
            log(f"[retry {attempt}/{retries}] {source} {url} {str(params)[:90]} -> {str(exc)[:100]}; sleeping {wait:.0f}s")
            time.sleep(wait)
    raise ApiError(f"gave up after {retries} attempts: {source} {url} {params}: {last_err}")


def cache_meta(source: str, method: str, url: str, params=None, body=None) -> dict | None:
    key = _key(method, url, params, body)
    p = cache_path(source, key)
    if p.exists():
        return json.loads(p.read_text())["meta"]
    return None


# ----------------------------------------------------------------------------------------------
# Source-specific thin wrappers
# ----------------------------------------------------------------------------------------------
CHEMBL_URL = "https://www.ebi.ac.uk/chembl/api/data"
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
DGIDB_URL = "https://dgidb.org/api/graphql"
UNIPROT_URL = "https://rest.uniprot.org/uniprotkb"


def _chembl_valid(d):
    if not isinstance(d, dict) or "page_meta" not in d:
        raise ValueError("ChEMBL response lacks page_meta")


def chembl_list(resource: str, params: dict, key_name: str, page_limit: int = 1000, max_pages: int = 50):
    """Fetch all pages of a ChEMBL list endpoint. Returns (records, total_count, truncated)."""
    out, total, offset, pages = [], None, 0, 0
    while True:
        p = dict(params)
        p["limit"] = page_limit
        p["offset"] = offset
        d = cached_request("chembl", "GET", f"{CHEMBL_URL}/{resource}.json", params=p, validate=_chembl_valid)
        total = d["page_meta"]["total_count"]
        out.extend(d.get(key_name, []))
        pages += 1
        if not d["page_meta"].get("next"):
            return out, total, False
        offset += page_limit
        if pages >= max_pages:
            return out, total, True


def graphql(source: str, url: str, query: str, variables: dict | None = None):
    body = {"query": query}
    if variables:
        body["variables"] = variables

    def _v(d):
        if not isinstance(d, dict) or ("data" not in d and "errors" not in d):
            raise ValueError("not a GraphQL response")

    d = cached_request(source, "POST", url, body=body, validate=_v)
    if d.get("errors") and not d.get("data"):
        raise ApiError(f"GraphQL error from {source}: {json.dumps(d['errors'])[:500]}")
    return d


def chunks(seq, n):
    seq = list(seq)
    for i in range(0, len(seq), n):
        yield seq[i : i + n]


def utc_today() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%d")
