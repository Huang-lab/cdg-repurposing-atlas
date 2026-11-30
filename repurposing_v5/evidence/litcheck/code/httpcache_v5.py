"""Polite, cached HTTP GET client of the version 5 evidence layer.

Adapted from `repurposing_v3/litcheck/code/httpcache.py` (copied, never imported or run in place, because the earlier code appends to a tracked log).

Design
- Every HTTP 200 answer is cached under <cache>/<sha256 of the request>.json, together with the fetch time (UTC), status, elapsed seconds and the number of attempts.
  Nothing else is cached, with one exception that the caller must ask for: `cache_errors(status, body)` may name an answer that is a deterministic property of the request.
  The ClinicalTrials.gov answer "too complicated query" (HTTP 400) is such an answer: the reduction of a long query is a sequence of them, and a rerun from the cache must not need the network.
  Never cached: HTTP 429, 5xx, 401 or 403, a timeout or a connection error, a 200 whose body fails the validator, and every other error.
  The E-utilities also answer a transient server-side failure with HTTP 400 (for example "External viewer error ... Timeout"), so an HTTP 400 from them is retried like a 5xx and never cached.
- At most 2.5 requests per second per host: a minimum interval of 0.40 s is enforced per host with a slot scheduler shared by all threads.
- Only two hosts may be called: eutils.ncbi.nlm.nih.gov and clinicaltrials.gov.
- Generic User-Agent only.  Only gene symbols, protein names, disease names and generic treatment words are ever placed in a request.  No credentials, no e-mail, no key.
- Timeouts: 8 s to connect, 20 s to read, and a total deadline of 30 s per attempt.
  Three attempts in total; HTTP 429 and 5xx back off before the next attempt (Retry-After is honoured up to 60 s).
  After the last failure SourceUnavailable is raised and the caller records the source as unavailable and moves on.
- HTTP 401 and 403, and a page that is a challenge or an access gate, are a refusal: AccessRefused is raised at once, nothing is retried or cached, and the caller records it and moves on.
  No gate is ever bypassed.
- Redirects are not followed, so a request cannot leave the two hosts.
- Every attempt is appended to the query log in the work folder (never to a file of the repository).
- The response body is untrusted text: it is only ever parsed as data.
- One download per request: two threads that ask for the same request at once make one download, and the second reads the cache.
  Without this, two forms of a gene with the same query could get two answers whose order of relevance differs, and only the later one would stay in the cache.
- Offline mode (`configure(offline=True)`) answers from the cache only and raises NotCached otherwise; a rerun from the cache is checked with it.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import re
import threading
import time
from pathlib import Path
from urllib.parse import urlencode

import requests

from common_v5 import work_harvest_dir

USER_AGENT = "generic-client"
ALLOWED_HOSTS = {"eutils.ncbi.nlm.nih.gov": "pubmed", "clinicaltrials.gov": "ctgov"}
MIN_INTERVAL_S = 0.40          # 2.5 requests per second per host
CONNECT_TIMEOUT_S = 8
READ_TIMEOUT_S = 20
TOTAL_DEADLINE_S = 30
MAX_BODY_BYTES = 64_000_000
ATTEMPTS = 3                   # first try plus two retries
BACKOFF_S = (5.0, 15.0)        # wait before the second and the third attempt
RETRY_AFTER_MAX_S = 60.0
RETRY_STATUS = (429, 500, 502, 503, 504)
REFUSED_STATUS = (401, 403)

_CHALLENGE_RE = re.compile(r"captcha|just a moment|access denied|attention required|are you a robot|cf-chl|unusual traffic|request blocked", re.IGNORECASE)

_cfg: dict = {"cache_dir": None, "log_path": None, "offline": False}
_next_slot: dict[str, float] = {}
_lock = threading.Lock()
_log_lock = threading.Lock()
_key_locks: dict[str, threading.Lock] = {}
_key_locks_guard = threading.Lock()
_stats = {"network": 0, "cache": 0}

LOG_FIELDS = ["timestamp_utc", "phase", "unit_id", "source", "label", "outcome", "http_status",
              "from_cache", "attempts", "elapsed_s", "cache_key", "full_url", "note"]


class SourceUnavailable(RuntimeError):
    """A request failed on every attempt (timeout, connection error, HTTP 429 or 5xx, an unusable body)."""

    def __init__(self, message: str, *, url: str, key: str, attempts: int):
        super().__init__(message)
        self.url = url
        self.key = key
        self.attempts = attempts


class AccessRefused(RuntimeError):
    """The service refused the request (HTTP 401 or 403) or answered with a challenge page.  Not retried, not cached, never bypassed."""

    def __init__(self, message: str, *, url: str, key: str, status: int | None):
        super().__init__(message)
        self.url = url
        self.key = key
        self.status = status


class NotCached(RuntimeError):
    """Offline mode: the request is not in the cache."""


class HostNotAllowed(ValueError):
    """Only the two hosts of this step may be called."""


def configure(cache_dir: Path | str | None = None, log_path: Path | str | None = None, offline: bool | None = None) -> None:
    """Point the client at another cache folder or log file, or switch offline mode on or off."""
    if cache_dir is not None:
        _cfg["cache_dir"] = Path(cache_dir)
    if log_path is not None:
        _cfg["log_path"] = Path(log_path)
    if offline is not None:
        _cfg["offline"] = bool(offline)


def cache_dir() -> Path:
    return _cfg["cache_dir"] or (work_harvest_dir() / "cache")


def log_path() -> Path:
    return _cfg["log_path"] or (work_harvest_dir() / "logs" / "query_log.csv")


def stats() -> dict:
    return dict(_stats)


def utcnow() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def request_key(method: str, url: str, params: dict | None) -> str:
    payload = json.dumps({"m": method, "u": url, "p": params or {}}, sort_keys=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def full_url(url: str, params: dict | None) -> str:
    return url + ("?" + urlencode(params) if params else "")


def _host(url: str) -> str:
    return url.split("/")[2]


def _throttle(host: str) -> None:
    """Reserve the next free slot for this host (slots are MIN_INTERVAL_S apart) and wait for it."""
    with _lock:
        now = time.monotonic()
        slot = max(now, _next_slot.get(host, 0.0))
        _next_slot[host] = slot + MIN_INTERVAL_S
    wait = slot - now
    if wait > 0:
        time.sleep(wait)


def log_row(**kw) -> None:
    row = {f: kw.get(f, "") for f in LOG_FIELDS}
    row["timestamp_utc"] = row["timestamp_utc"] or utcnow()
    path = log_path()
    with _log_lock:
        path.parent.mkdir(parents=True, exist_ok=True)
        new = not path.exists()
        with path.open("a", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=LOG_FIELDS)
            if new:
                w.writeheader()
            w.writerow(row)


class Response:
    """Minimal response wrapper that behaves the same for live and cached calls."""

    def __init__(self, entry: dict, from_cache: bool):
        self.entry = entry
        self.from_cache = from_cache
        self.status = entry["status"]
        self.text = entry["body_text"]
        self.key = entry["key"]
        self.fetched_at = entry["fetched_at_utc"]
        self.elapsed_s = entry.get("elapsed_s", 0.0)
        self.attempts = entry.get("attempts", 1)

    def json(self):
        return json.loads(self.text)


def looks_like_challenge(body: str) -> bool:
    """True for an HTML page that is a challenge or an access gate (it is a refusal and is never worked around)."""
    head = body[:4000]
    return bool(_CHALLENGE_RE.search(head)) and ("<html" in head.lower() or "<!doctype" in head.lower())


def _download(url: str, params: dict | None, headers: dict) -> tuple[int, str, dict, float]:
    """One live attempt with a hard total deadline.  Returns (status, body, headers, elapsed)."""
    t0 = time.monotonic()
    with requests.get(url, params=params, headers=headers, timeout=(CONNECT_TIMEOUT_S, READ_TIMEOUT_S),
                      stream=True, allow_redirects=False) as r:
        chunks: list[bytes] = []
        size = 0
        for chunk in r.iter_content(65536):
            chunks.append(chunk)
            size += len(chunk)
            if time.monotonic() - t0 > TOTAL_DEADLINE_S:
                raise requests.Timeout(f"total deadline of {TOTAL_DEADLINE_S}s exceeded")
            if size > MAX_BODY_BYTES:
                raise requests.RequestException(f"body larger than {MAX_BODY_BYTES} bytes")
        body = b"".join(chunks).decode("utf-8", errors="replace")
        keep = {k: v for k, v in r.headers.items() if k.lower() in ("content-type", "date", "retry-after")}
        return r.status_code, body, keep, round(time.monotonic() - t0, 3)


def get(url: str, params: dict | None = None, **kw) -> Response:
    """Cached GET (see `_get_once`); one thread at a time works on one request, so the same request is never downloaded twice at once."""
    key = request_key("GET", url, params)
    with _key_locks_guard:
        lock = _key_locks.setdefault(key, threading.Lock())
    with lock:
        return _get_once(url, params, **kw)


def _get_once(url: str, params: dict | None = None, *, phase: str = "", unit_id: str = "", label: str = "",
              validate=None, accept: str = "application/json", cache_errors=None) -> Response:
    """Cached GET.  Raises SourceUnavailable after the last failed attempt, AccessRefused on a refusal, NotCached offline.

    validate: optional callable(body_text) -> bool applied to HTTP 200 bodies; a body that fails it
    counts as a failed attempt (an error page served with status 200 is never cached).
    cache_errors: optional callable(status, body_text) -> bool; true for an error answer that is a deterministic property of the request (cached and returned)."""
    host = _host(url)
    if host not in ALLOWED_HOSTS:
        raise HostNotAllowed(f"{host} is not one of {sorted(ALLOWED_HOSTS)}")
    cdir = cache_dir()
    key = request_key("GET", url, params)
    path = cdir / f"{key}.json"
    furl = full_url(url, params)
    source = ALLOWED_HOSTS[host]
    if path.exists():
        resp = Response(json.loads(path.read_text(encoding="utf-8")), from_cache=True)
        _stats["cache"] += 1
        log_row(phase=phase, unit_id=unit_id, source=source, label=label, outcome="cache", http_status=resp.status,
                from_cache=True, attempts=0, elapsed_s=0, cache_key=key, full_url=furl)
        return resp
    if _cfg["offline"]:
        raise NotCached(f"offline mode and not in the cache: {furl}")

    cdir.mkdir(parents=True, exist_ok=True)
    headers = {"User-Agent": USER_AGENT, "Accept": accept}
    last = ""
    for attempt in range(1, ATTEMPTS + 1):
        _throttle(host)
        _stats["network"] += 1
        try:
            status, body, hdrs, elapsed = _download(url, params, headers)
        except (requests.RequestException, OSError) as exc:
            last = f"{type(exc).__name__}: {str(exc)[:200]}"
            log_row(phase=phase, unit_id=unit_id, source=source, label=label, outcome="failed", http_status="", from_cache=False,
                    attempts=attempt, elapsed_s="", cache_key=key, full_url=furl, note=last)
            if attempt < ATTEMPTS:
                time.sleep(BACKOFF_S[attempt - 1] / 2)
            continue
        if status in REFUSED_STATUS or (status == 200 and looks_like_challenge(body)):
            log_row(phase=phase, unit_id=unit_id, source=source, label=label, outcome="refused", http_status=status, from_cache=False,
                    attempts=attempt, elapsed_s=elapsed, cache_key=key, full_url=furl, note="access refused or challenge page")
            raise AccessRefused(f"HTTP {status}: access refused or challenge page", url=furl, key=key, status=status)
        if status in RETRY_STATUS or (status == 400 and host == "eutils.ncbi.nlm.nih.gov"):
            last = f"HTTP {status}"
            log_row(phase=phase, unit_id=unit_id, source=source, label=label, outcome="failed", http_status=status, from_cache=False,
                    attempts=attempt, elapsed_s=elapsed, cache_key=key, full_url=furl, note=last)
            if attempt < ATTEMPTS:
                wait = BACKOFF_S[attempt - 1]
                if status == 429:
                    try:
                        wait = max(wait, min(float(hdrs.get("retry-after", wait)), RETRY_AFTER_MAX_S))
                    except ValueError:
                        pass
                time.sleep(wait)
            continue
        if status == 200 and validate is not None and not validate(body):
            last = "HTTP 200 with an unusable body"
            log_row(phase=phase, unit_id=unit_id, source=source, label=label, outcome="failed", http_status=status, from_cache=False,
                    attempts=attempt, elapsed_s=elapsed, cache_key=key, full_url=furl, note=last)
            if attempt < ATTEMPTS:
                time.sleep(BACKOFF_S[attempt - 1] / 2)
            continue
        entry = {
            "key": key,
            "request": {"method": "GET", "url": url, "params": params or {}, "full_url": furl},
            "fetched_at_utc": utcnow(),
            "status": status,
            "elapsed_s": elapsed,
            "attempts": attempt,
            "headers": hdrs,
            "body_text": body,
        }
        if status == 200 or (cache_errors is not None and cache_errors(status, body)):
            tmp = path.with_suffix(f".{threading.get_ident()}.tmp")  # one temporary name per thread: two threads may fetch the same request
            tmp.write_text(json.dumps(entry), encoding="utf-8")
            tmp.replace(path)  # atomic: a half-written cache file is never seen by another thread
        log_row(phase=phase, unit_id=unit_id, source=source, label=label, outcome="ok" if status == 200 else "http_error",
                http_status=status, from_cache=False, attempts=attempt, elapsed_s=elapsed, cache_key=key, full_url=furl)
        return Response(entry, from_cache=False)
    raise SourceUnavailable(f"GET failed after {ATTEMPTS} attempts ({last})", url=furl, key=key, attempts=ATTEMPTS)
