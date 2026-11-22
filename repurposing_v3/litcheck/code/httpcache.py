"""Polite, cached HTTP GET client (adapted from the earlier program's httpcache.py).

Design
- Every successful or deterministic response (HTTP 200 and HTTP 4xx other than 429) is cached under
  cache/<sha256 of the request>.json together with the fetch time (UTC), status, elapsed seconds and
  the number of attempts.
- At most 2.5 requests per second per host: a minimum interval of 0.40 s is enforced per host with
  a slot scheduler shared by all threads.
- Generic User-Agent only.  Only gene symbols, protein names, compound names, ChEBI ids and query
  terms are ever placed in a request.  No credentials, no logins.
- Timeouts: 8 s to connect, 20 s to read, and a total deadline of 30 s per attempt (a slow body
  cannot hold a worker thread longer).  Two attempts in total (one retry).  HTTP 429 and 5xx back
  off before the retry (Retry-After is honoured up to 30 s).  Transient failures are never cached.
  After the second failure SourceUnavailable is raised and the caller records the source as
  unavailable and moves on.
- Every attempt is appended to the query log (logs/query_log.csv).
- The response body is untrusted text: it is only ever parsed as data.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import threading
import time
from pathlib import Path
from urllib.parse import urlencode

import requests

from common import LOG_DIR, ROOT

USER_AGENT = "generic-client"
MIN_INTERVAL_S = 0.40
CONNECT_TIMEOUT_S = 8
READ_TIMEOUT_S = 20
TOTAL_DEADLINE_S = 30
ATTEMPTS = 2  # first try plus one retry
RETRY_STATUS = (429, 500, 502, 503, 504)

_cfg = {"cache_dir": ROOT / "cache", "log_path": LOG_DIR / "query_log.csv"}
_next_slot: dict[str, float] = {}
_lock = threading.Lock()
_log_lock = threading.Lock()

LOG_FIELDS = ["timestamp_utc", "phase", "pair_id", "source", "label", "outcome", "http_status",
              "from_cache", "attempts", "elapsed_s", "cache_key", "full_url", "note"]

HOST_NAMES = {"www.ebi.ac.uk": "ebi", "rest.uniprot.org": "uniprot", "clinicaltrials.gov": "ctgov"}


class SourceUnavailable(RuntimeError):
    """Raised when a request failed twice (timeout, connection error, HTTP 429 or 5xx)."""

    def __init__(self, message: str, *, url: str, key: str, attempts: int):
        super().__init__(message)
        self.url = url
        self.key = key
        self.attempts = attempts


def configure(cache_dir: Path | str | None = None, log_path: Path | str | None = None) -> None:
    """Point the client at another cache folder or log file (used by the network re-run check)."""
    if cache_dir is not None:
        _cfg["cache_dir"] = Path(cache_dir)
    if log_path is not None:
        _cfg["log_path"] = Path(log_path)


def cache_dir() -> Path:
    return _cfg["cache_dir"]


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
    path: Path = _cfg["log_path"]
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


def _download(url: str, params: dict | None, headers: dict) -> tuple[int, str, dict, float]:
    """One live attempt with a hard total deadline.  Returns (status, body, headers, elapsed)."""
    t0 = time.monotonic()
    with requests.get(url, params=params, headers=headers,
                      timeout=(CONNECT_TIMEOUT_S, READ_TIMEOUT_S), stream=True) as r:
        chunks = []
        for chunk in r.iter_content(65536):
            chunks.append(chunk)
            if time.monotonic() - t0 > TOTAL_DEADLINE_S:
                raise requests.Timeout(f"total deadline of {TOTAL_DEADLINE_S}s exceeded")
        body = b"".join(chunks).decode("utf-8", errors="replace")
        keep = {k: v for k, v in r.headers.items()
                if k.lower() in ("content-type", "date", "retry-after", "x-uniprot-release")}
        return r.status_code, body, keep, round(time.monotonic() - t0, 3)


def get(url: str, params: dict | None = None, *, phase: str = "", pair_id: str = "",
        label: str = "", validate=None) -> Response:
    """Cached GET.  Raises SourceUnavailable after two failed attempts.

    validate: optional callable(body_text) -> bool applied to HTTP 200 bodies; a body that fails it
    counts as a failed attempt (an error page served with status 200 is never cached)."""
    cdir: Path = _cfg["cache_dir"]
    cdir.mkdir(parents=True, exist_ok=True)
    key = request_key("GET", url, params)
    path = cdir / f"{key}.json"
    furl = full_url(url, params)
    source = HOST_NAMES.get(_host(url), _host(url))
    if path.exists():
        resp = Response(json.loads(path.read_text(encoding="utf-8")), from_cache=True)
        log_row(phase=phase, pair_id=pair_id, source=source, label=label, outcome="cache",
                http_status=resp.status, from_cache=True, attempts=0, elapsed_s=0,
                cache_key=key, full_url=furl)
        return resp

    host = _host(url)
    headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
    last = ""
    for attempt in range(1, ATTEMPTS + 1):
        _throttle(host)
        try:
            status, body, hdrs, elapsed = _download(url, params, headers)
        except (requests.RequestException, OSError) as exc:
            last = f"{type(exc).__name__}: {str(exc)[:200]}"
            log_row(phase=phase, pair_id=pair_id, source=source, label=label, outcome="failed",
                    http_status="", from_cache=False, attempts=attempt, elapsed_s="",
                    cache_key=key, full_url=furl, note=last)
            if attempt < ATTEMPTS:
                time.sleep(2)
            continue
        if status in RETRY_STATUS:
            last = f"HTTP {status}"
            log_row(phase=phase, pair_id=pair_id, source=source, label=label, outcome="failed",
                    http_status=status, from_cache=False, attempts=attempt, elapsed_s=elapsed,
                    cache_key=key, full_url=furl, note=last)
            if attempt < ATTEMPTS:
                wait = 5.0
                if status == 429:
                    try:
                        wait = min(float(hdrs.get("retry-after", wait)), 30.0)
                    except ValueError:
                        pass
                else:
                    wait = 4.0
                time.sleep(wait)
            continue
        if status == 200 and validate is not None and not validate(body):
            last = "HTTP 200 with an unusable body"
            log_row(phase=phase, pair_id=pair_id, source=source, label=label, outcome="failed",
                    http_status=status, from_cache=False, attempts=attempt, elapsed_s=elapsed,
                    cache_key=key, full_url=furl, note=last)
            if attempt < ATTEMPTS:
                time.sleep(4)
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
        tmp = path.with_suffix(".tmp")
        tmp.write_text(json.dumps(entry), encoding="utf-8")
        tmp.replace(path)  # atomic: a half-written cache file is never seen by another thread
        log_row(phase=phase, pair_id=pair_id, source=source, label=label,
                outcome="ok" if status == 200 else "http_error", http_status=status,
                from_cache=False, attempts=attempt, elapsed_s=elapsed, cache_key=key,
                full_url=furl)
        return Response(entry, from_cache=False)
    raise SourceUnavailable(f"GET failed after {ATTEMPTS} attempts ({last})", url=furl, key=key,
                            attempts=ATTEMPTS)
