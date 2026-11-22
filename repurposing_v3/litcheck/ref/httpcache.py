"""Polite, cached HTTP GET client for the evidence check.

Design
- Every response is cached under evidence/cache/<sha256 of the request>.json together with the
  fetch time (UTC), HTTP status, elapsed seconds and the number of attempts.
- At most 3 requests per second per host (a minimum interval of 0.40 s is enforced per host).
- Generic User-Agent only. Only gene symbols, disease names, compound names, accessions and
  identifiers are ever placed in a request.
- Transient failures (HTTP 429, 5xx, timeouts) are retried with backoff and are NOT cached.
- Every call can be appended to results/query_log.csv through QueryLog.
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

ROOT = Path(__file__).resolve().parents[1]
CACHE_DIR = ROOT / "cache"
RESULTS_DIR = ROOT / "results"
USER_AGENT = "generic-client"
MIN_INTERVAL_S = 0.40  # <= 2.5 requests per second per host
_last_call: dict[str, float] = {}
_lock = threading.Lock()


def utcnow() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def request_key(method: str, url: str, params: dict | None) -> str:
    payload = json.dumps({"m": method, "u": url, "p": params or {}}, sort_keys=True)
    return hashlib.sha256(payload.encode()).hexdigest()


def _host(url: str) -> str:
    return url.split("/")[2]


def _throttle(host: str) -> None:
    with _lock:
        now = time.monotonic()
        wait = MIN_INTERVAL_S - (now - _last_call.get(host, 0.0))
        if wait > 0:
            time.sleep(wait)
        _last_call[host] = time.monotonic()


class Response:
    """Minimal response wrapper that behaves the same for live and cached calls."""

    def __init__(self, entry: dict, from_cache: bool):
        self.entry = entry
        self.from_cache = from_cache
        self.status = entry["status"]
        self.text = entry["body_text"]
        self.key = entry["key"]
        self.fetched_at = entry["fetched_at_utc"]
        self.headers = entry.get("headers", {})

    def json(self):
        return json.loads(self.text)


def get(url: str, params: dict | None = None, *, retries: int = 5, timeout: int = 200,
        extra_headers: dict | None = None) -> Response:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    key = request_key("GET", url, params)
    path = CACHE_DIR / f"{key}.json"
    if path.exists():
        return Response(json.loads(path.read_text()), from_cache=True)
    host = _host(url)
    headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
    if extra_headers:
        headers.update(extra_headers)
    last_err = None
    for attempt in range(1, retries + 1):
        _throttle(host)
        t0 = time.monotonic()
        try:
            r = requests.get(url, params=params, headers=headers, timeout=timeout)
        except requests.RequestException as exc:  # timeouts, connection resets
            last_err = f"{type(exc).__name__}: {exc}"
            time.sleep(min(3 * attempt, 30))
            continue
        elapsed = round(time.monotonic() - t0, 3)
        if r.status_code in (429, 500, 502, 503, 504):
            last_err = f"HTTP {r.status_code}"
            time.sleep(min(4 * attempt, 40))
            continue
        keep = {k: v for k, v in r.headers.items()
                if k.lower() in ("content-type", "x-uniprot-release", "x-uniprot-release-date", "date",
                                 "last-modified")}
        entry = {
            "key": key,
            "request": {"method": "GET", "url": url, "params": params or {},
                        "full_url": r.url},
            "fetched_at_utc": utcnow(),
            "status": r.status_code,
            "elapsed_s": elapsed,
            "attempts": attempt,
            "headers": keep,
            "body_text": r.text,
        }
        path.write_text(json.dumps(entry))
        return Response(entry, from_cache=False)
    raise RuntimeError(f"GET failed after {retries} attempts: {url} {params} ({last_err})")


class QueryLog:
    """Append-only CSV log of every query (cached or live)."""

    FIELDS = ["query_id", "timestamp_utc", "phase", "pair_id", "source", "scope", "query_text",
              "endpoint", "http_status", "hit_count", "n_returned", "from_cache", "cache_key",
              "fetched_at_utc"]

    def __init__(self, path: Path | None = None):
        self.path = path or (RESULTS_DIR / "query_log.csv")
        self.path.parent.mkdir(parents=True, exist_ok=True)
        if not self.path.exists():
            with self.path.open("w", newline="") as fh:
                csv.writer(fh).writerow(self.FIELDS)

    def add(self, **kw) -> None:
        row = {f: kw.get(f, "") for f in self.FIELDS}
        row["timestamp_utc"] = row["timestamp_utc"] or utcnow()
        with _lock:  # thread-safe append
            with self.path.open("a", newline="") as fh:
                csv.DictWriter(fh, fieldnames=self.FIELDS).writerow(row)


def full_url(url: str, params: dict | None) -> str:
    return url + ("?" + urlencode(params) if params else "")
