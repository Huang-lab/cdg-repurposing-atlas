#!/usr/bin/env python3
"""Cached and polite HTTP fetcher that keeps a data manifest.

Usage:
    python3 scripts/fetch.py URL RELATIVE_OUTPUT_PATH [--accept MIME] [--force]

The output path is relative to data/raw/.
Rules enforced here:
- a generic User-Agent, no credentials, no cookies;
- at most 2 requests per second per host (a 0.6 s gap, tracked in a lock file);
- a response is cached on disk, and a cached file is never fetched again;
- retries with back-off on HTTP 429 and 5xx, and no retry on 403 (a 403 stays a 403);
- a refusal to download anything larger than 2 GB;
- every fetch is appended to data/manifest.tsv with the retrieval time, size and SHA-256;
- every host is appended once to logs/hosts_seen.txt.
"""
import argparse
import fcntl
import hashlib
import os
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
MANIFEST = os.path.join(ROOT, "data", "manifest.tsv")
HOSTS = os.path.join(ROOT, "logs", "hosts_seen.txt")
LOCKDIR = os.path.join(ROOT, "logs", "hostlocks")
UA = "generic-client"
GAP_SECONDS = 0.6
MAX_BYTES = 2 * 1024 ** 3


def utc_now():
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def wait_for_host(host):
    os.makedirs(LOCKDIR, exist_ok=True)
    path = os.path.join(LOCKDIR, host.replace(":", "_"))
    with open(path, "a+") as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        fh.seek(0)
        txt = fh.read().strip()
        last = float(txt) if txt else 0.0
        delay = GAP_SECONDS - (time.time() - last)
        if delay > 0:
            time.sleep(delay)
        fh.seek(0)
        fh.truncate()
        fh.write(str(time.time()))
        fh.flush()
        fcntl.flock(fh, fcntl.LOCK_UN)


def note_host(host, url):
    os.makedirs(os.path.dirname(HOSTS), exist_ok=True)
    seen = set()
    if os.path.exists(HOSTS):
        with open(HOSTS) as fh:
            seen = {line.split("\t")[0] for line in fh if line.strip()}
    if host not in seen:
        with open(HOSTS, "a") as fh:
            fh.write(f"{host}\t{url}\n")


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def append_manifest(url, final_url, rel, status, size, digest):
    os.makedirs(os.path.dirname(MANIFEST), exist_ok=True)
    new = not os.path.exists(MANIFEST)
    with open(MANIFEST, "a") as fh:
        if new:
            fh.write("url\tfinal_url\tpath\tretrieved_utc\thttp_status\tbytes\tsha256\n")
        fh.write(f"{url}\t{final_url}\t{rel}\t{utc_now()}\t{status}\t{size}\t{digest}\n")


def fetch(url, rel, accept=None, force=False):
    out = os.path.join(RAW, rel)
    if os.path.exists(out) and os.path.getsize(out) > 0 and not force:
        return out, "cached"
    os.makedirs(os.path.dirname(out), exist_ok=True)
    host = urllib.parse.urlparse(url).netloc
    note_host(host, url)
    headers = {"User-Agent": UA}
    if accept:
        headers["Accept"] = accept
    last_err = None
    for attempt in range(5):
        wait_for_host(host)
        req = urllib.request.Request(url, headers=headers)
        try:
            with urllib.request.urlopen(req, timeout=120) as resp:
                status = resp.status
                final_url = resp.geturl()
                length = resp.headers.get("Content-Length")
                if length and int(length) > MAX_BYTES:
                    raise RuntimeError(f"refusing {length} bytes (over the 2 GB cap)")
                tmp = out + ".part"
                total = 0
                with open(tmp, "wb") as fh:
                    while True:
                        chunk = resp.read(1 << 20)
                        if not chunk:
                            break
                        total += len(chunk)
                        if total > MAX_BYTES:
                            raise RuntimeError("over the 2 GB cap while streaming")
                        fh.write(chunk)
                os.replace(tmp, out)
            digest = sha256_of(out)
            append_manifest(url, final_url, os.path.relpath(out, ROOT), status, total, digest)
            # Additional hosts reached by a redirect are recorded too.
            final_host = urllib.parse.urlparse(final_url).netloc
            if final_host != host:
                note_host(final_host, final_url)
            return out, f"fetched {total} bytes"
        except urllib.error.HTTPError as err:
            last_err = err
            if err.code == 403:
                append_manifest(url, "", rel, 403, 0, "")
                raise SystemExit(f"HTTP 403 for {url}: not retried, not bypassed")
            if err.code in (404, 400, 410):
                append_manifest(url, "", rel, err.code, 0, "")
                raise SystemExit(f"HTTP {err.code} for {url}")
            time.sleep(2 ** attempt)
        except Exception as err:  # network hiccups
            last_err = err
            time.sleep(2 ** attempt)
    raise SystemExit(f"failed after retries: {url}: {last_err}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("url")
    ap.add_argument("rel")
    ap.add_argument("--accept")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()
    path, msg = fetch(args.url, args.rel, args.accept, args.force)
    print(f"{msg}: {path}")


if __name__ == "__main__":
    sys.exit(main())
