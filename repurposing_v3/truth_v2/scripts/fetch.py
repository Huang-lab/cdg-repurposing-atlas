"""Polite cached downloader with a manifest.

Usage: python3 fetch.py <manifest.csv> <dest_file> <url> [--force]
A file that already exists is not fetched again (cache), and its manifest row is kept.
Every new download appends url, retrieval date (UTC), bytes and sha256 to the manifest.
"""
import csv
import datetime
import hashlib
import os
import sys
import time
import urllib.request

UA = "generic-client"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def fetch(manifest, dest, url, force=False, retries=4):
    if os.path.exists(dest) and not force:
        return dest
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    last = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=300) as r, open(dest + ".part", "wb") as out:
                while True:
                    b = r.read(1 << 20)
                    if not b:
                        break
                    out.write(b)
            os.replace(dest + ".part", dest)
            break
        except Exception as e:  # back off on any error
            last = e
            time.sleep(2 * (i + 1))
    else:
        raise RuntimeError(f"failed {url}: {last}")
    new = not os.path.exists(manifest)
    with open(manifest, "a", newline="") as f:
        w = csv.writer(f)
        if new:
            w.writerow(["url", "local_path", "retrieved_utc", "bytes", "sha256"])
        w.writerow([url, os.path.relpath(dest, os.path.dirname(os.path.abspath(manifest))),
                    datetime.datetime.utcnow().strftime("%Y-%m-%dT%H:%M:%SZ"),
                    os.path.getsize(dest), sha256(dest)])
    time.sleep(0.6)
    return dest


if __name__ == "__main__":
    a = [x for x in sys.argv[1:] if x != "--force"]
    fetch(a[0], a[1], a[2], force="--force" in sys.argv)
