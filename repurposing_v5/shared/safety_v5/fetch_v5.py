#!/usr/bin/env python3
"""Polite, cached downloads of the sources of the safety layer (rules: `SAFETY_RULES_V5.md`, sections 3 and 13).

Sources, each retrieved once and kept in the work folder (`CDG_V5_WORK`, default `~/.cache/cdg_v5_work`, subfolder `safety_v5`), never in git:
- the openFDA drug label export: the index `https://api.fda.gov/download.json` and the files that it lists for `drug/label`;
- the FDA liver-injury ranking (DILIrank): the dataset page and the workbook that its "Download Complete List" link points to;
- the Human Phenotype Ontology: `genes_to_phenotype.txt` and `hp.obo` from the purl addresses, with the release tag read from the redirects.

Why the label files and not the label API.
The label API holds the same records, but without a key it allows 1,000 requests a day for one address, a record is 100 to 500 KB, the API cannot cut a record to
the sections that are read, and there are thousands of drug names; the export is 14 files.
So the label step sends no drug name at all, and no request of this module carries a name, an identifier of a person or any other query.

Rules of the client (copied in spirit from `evidence/litcheck/code/httpcache_v5.py`, which caches small JSON bodies only):
- the client name is `generic-client`; no key, no cookie, no e-mail; HTTPS only; only the hosts of `ALLOWED_HOSTS`;
- one request at a time and at least `MIN_INTERVAL_S` seconds between two requests to one host;
- redirects are followed by hand, at most `MAX_REDIRECTS`, and only to an allowed host (the purl address of the HPO files goes through GitHub);
- a body is streamed to a temporary file, hashed (sha256) and renamed only when the answer is HTTP 200 and the content is what was asked for (a web page where a file is expected is refused);
- HTTP 429, 5xx, a timeout and a connection error are retried (three attempts, with a wait) and then raise `SourceUnavailable`;
- HTTP 401 and 403 and a challenge page are a refusal: `AccessRefused` is raised at once, nothing is retried, cached or worked around, and the caller records it;
- every attempt is appended to `logs/fetch_log.csv` of the work folder; the record of a download is `<file>.meta.json` next to it (address, final address, time, size, sha256);
- offline mode answers from the cache only and raises `NotCached` otherwise.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import json
import re
import sys
import threading
import time
import zipfile
from dataclasses import asdict, dataclass, field
from pathlib import Path
from urllib.parse import urljoin, urlsplit

import requests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import io_v5  # noqa: E402
import paths_v5  # noqa: E402

USER_AGENT = "generic-client"
ALLOWED_HOSTS = frozenset({
    "api.fda.gov", "download.open.fda.gov", "www.fda.gov",
    "purl.obolibrary.org", "github.com", "objects.githubusercontent.com", "release-assets.githubusercontent.com",
})
MIN_INTERVAL_S = 1.0
CONNECT_TIMEOUT_S = 15
READ_TIMEOUT_S = 90
TOTAL_DEADLINE_S = 1800
MAX_BYTES = 2_000_000_000
MAX_REDIRECTS = 6
ATTEMPTS = 3
BACKOFF_S = (10.0, 30.0)
RETRY_STATUS = (429, 500, 502, 503, 504)
REFUSED_STATUS = (401, 403)
REDIRECT_STATUS = (301, 302, 303, 307, 308)

LABEL_INDEX_URL = "https://api.fda.gov/download.json"
DILI_PAGE_URL = "https://www.fda.gov/science-research/liver-toxicity-knowledge-base-ltkb/drug-induced-liver-injury-rank-dilirank-dataset"
HPO_FILES = {
    "genes_to_phenotype.txt": "https://purl.obolibrary.org/obo/hp/hpoa/genes_to_phenotype.txt",
    "hp.obo": "https://purl.obolibrary.org/obo/hp.obo",
}

_CHALLENGE_RE = re.compile(r"captcha|just a moment|access denied|attention required|are you a robot|cf-chl|unusual traffic|request blocked", re.IGNORECASE)
_TAG_RE = re.compile(r"/releases/download/([^/]+)/")
_LOG_FIELDS = ["timestamp_utc", "name", "url", "outcome", "http_status", "attempt", "bytes", "note"]

_cfg: dict = {"root": None, "offline": False}
_slot_lock = threading.Lock()
_next_slot: dict[str, float] = {}
_log_lock = threading.Lock()


class SourceUnavailable(RuntimeError):
    """A request failed on every attempt (timeout, connection error, HTTP 429 or 5xx, a body that is not the file)."""


class AccessRefused(RuntimeError):
    """The service refused the request (HTTP 401 or 403) or answered with a challenge page.  Not retried and never worked around."""


class NotCached(RuntimeError):
    """Offline mode, and the source is not in the work folder."""


class HostNotAllowed(ValueError):
    """Only the hosts of `ALLOWED_HOSTS` may be called."""


@dataclass
class SourceRecord:
    """What is known about one stored source file."""
    name: str                      # path of the file under the cache folder, with "/" separators
    url: str                       # the address that was asked
    final_url: str                 # the address that answered (after the redirects)
    fetched_at_utc: str
    bytes: int
    sha256: str
    content_type: str = ""
    last_modified: str = ""
    redirect_chain: list[str] = field(default_factory=list)
    extra: dict = field(default_factory=dict)


def configure(root: Path | str | None = None, offline: bool | None = None) -> None:
    """Point the module at another cache folder (tests) or switch offline mode on or off."""
    if root is not None:
        _cfg["root"] = Path(root)
    if offline is not None:
        _cfg["offline"] = bool(offline)


def cache_root() -> Path:
    """The folder that holds the downloads of the safety layer."""
    return Path(_cfg["root"]) if _cfg["root"] is not None else paths_v5.work_dir() / "safety_v5"


def is_offline() -> bool:
    return bool(_cfg["offline"])


def utcnow() -> str:
    return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _log(name: str, url: str, outcome: str, status="", attempt="", size="", note="") -> None:
    path = paths_v5.check_writable(cache_root() / "logs" / "fetch_log.csv")
    with _log_lock:
        path.parent.mkdir(parents=True, exist_ok=True)
        new = not path.exists()
        with path.open("a", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=_LOG_FIELDS, lineterminator="\n")
            if new:
                writer.writeheader()
            writer.writerow({"timestamp_utc": utcnow(), "name": name, "url": url, "outcome": outcome, "http_status": status,
                             "attempt": attempt, "bytes": size, "note": note})


def _throttle(host: str) -> None:
    with _slot_lock:
        now = time.monotonic()
        slot = max(now, _next_slot.get(host, 0.0))
        _next_slot[host] = slot + MIN_INTERVAL_S
    wait = slot - now
    if wait > 0:
        time.sleep(wait)


def _checked_url(url: str) -> str:
    """An https address on an allowed host; an http address on an allowed host is upgraded to https."""
    parts = urlsplit(url)
    if parts.scheme not in ("http", "https") or parts.hostname not in ALLOWED_HOSTS:
        raise HostNotAllowed(f"{parts.hostname} is not one of {sorted(ALLOWED_HOSTS)}")
    return url.replace("http://", "https://", 1) if parts.scheme == "http" else url


def looks_like_challenge(head: bytes) -> bool:
    text = head[:4000].decode("utf-8", errors="replace")
    return bool(_CHALLENGE_RE.search(text)) and ("<html" in text.lower() or "<!doctype" in text.lower())


def _is_html(content_type: str, head: bytes) -> bool:
    text = head[:600].decode("utf-8", errors="replace").lower()
    return "html" in content_type.lower() or "<!doctype html" in text or "<html" in text


def public_url(url: str) -> str:
    """An address without its query string: a download address of a release asset carries a signed token, which is never stored or committed."""
    parts = urlsplit(url)
    return f"{parts.scheme}://{parts.netloc}{parts.path}"


def _meta_path(path: Path) -> Path:
    return path.with_name(path.name + ".meta.json")


def read_record(relative_name: str) -> SourceRecord | None:
    """The stored record of a cached file, or None when the file or its record is missing."""
    path = cache_root() / relative_name
    meta = _meta_path(path)
    if not path.exists() or not meta.exists():
        return None
    record = SourceRecord(**json.loads(meta.read_text(encoding="utf-8")))
    record.final_url = public_url(record.final_url)
    record.redirect_chain = [public_url(hop) for hop in record.redirect_chain]
    return record


def register_file(relative_name: str, url: str, *, fetched_at_utc: str, redirect_chain: list[str] | None = None, content_type: str = "", last_modified: str = "",
                  extra: dict | None = None) -> SourceRecord:
    """Write the record of a file that is already in the cache folder (its size and sha256 are measured), as a download would; used to set up a cache by hand, for instance in tests."""
    path = paths_v5.check_writable(cache_root() / relative_name)
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    record = SourceRecord(name=relative_name, url=url, final_url=public_url(url), fetched_at_utc=fetched_at_utc, bytes=path.stat().st_size, sha256=digest.hexdigest(),
                          content_type=content_type, last_modified=last_modified, redirect_chain=[public_url(h) for h in redirect_chain or []], extra=dict(extra or {}))
    io_v5.write_json(_meta_path(path), asdict(record))
    return record


def _download_once(url: str, target: Path, expect: str) -> tuple[SourceRecord | None, str, int]:
    """One live fetch with manual redirects.  Returns (record or None, note, last http status).  Raises AccessRefused."""
    headers = {"User-Agent": USER_AGENT, "Accept": "*/*"}
    chain: list[str] = []
    current = _checked_url(url)
    for _hop in range(MAX_REDIRECTS + 1):
        host = urlsplit(current).hostname
        _throttle(host)
        started = time.monotonic()
        with requests.get(current, headers=headers, timeout=(CONNECT_TIMEOUT_S, READ_TIMEOUT_S), stream=True, allow_redirects=False) as response:
            status = response.status_code
            if status in REDIRECT_STATUS:
                location = response.headers.get("location", "")
                if not location:
                    return None, "redirect without a location", status
                chain.append(current)
                current = _checked_url(urljoin(current, location))
                continue
            if status in REFUSED_STATUS:
                raise AccessRefused(f"HTTP {status} from {urlsplit(current).hostname}")
            if status != 200:
                return None, f"HTTP {status}", status
            content_type = response.headers.get("content-type", "")
            digest = hashlib.sha256()
            size = 0
            head = b""
            target.parent.mkdir(parents=True, exist_ok=True)
            temp = target.with_name(target.name + f".{threading.get_ident()}.part")
            paths_v5.check_writable(temp)
            with temp.open("wb") as handle:
                for chunk in response.iter_content(1 << 20):
                    if not head:
                        head = chunk[:4096]
                        if looks_like_challenge(head):
                            temp.unlink(missing_ok=True)
                            raise AccessRefused("challenge page")
                        if expect != "html" and _is_html(content_type, head):
                            temp.unlink(missing_ok=True)
                            return None, "a web page was served where a file was expected", status
                    handle.write(chunk)
                    digest.update(chunk)
                    size += len(chunk)
                    if size > MAX_BYTES or time.monotonic() - started > TOTAL_DEADLINE_S:
                        temp.unlink(missing_ok=True)
                        return None, "body too large or too slow", status
            if size == 0:
                temp.unlink(missing_ok=True)
                return None, "empty body", status
            if expect == "zip" and not zipfile.is_zipfile(temp):
                temp.unlink(missing_ok=True)
                return None, "not a zip file", status
            temp.replace(target)
            record = SourceRecord(name="", url=url, final_url=public_url(current), fetched_at_utc=utcnow(), bytes=size, sha256=digest.hexdigest(),
                                  content_type=content_type, last_modified=response.headers.get("last-modified", ""),
                                  redirect_chain=[public_url(hop) for hop in chain])
            return record, "", status
    return None, f"more than {MAX_REDIRECTS} redirects", 0


def fetch_file(url: str, relative_name: str, *, expect: str = "file", extra: dict | None = None) -> SourceRecord:
    """The cached file at `relative_name` (under the cache folder), downloaded first when it is not there.

    expect: "file" (anything but a web page), "zip", or "html".
    Raises NotCached offline, AccessRefused on a refusal, SourceUnavailable after the last failed attempt."""
    cached = read_record(relative_name)
    if cached is not None:
        _log(relative_name, url, "cache", note=cached.sha256[:12])
        return cached
    if is_offline():
        raise NotCached(f"offline mode and not in the work folder: {relative_name}")
    target = paths_v5.check_writable(cache_root() / relative_name)
    for stray in target.parent.glob(target.name + ".*.part"):     # what an interrupted download left behind
        stray.unlink()
    last = ""
    for attempt in range(1, ATTEMPTS + 1):
        try:
            record, note, status = _download_once(url, target, expect)
        except AccessRefused as exc:
            _log(relative_name, url, "refused", note=str(exc), attempt=attempt)
            raise
        except (requests.RequestException, OSError) as exc:
            record, note, status = None, f"{type(exc).__name__}: {str(exc)[:160]}", ""
        if record is not None:
            record.name = relative_name
            if extra:
                record.extra = dict(extra)
            io_v5.write_json(_meta_path(target), asdict(record))
            _log(relative_name, url, "ok", status=status, attempt=attempt, size=record.bytes)
            return record
        last = note
        _log(relative_name, url, "failed", status=status, attempt=attempt, note=note)
        if attempt < ATTEMPTS and (status in RETRY_STATUS or status == "" or "slow" in note or "not a zip" in note):
            time.sleep(BACKOFF_S[attempt - 1])
            continue
        break
    raise SourceUnavailable(f"{relative_name}: {last}")


# ---------------------------------------------------------------------------------------------
# the sources
# ---------------------------------------------------------------------------------------------
def fetch_label_index() -> tuple[SourceRecord, dict]:
    """The openFDA download index and its entry for `drug/label`."""
    record = fetch_file(LABEL_INDEX_URL, "labels/download.json")
    index = json.loads((cache_root() / "labels" / "download.json").read_text(encoding="utf-8"))
    return record, index["results"]["drug"]["label"]


def label_part_urls(label_index: dict) -> list[tuple[str, str]]:
    """(file name, address) of every partition of the label export, in order."""
    out = []
    for part in label_index["partitions"]:
        url = part["file"]
        if urlsplit(url).hostname != "download.open.fda.gov":
            raise HostNotAllowed(f"unexpected host in the label index: {url}")
        out.append((url.rsplit("/", 1)[-1], url))
    return out


def fetch_labels() -> tuple[SourceRecord, list[SourceRecord], dict]:
    """The index and every partition file of the label export."""
    index_record, label_index = fetch_label_index()
    parts = []
    for name, url in label_part_urls(label_index):
        part = next(p for p in label_index["partitions"] if p["file"] == url)
        parts.append(fetch_file(url, f"labels/{name}", expect="zip", extra={"records": part.get("records"), "size_mb": part.get("size_mb")}))
    return index_record, parts, label_index


def find_dili_link(page_html: str) -> str:
    """The address of the workbook: the link of the page whose text is 'Download Complete List'."""
    for match in re.finditer(r'<a\s[^>]*href="([^"]+)"[^>]*>(.*?)</a>', page_html, flags=re.S | re.I):
        text = re.sub(r"<[^>]+>", " ", match.group(2))
        if "download complete list" in " ".join(text.split()).lower():
            return urljoin("https://www.fda.gov/", match.group(1).replace("&amp;", "&"))
    raise SourceUnavailable("no 'Download Complete List' link on the DILIrank page")


def fetch_dilirank() -> tuple[SourceRecord, SourceRecord]:
    """The DILIrank page and its workbook."""
    page = fetch_file(DILI_PAGE_URL, "dilirank/page.html", expect="html")
    html = (cache_root() / "dilirank" / "page.html").read_text(encoding="utf-8", errors="replace")
    link = find_dili_link(html)
    workbook = fetch_file(link, "dilirank/dilirank.xlsx", expect="zip", extra={"page_url": page.final_url, "link": link})
    return page, workbook


def release_tag(record: SourceRecord) -> str:
    """The release tag that the redirects of an HPO file went through, or an empty string."""
    for hop in [*record.redirect_chain, record.final_url]:
        found = _TAG_RE.search(hop)
        if found:
            return found.group(1)
    return ""


def fetch_hpo() -> dict[str, SourceRecord]:
    """The two HPO files; they must come from one release (the tags of their redirects agree)."""
    records = {}
    for name, url in HPO_FILES.items():
        records[name] = fetch_file(url, f"hpo/{name}")
    tags = {name: release_tag(record) for name, record in records.items()}
    if len({tag for tag in tags.values() if tag}) > 1:
        raise SourceUnavailable(f"the HPO files come from different releases: {tags}")
    return records


def fetch_all() -> dict:
    """Every source, in one call; returns the records (the build writes them to `sources_v5.json`)."""
    index_record, parts, label_index = fetch_labels()
    page, workbook = fetch_dilirank()
    hpo = fetch_hpo()
    return {"label_index": index_record, "label_parts": parts, "label_meta": {k: v for k, v in label_index.items() if k != "partitions"},
            "dili_page": page, "dili_workbook": workbook, "hpo": hpo}


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Download the sources of the safety layer into the work folder (nothing is written into the repository).")
    parser.add_argument("--offline", action="store_true", help="check that every source is in the work folder, and do not use the network")
    args = parser.parse_args()
    configure(offline=args.offline)
    found = fetch_all()
    print(f"label index: {found['label_index'].sha256[:12]}; label files: {len(found['label_parts'])}; DILIrank workbook: {found['dili_workbook'].sha256[:12]}; "
          f"HPO files: {', '.join(found['hpo'])}")
