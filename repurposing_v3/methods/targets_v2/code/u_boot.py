"""Bootstrap for the universe run of the direction-aware target matcher (baselines_v2).

The frozen first-program modules (common, fetch, protocol, match, paralogs, exploratory, coverage, ...) sit next to this file,
byte-identical to the originals (see ../FROZEN_FIRST_PROGRAM_CODE.sha256).
This module changes only the transport and the paths, never a rule or a threshold:
  - at most 2 requests per second per host (a token spacing of 0.6 s) and at most 2 concurrent requests per host,
    because the shared brief asks for this and the frozen client used up to 4 concurrent workers;
  - the shared-input path points at the real shared folder (the frozen code expects it one level above its own folder);
  - the Open Targets target and drug lookups are fetched in batches (same query fields, same data), see u_fetch_batched.py.
Import this module first, before any other module of this folder.
"""
from __future__ import annotations

import os
import pathlib
import sys
import threading
import time
import urllib.parse

HERE = pathlib.Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import requests  # noqa: E402

import common  # noqa: E402  (frozen module)

BASELINES = HERE.parent.parent                 # .../baselines_v2
REPURPOSING = pathlib.Path(os.environ.get("REPURPOSING_ROOT", str(BASELINES.parent)))   # .../repurposing (shared/ lives here)
SHARED_REAL = REPURPOSING / "shared"
MIN_INTERVAL_S = 0.6                           # 1.67 requests per second per host, below the cap of 2
MAX_CONCURRENT = 2


class _HostLimiter:
    def __init__(self, interval: float):
        self.interval = interval
        self.lock = threading.Lock()
        self.next_slot: dict[str, float] = {}

    def wait(self, host: str) -> None:
        with self.lock:
            now = time.monotonic()
            slot = max(now, self.next_slot.get(host, 0.0))
            self.next_slot[host] = slot + self.interval
        delay = slot - now
        if delay > 0:
            time.sleep(delay)


_LIMITER = _HostLimiter(MIN_INTERVAL_S)
_REAL_GET, _REAL_POST = requests.get, requests.post


def _host(url: str) -> str:
    return urllib.parse.urlparse(url).netloc


def _limited_get(url, **kw):
    _LIMITER.wait(_host(url))
    return _REAL_GET(url, **kw)


def _limited_post(url, **kw):
    _LIMITER.wait(_host(url))
    return _REAL_POST(url, **kw)


def install() -> None:
    requests.get, requests.post = _limited_get, _limited_post
    for k in list(common._SEMS):
        common._SEMS[k] = threading.Semaphore(MAX_CONCURRENT)
    common.SHARED = SHARED_REAL
    import inputs  # frozen module; it did `from common import SHARED` at import time
    inputs.SHARED = SHARED_REAL


install()
