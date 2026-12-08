"""Put the package of version 8 on the import path, so its tests import `rp8` the way `run.py` does.

Every test file here is named `test_v8_*.py` and every module of the package lives under `rp8`, so neither can collide with a file of another package when pytest runs them all in one session.
"""
import sys
from pathlib import Path

PACKAGE = Path(__file__).resolve().parents[1]
if str(PACKAGE) not in sys.path:
    sys.path.insert(0, str(PACKAGE))
