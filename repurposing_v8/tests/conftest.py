"""Put the package of version 8 on the import path, so its tests import `rp8` the way `run.py` does, and hand the tests the one script that lives beside the packages.

Every test file here is named `test_v8_*.py` and every module of the package lives under `rp8`, so neither can collide with a file of another package when pytest runs them all in one session.

The independent recount is a script of the repository, not a module of the package, on purpose: it must share no code with what it checks. A test that needs it asks for the `recount` fixture,
which loads it from where the repository keeps it, and which skips when this package is run on its own and the script is not beside it. Set `CDG_REQUIRE_ARCHIVES=1` in the whole repository
and a missing script is an error and not a skip, because a skipped check would hide a recount that no longer agrees.
"""
import importlib.util
import os
import sys
from pathlib import Path

import pytest

PACKAGE = Path(__file__).resolve().parents[1]
if str(PACKAGE) not in sys.path:
    sys.path.insert(0, str(PACKAGE))

RECOUNT_SCRIPT = PACKAGE.parent / "scripts" / "recount_rates.py"


@pytest.fixture(scope="session")
def recount():
    """The independent recount, loaded as a module so that a test can point it at a folder of its own."""
    if not RECOUNT_SCRIPT.is_file() and os.environ.get("CDG_REQUIRE_ARCHIVES") != "1":
        pytest.skip("the recount script lives beside the packages and is not here; set CDG_REQUIRE_ARCHIVES=1 in the whole repository to require this check")
    spec = importlib.util.spec_from_file_location("recount_rates", RECOUNT_SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
