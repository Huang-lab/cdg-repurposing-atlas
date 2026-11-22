"""pytest set-up: the code folder on the path (isolated mode does not add it), offline mode for every test."""
import os
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "code"))
os.environ.setdefault("CDG_OFFLINE", "1")
