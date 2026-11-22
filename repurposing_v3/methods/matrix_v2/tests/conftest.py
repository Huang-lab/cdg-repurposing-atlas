"""pytest set-up: paths shared by the tests."""
import os
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
os.environ.setdefault("REPURPOSING_ROOT", str(ROOT.parent.parent))
