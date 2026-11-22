"""Known-answer case: the universe run must reproduce the first program's CDG hit files byte for byte."""
import hashlib
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
FIRST_PROGRAM_SHA256 = {   # sha256 of targets/results/<file> of the first program (read-only originals), computed on 2026-11-19
    "hits.csv": "2c1da3dc9e3a248a225b2f9b2d49f08ea584dec30033a9d0aa54daafbbbea472",
    "hits_detailed.csv": "af38ea8a96e6f4fdc5655dce6f38ae8e0f047fe02efdcbaa63220b80314bdc6b",
    "hits_untyped_claims.csv": "d1e112387dc2cfc5d290925b511d575317143f9f72014a836bcfa51c6425843e",
}


def test_cdg_hit_files_are_byte_identical_to_the_first_program():
    for name, digest in FIRST_PROGRAM_SHA256.items():
        assert hashlib.sha256((ROOT / "results" / name).read_bytes()).hexdigest() == digest, name


def test_cdg_hit_counts_match_the_first_program_summary():
    import csv
    rows = list(csv.DictReader(open(ROOT / "results" / "hits.csv", newline="", encoding="utf-8")))
    assert len(rows) == 32
    assert sum(1 for r in rows if r["direction_compatible"] == "yes") == 4
    assert sum(1 for r in rows if r["direction_compatible"] == "no") == 10
    assert sum(1 for r in rows if r["direction_compatible"] == "unresolved") == 18
    untyped = list(csv.DictReader(open(ROOT / "results" / "hits_untyped_claims.csv", newline="", encoding="utf-8")))
    assert len(untyped) == 249
