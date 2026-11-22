# The abundance table must have been opened first by code/prepare_data.py with the frozen protocol hashes (run after prepare_data).
# Usage: python -I tests/test_audit.py <glm101_pass3 dir>
import hashlib, sys
from pathlib import Path
G = Path(sys.argv[1]).resolve()
rec = dict(reversed(l.split()) for l in (G / "PROTOCOL_PASS3.sha256").read_text().splitlines() if l.split()[-1].endswith(".md"))
lines = (G / "logs/abundance_first_opened.txt").read_text().splitlines()
assert lines[0].startswith("first_open")
for l in lines:
    assert rec["PROTOCOL_PASS3.md"] in l and rec["PROTOCOL_PASS3_ADDENDUM_v1.1.md"] in l
    assert hashlib.sha256((G / "PROTOCOL_PASS3_ADDENDUM_v1.1.md").read_bytes()).hexdigest() in l
print("audit test PASSED")
