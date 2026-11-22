# Checks of the frozen inputs and of the digitisation (usage: python -I tests/test_inputs.py <glm101_pass3 dir>).
import hashlib, math, sys
from pathlib import Path
import pandas as pd
G = Path(sys.argv[1]).resolve()
sha = lambda p: hashlib.sha256((G / p).read_bytes()).hexdigest()
rec = dict(reversed(l.split()) for l in (G / "PROTOCOL_PASS3.sha256").read_text().splitlines() if l.split()[-1].endswith(".md"))
assert rec["PROTOCOL_PASS3.md"] == sha("PROTOCOL_PASS3.md") and rec["PROTOCOL_PASS3_ADDENDUM_v1.1.md"] == sha("PROTOCOL_PASS3_ADDENDUM_v1.1.md")
assert sha("notes/documented_values.csv") == "15399c45370754a2fc7048a4e94e0bac406981ead8a49bdc16f7e811bf6e3010"
assert sha("notes/holdout_split.csv") == "907527f2e7295bb6b8a36bbafbe7323a412b369efc3f2d6fb59ec4529b41979a"
assert sha("notes/heatmap_values.csv") == "8c6dcd1bf80722afd006bd73201e8c295cf87574b24f958f8aed583127617172"
assert sha("notes/exclusion_list.csv") == "97e6618420739a6165613b4c86523ec89d225faa9f31e10052b3ae59086f0d6a"
d = pd.read_csv(G / "notes/documented_values.csv")
v = d[(d.kind == "volcano") & (d.gene == "HMGCR")].set_index("disease")["value"]
for dis, fold in [("PMM2", 3.6), ("ALG2", 3.4), ("ALG11", 4.2)]:
    assert abs(v[dis] - math.log2(fold)) < 0.05, (dis, v[dis])   # digitised volcano reproduces the text value
s = pd.read_csv(G / "notes/holdout_split.csv")
assert (s.set == "holdout").mean() >= 1 / 3 and not s[s.is_core].set.eq("holdout").any()
h = pd.read_csv(G / "notes/heatmap_values.csv")
assert len(h) == 480 and h.rgb_distance_to_bar.max() < 20
print("input tests PASSED")
