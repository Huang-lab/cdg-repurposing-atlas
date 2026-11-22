# Known-answer test of code/layout.py: a synthetic plex with a planted layout must be recovered (pairing, orientation, disease sets).
# Usage: python -I tests/test_known_answer.py <glm101_pass3 dir>
import json, shutil, subprocess, sys, tempfile
from pathlib import Path
import numpy as np
import pandas as pd

G = Path(sys.argv[1]).resolve()
CH = ["126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C", "132N", "132C", "133N", "133C", "134N"]
rng = np.random.default_rng(7)
heat = pd.read_csv(G / "notes/heatmap_values.csv")
doc = pd.read_csv(G / "notes/documented_values.csv")
named = sorted(set(doc["gene"]))
genes = named + [f"SYN{i}" for i in range(3000)]
n = len(genes)
donor = rng.normal(0, 0.5, (8, n))
# planted: donor i -> channels (treated, untreated); diseases PMM2 donors 0-2, ALG2 3-5, ALG11 6-7
perm = rng.permutation(16)
chan = {i: (int(perm[2 * i]), int(perm[2 * i + 1])) for i in range(8)}
dis_of = {0: ("PMM2", 1), 1: ("PMM2", 2), 2: ("PMM2", 3), 3: ("ALG2", 1), 4: ("ALG2", 2), 5: ("ALG2", 3), 6: ("ALG11", 1), 7: ("ALG11", 2)}
X = np.zeros((n, 16))
for i in range(8):
    t, u = chan[i]
    X[:, t] = donor[i] + rng.normal(0, 0.1, n)
    X[:, u] = donor[i] + rng.normal(0, 0.1, n)
gi = {g: k for k, g in enumerate(genes)}
for g in ["HMGCR", "LDLR", "FDFT1", "SQLE"]:
    for i in range(8):
        X[gi[g], chan[i][0]] += 1.8
for (d, k) in set(dis_of.values()):
    i = [x for x, v in dis_of.items() if v == (d, k)][0]
    h = heat[(heat["disease"] == d)]
    for g in h["protein"].unique():
        hv = h[h["protein"] == g].set_index("column")["value_0min_1max"]
        X[gi[g], chan[i][0]] += 2 * hv[f"P{k}_T"]
        X[gi[g], chan[i][1]] += 2 * hv[f"P{k}_U"]
with tempfile.TemporaryDirectory() as td:
    T = Path(td)
    for f in ["notes", "code"]:
        shutil.copytree(G / f, T / f)
    (T / "data").mkdir()
    lin = 100 * 2 ** (X - X.mean(1, keepdims=True))
    df = pd.DataFrame(lin, columns=CH); df.insert(0, "symbol", genes); df.insert(0, "accession", genes)
    df.insert(2, "description", ""); df.insert(3, "n_peptides", 5); df.insert(4, "n_unique", 5); df.insert(5, "n_psms", 20)
    df.to_csv(T / "data/prepared.csv.gz", index=False)
    pd.DataFrame(columns=["symbol"] + [f"ab_{c}" for c in CH]).to_csv(T / "data/sex_markers.csv", index=False)
    r = subprocess.run([sys.executable, "-I", str(T / "code/layout.py"), str(T), "--quick"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    acc = json.loads((T / "results/layout_acceptance.json").read_text())
planted_pairs = sorted(tuple(sorted((CH[a], CH[b]), key=CH.index)) for a, b in chan.values())
got_pairs = sorted(tuple(p) for p in acc["pairing"]["pairs"])
assert got_pairs == planted_pairs, (got_pairs, planted_pairs)
treated_planted = {CH[t] for t, u in chan.values()}
for d in ["PMM2", "ALG2", "ALG11"]:
    got = {x["treated"] for x in acc["assignment"][d]}
    want = {CH[chan[i][0]] for i, v in dis_of.items() if v[0] == d}
    assert got == want, (d, got, want)
assert acc["pairing"]["accepted"] and acc["orientation"]["O2"]
print("known-answer test PASSED: planted pairing, orientation and disease sets recovered")
