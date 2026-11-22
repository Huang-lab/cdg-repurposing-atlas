"""Stage 2b: choose the two score weights by leave-one-cluster-out on the dev truth.

Grid: gap_weight in {1, 0} (species reachable only through a gap-filled uptake), trivial_weight in {1, 0.5}
(end-product rescue).  For each setting the shared scorer gives per-pair within-gene percentiles; for each disorder
cluster the setting with the lowest mean percentile on the OTHER clusters is applied to the held-out cluster.
Reports the LOCO MPR next to the untuned default (1, 1) and the in-sample best; writes results/tuning_loco.json.
Usage: .venv/bin/python -I code/tune_dev.py <screen names...>
"""
from __future__ import annotations

import csv
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
S = ROOT.parent / "shared"
TRUTH = [S / "truth_v2_dev.csv", S / "library_v2" / "truth_cdg33_mapped.csv"]
GRID = [(1.0, 1.0), (0.0, 1.0), (1.0, 0.5), (0.0, 0.5)]


def cluster_of():
    out = {}
    for t in TRUTH:
        for r in csv.DictReader(open(t)):
            out[r["truth_id"]] = r.get("cluster_id") or f"cdg:{r['gene']}"
    return out


def run(screens, gw, tw):
    d = ROOT / "build" / "tune" / f"g{gw}_t{tw}"
    d.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, "-I", str(ROOT / "code" / "assemble_v2.py"), *screens, "--outdir", str(d.relative_to(ROOT)),
                    "--gap-weight", str(gw), "--trivial-weight", str(tw), "--genes-file", str(ROOT / "build" / "stage2_genes_symbols.txt")],
                   check=True, cwd=ROOT)
    subprocess.run([str(ROOT / ".venv_score" / "bin" / "python"), "-I", str(S / "harness" / "score.py"),
                    "--scores", str(d / "scores_long.csv.gz"), "--scope", str(d / "scope.json"),
                    "--truth", *map(str, TRUTH), "--pop-truth", *map(str, TRUTH), "--library-dir", str(S / "library_v2"),
                    "--out", str(d / "bench"), "--label", "tune", "--nboot", "200", "--nperm", "200"], check=True, cwd=ROOT,
                   stdout=subprocess.DEVNULL)
    return list(csv.DictReader(open(d / "bench_pairs.csv")))


def main():
    screens = sys.argv[1:]
    cl = cluster_of()
    per = {}
    for gw, tw in GRID:
        rows = run(screens, gw, tw)
        pct = {}
        for r in rows:
            if r.get("label", "").startswith("positive") and str(r.get("covered", "")).lower() in ("true", "1", "yes"):
                pct[r["truth_id"]] = float(r["pct"])
        per[(gw, tw)] = pct
    ids = sorted(set.intersection(*[set(p) for p in per.values()]))
    clusters = sorted({cl.get(i, i) for i in ids})
    mean = lambda v: sum(v) / len(v) if v else float("nan")
    loco = []
    choice = {}
    for c in clusters:
        train = [i for i in ids if cl.get(i, i) != c]
        best = min(GRID, key=lambda k: (round(mean([per[k][i] for i in train]), 6), GRID.index(k)))
        choice[c] = best
        loco += [per[best][i] for i in ids if cl.get(i, i) == c]
    out = dict(n_covered_positives=len(ids), n_clusters=len(clusters),
               mpr_by_setting={f"gap{k[0]}_triv{k[1]}": mean([v[i] for i in ids]) for k, v in per.items()},
               mpr_loco=mean(loco), default="gap1.0_triv1.0",
               loco_choices=defaultdict(int))
    for c, k in choice.items():
        out["loco_choices"][f"gap{k[0]}_triv{k[1]}"] += 1
    json.dump(out, open(ROOT / "results" / "tuning_loco.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
