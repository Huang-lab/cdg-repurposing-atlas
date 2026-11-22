"""Assignments for the blinded graders (coordinator).

Reads litcheck/packets_summary.csv. Pairs without any shown record or trial are graded E0 automatically (grading/auto_e0.csv).
The other pairs are split at random (seeded) over N graders (R1..RN); a random 25 percent of them is graded a second time by a different
grader (assignment_R<i>b.csv, to be graded by the grader named R<i>), without that grader seeing the first grade.
Usage: python3 -I make_assignments.py <litcheck_dir> [--graders 4] [--seed 20261123] [--second-fraction 0.25]
"""
import argparse
import csv
from pathlib import Path

import numpy as np
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("litcheck", type=Path)
ap.add_argument("--graders", type=int, default=4)
ap.add_argument("--seed", type=int, default=20261123)
ap.add_argument("--second-fraction", type=float, default=0.25)
a = ap.parse_args()
rng = np.random.default_rng(a.seed)
summ = pd.read_csv(a.litcheck / "packets_summary.csv")
for col in ("n_shown", "n_trials"):
    summ[col] = pd.to_numeric(summ[col], errors="coerce").fillna(0).astype(int)
auto = summ[(summ["n_shown"] + summ["n_trials"]) == 0]["pair_id"].tolist()
todo = summ[(summ["n_shown"] + summ["n_trials"]) > 0]["pair_id"].tolist()
gdir = a.litcheck / "grading"
gdir.mkdir(exist_ok=True)
with open(gdir / "auto_e0.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["pair_id", "level", "contra", "best_pmid", "best_nct", "n_relevant_records", "justification", "quote"])
    for pid in sorted(auto):
        w.writerow([pid, "E0", "none", "", "", 0, "No record that mentions both the intervention and the gene or disorder in title or abstract was retrieved, and no trial.", ""])
order = rng.permutation(len(todo))
todo = [todo[i] for i in order]
first = {f"R{i + 1}": [] for i in range(a.graders)}
owner = {}
for k, pid in enumerate(todo):
    g = f"R{k % a.graders + 1}"
    first[g].append(pid)
    owner[pid] = g
n_second = int(round(a.second_fraction * len(todo)))
second_ids = list(rng.choice(todo, size=n_second, replace=False))
second = {f"R{i + 1}": [] for i in range(a.graders)}
for j, pid in enumerate(second_ids):
    own = int(owner[pid][1:])
    # the next grader in the ring grades it a second time
    g2 = f"R{own % a.graders + 1}"
    second[g2].append(pid)
for g, ids in first.items():
    pd.DataFrame({"pair_id": sorted(ids)}).to_csv(gdir / f"assignment_{g}.csv", index=False)
for g, ids in second.items():
    pd.DataFrame({"pair_id": sorted(ids)}).to_csv(gdir / f"assignment_{g}b.csv", index=False)
print(f"{len(auto)} pairs auto E0; {len(todo)} to grade; first-grader sizes {[len(v) for v in first.values()]}; second sizes {[len(v) for v in second.values()]}")
