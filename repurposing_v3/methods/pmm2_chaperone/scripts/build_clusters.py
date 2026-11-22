#!/usr/bin/env python3
"""Chemotype clusters of the benchmark actives.

Clusters are the connected components of the graph whose edges join two actives with ECFP4 Tanimoto > 0.35
(the same threshold that keeps decoys dissimilar to actives).
PMM2 actives (primary, secondary and indirect) and external actives are clustered within their own set.
Output: benchmark/clusters.csv
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chemlib as C  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
THRESH = 0.35


def components(sim):
    n = sim.shape[0]
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i in range(n):
        for j in range(i + 1, n):
            if sim[i, j] > THRESH:
                parent[find(i)] = find(j)
    roots = {}
    labels = []
    for i in range(n):
        r = find(i)
        labels.append(roots.setdefault(r, len(roots) + 1))
    return labels


def main():
    rows = []
    a = pd.read_csv(os.path.join(ROOT, "benchmark", "actives.csv"), dtype=str)
    a = a[a.role.isin(["pmm2_primary", "pmm2_secondary"])].reset_index(drop=True)
    fps = [C.ecfp4(C.standardize(s)) for s in a.smiles_standardized]
    sim = C.tanimoto_matrix(fps, fps)
    lab = components(sim)
    for i, r in a.iterrows():
        rows.append({"benchmark_set": "pmm2", "active_id": r["active_id"], "name": r["name"], "role": r["role"], "cluster": f"pmm2_c{lab[i]}", "max_sim_to_other_actives": round(float(np.sort(sim[i])[-2]), 3)})
    e = pd.read_csv(os.path.join(ROOT, "benchmark", "external_actives.csv"), dtype=str)
    fps = [C.ecfp4(C.standardize(s)) for s in e.smiles_standardized]
    sim = C.tanimoto_matrix(fps, fps)
    lab = components(sim)
    for i, r in e.iterrows():
        rows.append({"benchmark_set": "external", "active_id": r["ext_id"], "name": r["name"], "role": r["role"], "cluster": f"ext_c{lab[i]}", "max_sim_to_other_actives": round(float(np.sort(sim[i])[-2]), 3)})
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(ROOT, "benchmark", "clusters.csv"), index=False)
    pd.set_option("display.width", 220)
    print(df.to_string(index=False))
    print(df.groupby(["benchmark_set", "role"]).cluster.nunique())


if __name__ == "__main__":
    main()
