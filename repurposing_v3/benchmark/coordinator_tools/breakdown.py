import os
import sys, json, numpy as np, pandas as pd
from pathlib import Path
SR = Path(os.environ["BUILD_TREE"])
sys.path.insert(0, str(SR / "benchmark_v2/harness"))
import score as S
import stack as ST
cfg = json.load(open(SR / "benchmark_v2/release/config_nutr_release.json"))
prm = json.load(open(SR / "coord/extra_out/release/model_params.json"))
lib = Path(cfg["library_dir"]); lib_ids = S.load_library_ids(lib, cfg["libraries"])
canon = S.Canon(lib_ids, S.read_table(lib / "equivalence.csv")); item_index = {c: i for i, c in enumerate(canon.ids)}
methods = [ST.MethodFeatures(m, lib_ids, canon, item_index) for m in cfg["methods"]]
adj = S.RankTable(S.adjacency_frame(Path(cfg["adjacency"])), lib_ids, canon)
dev = S.load_truth([Path(p) for p in cfg["dev_truth"]])
pop = ST.Priors(dev, canon, S.POS_LABELS); contra = ST.Priors(dev, canon, ("contraindicated",))
names = {i: n for i, n in zip(S.read_table(lib / "L_nutr.csv")["intervention_id"], S.read_table(lib / "L_nutr.csv")["name"])}
def label(c):
    m = sorted([i for i in lib_ids if canon(i) == c]); return str(names.get(m[0], m[0]))[:26]
def contrib(gene, item_pat):
    M = ST.gene_matrix(gene, methods, pop, contra, adj)
    Z = (M - np.array(prm["mean"])) / np.array(prm["scale"])
    C = Z * np.array(prm["coef"])
    s = C.sum(1) + prm["intercept"]
    order = np.argsort(-s)
    inv = {i: c for c, i in item_index.items()}
    for k in order[:0]: pass
    out = []
    for k, c in inv.items():
        if item_pat.lower() in label(c).lower() or item_pat == c:
            out.append((int((s > s[k]).sum() + 1), label(c), [round(float(x), 3) for x in C[k]], [round(float(x), 3) for x in M[k]], round(float(s[k]), 3)))
    return out, names
if __name__ == "__main__":
    for g, pat in [("PGM1", "galactose"), ("PGM1", "EQ:sugar:D-galactose"), ("MPI", "mannose"), ("GALE", "galactose")]:
        res, _ = contrib(g, pat)
        print(g, pat)
        for r in res[:4]: print("  rank", r[0], r[1], "contrib[rank,listed,att,pop,contra,adj]=", r[2], "x=", r[3], "score", r[4])
    print(prm["names"])
