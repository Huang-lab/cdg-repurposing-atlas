"""Gene-specific residual of a fitted stack: the stack's linear score with the generic prior terms removed (coordinator, exploratory).

Usage: residual_scores.py <config.json> <model_params.json> <out_dir> <mode: pop|both>
pop  = drop the popularity prior term; both = drop the popularity and the contraindication prior terms (gene-specific evidence only).
The output is scored on spent block A only (Amendment 2 reserves block B for the pre-registered rankers).
"""
import os
import sys
import json
import numpy as np
import pandas as pd
from pathlib import Path

SR = Path(os.environ["BUILD_TREE"])
sys.path.insert(0, str(SR / "benchmark_v2/harness"))
import score as S  # noqa: E402
import stack as ST  # noqa: E402

cfg = json.load(open(sys.argv[1]))
prm = json.load(open(sys.argv[2]))
out = Path(sys.argv[3])
mode = sys.argv[4]
out.mkdir(parents=True, exist_ok=True)
lib = Path(cfg["library_dir"])
lib_ids = S.load_library_ids(lib, cfg["libraries"])
canon = S.Canon(lib_ids, S.read_table(lib / "equivalence.csv"))
item_index = {c: i for i, c in enumerate(canon.ids)}
methods = [ST.MethodFeatures(m, lib_ids, canon, item_index) for m in cfg["methods"]]
adj = S.RankTable(S.adjacency_frame(Path(cfg["adjacency"])), lib_ids, canon) if cfg.get("adjacency") else None
dev = S.load_truth([Path(p) for p in cfg["dev_truth"]])
pop = ST.Priors(dev, canon, S.POS_LABELS)
contra = ST.Priors(dev, canon, ("contraindicated",))
names = prm["names"]
drop = {"prior:popularity"} | ({"prior:contraindicated"} if mode == "both" else set())
keep = np.array([n not in drop for n in names], float)
mean, scale, coef = np.array(prm["mean"]), np.array(prm["scale"]), np.array(prm["coef"])
universe_all = set().union(*[m.universe for m in methods])
genes_out = sorted(universe_all | set(pop.cluster_of))
inv = {i: c for c, i in item_index.items()}
members_of = {}
for iid, gid in canon.map.items():
    members_of.setdefault(gid, []).append(iid)
rows = []
for g in genes_out:
    M = ST.gene_matrix(g, methods, pop, contra, adj)
    s = (((M - mean) / scale) * coef * keep).sum(1)
    frame = pd.DataFrame({"gene": g, "canon": [inv[i] for i in range(len(s))], "score": s})
    frame["intervention_id"] = frame["canon"].map(lambda c: members_of.get(c, [c]))
    rows.append(frame.explode("intervention_id")[["gene", "intervention_id", "score"]])
res = pd.concat(rows, ignore_index=True)
res.to_csv(out / "scores_long.csv.gz", index=False, compression={"method": "gzip", "mtime": 0})
(out / "universe_genes.txt").write_text("\n".join(genes_out) + "\n")
(out / "scope.json").write_text(json.dumps({"genes_file": "universe_genes.txt", "libraries": cfg["libraries"], "mechanism_classes": ["stacked"],
                                            "notes": f"residual of the fitted stack with generic prior terms removed (mode {mode})"}, indent=1))
print("written", out, len(res))
