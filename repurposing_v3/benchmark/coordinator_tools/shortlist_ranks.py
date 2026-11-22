"""Where does the validated ranker place the first-program shortlist pairs? (coordinator analysis, descriptive)"""
import os
import sys, re, json
import numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, os.environ["BUILD_TREE"] + "/benchmark_v2/harness")
import score as S
import stack as ST
SR = Path(os.environ["BUILD_TREE"])
lib = SR / "shared/library_v2"
lib_ids = S.load_library_ids(lib, ["L_nutr"])
canon = S.Canon(lib_ids, S.read_table(lib / "equivalence.csv"))
manual = {"uridine": "N:1552", "uracil": "N:1549", "cytidine": "N:884", "zinc": "N:1581", "lactose": "N:1171", "ADP-mannose": "N:724",
          "glucose-1,6-bisphosphate": "N:1024", "D-mannose": "N:1227", "D-galactose": "N:1012", "L-fucose": "N:1590",
          "N-acetyl-D-glucosamine": "N:1264", "manganese": "N:1217"}
sl = pd.read_csv(SR / "validation_package/inputs/shortlist.csv")
train = S.load_truth([SR / "shared/truth_v2_dev.csv", lib / "truth_cdg33_mapped.csv", SR / "benchmark_v2/private/truth_v2_sealed_A.csv",
                      SR / "benchmark_v2/private/truth_v2_sealed_B.csv"])
pop = ST.Priors(train, canon, S.POS_LABELS)
items = sorted(set(canon(i) for i in lib_ids)); idx = {c: k for k, c in enumerate(canon.ids)}
def load(path):
    d = S.read_table(Path(path), usecols=["gene", "intervention_id", "score"]); d = d[d.intervention_id.isin(lib_ids)].copy()
    d["score"] = pd.to_numeric(d["score"], errors="coerce"); d = d.dropna(subset=["score"])
    d["c"] = d.intervention_id.map(canon); return d.groupby(["gene", "c"], as_index=False)["score"].max()
rel = load(SR / "benchmark_v2/release/nutr_release/scores_long.csv.gz")
cof = load(SR / "cofactors_v2/results/scores_long.csv.gz")
met = load(SR / "metabolic_v2/results/scores_long.csv.gz")
def rank_in(df, g, c):
    sub = df[df.gene == g]
    if not len(sub): return None, None
    r = sub[sub.c == c]
    if not len(r): return None, len(sub)
    s = r.score.iloc[0]; return int((sub.score > s).sum() + 1), len(sub)
rows = []
for _, r in sl.iterrows():
    iid = manual.get(r.intervention)
    if iid is None: continue
    c = canon(iid); g = r.gene
    rr, n = rank_in(rel, g, c)
    pv = pop.vector(g); pr = int((pv > pv[idx[c]]).sum() + 1)
    cr, cn = rank_in(cof, g, c); mr, mn = rank_in(met, g, c)
    rows.append(dict(tier=r.tier, pair_id=r.pair_id, gene=g, intervention=r.intervention, item=c, novelty_verdict=r.novelty_verdict, evidence_level=r.evidence_level,
                     release_rank=rr, of=n, popularity_only_rank=pr, popularity_count=int(round(np.expm1(pv[idx[c]]))),
                     cofactors_listed_rank=cr, cofactors_n_listed=cn, metabolic_listed_rank=mr, metabolic_n_listed=mn))
out = pd.DataFrame(rows)
out.to_csv(SR / "coord/shortlist_ranks.csv", index=False)
pd.set_option("display.width", 250)
print(out.drop(columns=["item"]).to_string())
