"""Dev recovery table: for every covered dev positive of the declared class, its percentile and, when it is scored, the lever that recovered it.
Also lists the scored pairs that match no dev truth row (false-lead candidates) and the clinical-negative / contraindicated dev rows that were scored.
Usage: .venv_score/bin/python -I code/recovery_report.py"""
import csv
import gzip
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SHARED = ROOT.parent / "shared"
scores = pd.read_csv(ROOT / "results" / "scores_long.csv.gz", dtype=str, keep_default_na=False)
pairs = pd.read_csv(ROOT / "results" / "benchmark_dev_declared_class_pairs.csv", dtype=str, keep_default_na=False)
allp = pd.read_csv(ROOT / "results" / "benchmark_dev_pairs.csv", dtype=str, keep_default_na=False)
lib = pd.read_csv(SHARED / "library_v2" / "L_drug.csv", dtype=str, keep_default_na=False).set_index("intervention_id")["name"]
key = scores.set_index(["gene", "intervention_id"])
rows = []
for r in pairs.itertuples():
    if r.label not in ("positive_strict", "positive_weak"):
        continue
    d = dict(truth_id=r.truth_id, gene=r.gene, cluster=r.cluster_id, drug=lib.get(r.intervention_id, r.intervention_id), label=r.label,
             covered=r.covered, reason_uncovered=r.reason_uncovered, pct=r.pct, n_greater=r.n_gt, n_equal=r.n_eq, top10=r.top10,
             accumulating_metabolite="", lever_genes="", steps="", benefit="")
    if r.covered == "True" and (r.gene, r.intervention_id) in key.index:
        k = key.loc[(r.gene, r.intervention_id)]
        d.update(accumulating_metabolite=k["accumulating_metabolite"], lever_genes=k["lever_genes"], steps=k["steps"], benefit=k["benefit"])
    rows.append(d)
rec = pd.DataFrame(rows)
rec.to_csv(ROOT / "results" / "recovered_rows.csv", index=False)
print(rec[rec.covered == "True"].sort_values("pct", key=lambda s: s.astype(float))[["truth_id", "gene", "drug", "pct", "accumulating_metabolite", "lever_genes", "steps"]].to_string())
# scored pairs that match no dev row of any label
truth = pd.concat([pd.read_csv(SHARED / "truth_v2_dev.csv", dtype=str, keep_default_na=False),
                   pd.read_csv(SHARED / "library_v2" / "truth_cdg33_mapped.csv", dtype=str, keep_default_na=False)])
tk = {(g, i): (lab, mc) for g, i, lab, mc in zip(truth.gene, truth.intervention_id, truth.label, truth.mechanism_class)}
out = []
for r in scores.itertuples():
    lab = tk.get((r.gene, r.intervention_id))
    out.append(dict(gene=r.gene, drug=r.drug, intervention_id=r.intervention_id, score=r.score, benefit=r.benefit, steps=r.steps,
                    metabolite=r.accumulating_metabolite, lever_genes=r.lever_genes, dev_truth_label=lab[0] if lab else "not in dev truth",
                    dev_truth_class=lab[1] if lab else ""))
pd.DataFrame(out).to_csv(ROOT / "results" / "scored_pairs_vs_dev_truth.csv", index=False)
o = pd.DataFrame(out)
print(o.groupby(["gene", "dev_truth_label"]).size())

# gain by disorder cluster (gene-specific gain over the gene-shuffle expectation), both views
frames = []
for view, path in (("declared_class", "benchmark_dev_declared_class_pairs.csv"), ("all_covered", "benchmark_dev_pairs.csv")):
    d = pd.read_csv(ROOT / "results" / path)
    p = d[d["label"].isin(["positive_strict", "positive_weak"]) & d["covered"]]
    g = p.groupby("cluster_id").agg(n_positives=("pct", "size"), mean_pct=("pct", "mean"), gain_sum=("gain_vs_null", "sum"),
                                    genes=("gene", lambda s: ";".join(sorted(set(s)))))
    g["share_of_total_gain"] = g["gain_sum"] / g["gain_sum"].sum()
    g.insert(0, "view", view)
    frames.append(g.sort_values("gain_sum", ascending=False).reset_index())
pd.concat(frames).to_csv(ROOT / "results" / "gain_by_cluster.csv", index=False)
print(frames[0].head(5).to_string())
