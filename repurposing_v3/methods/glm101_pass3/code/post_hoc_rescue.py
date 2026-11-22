# Post hoc diagnostics of the known-rescue result (descriptive; they can only lower a verdict, never raise one).
# H2: Spearman rho between each disease log2FC and the mean difference of every balanced 8-versus-8 split of the 16 GLM101 channels
#     (6,435 splits), to place the treatment split in the distribution of all splits of the same data.
# H3: dependence of each log2FC vector on log2 PSMs, and the partial Spearman rho after removing it.
# Usage: python -I code/post_hoc_rescue.py <glm101_pass3 dir>
import itertools, json, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import rankdata

G = Path(sys.argv[1]).resolve(); PROT = G.parent / "proteomics"
CH = ["126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C", "132N", "132C", "133N", "133C", "134N"]
acc = json.loads((G / "results/layout_acceptance.json").read_text())
treated = set(acc["level_T"]["treated"])
p = pd.read_csv(G / "data/prepared.csv.gz")
L = np.log2(p[CH].to_numpy(float)); L = L - np.median(L, 0)
sym = p["symbol"].to_numpy()
def by_gene(df):
    d = df[df["symbol"].fillna("") != ""].copy(); d["a"] = d["t"].abs()
    return d.sort_values("a", ascending=False).drop_duplicates("symbol").set_index("symbol")
dis = {c: by_gene(pd.read_csv(PROT / f"results/de_pass2_{s}_{c}.csv.gz")) for c, s in [("PMM2-Control", "PXD044327"), ("ALG1-Control", "PXD044327"), ("SRD5A3-Control", "PXD055397")]}
eff = by_gene(pd.read_csv(G / "results/de_glm101_pooled.csv.gz"))
splits = [s for s in itertools.combinations(range(16), 8) if 0 in s]
assert len(splits) == 6435
tsplit = tuple(sorted(CH.index(c) for c in treated))
rows = []
for c, d in dis.items():
    sh = [g for g in sym if g in d.index]
    idx = np.array([i for i, g in enumerate(sym) if g in d.index])
    rx = rankdata(d.loc[sym[idx], "logFC"].to_numpy())
    rx = (rx - rx.mean()) / rx.std()
    Ls = L[idx]
    rhos = np.empty(len(splits)); tr_rho = None
    for k, s in enumerate(splits):
        m = np.zeros(16, bool); m[list(s)] = True
        y = rankdata(Ls[:, m].mean(1) - Ls[:, ~m].mean(1)); y = (y - y.mean()) / y.std()
        rhos[k] = (rx * y).mean()
    m = np.zeros(16, bool); m[list(tsplit)] = True
    y = rankdata(Ls[:, m].mean(1) - Ls[:, ~m].mean(1)); y = (y - y.mean()) / y.std(); tr_rho = float((rx * y).mean())
    # H3: log2 PSM dependence (from the GLM101 table) and partial rho
    sh2 = d.index.intersection(eff.index)
    a, b = rankdata(d.loc[sh2, "logFC"]), rankdata(eff.loc[sh2, "logFC"]); z = rankdata(np.log2(eff.loc[sh2, "n_psms"].clip(lower=1)))
    r = lambda u, v: float(np.corrcoef(u, v)[0, 1])
    rab, raz, rbz = r(a, b), r(a, z), r(b, z)
    partial = (rab - raz * rbz) / np.sqrt((1 - raz ** 2) * (1 - rbz ** 2))
    rows.append(dict(disease_contrast=c, treatment_split_rho=round(tr_rho, 4), splits=len(splits),
                     fraction_of_splits_with_rho_le_treatment=round(float((rhos <= tr_rho + 1e-12).mean()), 5),
                     split_rho_min=round(float(rhos.min()), 4), split_rho_5pct=round(float(np.quantile(rhos, 0.05)), 4), split_rho_median=round(float(np.median(rhos)), 4),
                     split_rho_95pct=round(float(np.quantile(rhos, 0.95)), 4), split_rho_max=round(float(rhos.max()), 4),
                     rho_disease_vs_log2psm=round(raz, 4), rho_glm101_vs_log2psm=round(rbz, 4), partial_rho_given_log2psm=round(float(partial), 4)))
out = pd.DataFrame(rows); out.to_csv(G / "results/post_hoc_rescue_diagnostics.csv", index=False)
print(out.to_string())

# annotate the known-rescue table (the pre-registered columns are not changed; a post hoc column is added)
kr = pd.read_csv(G / "results/known_rescue_validation_pass3.csv")
note = {r["disease_contrast"]: r for r in rows}
def ph(row):
    if row["status"] != "tested":
        return ""
    r = note[row["disease_contrast"]]
    return (f"post hoc H2: {100 * r['fraction_of_splits_with_rho_le_treatment']:.1f}% of all 6,435 balanced channel splits of the same plex give a rho at least as negative "
            f"(split rho range {r['split_rho_min']} to {r['split_rho_max']}), so the reversal is not specific to the treatment split; verdict lowered to 'not shown to be specifically rescue-sensitive'")
kr["post_hoc_note"] = kr.apply(ph, axis=1)
kr["verdict_after_post_hoc"] = [("not shown to be specifically rescue-sensitive (pre-registered rule met, post hoc H2 lowers it)" if (s == "tested" and "rule met" in str(v) or v == "rescue-sensitive") else v)
                                for s, v in zip(kr["status"], kr["rescue_sensitive"])]
kr.to_csv(G / "results/known_rescue_validation_pass3.csv", index=False)
