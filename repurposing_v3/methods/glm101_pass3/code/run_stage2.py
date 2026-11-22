# Stage 2 after the layout decision (PROTOCOL_PASS3.md section 6, addendum A and B).
# Reads only the frozen results/layout_acceptance.json (its SHA-256 must match logs/layout_frozen.sha256), decides which contrasts are allowed,
# runs them with code/contrast.R, compares with the paper's counts, and runs the known-rescue validation in versions (i) and (ii).
# Usage: python -I code/run_stage2.py <glm101_pass3 dir>
import hashlib, json, os, subprocess, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

G = Path(sys.argv[1]).resolve()
REPO = G.parent
PROT = REPO / "proteomics"
RES = G / "results"; DET = RES / "layout_details"
RSCRIPT = os.environ.get("RSCRIPT", "/usr/local/bin/Rscript")
CH = ["126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C", "132N", "132C", "133N", "133C", "134N"]
LABEL = "layout reconstructed"

acc_path = RES / "layout_acceptance.json"
frozen = (G / "logs/layout_frozen.sha256").read_text().split()[0]
if hashlib.sha256(acc_path.read_bytes()).hexdigest() != frozen:
    sys.exit("REFUSED: layout_acceptance.json differs from its frozen hash")
acc = json.loads(acc_path.read_text())

EFFECTS = {"PMM2": "GLM101-treated vs untreated, PMM2 lines", "ALG2": "GLM101-treated vs untreated, ALG2 lines",
           "ALG11": "GLM101-treated vs untreated, ALG11 lines", "pooled": "GLM101-treated vs untreated, all eight lines (pooled)"}

# ---------------------------------------------------------------- allowed contrasts
designs = {}
level = "rejected"
if acc["level_O_accepted"]:
    level = "O"
    pairs = acc["pairing"]["pairs"]; o = acc["orientation"]["best_layout_orientation"]
    rows = []
    for i, ((a, b), oo) in enumerate(zip(pairs, o)):
        rows += [dict(channel=a, treatment="treated" if oo == 1 else "untreated", line=f"line{i+1}"),
                 dict(channel=b, treatment="untreated" if oo == 1 else "treated", line=f"line{i+1}")]
    designs["pooled"] = (pd.DataFrame(rows), "paired, line-blocked")
    for d in ["PMM2", "ALG2", "ALG11"]:
        if acc["level_D_accepted"] or acc["per_disease"][d]["identified"]:
            r = []
            for k, ind in enumerate(acc["assignment"][d]):
                r += [dict(channel=ind["treated"], treatment="treated", line=f"{d}_P{k+1}"), dict(channel=ind["untreated"], treatment="untreated", line=f"{d}_P{k+1}")]
            designs[d] = (pd.DataFrame(r), "paired, line-blocked")
elif acc.get("level_T") and acc["level_T"].get("accepted"):
    level = "T"
    tr = set(acc["level_T"]["treated"])
    designs["pooled"] = (pd.DataFrame([dict(channel=c, treatment="treated" if c in tr else "untreated", line="") for c in CH]), "unpaired, treatment split only")
print("level:", level, "contrasts:", list(designs))

# ---------------------------------------------------------------- contrasts
prep = G / "data/prepared.csv.gz"
summ = []
for key, lab in EFFECTS.items():
    if key not in designs:
        why = {"rejected": "layout not identifiable: neither Level O nor Level T was accepted (PROTOCOL_PASS3 section 7)",
               "T": "only the pooled unpaired contrast is allowed under Level T (addendum A)",
               "O": "disease assignment not identified (Level D and per-disease identification not accepted)"}[level]
        summ.append(dict(contrast=lab, status="blocked", label="", reason=why)); continue
    des, kind = designs[key]
    dp = DET / f"design_{key}.csv"; des.to_csv(dp, index=False)
    out = RES / f"de_glm101_{key}.csv.gz"
    r = subprocess.run([RSCRIPT, str(G / "code/contrast.R"), str(prep), str(dp), str(out)], capture_output=True, text=True, env={**os.environ, "R_LIBS": os.environ.get("R_LIBS", "")})
    if r.returncode != 0:
        sys.exit(r.stderr)
    line = [l for l in r.stdout.splitlines() if l.startswith("SUMMARY")][0]
    s = dict(x.split("=") for x in line.split("\t")[1:])
    # comparison with the paper: unpaired two-sample t-test on the same log2 values (technical, never a gate)
    p = pd.read_csv(prep)
    Lg = np.log2(p[des["channel"]].to_numpy(float)); Lg = Lg - np.median(Lg, 0) + np.median(np.median(Lg, 0))
    t_ = des["treatment"].to_numpy() == "treated"
    lfc = Lg[:, t_].mean(1) - Lg[:, ~t_].mean(1)
    pv = stats.ttest_ind(Lg[:, t_], Lg[:, ~t_], axis=1).pvalue
    paper_like = int(((pv < 0.05) & (np.abs(lfc) >= 0.58)).sum())
    summ.append(dict(contrast=lab, status="analysed", label=f"{LABEL}; {kind}", units=s["units"], proteins_tested=s["proteins"], residual_df=s["residual_df"],
                     BH_q_lt_005=s["q005"], tier1_up=s["t1_up"], tier1_down=s["t1_down"], tier2_up=s["t2_up"], tier2_down=s["t2_down"], tier_reached=s["tier"], min_q=s["min_q"],
                     unpaired_t_p005_abslfc058=paper_like,
                     paper_count={"PMM2": "44", "ALG2": "36", "ALG11": "0 in the text (contradicted by Fig S4A)", "pooled": "not reported"}[key], reason=""))
pd.DataFrame(summ).to_csv(RES / "glm101_contrasts.csv", index=False)
print(pd.DataFrame(summ).to_string())

# named proteins under the analysed contrasts
doc = pd.read_csv(G / "notes/documented_values.csv")
named = []
for key in designs:
    de = pd.read_csv(RES / f"de_glm101_{key}.csv.gz").set_index("symbol")
    rows = doc if key == "pooled" else doc[doc["disease"] == key]
    for _, r in rows.iterrows():
        named.append(dict(contrast=key, disease_of_statement=r["disease"], gene=r["gene"], kind=r["kind"], published=r["value"], set=r["set"],
                          ours_logFC=round(float(de.loc[r["gene"], "logFC"]), 3) if r["gene"] in de.index else None))
pd.DataFrame(named).to_csv(RES / "glm101_named_proteins.csv", index=False)

# ---------------------------------------------------------------- known-rescue (PROTOCOL_PASS2 section 6, twice: (i) all, (ii) exclusion list removed)
sys.path.insert(0, str(PROT / "code"))
from known_rescue import rescue_validation  # noqa: E402  pass 1 function, imported unchanged
excl = set(pd.read_csv(G / "notes/exclusion_list.csv")["gene"])

def by_gene(df):
    d = df[df["symbol"].fillna("") != ""].copy()
    d["abs_t"] = d["t"].abs()
    return d.sort_values("abs_t", ascending=False).drop_duplicates("symbol").set_index("symbol")[["logFC", "t"]]

DISEASE = [("PMM2-Control", "PXD044327", "PMM2"), ("ALG1-Control", "PXD044327", "pooled"), ("SRD5A3-Control", "PXD055397", "pooled")]
gates = pd.read_csv(PROT / "results/gates_pass2.csv")
rows, vid = [], 0
for contrast, study, primary in DISEASE:
    dis = by_gene(pd.read_csv(PROT / f"results/de_pass2_{study}_{contrast}.csv.gz"))
    tier = int(gates.loc[gates["contrast"] == contrast, "tier_reached"].iloc[0])
    for key, lab in EFFECTS.items():
        vid += 1
        pairing = "primary" if key == primary else "secondary"
        base = dict(validation_id=f"KRP3_{vid}", pass2_id=f"KRP2_{vid}", disease_contrast=contrast, disease_tier_reached=tier, glm101_effect=lab, pairing=pairing)
        if key not in designs:
            rows.append(dict(base, status="untestable", label="", reason=[s for s in summ if s["contrast"] == lab][0]["reason"])); continue
        eff = by_gene(pd.read_csv(RES / f"de_glm101_{key}.csv.gz"))
        out = dict(base, status="tested", label=f"{LABEL}; {designs[key][1]}")
        rules = []
        for ver, (dd, ee) in {"i": (dis, eff), "ii": (dis[~dis.index.isin(excl)], eff[~eff.index.isin(excl)])}.items():
            r = rescue_validation(dd, ee, nperm=10000)
            rule = r["spearman_rho_all"] < 0 and r["perm_p_rho_all"] < 0.05
            rules.append(rule)
            out.update({f"{ver}_shared": r["n_shared"], f"{ver}_rho": round(r["spearman_rho_all"], 4), f"{ver}_p": round(r["perm_p_rho_all"], 5),
                        f"{ver}_reversal_fraction": round(r["reversal_fraction_all"], 4), f"{ver}_reversal_p": round(r["perm_p_reversal_fraction_all"], 5),
                        f"{ver}_topq_rho": round(r["spearman_rho_top_quarter_abs_t"], 4), f"{ver}_topq_p": round(r["perm_p_rho_top_quarter_abs_t"], 5), f"{ver}_rule_met": rule})
        both = all(rules)
        out["rescue_sensitive"] = (("rescue-sensitive" if both else "not shown to be rescue-sensitive") if pairing == "primary"
                                   else ("rule met in (i) and (ii) (secondary pairing, does not decide)" if both else "rule not met in both versions (secondary pairing)"))
        out["reason"] = "no empty-liposome control: carrier and mannose-1-phosphate effects cannot be separated"
        rows.append(out)
kr = pd.DataFrame(rows)
kr.to_csv(RES / "known_rescue_validation_pass3.csv", index=False)
print(kr.drop(columns=["reason"]).to_string())
