#!/usr/bin/env python
"""Analysis of the blinded literature check (coordinator tool); follows ANALYSIS_PLAN.md, which was hashed before any grade existed.

Usage: python -I analyze_litcheck.py --key <litcheck_key.csv> --grading-dir <litcheck/grading> --hit-table <cdg_nutrient_hits_v3.csv> --out <prefix>
Writes <prefix>_pairs.csv (unblinded graded pairs), <prefix>_summary.json and <prefix>_summary.md.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

LEVELS = {"E0": 0, "E1": 1, "E2": 2, "E3": 3, "E4": 4, "E5": 5}
BULK = {"H+", "H2O", "O2", "CO2", "HCO3-", "phosphate", "diphosphate", "Pi", "PPi", "water", "proton", "oxygen", "carbon dioxide"}


def qwk(a, b, k=6):
    a, b = np.asarray(a, int), np.asarray(b, int)
    O = np.zeros((k, k))
    for x, y in zip(a, b):
        O[x, y] += 1
    W = np.array([[((i - j) ** 2) / ((k - 1) ** 2) for j in range(k)] for i in range(k)])
    E = np.outer(O.sum(1), O.sum(0)) / O.sum()
    return float(1 - (W * O).sum() / (W * E).sum()) if (W * E).sum() > 0 else float("nan")


def load_grades(gdir: Path):
    main, second = [], []
    auto = gdir / "auto_e0.csv"
    if auto.exists():
        main.append(pd.read_csv(auto))
    for p in sorted(gdir.glob("grades_R*.csv")):
        (second if p.stem.endswith("b") else main).append(pd.read_csv(p))
    m = pd.concat(main, ignore_index=True).drop_duplicates("pair_id")
    s = pd.concat(second, ignore_index=True).drop_duplicates("pair_id") if second else pd.DataFrame(columns=m.columns)
    return m, s


def boot_rd(hit: pd.DataFrame, ctl: pd.DataFrame, col: str, nboot: int, rng) -> tuple[float, float, float]:
    genes = sorted(set(hit["cluster"]) | set(ctl["cluster"]))
    h = {g: sub[col].to_numpy() for g, sub in hit.groupby("cluster")}
    c = {g: sub[col].to_numpy() for g, sub in ctl.groupby("cluster")}
    point = hit[col].mean() - ctl[col].mean()
    out = []
    for _ in range(nboot):
        pick = rng.choice(len(genes), size=len(genes), replace=True)
        hh = np.concatenate([h[genes[i]] for i in pick if genes[i] in h] or [np.array([])])
        cc = np.concatenate([c[genes[i]] for i in pick if genes[i] in c] or [np.array([])])
        if len(hh) and len(cc):
            out.append(hh.mean() - cc.mean())
    lo, hi = np.percentile(out, [2.5, 97.5])
    return float(point), float(lo), float(hi)


def compare(name, hit, ctl, rng, nboot):
    r = {"comparison": name, "n_hits": int(len(hit)), "n_controls": int(len(ctl))}
    for lab, thr in (("E3plus", 3), ("E2plus", 2), ("E4plus", 4)):
        hh, cc = (hit["level_n"] >= thr).astype(int), (ctl["level_n"] >= thr).astype(int)
        a, b, c_, d = int(hh.sum()), int(len(hh) - hh.sum()), int(cc.sum()), int(len(cc) - cc.sum())
        _, p = fisher_exact([[a, b], [c_, d]], alternative="greater")
        hit2, ctl2 = hit.assign(_x=hh.values), ctl.assign(_x=cc.values)
        pt, lo, hi = boot_rd(hit2, ctl2, "_x", nboot, rng)
        r[lab] = {"hits": f"{a}/{len(hh)}", "controls": f"{c_}/{len(cc)}", "share_hits": round(a / max(1, len(hh)), 3), "share_controls": round(c_ / max(1, len(cc)), 3),
                  "risk_difference": round(pt, 3), "ci95": [round(lo, 3), round(hi, 3)], "fisher_p_one_sided": float(p)}
    r["mean_level_hits"] = round(float(hit["level_n"].mean()), 3)
    r["mean_level_controls"] = round(float(ctl["level_n"].mean()), 3)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--key", required=True, type=Path)
    ap.add_argument("--grading-dir", required=True, type=Path)
    ap.add_argument("--hit-table", type=Path, default=None)
    ap.add_argument("--equivalence", type=Path, default=None, help="equivalence.csv; ids of equivalent forms are matched through their group")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--nboot", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=20261124)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    key = pd.read_csv(a.key)
    main_g, second_g = load_grades(a.grading_dir)
    key = key.merge(main_g[["pair_id", "level", "contra", "best_pmid", "best_nct", "justification"]], on="pair_id", how="left")
    missing = int(key["level"].isna().sum())
    key["level_n"] = key["level"].map(LEVELS)
    key["is_hit"] = key["kind"] == "hit"
    key["in_S"] = key["sets"].fillna("").map(lambda s: "S" in s.split(","))
    key["in_G"] = key["sets"].fillna("").map(lambda s: "G" in s.split(","))
    key["cluster"] = np.where((key["kind"] == "control") & (key["sets"] == "SW"), key["matched_to"], key["gene"])
    key["bulk"] = key["intervention_name"].isin(BULK)
    out = {"n_pairs": int(len(key)), "n_ungraded": missing}
    key = key.dropna(subset=["level_n"]).copy()
    key["level_n"] = key["level_n"].astype(int)

    cal_pos = key[key["kind"] == "calibration_positive"]
    cal_neg = key[key["kind"] == "calibration_negative"]
    out["calibration"] = {"positives_E4plus": f"{int((cal_pos.level_n >= 4).sum())}/{len(cal_pos)}", "negatives_E1minus": f"{int((cal_neg.level_n <= 1).sum())}/{len(cal_neg)}",
                          "passed": bool((cal_pos.level_n >= 4).sum() >= 6 and (cal_neg.level_n <= 1).sum() >= 7)}
    if len(second_g):
        sg = second_g.merge(main_g, on="pair_id", suffixes=("_2", "_1"))
        a1, a2 = sg["level_1"].map(LEVELS), sg["level_2"].map(LEVELS)
        out["agreement"] = {"n_double_graded": int(len(sg)), "exact": round(float((a1 == a2).mean()), 3), "within_one": round(float(((a1 - a2).abs() <= 1).mean()), 3),
                            "weighted_kappa": round(qwk(a1, a2), 3), "same_E3plus_call": round(float(((a1 >= 3) == (a2 >= 3)).mean()), 3)}
    S_hit = key[key["is_hit"] & key["in_S"]]
    G_hit = key[key["is_hit"] & key["in_G"]]
    SW = key[(key["kind"] == "control") & (key["sets"] == "SW")]
    S_ctl = key[(key["kind"] == "control") & (key["sets"] == "S")]
    G_ctl = key[(key["kind"] == "control") & (key["sets"] == "G")]
    comps = [compare("P1 specific hits vs same-compound other-gene controls", S_hit, SW, rng, a.nboot),
             compare("P2 specific hits vs same-gene popularity-matched controls", S_hit, S_ctl, rng, a.nboot),
             compare("P3 generic hits vs same-gene popularity-matched controls", G_hit, G_ctl, rng, a.nboot)]
    ps = sorted((c["E3plus"]["fisher_p_one_sided"], i) for i, c in enumerate(comps))
    m = len(ps)
    holm, running = {}, 0.0
    for r, (p, i) in enumerate(ps):
        running = max(running, min(1.0, (m - r) * p))
        holm[i] = running
    for i, c in enumerate(comps):
        c["E3plus"]["holm_adjusted_p"] = holm[i]
    out["comparisons"] = comps
    p1 = comps[0]["E3plus"]
    out["decision_P1"] = "enrichment confirmed" if (p1["fisher_p_one_sided"] < 0.05 and p1["risk_difference"] >= 0.10) else "not enriched over matched random pairs"
    sens = []
    sens.append(compare("P1 without bulk species", S_hit[~S_hit["bulk"]], SW[~SW["bulk"]], rng, a.nboot))
    if a.hit_table is not None and a.hit_table.exists():
        canon = {}
        if a.equivalence is not None and a.equivalence.exists():
            eq = pd.read_csv(a.equivalence)
            canon = dict(zip(eq["intervention_id"], eq["group_id"]))
        ht = pd.read_csv(a.hit_table)[["gene", "intervention_id", "evidence_class"]]
        cls = {(g, canon.get(i, i)): c for g, i, c in zip(ht["gene"], ht["intervention_id"], ht["evidence_class"])}
        S2 = S_hit.copy()
        S2["evidence_class"] = [("bulk species (H+, H2O, O2, CO2, HCO3-)" if n in BULK else cls.get((g, canon.get(i, i)), "not in hit table"))
                                for g, i, n in zip(S2["gene"], S2["intervention_id"], S2["intervention_name"])]
        out["S_hits_by_evidence_class"] = {c: {"n": int(len(s)), "E2plus": int((s.level_n >= 2).sum()), "E3plus": int((s.level_n >= 3).sum()), "mean_level": round(float(s.level_n.mean()), 2)} for c, s in S2.groupby("evidence_class")}
    out["sensitivity"] = sens
    out["level_counts"] = {k: key[key["kind"] == k]["level"].value_counts().sort_index().to_dict() for k in ("hit", "control", "calibration_positive", "calibration_negative")}
    key.drop(columns=["cluster"]).to_csv(str(a.out) + "_pairs.csv", index=False)
    Path(str(a.out) + "_summary.json").write_text(json.dumps(out, indent=2, default=str), encoding="utf-8")
    lines = ["# Blinded literature check: result", "",
             f"Pairs {out['n_pairs']}, ungraded {out['n_ungraded']}.", ""]
    cal = out["calibration"]
    lines += [f"Calibration: textbook positives graded E4 or higher {cal['positives_E4plus']}, nonsense pairs graded E1 or lower {cal['negatives_E1minus']}; passed: {cal['passed']}.", ""]
    if "agreement" in out:
        g = out["agreement"]
        lines += [f"Second grader on {g['n_double_graded']} pairs: exact agreement {g['exact']}, within one level {g['within_one']}, weighted kappa {g['weighted_kappa']}, same E3-or-higher call {g['same_E3plus_call']}.", ""]
    for c in comps:
        e = c["E3plus"]
        lines += [f"**{c['comparison']}**: E3 or higher in {e['hits']} hits ({e['share_hits']}) against {e['controls']} controls ({e['share_controls']}); "
                  f"risk difference {e['risk_difference']} (95% CI {e['ci95'][0]} to {e['ci95'][1]}), one-sided Fisher p {e['fisher_p_one_sided']:.4f}, Holm-adjusted {e['holm_adjusted_p']:.4f}.", ""]
    lines += [f"Decision for the specific hits (P1): {out['decision_P1']}.", ""]
    Path(str(a.out) + "_summary.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
