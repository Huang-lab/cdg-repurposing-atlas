"""Sensitivity analyses on the dev benchmark (forced-input level, tolerability threshold, lever depth, isozyme rule).

Every variant is scored with the shared scorer on (a) the dev rows of the declared mechanism class and (b) every covered dev positive.
Usage: .venv/bin/python -I code/sensitivity.py            (writes results/sensitivity.csv and results/sensitivity.md)
"""
from __future__ import annotations

import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import acc_screen as SC  # noqa: E402
import acc_system as AS  # noqa: E402
import assemble as A  # noqa: E402

SHARED = ROOT.parent / "shared"
OUT = ROOT / "results" / "sens"
NB = 2000


def score(scores_path, label, truth, extra_pop=True):
    out = OUT / f"bench_{label}"
    cmd = [str(ROOT / ".venv_score" / "bin" / "python"), "-I", str(ROOT / "harness" / "score.py"), "--scores", str(scores_path), "--scope",
           str(ROOT / "results" / "scope.json"), "--truth", *[str(t) for t in truth], "--library-dir", str(SHARED / "library_v2"),
           "--pop-truth", str(SHARED / "truth_v2_dev.csv"), str(SHARED / "library_v2" / "truth_cdg33_mapped.csv"), "--out", str(out),
           "--label", label, "--nboot", str(NB), "--nperm", str(NB)]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
    return json.loads(Path(f"{out}_summary.json").read_text())


def row(name, summ_cls, summ_all):
    def g(s, path, default=""):
        cur = s
        for k in path:
            if not isinstance(cur, dict) or k not in cur:
                return default
            cur = cur[k]
        return cur
    r = {"variant": name}
    for pre, s in (("cls", summ_cls), ("all", summ_all)):
        r[f"{pre}_covered_positives"] = g(s, ["coverage", "positives_covered"])
        r[f"{pre}_mpr"] = round(g(s, ["skill", "mpr"], float("nan")), 4)
        r[f"{pre}_mpr_ci_hi"] = round(g(s, ["skill", "mpr_ci"], [0, float("nan")])[1], 4)
        r[f"{pre}_gain"] = round(g(s, ["skill", "gain_vs_gene_shuffle_null"], float("nan")), 4)
        r[f"{pre}_gain_jackknife_min"] = round(g(s, ["skill", "gain_jackknife_min"], float("nan")), 4)
        r[f"{pre}_gain_drop_top2"] = round(g(s, ["skill", "gain_drop_top2_clusters"], float("nan")), 4)
        r[f"{pre}_top10"] = round(g(s, ["skill", "topk", "10", "recall"], float("nan")), 4)
        r[f"{pre}_verdict"] = g(s, ["gate", "verdict"])
    return r


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    s = AS.get_system()
    fam = {frozenset(s["sym2ens"][x] for x in syms if x in s["sym2ens"]) for syms in SC.FAMILY_LEVER.values()}
    tol = A.load_tolerance()
    gi = A.gene_info()
    dev1, dev2 = SHARED / "truth_v2_dev.csv", SHARED / "library_v2" / "truth_cdg33_mapped.csv"
    cls_truth = ROOT / "results" / "dev_truth_declared_class.csv"
    variants = [("primary", "primary", dict()),
                ("tolerance_0.80", "primary", dict(tol_threshold=0.80)),
                ("tolerance_0.95", "primary", dict(tol_threshold=0.95)),
                ("depth_2", "primary", dict(max_steps=2)),
                ("depth_4", "primary", dict(max_steps=4)),
                ("relaxed_isozymes", "primary", dict(rule="relaxed"))]
    for name in ("f0.25", "f1.0"):
        if (ROOT / "build" / f"acc_parts_{name}").exists() and (ROOT / "build" / f"acc_parts_{name}_res10").exists():
            variants.append((f"forced_x{'0.5' if name == 'f0.25' else '2'}", name, dict()))
    rows = []
    for name, tag, kw in variants:
        recs = A.load_final_with_fallback(tag) if tag != "primary" else A.load_final(tag)
        rule = kw.pop("rule", "strict")
        pairs = A.build_pairs(recs, tol, rule, family_sets=fam, **kw)
        p = OUT / f"scores_{name}.csv.gz"
        n = A.write_scores(pairs, p, gi)
        s_cls = score(p, f"{name}_cls", [cls_truth])
        s_all = score(p, f"{name}_all", [dev1, dev2])
        r = row(name, s_cls, s_all)
        r["scored_pairs"] = n
        r["genes_with_pairs"] = len({k[0] for k in pairs})
        rows.append(r)
        print(name, r["scored_pairs"], r["cls_mpr"], r["cls_gain"], r["cls_verdict"], flush=True)
    with open(ROOT / "results" / "sensitivity.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    lines = ["# Sensitivity analyses (dev benchmark)", "",
             "Each row is a complete variant scored with the shared scorer (2,000 bootstrap resamples and permutations).",
             "cls = dev rows of the declared mechanism class, all = every covered dev positive.", ""]
    keys = list(rows[0])
    lines.append("| " + " | ".join(keys) + " |")
    lines.append("| " + " | ".join("---" for _ in keys) + " |")
    for r in rows:
        lines.append("| " + " | ".join(str(r[k]) for k in keys) + " |")
    (ROOT / "results" / "sensitivity.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
