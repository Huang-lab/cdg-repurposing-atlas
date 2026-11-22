"""Quality checks on the finished retrieval.

1. One query builder for all pairs: every output file carries the same builder identity (hashes of
   qbuild.py, parse.py, retrieve.py and the synonym tables), it equals the identity of the code on
   disk, and the stored query texts are reproduced exactly from the stored term lists by qbuild.
2. Reproducibility: N random pairs (seeded) are re-run (a) from the cache and (b) from the network
   into a separate cache folder; the records are compared with the stored ones.
3. Pairs with zero records (they will be graded E0 without a grader) and pairs with a source that
   did not answer.

Writes quality/quality_report.md, quality/quality_report.json, quality/zero_record_pairs.csv.
"""
from __future__ import annotations

import argparse
import csv
import json
import random
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import httpcache  # noqa: E402
import qbuild  # noqa: E402
import retrieve  # noqa: E402
from common import OUT_DIR, QUALITY_DIR, ROOT, load_pairs  # noqa: E402
from synonyms import load_gene_synonyms, load_intervention_synonyms  # noqa: E402

SEED = 20261120
N_PAIRS = 10


def load_outputs() -> dict[str, dict]:
    out = {}
    for p in load_pairs():
        path = OUT_DIR / f"{p['pair_id']}.json"
        if path.exists():
            out[p["pair_id"]] = json.loads(path.read_text(encoding="utf-8"))
    return out


def check_builder(outputs: dict[str, dict], pairs: list[dict]) -> dict:
    gene_syn, iv_syn = load_gene_synonyms(), load_intervention_synonyms()
    current = retrieve.builder_meta()
    metas = {json.dumps(d["builder"], sort_keys=True) for d in outputs.values()}
    differing_from_disk = [pid for pid, d in outputs.items() if d["builder"] != current]
    mismatches = []
    for p in pairs:
        d = outputs.get(p["pair_id"])
        if d is None:
            continue
        qs = qbuild.build_pair_queries(p["gene"], p["intervention_id"], gene_syn, iv_syn)
        ok = (d["europepmc"]["q1"]["query"] == qs["epmc_q1"]
              and d["terms"]["gene_terms"] == qs["gene_terms"]
              and d["terms"]["intervention_terms"] == qs["intervention_terms"]
              and d["terms"]["condition_terms"] == qs["condition_terms"])
        q2 = d["europepmc"]["q2"]
        if "query" in q2:
            ok = ok and q2["query"] == qs["epmc_q2"]
        t1 = d["clinicaltrials"]["t1"]
        if not t1.get("terms_dropped"):
            ok = ok and t1["params"] == qs["ct_t1"]
        if not ok:
            mismatches.append(p["pair_id"])
    return {"n_output_files": len(outputs), "n_distinct_builder_identities": len(metas),
            "builder_identity": current, "files_differing_from_code_on_disk": differing_from_disk,
            "files_whose_queries_do_not_reproduce": mismatches}


def comparable(d: dict) -> dict:
    """The part of an output file that must not depend on when it was fetched."""
    e, c = d["europepmc"], d["clinicaltrials"]
    return {
        "epmc_status": e["status"],
        "epmc_q1_query": e["q1"].get("query"),
        "epmc_q2_query": e["q2"].get("query"),
        "epmc_records": e["records"],
        "ct_status": c["status"],
        "ct_params": c["t1"].get("params"),
        "ct_studies": c["studies"],
    }


def counts(d: dict) -> dict:
    return {"epmc_q1_total": d["europepmc"]["q1"].get("total_count"),
            "epmc_q2_total": d["europepmc"]["q2"].get("total_count"),
            "ct_total": d["clinicaltrials"]["t1"].get("total_count")}


def compare(a: dict, b: dict) -> dict:
    ca, cb = comparable(a), comparable(b)
    answered = all(x["europepmc"]["status"] == "ok" and x["clinicaltrials"]["status"] == "ok" for x in (a, b))
    ids = lambda d: [(r["source"], r["id"]) for r in d["epmc_records"]]  # noqa: E731
    nct = lambda d: [s["nct_id"] for s in d["ct_studies"]]  # noqa: E731
    return {
        "both_runs_answered": answered,
        "epmc_same_records_in_same_order": ids(ca) == ids(cb),
        "epmc_identical_content": ca["epmc_records"] == cb["epmc_records"],
        "ct_same_studies_in_same_order": nct(ca) == nct(cb),
        "ct_identical_content": ca["ct_studies"] == cb["ct_studies"],
        "same_query_texts": (ca["epmc_q1_query"], ca["epmc_q2_query"], ca["ct_params"])
                            == (cb["epmc_q1_query"], cb["epmc_q2_query"], cb["ct_params"]),
        "same_status": (ca["epmc_status"], ca["ct_status"]) == (cb["epmc_status"], cb["ct_status"]),
        "same_total_counts": counts(a) == counts(b),
        "total_counts_stored": counts(a),
        "total_counts_rerun": counts(b),
    }


def rerun(pairs: list[dict], cache_dir: Path | None, log_path: Path) -> dict[str, dict]:
    httpcache.configure(cache_dir=cache_dir or (ROOT / "cache"), log_path=log_path)
    gene_syn, iv_syn = load_gene_synonyms(), load_intervention_synonyms()
    meta = retrieve.builder_meta()
    with ThreadPoolExecutor(max_workers=retrieve.MAX_WORKERS) as ex:
        res = list(ex.map(lambda p: retrieve.process_pair(p, gene_syn, iv_syn, meta), pairs))
    return {r["pair_id"]: r for r in res}


def md_lines(report: dict) -> list[str]:
    L: list[str] = ["# Quality report", ""]
    b = report["builder_check"]
    L += ["## One query builder for all pairs", "",
          f"Output files found: {b['n_output_files']} of {report['n_pairs']} pairs.",
          f"Distinct builder identities across the output files: {b['n_distinct_builder_identities']}.",
          f"Files whose builder identity differs from the code on disk: {len(b['files_differing_from_code_on_disk'])}.",
          f"Files whose stored query texts and parameters are not reproduced from the stored term lists: "
          f"{len(b['files_whose_queries_do_not_reproduce'])}.", ""]
    for k, v in b["builder_identity"].items():
        L.append(f"- {k}: {v}")
    L.append("")
    if report.get("reproducibility"):
        r = report["reproducibility"]
        L += ["## Re-run of random pairs", "",
              f"Seed {r['seed']}, {len(r['pair_ids'])} pairs: {', '.join(r['pair_ids'])}.", ""]
        for name in ("from_cache", "from_network"):
            sec = r.get(name)
            if not sec:
                continue
            ok = [pid for pid, c in sec.items() if c["both_runs_answered"] and c["epmc_identical_content"]
                  and c["ct_identical_content"] and c["same_query_texts"] and c["same_status"]]
            L.append(f"Re-run {name.replace('_', ' ')}: {len(ok)} of {len(sec)} pairs have identical records "
                     f"(Europe PMC and ClinicalTrials.gov), query texts and statuses.")
            for pid, c in sec.items():
                if pid in ok and c["same_total_counts"]:
                    continue
                L.append(f"- {pid}: " + "; ".join(f"{k}={v}" for k, v in c.items()
                                                  if not isinstance(v, dict) and v is not True))
                if not c["same_total_counts"]:
                    L.append(f"  total counts stored {c['total_counts_stored']}, re-run {c['total_counts_rerun']}")
            L.append("")
    z = report["zero_records"]
    L += ["## Pairs with zero records", "",
          f"Pairs with zero Europe PMC records and zero studies, both sources answering: {len(z['zero_both'])}.",
          f"Pairs with zero Europe PMC records (any trial status): {len(z['zero_epmc'])}.",
          f"Pairs with zero studies: {len(z['zero_trials'])}.",
          f"Pairs where a source did not answer or returned an error: {len(z['source_problem'])}.", ""]
    if z["zero_both"]:
        L.append("Zero in both sources: " + ", ".join(z["zero_both"]) + ".")
        L.append("")
    if z["source_problem"]:
        L.append("Source problem: " + ", ".join(f"{pid} ({s})" for pid, s in z["source_problem"].items()) + ".")
        L.append("")
    return L


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=SEED)
    ap.add_argument("--n", type=int, default=N_PAIRS)
    ap.add_argument("--skip-network", action="store_true")
    args = ap.parse_args(argv)

    QUALITY_DIR.mkdir(parents=True, exist_ok=True)
    pairs = load_pairs()
    outputs = load_outputs()
    report: dict = {"n_pairs": len(pairs)}
    report["builder_check"] = check_builder(outputs, pairs)

    # zero records
    zero_both, zero_epmc, zero_trials, problem = [], [], [], {}
    for p in pairs:
        d = outputs.get(p["pair_id"])
        if d is None:
            problem[p["pair_id"]] = "no output file"
            continue
        e, c = d["europepmc"], d["clinicaltrials"]
        if e["status"] != "ok" or c["status"] != "ok":
            problem[p["pair_id"]] = f"epmc {e['status']}, trials {c['status']}"
        if e["n_records"] == 0 and e["status"] == "ok":
            zero_epmc.append(p["pair_id"])
        if c["n_studies"] == 0 and c["status"] == "ok":
            zero_trials.append(p["pair_id"])
        if e["n_records"] == 0 and c["n_studies"] == 0 and e["status"] == "ok" and c["status"] == "ok":
            zero_both.append(p["pair_id"])
    report["zero_records"] = {"zero_both": zero_both, "zero_epmc": zero_epmc, "zero_trials": zero_trials,
                              "source_problem": problem}
    with (QUALITY_DIR / "zero_record_pairs.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["pair_id", "gene", "intervention_name", "zero_epmc_records", "zero_trials"])
        by_id = {p["pair_id"]: p for p in pairs}
        for pid in zero_both:
            w.writerow([pid, by_id[pid]["gene"], by_id[pid]["intervention_name"], "yes", "yes"])

    # reproducibility
    ids = sorted(outputs)
    chosen_ids = random.Random(args.seed).sample(ids, min(args.n, len(ids))) if ids else []
    chosen = [p for p in pairs if p["pair_id"] in set(chosen_ids)]
    rep: dict = {"seed": args.seed, "pair_ids": [p["pair_id"] for p in chosen]}
    cache_runs = rerun(chosen, None, QUALITY_DIR / "rerun_from_cache_log.csv")
    rep["from_cache"] = {pid: compare(outputs[pid], r) for pid, r in cache_runs.items()}
    if not args.skip_network:
        net_cache = QUALITY_DIR / "network_recheck_cache"
        shutil.rmtree(net_cache, ignore_errors=True)  # a network re-run must not be served from an older re-run
        net_runs = rerun(chosen, net_cache, QUALITY_DIR / "rerun_from_network_log.csv")
        again = [p for p in chosen if net_runs[p["pair_id"]]["europepmc"]["status"] != "ok"
                 or net_runs[p["pair_id"]]["clinicaltrials"]["status"] != "ok"]
        if again:  # the service was slow: one more attempt for those pairs (answered requests are cached)
            net_runs.update(rerun(again, net_cache, QUALITY_DIR / "rerun_from_network_log.csv"))
        rep["from_network"] = {pid: compare(outputs[pid], r) for pid, r in net_runs.items()}
    httpcache.configure(cache_dir=ROOT / "cache", log_path=ROOT / "logs" / "query_log.csv")
    report["reproducibility"] = rep

    (QUALITY_DIR / "quality_report.json").write_text(json.dumps(report, indent=1, ensure_ascii=False) + "\n",
                                                     encoding="utf-8")
    (QUALITY_DIR / "quality_report.md").write_text("\n".join(md_lines(report)) + "\n", encoding="utf-8")
    print("\n".join(md_lines(report)))
    bad = (report["builder_check"]["n_distinct_builder_identities"] != 1
           or report["builder_check"]["files_differing_from_code_on_disk"]
           or report["builder_check"]["files_whose_queries_do_not_reproduce"])
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
