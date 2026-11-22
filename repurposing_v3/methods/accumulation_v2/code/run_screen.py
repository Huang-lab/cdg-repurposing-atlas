"""Stage A: accumulation screen over the universe genes (parallel, checkpointed per gene).

Usage: .venv/bin/python -I code/run_screen.py [--genes FILE] [--tag NAME] [--forced-fraction X] [--workers N]
Output: build/acc_parts_<tag>/<gene>.json (one record per gene), progress in logs/screen_<tag>.log
"""
from __future__ import annotations

import argparse
import csv
import json
import multiprocessing as mp
import os
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))

_CTX = {}


def _init(ref_path, forced_fraction, state):
    os.environ["OMP_NUM_THREADS"] = "1"
    import acc_screen as SC
    ref = pickle.load(open(ref_path, "rb"))
    _CTX["ctx"] = SC.Context(ref["closed_orphans"], ref["B_wt"], ref["v_wt"], forced_fraction=forced_fraction, state=state)


def _task(sym):
    try:
        return _CTX["ctx"].screen_gene(sym)
    except Exception as e:      # noqa: BLE001
        return dict(gene=sym, error=repr(e))


def dev_genes():
    out = []
    for path in (ROOT.parent / "shared" / "truth_v2_dev.csv", ROOT.parent / "shared" / "library_v2" / "truth_cdg33_mapped.csv"):
        with open(path, newline="", encoding="utf-8") as f:
            out += [r["gene"] for r in csv.DictReader(f)]
    return sorted(set(out))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genes", default=str(ROOT / "data" / "stage2_genes_symbols.txt"))
    ap.add_argument("--tag", default="primary")
    ap.add_argument("--forced-fraction", type=float, default=0.5)
    ap.add_argument("--ref", default=str(ROOT / "build" / "wt_reference.pkl"))
    ap.add_argument("--state", default="ko", choices=["ko", "res10"])
    ap.add_argument("--workers", type=int, default=int(os.environ.get("CDG_WORKERS", "3")))
    ap.add_argument("--dev-first", action="store_true", default=True)
    a = ap.parse_args()
    genes = [x.strip() for x in open(a.genes) if x.strip()]
    dg = set(dev_genes())
    genes = sorted(genes, key=lambda g: (g not in dg, g))
    part = ROOT / "build" / f"acc_parts_{a.tag}"
    part.mkdir(parents=True, exist_ok=True)
    todo = [g for g in genes if not (part / f"{g}.json").exists()]
    print(time.strftime("%H:%M:%S"), f"{len(genes)} genes, {len(todo)} to run, workers={a.workers}, tag={a.tag}", flush=True)
    t0 = time.time()
    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=a.workers, mp_context=ctx, initializer=_init, initargs=(a.ref, a.forced_fraction, a.state)) as ex:
        for i, rec in enumerate(ex.map(_task, todo, chunksize=1)):
            if "error" in rec:
                print("ERROR", rec, flush=True)
                continue
            (part / f"{rec['gene']}.json").write_text(json.dumps(rec))
            nacc = len(rec["accumulating"])
            print(time.strftime("%H:%M:%S"), f"[{i+1}/{len(todo)}] {rec['gene']} cand={rec['n_candidates']} acc={nacc} "
                  f"({rec['seconds']:.0f}s, elapsed {time.time()-t0:.0f}s)", flush=True)
    print("done", time.strftime("%H:%M:%S"), flush=True)


if __name__ == "__main__":
    main()
