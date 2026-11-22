"""Stage B: tolerability of every lever of stage A in the wild-type model (one check per isozyme group and level).

A lever (set of genes U) disables the reactions R_U.  The wild type (unused orphan reactions closed, forced inputs optional) must keep
at least TOL of its maximum growth when R_U is blocked (100 %) or capped at 50 % of its parsimonious wild-type flux.
Output: build/tolerance.json  {"GENE1|GENE2": {"ret100": x, "ret50": y, "n_rxn": k}}  (retained growth fractions)
"""
from __future__ import annotations

import argparse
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


def _init(ref_path, forced_fraction, state="ko"):
    os.environ["OMP_NUM_THREADS"] = "1"
    import acc_screen as SC
    ref = pickle.load(open(ref_path, "rb"))
    _CTX["ctx"] = SC.Context(ref["closed_orphans"], ref["B_wt"], ref["v_wt"], forced_fraction=forced_fraction)


def _task(key):
    ctx = _CTX["ctx"]
    U = frozenset(key.split("|"))
    cols = ctx.rU(U)
    lp = ctx.lp
    lp.fresh_start()
    out = dict(n_rxn=len(cols))
    for lab, h in (("ret100", 1.0), ("ret50", 0.5)):
        lp.reset_all()
        lp.close(ctx.closed_orphans)
        for j in cols:
            lp.inhibit(j, h, ctx.v_wt[j])
        B = lp.maximize(ctx.bio)
        out[lab] = None if B is None else B / ctx.B_wt
        if h == 1.0 and out[lab] is not None and out[lab] >= 0.999:
            out["ret50"] = out[lab]                         # a full block that costs nothing needs no partial check
            break
    lp.reset_all()
    return key, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="primary")
    ap.add_argument("--ref", default=str(ROOT / "build" / "wt_reference.pkl"))
    ap.add_argument("--forced-fraction", type=float, default=0.5)
    ap.add_argument("--out", default=str(ROOT / "build" / "tolerance.json"))
    ap.add_argument("--workers", type=int, default=int(os.environ.get("CDG_WORKERS", "3")))
    a = ap.parse_args()
    import assemble as A
    keys = set()
    for r in (A.load_final_with_fallback(a.tag) if a.tag != "primary" else A.load_final(a.tag)).values():
        for acc in r.get("accumulating", []):
            for lev in acc["levers"]:
                if (lev.get("benefit100") or 0) > 1e-3:
                    keys.add("|".join(sorted(lev["genes"])))
    out = Path(a.out)
    done = json.loads(out.read_text()) if out.exists() else {}
    todo = sorted(k for k in keys if k not in done)
    print(time.strftime("%H:%M:%S"), f"{len(keys)} levers, {len(todo)} to check", flush=True)
    ctx = mp.get_context("spawn")
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=a.workers, mp_context=ctx, initializer=_init, initargs=(a.ref, a.forced_fraction)) as ex:
        for i, (k, r) in enumerate(ex.map(_task, todo, chunksize=1)):
            done[k] = r
            if (i + 1) % 20 == 0:
                out.write_text(json.dumps(done))
                print(time.strftime("%H:%M:%S"), f"[{i+1}/{len(todo)}] {time.time()-t0:.0f}s", flush=True)
    out.write_text(json.dumps(done))
    print("done", len(done), flush=True)


if __name__ == "__main__":
    main()
