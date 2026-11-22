"""Wild-type reference of the accumulation protocol: maximum growth, the orphan reactions that the wild type cannot do without
(all other orphan enzymatic reactions are closed in every state), and a parsimonious flux distribution used as the reference of a
partial inhibition in the tolerability check.  Output: build/wt_reference.pkl"""
import pickle
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import acc_ref as R  # noqa: E402
import acc_system as AS  # noqa: E402


def main(forced_fraction=R.FORCED_FRACTION, out=None):
    t0 = time.time()
    s = AS.get_system()
    lp, s2 = R.build_lp(s, forced_fraction)
    B = lp.maximize(s["biomass_col"])
    orph = R.orphan_enzymatic(s)
    used, slack = R.min_orphan_usage(lp, s, orph, 0.99 * B)
    closed = [j for j in orph if j not in set(used)]
    # parsimonious reference over all model reactions with the unused orphans closed
    allcols = list(range(s["n"]))
    used2, slack2, v = R.min_orphan_usage(lp, s, allcols, 0.99 * B, closed=closed, return_flux=True)
    ref = dict(B_wt=B, orphans=orph, used_orphans=used, closed_orphans=closed, v_wt=v, slack_star=slack, slack_pfba=slack2,
               forced_fraction=forced_fraction, rxn_ids_closed=[s["rxn_ids"][j] for j in closed])
    out = out or ROOT / "build" / "wt_reference.pkl"
    pickle.dump(ref, open(out, "wb"))
    print(f"B_wt={B:.6f}; orphan enzymatic reactions {len(orph)}, kept {len(used)}, closed {len(closed)}; slack {slack:.3g} / {slack2:.3g}; "
          f"{time.time()-t0:.0f}s")
    return ref


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--forced-fraction", type=float, default=R.FORCED_FRACTION)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    main(a.forced_fraction, Path(a.out) if a.out else None)
