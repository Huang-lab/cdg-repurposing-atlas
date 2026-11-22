"""Rule D1 (direction): rerun the first-program pipeline with and without the v2 direction rule.

Rule D1: every gene is treated as loss of function, so a row whose desired direction is unresolved is
`restore` (supply or enhance), except a row whose gene-phenotype identity is blocked (qualifier
`blocked_identity_conflict`).
The first-program code (code_v1/, a verbatim copy) runs twice on the first-program UniProt, ChEBI and CTD
caches: once unchanged (base) and once with D1 patched into rules.row_direction_class (newdir).
Output: results/stage1/direction_rule_changes.csv and results/stage1/direction_rule_summary.json.
"""

from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from common import BUILD, DATA, RESULTS, ROOT, SHARED, write_csv  # noqa: E402

V1_RESULTS = ROOT.parent / "cofactors" / "results"
V1_PROTOCOL = ROOT.parent / "cofactors" / "PROTOCOL.md"

OLD = """    quals = [name for pat, name in V.DIRECTION_QUALIFIERS if re.search(pat, text, flags=re.I)]
    return cls, quals"""
NEW = """    quals = [name for pat, name in V.DIRECTION_QUALIFIERS if re.search(pat, text, flags=re.I)]
    # v2 rule D1: every gene is loss of function, so an unresolved row is restore (supply or enhance),
    # except a row whose gene-phenotype identity is blocked.
    if cls == "unresolved" and "blocked_identity_conflict" not in quals:
        cls = "restore"
    return cls, quals"""


def prepare(variant: str) -> Path:
    base = BUILD / "v1rerun"
    base.mkdir(parents=True, exist_ok=True)
    link = base / "shared"
    if not link.exists():
        link.symlink_to(SHARED)
    d = base / variant
    if d.exists():
        shutil.rmtree(d)
    for sub in ("code", "data", "results", "logs"):
        (d / sub).mkdir(parents=True)
    for f in (ROOT / "code_v1").glob("*.py"):
        shutil.copy(f, d / "code" / f.name)
    (d / "data" / "chebi").symlink_to(DATA / "chebi")
    (d / "data" / "ctd").symlink_to(DATA / "ctd")
    (d / "data" / "uniprot").symlink_to(DATA / "uniprot_v1")
    for f in V1_RESULTS.glob("protocol_frozen.*"):
        shutil.copy(f, d / "results" / f.name)
    shutil.copy(V1_PROTOCOL, d / "PROTOCOL.md")
    if variant == "newdir":
        p = d / "code" / "rules.py"
        s = p.read_text(encoding="utf-8")
        assert OLD in s
        p.write_text(s.replace(OLD, NEW), encoding="utf-8")
    return d


def run(d: Path) -> None:
    env = dict(os.environ, COFACTOR_ROOT=str(d))
    with open(d / "logs" / "out.txt", "w") as fh:
        subprocess.run([sys.executable, "-I", "code/run_pipeline.py"], cwd=d, env=env, check=True, stdout=fh)


def load(p: Path) -> dict:
    with open(p, newline="", encoding="utf-8") as fh:
        return {(r["gene"], r["mechanism_label"], r["intervention_id"], r["intervention"]): r for r in csv.DictReader(fh)}


def main() -> None:
    dirs = {v: prepare(v) for v in ("base", "newdir")}
    for d in dirs.values():
        run(d)
    a, b = load(dirs["base"] / "results" / "hits.csv"), load(dirs["newdir"] / "results" / "hits.csv")
    identical = (dirs["base"] / "results" / "hits.csv").read_bytes() == (V1_RESULTS / "hits.csv").read_bytes()
    assert a.keys() == b.keys()
    rows = []
    for k in sorted(a):
        x, y = a[k]["direction_compatible"], b[k]["direction_compatible"]
        if x != y:
            rows.append(
                {
                    "gene": k[0],
                    "mechanism_label": k[1],
                    "intervention": k[3],
                    "intervention_id": k[2],
                    "v1_direction": x,
                    "v2_direction": y,
                    "tier": a[k]["evidence_note"].split(":")[0],
                    "rank_v1": a[k]["rank_within_gene"],
                    "rank_v2": b[k]["rank_within_gene"],
                }
            )
    out = RESULTS / "stage1"
    write_csv(out / "direction_rule_changes.csv", rows, list(rows[0].keys()))
    summary = {
        "base_hits_identical_to_first_program": identical,
        "n_hits": len(a),
        "n_changed": len(rows),
        "changes": {f"{x}->{y}": n for (x, y), n in Counter((r["v1_direction"], r["v2_direction"]) for r in rows).items()},
        "by_gene": dict(Counter(f"{r['gene']}:{r['v2_direction']}" for r in rows)),
        "direction_counts_v1": dict(Counter(r["direction_compatible"] for r in a.values())),
        "direction_counts_v2": dict(Counter(r["direction_compatible"] for r in b.values())),
    }
    (out / "direction_rule_summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True), encoding="utf-8")
    print(json.dumps(summary, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
