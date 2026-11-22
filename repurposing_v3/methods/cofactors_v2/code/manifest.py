"""Write data/MANIFEST.tsv: path, bytes, sha256, source URL and retrieval time of every input file.

Sources come from logs/downloads.jsonl (this program) or, for files copied from the first program,
from ../cofactors/logs/downloads.jsonl.
"""

from __future__ import annotations

import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from common import DATA, LOGS, ROOT, sha256_file  # noqa: E402

V1_LOG = ROOT.parent / "cofactors" / "logs" / "downloads.jsonl"
COPIED = {"chebi": "chebi", "ctd": "ctd", "ctd_terms": "ctd_terms", "uniprot_v1": "uniprot"}


def _log(path):
    out = {}
    if path.exists():
        for line in path.read_text(encoding="utf-8").splitlines():
            r = json.loads(line)
            if r.get("dest"):
                out[r["dest"]] = r
    return out


def main() -> None:
    mine, v1 = _log(LOGS / "downloads.jsonl"), _log(V1_LOG)
    uni_meta = [json.loads(x) for x in (DATA / "uniprot" / "fetch_meta.jsonl").read_text().splitlines()] if (DATA / "uniprot" / "fetch_meta.jsonl").exists() else []
    rows = []
    for p in sorted(DATA.rglob("*")):
        if not p.is_file() or p.name == "MANIFEST.tsv":
            continue
        rel = str(p.relative_to(ROOT))
        top = p.relative_to(DATA).parts[0]
        rec = mine.get(rel)
        src, when, note = "", "", ""
        if rec:
            src, when = rec["url"], rec.get("fetched_utc", "")
        elif top in COPIED:
            v1rel = "data/" + COPIED[top] + "/" + "/".join(p.relative_to(DATA).parts[1:])
            r1 = v1.get(v1rel)
            src = r1["url"] if r1 else "first program (../cofactors/" + v1rel + ")"
            when = r1.get("fetched_utc", "") if r1 else "2026-11-19"
            note = "copied from the first program"
        elif top == "uniprot":
            src = "https://rest.uniprot.org/uniprotkb/accessions (batched; see data/uniprot/fetch_meta.jsonl)"
            when = (uni_meta[0]["fetched_utc"] + " to " + uni_meta[-1]["fetched_utc"]) if uni_meta else ""
            note = "release " + ",".join(sorted({m.get("uniprot_release") or "" for m in uni_meta}))
        elif top == "alphafold":
            src = "https://alphafold.ebi.ac.uk (api/prediction and files)"
            note = "AlphaFold DB model or API response"
        rows.append((rel, str(p.stat().st_size), sha256_file(p), src, when, note))
    with open(DATA / "MANIFEST.tsv", "w", encoding="utf-8") as fh:
        fh.write("path\tbytes\tsha256\tsource\tretrieved_utc\tnote\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    print(f"{len(rows)} files in data/MANIFEST.tsv")


if __name__ == "__main__":
    main()
