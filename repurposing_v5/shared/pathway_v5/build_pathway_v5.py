#!/usr/bin/env python3
"""Write the pinned table of Reactome parent and child pathways of Homo sapiens, and its record.

usage (repository root):
    repurposing_v5/.venv/bin/python -I repurposing_v5/shared/pathway_v5/build_pathway_v5.py --download
        downloads `ReactomePathwaysRelation.txt` and the version number of the database into the work folder (outside the repository), and builds the table;
    repurposing_v5/.venv/bin/python -I repurposing_v5/shared/pathway_v5/build_pathway_v5.py --from <ReactomePathwaysRelation.txt> --release <n>
        builds it from a file that is already there.

Only the pathway identifiers and the tree are sent and stored; no gene, drug or label is involved.
The request carries a generic client name.
The table is read by `pathway_v5.py`; the record `PATHWAY_V5_FROZEN.json` holds the release, the hash of the downloaded file and the sizes of the two sets.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import pathway_v5 as pw  # noqa: E402
from io_v5 import sha256_file, write_csv, write_json  # noqa: E402
from paths_v5 import work_dir  # noqa: E402

RELATION_URL = "https://reactome.org/download/current/ReactomePathwaysRelation.txt"
VERSION_URL = "https://reactome.org/ContentService/data/database/version"
CLIENT = "generic-client"


def download() -> tuple[Path, str]:
    import requests

    folder = work_dir() / "downloads" / "reactome"
    folder.mkdir(parents=True, exist_ok=True)
    release = requests.get(VERSION_URL, headers={"User-Agent": CLIENT}, timeout=60).text.strip()
    body = requests.get(RELATION_URL, headers={"User-Agent": CLIENT}, timeout=120)
    body.raise_for_status()
    path = folder / f"ReactomePathwaysRelation_release{release}.txt"
    path.write_bytes(body.content)
    return path, release


def build(source: Path, release: str, downloaded_utc: str) -> dict:
    rows = []
    for line in source.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) >= 2 and parts[0].startswith("R-HSA-") and parts[1].startswith("R-HSA-"):
            rows.append((parts[0].strip(), parts[1].strip()))
    frame = pd.DataFrame(sorted(set(rows)), columns=["parent", "child"])
    write_csv(pw.RELATION, frame)
    children = pw.load_children()
    v4_set = pw.version_4_metabolic_or_transport_pathways()
    metabolism = pw.metabolism_tree_pathways()
    record = {
        "source": RELATION_URL,
        "reactome_release": release,
        "downloaded_utc": downloaded_utc,
        "source_file_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "human_parent_child_rows": int(len(frame)),
        "table_file": pw.RELATION.name,
        "table_sha256": sha256_file(pw.RELATION),
        "version_4_roots": sorted(pw.V4_ROOTS),
        "version_4_excluded_subtrees": sorted(pw.V4_EXCLUDED_SUBTREES),
        "metabolism_root": pw.METABOLISM_ROOT,
        "pathways_in_version_4_set": len(v4_set),
        "pathways_in_metabolism_tree": len(metabolism),
        "human_parents": len(children),
    }
    write_json(HERE / "PATHWAY_V5_FROZEN.json", record)
    return record


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--from", dest="source")
    parser.add_argument("--release")
    parser.add_argument("--downloaded-utc", default="")
    args = parser.parse_args()
    if args.download:
        import datetime as dt

        source, release = download()
        stamp = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    elif args.source and args.release:
        source, release, stamp = Path(args.source), args.release, args.downloaded_utc
    else:
        raise SystemExit(__doc__)
    print(json.dumps(build(source, release, stamp), indent=2))


if __name__ == "__main__":
    main()
