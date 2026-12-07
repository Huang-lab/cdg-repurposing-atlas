#!/usr/bin/env python3
"""Publish the pages of one folder as the public site.

`standalone_reports/` is the folder Vercel serves, so everything in it is public once it is deployed.
Nothing is written into it by hand and nothing is built in it: one folder of finished pages is copied in, and this is the only script that does it.
`site/latest.json` names that folder, so moving the site to a new version is one line there and one run of this script.

Usage, from the repository root:
    python3 -I site/publish.py            copy every file of the named folder into standalone_reports/, and remove any file that the folder no longer holds
    python3 -I site/publish.py --check    write nothing; exit 1 when standalone_reports/ is not exactly that folder

The script needs only the standard library.
"""
from __future__ import annotations

import argparse
import filecmp
import json
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
LATEST = Path(__file__).resolve().parent / "latest.json"
SERVED = REPO / "standalone_reports"


def source_dir() -> Path:
    """The folder of finished pages that the public site publishes, as `site/latest.json` names it."""
    name = json.loads(LATEST.read_text(encoding="utf-8"))["source"]
    path = REPO / name
    if not path.is_dir():
        raise SystemExit(f"site/latest.json names {name}, which is not a folder of this repository")
    return path


def relative_files(root: Path) -> list[Path]:
    """Every file of a folder, including the files of its subfolders, in a fixed order."""
    return sorted(p.relative_to(root) for p in root.rglob("*") if p.is_file())


def differences(source: Path) -> list[str]:
    """What stands between the served folder and the source folder, in the words of someone reading the report."""
    out: list[str] = []
    want, have = relative_files(source), relative_files(SERVED)
    for name in sorted(set(want) - set(have)):
        out.append(f"missing from standalone_reports/: {name}")
    for name in sorted(set(have) - set(want)):
        out.append(f"served but not in {source.relative_to(REPO)}/: {name}")
    for name in sorted(set(want) & set(have)):
        if not filecmp.cmp(source / name, SERVED / name, shallow=False):
            out.append(f"differs from {source.relative_to(REPO)}/: {name}")
    return out


def publish(source: Path) -> None:
    for name in relative_files(SERVED):
        if not (source / name).is_file():
            (SERVED / name).unlink()
            print(f"removed standalone_reports/{name}")
    for name in relative_files(source):
        target = SERVED / name
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.is_file() or not filecmp.cmp(source / name, target, shallow=False):
            shutil.copyfile(source / name, target)
            print(f"published standalone_reports/{name}")
    for folder in sorted((p for p in SERVED.rglob("*") if p.is_dir()), reverse=True):
        if not any(folder.iterdir()):
            folder.rmdir()


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="write nothing; report what differs and exit 1")
    args = ap.parse_args(argv)
    source = source_dir()
    if args.check:
        found = differences(source)
        for line in found:
            print(line)
        print(f"standalone_reports/ is {source.relative_to(REPO)}/" if not found else "run: python3 -I site/publish.py")
        return 1 if found else 0
    publish(source)
    print(f"standalone_reports/ now holds the {len(relative_files(source))} files of {source.relative_to(REPO)}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
