#!/usr/bin/env python3
"""The first stage: check that every input is the file the manifest records.

Version 8 reads nothing outside its own folder, so `inputs/` is the whole of what it knows.
If one of those files were replaced, every number after it would change quietly, so the run starts by refusing to go on when a file is not the one that was copied in.
`inputs/INPUTS_MANIFEST.json` also says, for each file, what it is for and where it came from, which is what `INPUTS.md` is generated from.
"""
from __future__ import annotations

import json

from . import io, paths


class InputChanged(RuntimeError):
    """Raised when a file in `inputs/` is not the file the manifest records."""


def manifest() -> dict:
    if not paths.INPUTS_MANIFEST.is_file():
        raise InputChanged("inputs/INPUTS_MANIFEST.json is missing; run python3 -I scripts/vendor_v8_inputs.py")
    try:
        found = json.loads(paths.INPUTS_MANIFEST.read_text(encoding="utf-8"))
    except ValueError as error:
        raise InputChanged(f"inputs/INPUTS_MANIFEST.json cannot be read ({error}); run python3 -I scripts/vendor_v8_inputs.py") from error
    if not isinstance(found, dict) or not isinstance(found.get("files"), list):
        raise InputChanged("inputs/INPUTS_MANIFEST.json does not list the files it records; run python3 -I scripts/vendor_v8_inputs.py")
    return found


def differences() -> list[str]:
    """What stands between `inputs/` and the manifest, in the words of someone reading the report."""
    listed = manifest()["files"]
    out: list[str] = []
    for entry in listed:
        path = paths.INPUTS / entry["path"]
        if not path.is_file():
            out.append(f"missing: inputs/{entry['path']}")
        elif path.stat().st_size != entry["bytes"] or io.sha256_file(path) != entry["sha256"]:
            out.append(f"not the file that was copied in: inputs/{entry['path']}")
    recorded = {entry["path"] for entry in listed}
    for path in sorted(paths.INPUTS.rglob("*")):
        if path.is_file() and path != paths.INPUTS_MANIFEST and path.relative_to(paths.INPUTS).as_posix() not in recorded:
            out.append(f"present but not recorded: inputs/{path.relative_to(paths.INPUTS).as_posix()}")
    return out


def problems() -> list[str]:
    """What is wrong with the inputs, for a caller that has to decide and may not crash: `differences`, and a manifest that is missing or cannot be read as one more thing that is wrong."""
    try:
        return differences()
    except InputChanged as error:
        return [str(error)]


def run() -> dict:
    found = differences()
    if found:
        raise InputChanged("\n".join(found + ["run: python3 -I scripts/vendor_v8_inputs.py"]))
    listed = manifest()["files"]
    return {
        "inputs": len(listed),
        "bytes": sum(entry["bytes"] for entry in listed),
        "largest": max(entry["bytes"] for entry in listed),
        "copied": sum(1 for entry in listed if entry["kind"] == "copied"),
        "derived": sum(1 for entry in listed if entry["kind"] == "derived"),
    }
