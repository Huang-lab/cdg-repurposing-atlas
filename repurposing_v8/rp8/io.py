#!/usr/bin/env python3
"""Writing and reading files, so that the same inputs always give the same bytes.

Three rules are kept here rather than in every builder:
every write goes through `paths.check_writable`, so nothing is written where this package may not write;
a file kept in the package stays under 4.8 MB, which is the limit `scripts/check_hygiene.sh` enforces on a tracked file;
and a file named by the freeze record is never written with different bytes, so a rerun of a stage after the freeze is a check and not a quiet change.

A table that outgrows the size limit is written in shards, with an index that carries the hash of each shard and the hash of the whole table.
`read_table` puts the shards back together, so the rest of the package neither knows nor cares whether a table is one file or several.
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
from pathlib import Path

import pandas as pd

from . import paths

MAX_COMMITTED_BYTES = 4_800_000
SHARD_INDEX_SUFFIX = ".shards.json"


class FrozenFileChanged(RuntimeError):
    """Raised when a stage would write different bytes to a file the freeze record names."""


class MachinePath(ValueError):
    """Raised when a file would name the machine that wrote it."""


def _spellings(name: str) -> tuple[bytes, ...]:
    """Every way a place can end up in a file: as it is, and as JSON writes it, which escapes a backslash and, for a name with a letter outside ASCII, writes the letter as a code."""
    plain = name
    escaped_ascii = json.dumps(name, ensure_ascii=True)[1:-1]
    escaped_utf8 = json.dumps(name, ensure_ascii=False)[1:-1]
    return tuple(sorted({form.encode("utf-8") for form in (plain, escaped_ascii, escaped_utf8)}))


def _assert_no_machine_path(raw: bytes) -> None:
    """Refuse text that holds the home folder, the folder of the package or the work folder, so that no record can name the machine that built it."""
    for name in paths.machine_paths():
        if any(form in raw for form in _spellings(name)):
            raise MachinePath(f"this file would contain {name!r}, a place on the machine that built it; name the work folder by what it is and not by where it is")


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_freeze_record() -> dict:
    """The freeze record as it was written, or nothing at all before the freeze.

    A record that cannot be read is an error and not an empty record: nothing could then be said to be frozen, so a write has to stop and say why, and the record has to be restored from the commit it was taken at.
    """
    if not paths.FREEZE_RECORD.is_file():
        return {}
    try:
        record = json.loads(paths.FREEZE_RECORD.read_text(encoding="utf-8"))
    except ValueError as error:   # a JSON error and a text that is not UTF-8 are both this
        raise FrozenFileChanged(f"the freeze record cannot be read ({error}), so nothing can be said to be frozen; restore it from the commit it was taken at") from error
    if not isinstance(record, dict) or not isinstance(record.get("sha256", {}), dict):
        raise FrozenFileChanged("the freeze record cannot be read (it is not a record of files and their hashes), so nothing can be said to be frozen; restore it from the commit it was taken at")
    return record


def frozen_hashes() -> dict[str, str]:
    """What the freeze record says each file should hash to, or nothing at all before the freeze."""
    return dict(read_freeze_record().get("sha256", {}))


def _guard_frozen(target: Path, data: bytes) -> None:
    recorded = frozen_hashes().get(_name_in_package(target))
    if recorded is not None and sha256_bytes(data) != recorded:
        raise FrozenFileChanged(
            f"{_name_in_package(target)} is named by the freeze record and would change; "
            "the benchmark was frozen on the file as it is, so either restore it or start a new release"
        )


def _name_in_package(path: Path) -> str:
    resolved = Path(path).resolve()
    package = paths.PACKAGE.resolve()
    return resolved.relative_to(package).as_posix() if package in resolved.parents else str(resolved)


def _put(path: str | Path, data: bytes) -> Path:
    target = paths.check_writable(path)
    _assert_no_machine_path(data)
    if paths.in_package(target) and len(data) > MAX_COMMITTED_BYTES:
        raise ValueError(
            f"{target.name} would be {len(data):,} bytes; a file kept in the package stays under {MAX_COMMITTED_BYTES:,}. "
            "Write it with write_table, which shards a table that outgrows the limit."
        )
    _guard_frozen(target, data)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(data)
    return target


def write_text(path: str | Path, text: str) -> Path:
    return _put(path, text.encode("utf-8"))


def write_lines(path: str | Path, lines: list[str] | tuple[str, ...]) -> Path:
    return write_text(path, "\n".join(lines) + "\n")


def write_json(path: str | Path, obj) -> Path:
    return write_text(path, json.dumps(obj, indent=2, sort_keys=True, ensure_ascii=True) + "\n")


def _csv_bytes(frame: pd.DataFrame, gzipped: bool) -> bytes:
    data = frame.to_csv(index=False, lineterminator="\n").encode("utf-8")
    _assert_no_machine_path(data)   # before compression: compressed bytes hide the text
    if gzipped:
        buffer = io.BytesIO()
        with gzip.GzipFile(fileobj=buffer, mode="wb", mtime=0) as handle:
            handle.write(data)
        data = buffer.getvalue()
    return data


def write_csv(path: str | Path, frame: pd.DataFrame) -> Path:
    """One table in one file. A `.gz` name is gzipped with the time left out, so the bytes depend only on the rows."""
    return _put(path, _csv_bytes(frame, str(path).endswith(".gz")))


def write_table(path: str | Path, frame: pd.DataFrame, sort_by: list[str] | None = None) -> Path:
    """One table, in one file when it fits and in shards when it does not.

    The rows are sorted first, so which row lands in which shard depends only on the table and never on the order a builder happened to produce.
    How many rows go in a shard is worked out from how large the whole table turns out to be, not fixed in advance: a table of long sentences and a table of numbers
    do not have the same number of rows in 4.8 MB, and a shard that is itself too large to keep would be no use at all.
    The index beside the shards carries the hash of each shard and the hash of the whole table, so the freeze record can name the table and not its pieces.
    """
    target = Path(path)
    gzipped = str(target).endswith(".gz")
    ordered = frame.sort_values(sort_by, kind="mergesort").reset_index(drop=True) if sort_by else frame
    whole = _csv_bytes(ordered, gzipped)
    index_path = Path(str(target) + SHARD_INDEX_SUFFIX)

    def clear_shards() -> None:
        if index_path.is_file():
            index_path.unlink()
        for stale in sorted(target.parent.glob(_shard_glob(target))):
            stale.unlink()

    if len(whole) <= MAX_COMMITTED_BYTES or not paths.in_package(paths.check_writable(target)):
        clear_shards()
        return _put(target, whole)

    # Start from the share of the limit the whole table needs, then halve until every shard really does fit.
    # Compression means a shard's size cannot be worked out from its row count exactly, so it is measured rather than assumed.
    rows_per_shard = max(1, len(ordered) * MAX_COMMITTED_BYTES // (len(whole) * 2))
    while True:
        pieces = [ordered.iloc[start:start + rows_per_shard] for start in range(0, len(ordered), rows_per_shard)]
        written = [(_shard_name(target, number), piece, _csv_bytes(piece, gzipped)) for number, piece in enumerate(pieces, 1)]
        if all(len(data) <= MAX_COMMITTED_BYTES for _name, _piece, data in written) or rows_per_shard == 1:
            break
        rows_per_shard = max(1, rows_per_shard // 2)

    clear_shards()
    shards = []
    for name, piece, data in written:
        _put(target.parent / name, data)
        shards.append({"name": name, "rows": int(len(piece)), "sha256": sha256_bytes(data)})
    if target.is_file():
        target.unlink()
    write_json(index_path, {"table": target.name, "rows": int(len(ordered)), "sha256_whole": sha256_bytes(whole), "shards": shards})
    return index_path


def _shard_name(target: Path, number: int) -> str:
    stem = target.name[:-3] if target.name.endswith(".gz") else target.name
    stem, _, extension = stem.rpartition(".")
    tail = f".{extension}.gz" if target.name.endswith(".gz") else f".{extension}"
    return f"{stem}.part{number:03d}{tail}"


def _shard_glob(target: Path) -> str:
    stem = target.name[:-3] if target.name.endswith(".gz") else target.name
    stem, _, extension = stem.rpartition(".")
    tail = f".{extension}.gz" if target.name.endswith(".gz") else f".{extension}"
    return f"{stem}.part*{tail}"


def read_table(path: str | Path, **kwargs) -> pd.DataFrame:
    """One table, whether it was written as one file or as shards."""
    target = Path(path)
    index_path = Path(str(target) + SHARD_INDEX_SUFFIX)
    if index_path.is_file():
        index = json.loads(index_path.read_text(encoding="utf-8"))
        pieces = []
        for shard in index["shards"]:
            piece_path = target.parent / shard["name"]
            if sha256_file(piece_path) != shard["sha256"]:
                raise ValueError(f"{shard['name']} does not hash to what {index_path.name} records")
            pieces.append(pd.read_csv(piece_path, **kwargs))
        whole = pd.concat(pieces, ignore_index=True)
        if len(whole) != index["rows"]:
            raise ValueError(f"{index_path.name} records {index['rows']:,} rows and the shards hold {len(whole):,}")
        return whole
    return pd.read_csv(target, **kwargs)
