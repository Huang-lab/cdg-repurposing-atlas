#!/usr/bin/env python3
"""How alike two compounds are, from the structure keys that PubChem records for them.

PubChem describes every compound by 881 yes-or-no questions about its structure: does it contain a ring of this size, this atom next to that one, this group. The answers are its **structure keys**.
Two compounds are alike to the degree that they answer yes to the same questions: the number of questions both answer yes to, divided by the number either answers yes to, which is 1 for the same keys
and 0 for none in common (the Tanimoto coefficient). PubChem's own page of similar compounds uses 0.90 as its default, and that is the value `CLOSE` takes here.

**What the keys do not see.** They do not record the handedness of a molecule, so a compound, its mirror image and its stereoisomers have the same keys (glucose, galactose and mannose, which differ only in
where a hydroxyl points, are the same to them). An item whose keys are identical to a metabolite's is therefore left out, not called a look-alike of it: it may be that metabolite, or a stereoisomer of it,
and the keys cannot say which. They are also coarse: a sugar and the ring with a nitrogen in place of the oxygen (migalastat and galactose) come out at about 0.5,
so this method misses the iminosugars that the best-known look-alike treatments are, and a page that says what the method finds has to say so.

Nothing is fitted and no chemistry library is used. The keys are PubChem's, fetched once by `scripts/fetch_v8_inputs.py` and kept in `inputs/`, and the arithmetic is integer counting, so the result
is the same on any machine: the sums are whole numbers well inside what a 32-bit float holds exactly, whatever order they are added in.
"""
from __future__ import annotations

import base64
from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import pandas as pd

from . import library, paths

KEYS = 881
# The similarity from which two compounds are called close, which is PubChem's own default for similar compounds, and the lowest similarity this package looks at.
CLOSE = 0.90
FAIRLY_CLOSE = 0.80


def decode(text: str) -> np.ndarray:
    """The 881 yes-or-no answers of one compound, as zeros and ones. PubChem writes them as base64: four bytes that say how many there are, then the answers, the first in the top bit of the first byte."""
    raw = base64.b64decode(text)
    if int.from_bytes(raw[:4], "big") != KEYS:
        raise ValueError(f"expected {KEYS} structure keys, the record says {int.from_bytes(raw[:4], 'big')}")
    return np.unpackbits(np.frombuffer(raw[4:], dtype=np.uint8))[:KEYS]


def _read(path, identifier: str) -> dict[str, np.ndarray]:
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    return {row[0]: decode(row[1]) for row in zip(frame[identifier], frame["fingerprint"])}


@lru_cache(maxsize=1)
def catalogue_keys() -> dict[str, np.ndarray]:
    """The structure keys of every catalogue entry PubChem knows, by InChIKey."""
    return _read(paths.LIBRARY / "catalogue_structure_keys.csv.gz", "inchikey")


@lru_cache(maxsize=1)
def metabolite_keys() -> dict[str, np.ndarray]:
    """The structure keys of every metabolite of the metabolic model that has a PubChem compound number, by that number."""
    return _read(paths.MODEL / "metabolite_structure_keys.csv.gz", "cid")


@lru_cache(maxsize=1)
def _entries() -> tuple[tuple[tuple[str, str], ...], np.ndarray]:
    """One row for every catalogue entry, of either catalogue, that has structure keys: the (track, item) it belongs to, and its keys."""
    keys = catalogue_keys()
    owners: list[tuple[str, str]] = []
    rows: list[np.ndarray] = []
    for track in (library.DRUG, library.NUTRIENT):
        for item, inchikeys in sorted(library.inchikeys_of_items(track).items()):
            for inchikey in inchikeys:
                if inchikey in keys:
                    owners.append((track, item))
                    rows.append(keys[inchikey])
    return tuple(owners), np.stack(rows).astype(np.float32)


@dataclass(frozen=True)
class Alike:
    track: str
    item: str
    similarity: float


def similarity(one: np.ndarray, other: np.ndarray) -> float:
    """How alike two sets of structure keys are, from 0 to 1."""
    both = int(np.logical_and(one, other).sum())
    either = int(np.logical_or(one, other).sum())
    return both / either if either else 0.0


@lru_cache(maxsize=None)
def alike(cid: str) -> tuple[Alike, ...]:
    """The items of the two catalogues whose structure keys are alike to those of one compound, from `FAIRLY_CLOSE` up, the closest first, each item at its closest entry.

    An item with an entry whose keys are the compound's own is left out: it is the compound, its mirror image or a stereoisomer of it, which the keys cannot tell apart.
    """
    keys = metabolite_keys().get(cid)
    if keys is None:
        return ()
    owners, matrix = _entries()
    probe = keys.astype(np.float32)
    both = matrix @ probe                                   # whole numbers, exact in a float whatever the order of the sums
    either = matrix.sum(axis=1) + probe.sum() - both
    ratio = np.divide(both.astype(np.float64), either.astype(np.float64), out=np.zeros(len(owners)), where=either > 0)
    the_compound_itself = {owners[i] for i in np.nonzero((both == either) & (either > 0))[0]}
    best: dict[tuple[str, str], float] = {}
    for i in np.nonzero(ratio >= FAIRLY_CLOSE)[0]:
        if owners[i] not in the_compound_itself:
            best[owners[i]] = max(best.get(owners[i], 0.0), float(ratio[i]))
    return tuple(Alike(track, item, round(value, 6)) for (track, item), value in sorted(best.items(), key=lambda kv: (-kv[1], kv[0])))
