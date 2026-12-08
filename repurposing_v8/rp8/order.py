#!/usr/bin/env python3
"""The order a reader sees the leads of a gene in, written once, so that the order that is scored is the order that is shown.

In version 7 the leads were scored in the order of how direct each method's reasoning is, while the figure beside each kind of lead was ordered by a different rule,
and a lead with a better record could sit below one with a worse record. The score then measured a list that was not the one on the page, and the defect could not be repaired afterwards
without choosing a new order knowing how the first had come out.

Here the order of the kinds of lead is a file, `outputs/benchmark/kinds_order.json`, written from the development list alone and named by the freeze record.
The scorer and the table builder both call `display_order`, which reads that file, so there is one order and it was fixed before any other list was opened.
Until that file is written the kinds are in the order of how direct each method's reasoning is, which is what the methods are developed against, and `provisional()` says so.

**What the order is.** A kind of lead (a method and the grade the method itself gave, such as `supply/S2`; the grade the register lowered a lead to is a separate layer, see `benchmark/measure.py`) is *main* when its range on the development list is above what picking at random would have found,
and *exploratory* when it is not: the range includes chance, or is below it, or there are too few leads to say, or the method cannot be tested.
On each track the main kinds come first, the one with the highest low end of its range first, and the exploratory kinds follow in the order of how direct their reasoning is.
A kind that the file does not name, because its method did not exist when the file was written, is exploratory and goes last: it has no record, and no record is not a good one.
"""
from __future__ import annotations

import json
from collections.abc import Callable, Mapping
from functools import lru_cache

from . import nominate, paths

BETTER_THAN_GUESSING = "better than guessing"


@lru_cache(maxsize=1)
def _written() -> dict | None:
    if not paths.KINDS_ORDER.is_file():
        return None
    return json.loads(paths.KINDS_ORDER.read_text(encoding="utf-8"))


def reload() -> None:
    """Forget what was read, for a caller that has just written the file."""
    _written.cache_clear()


def provisional() -> bool:
    """Whether the order of the kinds has not been fixed yet."""
    return _written() is None


def directness(kind: str) -> int:
    """Where the grade of a kind stands in its own method's order, counting from the most direct. The one number that is comparable between methods."""
    method, _, grade = kind.partition("/")
    return nominate.BY_NAME[method].GRADES.index(grade)


def method_position(kind_or_method: str) -> int:
    method = kind_or_method.partition("/")[0]
    return list(nominate.BY_NAME).index(method)


def fixed_order(estimates: Mapping[str, Mapping[str, Mapping]], directness_of: Callable[[str], int] = directness, position_of: Callable[[str], int] = method_position) -> dict:
    """The document that is written: for each track, the kinds in the order a reader sees them, and which of them are exploratory.

    `estimates[track][kind]` is what the development list says about a kind: its `label` for question one and, when it has one, its rate and the low end of the rate's range.
    A pure function of those figures, so a test can feed it made-up ones and check every rule of the order by hand.
    """
    order: dict[str, list[str]] = {}
    exploratory: dict[str, list[str]] = {}
    for track, by_kind in sorted(estimates.items()):
        main = [kind for kind, found in by_kind.items() if found["label"] == BETTER_THAN_GUESSING]
        rest = [kind for kind in by_kind if kind not in main]
        main.sort(key=lambda kind: (-by_kind[kind]["low"], -by_kind[kind]["rate"], directness_of(kind), position_of(kind), kind))
        rest.sort(key=lambda kind: (directness_of(kind), position_of(kind), kind))
        order[track] = main + rest
        exploratory[track] = sorted(rest)
    return {
        "what_this_is": (
            "The order of the kinds of lead on each track, from the development list alone, fixed before any other list was read. "
            "A kind is main when its range on that list is above chance and exploratory when it is not."
        ),
        "basis": "the development list only",
        "order": order,
        "exploratory": exploratory,
    }


def kind_rank(kind: str, track: str) -> int:
    """Where a kind of lead stands on a track: first is 0.

    The fixed order if it has been written, and the order of how direct each method's reasoning is if it has not. A kind that the fixed order does not name goes after every kind it does,
    in the order of directness, rather than stopping a build.
    """
    written = _written()
    if written is not None:
        order = written["order"].get(track, [])
        if kind in order:
            return order.index(kind)
        return len(order) + directness(kind)
    return directness(kind)


def is_exploratory(kind: str, track: str) -> bool:
    """Whether a kind is exploratory on a track. Nothing is, until the order has been written: there is no record yet to say so."""
    written = _written()
    if written is None:
        return False
    return kind in written["exploratory"].get(track, []) or kind not in written["order"].get(track, [])


def display_order(found: list) -> list:
    """Nominations in the order a reader sees them: by the order of their kind, then by method, then by the method's own number, then by item, so the order never depends on a dictionary."""
    return sorted(found, key=lambda n: (kind_rank(n.candidate.bin, n.candidate.track), method_position(n.candidate.method), -n.candidate.strength, n.candidate.item))
