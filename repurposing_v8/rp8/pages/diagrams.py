#!/usr/bin/env python3
"""The small pictures the slides are built from: an icon, a row of boxes joined by arrows, a grid of squares that stands for a count, a gauge, a timeline and the key to the tags.

A slide says one thing, and says it with a picture first and a short plain sentence under it. These pieces draw the pictures, and none of them holds a figure of its own: every number is handed in by the slide,
which reads it from the facts, so a picture cannot say what the tables do not. What a piece draws is decoration (an arrow, a ring, where a dot sits in a key) or it is a count that was handed in.

The markup is plain HTML and inline SVG. The slides style it at the size of a slide, and it needs no script.
"""
from __future__ import annotations

from .shell import esc

# Each icon is drawn in a box of 48 by 48 with a line of one width, in the colour of the text around it, so that one set serves a light slide and a dark one.
ICONS = {
    "gene": '<path d="M14 6C14 16 34 16 34 26S14 36 14 46"/><path d="M34 6C34 16 14 16 14 26S34 36 34 46"/><path d="M17 9.5H31M20 21H28M20 31H28M17 42.5H31"/>',
    "gear": '<circle cx="24" cy="24" r="11"/><circle cx="24" cy="24" r="4"/><path d="M24 8V13M24 35V40M8 24H13M35 24H40M12.7 12.7L16.2 16.2M31.8 31.8L35.3 35.3M12.7 35.3L16.2 31.8M31.8 16.2L35.3 12.7"/>',
    "flask": '<path d="M19 6H29M21 6V19L9 40A3 3 0 0 0 12 45H36A3 3 0 0 0 39 40L27 19V6"/><path d="M14 33H34"/>',
    "lock": '<rect x="11" y="21" width="26" height="21" rx="3"/><path d="M16 21V15A8 8 0 0 1 32 15V21"/><circle cx="24" cy="31" r="2.5"/>',
    "eye": '<path d="M3 24S11 10 24 10 45 24 45 24 37 38 24 38 3 24 3 24Z"/><circle cx="24" cy="24" r="6"/>',
    "pencil": '<path d="M8 40L10 31 33 8 40 15 17 38Z"/><path d="M29 12L36 19"/>',
    "check": '<path d="M9 25L19 35 39 13"/>',
    "x": '<path d="M12 12L36 36M36 12L12 36"/>',
    "flag": '<path d="M12 43V7"/><path d="M12 9H37L31 18 37 27H12"/>',
    "stop": '<path d="M17 6H31L42 17V31L31 42H17L6 31V17Z"/><path d="M16 24H32"/>',
    "down": '<path d="M24 8V38M12 27L24 39 36 27"/>',
    "dice": '<rect x="8" y="8" width="32" height="32" rx="6"/><circle cx="17" cy="17" r="2.2"/><circle cx="24" cy="24" r="2.2"/><circle cx="31" cy="31" r="2.2"/>',
    "overlap": '<circle cx="18" cy="24" r="12"/><circle cx="30" cy="24" r="12"/>',
    "target": '<circle cx="24" cy="24" r="18"/><circle cx="24" cy="24" r="11"/><circle cx="24" cy="24" r="4"/>',
    "warning": '<path d="M24 6L44 40H4Z"/><path d="M24 19V29M24 34.5V35"/>',
    "book": '<path d="M7 10C13 8 19 8 24 12 29 8 35 8 41 10V38C35 36 29 36 24 40 19 36 13 36 7 38Z"/><path d="M24 12V40"/>',
    "funnel": '<path d="M6 10H42L28 26V39L20 43V26Z"/>',
    "clock": '<circle cx="24" cy="24" r="18"/><path d="M24 12V24L32 29"/>',
    "map": '<path d="M6 12L17 8 31 12 42 8V36L31 40 17 36 6 40Z"/><path d="M17 8V36M31 12V40"/>',
    "scale": '<path d="M24 8V40M12 40H36M8 15H40"/><path d="M8 15L3 28A6 5 0 0 0 15 28ZM40 15L33 28A6 5 0 0 0 45 28Z"/>',
    "arrow": '<path d="M6 24H38M27 12L39 24 27 36"/>',
    "list": '<path d="M18 12H42M18 24H42M18 36H42"/><circle cx="9" cy="12" r="2"/><circle cx="9" cy="24" r="2"/><circle cx="9" cy="36" r="2"/>',
}


def icon(name: str, size: str = "") -> str:
    """One icon, as an inline picture that carries no words of its own: the words are beside it."""
    return f'<svg class="ic{(" " + size) if size else ""}" viewBox="0 0 48 48" aria-hidden="true" focusable="false">{ICONS[name]}</svg>'


def chip(text: str, tone: str = "") -> str:
    return f'<span class="chip{(" " + tone) if tone else ""}">{esc(text)}</span>'


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Boxes and arrows
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def node(glyph: str, title: str, sub: str = "", tone: str = "", figure: str = "") -> str:
    """One box of a row: an icon (or a figure), what it is, and a few words that say more."""
    mark = f'<span class="fig">{esc(figure)}</span>' if figure else icon(glyph, "lg")
    return (f'<div class="node{(" " + tone) if tone else ""}">{mark}<b>{esc(title)}</b>'
            + (f'<span class="say">{esc(sub)}</span>' if sub else "") + "</div>")


def flow(nodes: list[str]) -> str:
    """Boxes in a row with an arrow between each two of them."""
    join = f'<div class="join">{icon("arrow")}</div>'
    return '<div class="flow">' + join.join(nodes) + "</div>"


def boxes(nodes: list[str]) -> str:
    """Boxes in a row, side by side, with nothing joining them."""
    return '<div class="flow apart">' + "".join(nodes) + "</div>"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A count, drawn as squares
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def spread(total: int, marked: int) -> set[int]:
    """Which of `total` places carry a mark: spread evenly from end to end, so that where a mark sits is never read as meaning something."""
    if marked <= 0 or total <= 0:
        return set()
    marked = min(marked, total)
    return {min(total - 1, int((index + 0.5) * total / marked)) for index in range(marked)}


def grid_of_squares(total: int, marked: int, columns: int, cell: int, gap: int) -> str:
    """`total` small squares in rows of `columns`, `marked` of them filled. A count of a thousand is a thousand squares, and a reader sees how few are filled."""
    on = spread(total, marked)
    squares = "".join(f'<i class="{"hit" if index in on else ""}"></i>' for index in range(total))
    return f'<div class="pict" role="img" style="grid-template-columns:repeat({columns},{cell}px);gap:{gap}px">{squares}</div>'


def fitted(total: int, across: int, gap: int, biggest: int = 64) -> int:
    """How wide a square may be so that `total` of them with `gap` between each two fill `across` pixels and no more."""
    return max(8, min(biggest, (across - gap * (total - 1)) // max(1, total)))


def squares_row(total: int, marked: int, size: int | None = None, gap: int = 8, across: int = 1696, tone: str = "") -> str:
    """One square for each gene, in a row; the ones that have a known treatment are filled. With no size given, the row fills `across` pixels, the width of a slide's text.

    `tone` names the colour of the filled squares when it is not the usual one: "stop" is the colour of a caution.
    """
    size = fitted(total, across, gap) if size is None else size
    on = spread(total, marked)
    squares = "".join(f'<i class="sq{(" on" + (" " + tone if tone else "")) if index in on else ""}"></i>' for index in range(total))
    return f'<div class="sqrow" role="img" style="--sq:{size}px;--gp:{gap}px">{squares}</div>'


def marks_of_two(total: int, first: int, second: int) -> tuple[set[int], set[int]]:
    """Where two kinds of mark sit among `total` places: all the marks are spread evenly, and the second kind is spread evenly among them, so that neither is read as coming first."""
    places = sorted(spread(total, first + second))
    second_at = spread(len(places), second)
    return ({place for index, place in enumerate(places) if index not in second_at}, {place for index, place in enumerate(places) if index in second_at})


def squares_two(total: int, gained: int, lost: int, size: int | None = None, gap: int = 8, across: int = 1696) -> str:
    """One square for each gene: those that gained a known treatment in one colour, those that lost one in another, and the rest unmarked."""
    size = fitted(total, across, gap) if size is None else size
    gain, loss = marks_of_two(total, gained, lost)
    squares = "".join(f'<i class="sq{" gain" if index in gain else " lost" if index in loss else ""}"></i>' for index in range(total))
    return f'<div class="sqrow" role="img" style="--sq:{size}px;--gp:{gap}px">{squares}</div>'


def key_squares(items: list[tuple[str, str]]) -> str:
    """The key to a row of squares: a small square in each colour and what it stands for. Each item is (the square's class, what it means)."""
    return '<div class="sqkey">' + "".join(f'<span><i class="sq {esc(cls)}"></i>{esc(text)}</span>' for cls, text in items) + "</div>"


def slots(total: int, swapped: int, size: int = 64, gap: int = 10) -> str:
    """The places of a list, in order, with the last `swapped` of them drawn in the other colour: the places given to another list."""
    squares = "".join(f'<i class="slot{" swap" if index >= total - swapped else ""}"></i>' for index in range(total))
    return f'<div class="slots" role="img" style="--sq:{size}px;--gp:{gap}px">{squares}</div>'


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A gauge: how far a count has got towards what was required
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def gauge(label: str, value: int, needed: int, said: str) -> str:
    """A bar filled as far as `value` has got towards `needed`, with a mark where `needed` is. A value beyond the mark fills the whole bar."""
    fill = max(0.0, min(1.0, value / needed)) if needed else 0.0
    return (f'<div class="gauge"><div class="gl">{esc(label)}</div>'
            f'<div class="gtrack"><span class="gfill" style="width:{100 * fill:.1f}%"></span><span class="gmark"></span></div>'
            f'<div class="gv">{esc(said)}</div></div>')


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# A timeline
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def timeline(events: list[tuple[str, str, str, str]]) -> str:
    """Events along a line. Each is (glyph, what happened, when or a few more words, tone)."""
    out = ['<div class="tl">']
    for glyph, what, when, tone in events:
        out.append(f'<div class="ev{(" " + tone) if tone else ""}"><span class="dot">{icon(glyph)}</span><b>{esc(what)}</b>'
                   + (f'<span class="say">{esc(when)}</span>' if when else "") + "</div>")
    out.append("</div>")
    return "".join(out)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The key to the tags: what each one looks like on the picture, drawn once
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

# Where, on a track of the picture, each answer sits: the end points of the line and the dot, as a share of the track's width, and where the dashed line of chance is.
# These places are drawn to show the idea and are no data.
KEY_POSITIONS = {
    "better than guessing": (62, 86, 74),
    "not distinguishable from guessing": (22, 74, 46),
    "worse than guessing": (8, 30, 18),
    "too few to tell": None,
    "cannot be tested": None,
}
KEY_CHANCE = 40


def key_track(label: str) -> str:
    places = KEY_POSITIONS[label]
    inner = f'<span class="plot-chance" style="left:{KEY_CHANCE}%"></span>'
    if places:
        left, right, dot = places
        inner += f'<span class="plot-whisk" style="left:{left}%;width:{right - left}%"></span><span class="plot-dot" style="left:{dot}%"></span>'
    return f'<span class="plot-track key" aria-hidden="true">{inner}</span>'


def key_rows(labels: list[tuple[str, str, str, str]]) -> str:
    """One row for each answer: a little picture of it, its tag, and what it means. Each entry is (label, tag class, tag words, what it means)."""
    rows = []
    for label, cls, words, meaning in labels:
        rows.append(f'<div class="keyrow">{key_track(label)}<span class="tag {esc(cls)}">{esc(words)}</span><span class="km">{esc(meaning)}</span></div>')
    return '<div class="keyrows">' + "".join(rows) + "</div>"
