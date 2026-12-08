#!/usr/bin/env python3
"""The pieces more than one page draws: the name each method is given in front of a reader, a dot with its range, and a bar.

A method is called one thing everywhere a reader can see it.
Inside the package a method has a short name that is convenient to write in code; on a page that short name says nothing, so it is translated here, in one place,
and nowhere else, so two pages cannot call the same method two different things.

The dot and its range is the one picture in this package. It answers the only question a reader has about a measured number: how sure is it, and what would a
reader have got by knowing nothing. The dot is what the method did, the line through it is the range the counts allow, and the two marks are what guessing and
what simply knowing the common treatments would have done on the same genes.
"""
from __future__ import annotations

import re

from .shell import esc, number, share

# A reason written by a method may name a reaction by the identifier it carries in the model of the cell's chemistry.
# That identifier is worth keeping in a published table, where somebody may want to look the reaction up, and is meaningless in a sentence on a page,
# so it is turned back into words here, in the one place where sentences are prepared for a reader.
MODEL_REACTION = re.compile(r"\((\d+) in the metabolic model, for example R_MAR\d+\)")
ANY_REACTION = re.compile(r"\bR_MAR\d+\b")


def plainly(text: str) -> str:
    """One reason, with every identifier in it said in words."""
    def in_words(match: re.Match) -> str:
        count = int(match.group(1))
        return f"({count} reaction{'' if count == 1 else 's'} in the model of the cell's chemistry)"

    return ANY_REACTION.sub("a reaction in the model of the cell's chemistry", MODEL_REACTION.sub(in_words, text or ""))

# What each method is called in front of a reader. The key is what the code calls it; the value is what everybody else sees.
METHOD_TITLE = {
    "supply": "Give back what the broken step made",
    "bypass": "Feed a route around the block",
    "donor": "Raise the sugar donor",
    "borrowed": "Borrow from a gene next door",
    "transcription": "Raise the gene itself in cells",
}
# A one-word handle for the same method, for a chip beside a lead where a sentence will not fit.
METHOD_SHORT = {
    "supply": "direct supply",
    "bypass": "a route around",
    "donor": "sugar donor",
    "borrowed": "borrowed",
    "transcription": "raised in cells",
}
LABEL_TAG = {
    "tested": "tag-ok",
    "weak": "tag-caution",
    "none": "tag-caution",
    "untestable": "tag-soft",
    "few": "tag-soft",
}


def method_title(method: str) -> str:
    return METHOD_TITLE.get(method, method)


def method_short(method: str) -> str:
    return METHOD_SHORT.get(method, method)


def kind_rate(kind: dict) -> str:
    """How often a lead of this kind turned out to be a known treatment, counting every lead, in words: about 1 in N, none in N, or too few to tell.

    This is the figure to read. The one first published counted at most a few leads from any one disease and flattered the kinds that show many leads.
    """
    every = kind["every_lead"]
    if not kind["enough_to_tell"]:
        return "too few to tell"
    if every["about_one_in"] is None:
        return f"none in {number(every['leads'])}"
    return f"about 1 in {number(every['about_one_in'])}"


def kind_rate_as_first_published(kind: dict) -> str:
    return f"about 1 in {number(kind['about_one_in'])}" if kind["enough_to_tell"] else "too few to tell"


def kind_rate_by_chance(kind: dict) -> str:
    """What picking the same number of leads at random would have got, as the same kind of figure, so that the two can be read side by side."""
    by_chance = kind["every_lead"]["by_chance_about_one_in"]
    return f"about 1 in {number(by_chance)}" if kind["enough_to_tell"] and by_chance else "-"


def kind_order(kind: dict) -> float:
    """Best first, by the figure to read. A kind with no known treatment among its leads is the weakest there is."""
    return kind["every_lead"]["about_one_in"] or float("inf")


def how_good(one_in: int | None) -> str:
    """The class of the small square beside a lead, so that a reader sees at a glance what the row behind the name is worth."""
    if one_in is None:
        return "r-thin"
    if one_in <= 4:
        return "r-strong"
    if one_in <= 20:
        return "r-fair"
    return "r-thin"


def scale_for(values) -> float:
    """The widest value a plot has to hold, rounded up to a round number, so every method of one track is drawn on the same scale."""
    top = max([v for v in values if v is not None] or [0.1])
    step = 0.05 if top <= 0.2 else 0.1
    scaled = step
    while scaled < top * 1.08:
        scaled += step
    return min(1.0, scaled)


def rate_plot(rows: list[dict], *, scale: float, right_heading: str, legend: bool = False) -> str:
    """One row for each thing measured: a name, a track with a dot and its range on it, and the counts that produced the dot.

    `rows` carry `name`, `sub`, `value`, `low`, `high`, `marks` (a list of `(value, title)`) and `says`.
    """
    def pos(value: float) -> float:
        return max(0.0, min(100.0, 100.0 * value / scale))

    out = [f'<div class="plot-head"><span class="muted"><b>What was measured</b></span>'
           f'<span class="muted"><b>How often, of the genes asked about</b></span><span class="muted"><b>{esc(right_heading)}</b></span></div>',
           '<div class="plot-rows">']
    for row in rows:
        low, high = row.get("low"), row.get("high")
        whisk = ""
        if low is not None and high is not None:
            whisk = f'<span class="plot-whisk" style="left:{pos(low):.2f}%;width:{max(0.3, pos(high) - pos(low)):.2f}%"></span>'
        marks = "".join(
            f'<span class="plot-mark" style="left:{pos(value):.2f}%" title="{esc(title)}"></span>'
            for value, title in row.get("marks", ())
        )
        out.append(
            f'<div class="plot-row"><span class="nm"><b>{esc(row["name"])}</b>'
            + (f'<span class="sub">{esc(row["sub"])}</span>' if row.get("sub") else "")
            + f'</span><span class="plot-track">{whisk}{marks}'
            f'<span class="plot-dot" style="left:{pos(row["value"]):.2f}%" title="{esc(share(row["value"]))}"></span></span>'
            f'<span class="muted">{esc(row["says"])}</span></div>'
        )
    ticks = "".join(f'<span style="left:{fraction * 20}%">{share(scale * fraction / 5)}</span>' for fraction in range(6))
    out.append("</div>")
    out.append(f'<div class="plot-axis"><span></span><span class="ticks">{ticks}</span><span></span></div>')
    if legend:
        out.append(LEGEND)
    return "".join(out)


LEGEND = ('<div class="legend"><span><i></i>what the method did, with the range the counts allow</span>'
          '<span><i class="mark"></i>what a list of the treatments other diseases use would have done on the same genes</span></div>')


def funnel(rows: list[tuple[str, float, str, str]]) -> str:
    """A bar for each row, all on the same scale, with the count at the end: name, share of the widest bar, what to write at the end, bar colour."""
    widest = max([value for _, value, _, _ in rows] or [1.0]) or 1.0
    bars = "".join(
        f'<div class="row"><span>{esc(name)}</span><span class="track">'
        f'<span class="bar{(" " + colour) if colour else ""}" style="width:{100.0 * value / widest:.1f}%"></span></span>'
        f'<span class="val">{esc(says)}</span></div>'
        for name, value, says, colour in rows
    )
    return f'<div class="funnel">{bars}</div>'


def record_links(records: str) -> str:
    """The published records behind a row, as links a reader can open, and nothing else."""
    out = []
    for token in (records or "").replace(";", " ").split():
        token = token.strip().strip(",")
        if token.startswith("PMID:"):
            out.append(f'<a href="https://pubmed.ncbi.nlm.nih.gov/{esc(token[5:])}/" target="_blank" rel="noopener noreferrer">paper {esc(token[5:])}</a>')
        elif token.startswith("NCT"):
            trial = token.split(":", 1)[-1]  # the tables write a trial as NCT:NCT01234567, and a link to that whole token goes nowhere
            out.append(f'<a href="https://clinicaltrials.gov/study/{esc(trial)}" target="_blank" rel="noopener noreferrer">trial {esc(trial)}</a>')
    return '<span class="srcs">' + "".join(out) + "</span>" if out else ""


def kpi(value: str, says: str, limit: str) -> str:
    return (f'<div class="kpi"><span class="val">{esc(value)}</span><span class="lbl">{esc(says)}</span>'
            f'<span class="sub"><b>What limits it:</b> {esc(limit)}</span></div>')


def counts_sentence(found: dict) -> str:
    """What a method did on one track, in one sentence of counts, with what knowing nothing would have done beside it."""
    return (
        f"it put a known treatment in the first ten leads for {number(found['genes_with_one_in_the_first_ten'])} of "
        f"{number(found['genes_tested'])} other genetic diseases. "
        f"Picking ten at random would do that for about {found['share_by_chance'] * found['genes_tested']:.0f} of them, "
        f"and a list of the treatments other diseases use for about {found['share_for_the_common_treatments'] * found['genes_tested']:.0f}."
    )


def known_among(shown: int, known: int, particular: int) -> str:
    """How many of the leads a method showed turned out to be known treatments, with the words made to agree with the counts."""
    body = (f"{number(known)} of {number(shown)} {'lead' if shown == 1 else 'leads'} it showed "
            f"{'was a known treatment' if known == 1 else 'were known treatments'}")
    return body + f", {number(particular)} of them used by no other disease"
