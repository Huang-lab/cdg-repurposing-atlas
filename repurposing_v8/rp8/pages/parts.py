#!/usr/bin/env python3
"""The pieces more than one page draws: sentences made from the figures, the two pictures, and the translation of what the package calls things into what a reader would.

A method is called one thing everywhere a reader can see it, and the report card is where it is named (`TITLES`, `SHORT`), so two pages cannot call the same method two different things.

There are two pictures in this release, and each answers one question a reader has about a measured number.
The first is the *lift plot*: how many times better than picking at random a kind of lead did, as a dot with the range the counts allow around it, on a scale that goes up by tens
because a method that is 8 times better and one that is 165 times better have to be on the same picture. The line at 1 is what picking at random does, so a range that crosses it says "could be chance"
without a word. The second is the *gap plot*: how many more genes had a known treatment among the first ten leads when three of the common list's ten were replaced by the method's, with its range
and a line at zero.

Everything a reader sees is made here from numbers of the facts. Nothing is typed in a sentence that a number could be put in.
"""
from __future__ import annotations

import math
import re

from . import facts as facts_module
from .shell import esc, number, share

# A reason written by a method may name a reaction by the identifier it carries in the model of the cell's chemistry.
# That identifier is worth keeping in a published table, where somebody may want to look the reaction up, and is meaningless in a sentence on a page,
# so it is turned back into words here, in the one place where sentences are prepared for a reader.
MODEL_REACTION = re.compile(r"\((\d+) in the metabolic model, for example R_MAR\d+\)")
ANY_REACTION = re.compile(r"\bR_MAR\d+\b")
INSIDE_A_NAME = re.compile(r"(?<=[A-Za-z])_(?=[A-Za-z])")

# What the package calls a list of answers, and what a reader would. The package says "block" for a list that was opened in an earlier version, and nobody outside it has a use for the letter.
THE_WORDS = (
    (re.compile(r"the development list"), "the list the methods were built on"),
    (re.compile(r"\bblocks? [A-E]\b(?: and [A-E]\b)*"), "an earlier list of answers"),
    (re.compile(r"\bthe scorecard\b"), "the table of methods"),
)

# The resources a method's inputs may share with a list of answers, in words. A resource that is not here stops the build: a page must never print a name that means nothing to its reader.
RESOURCE_WORDS = {
    "ChEMBL": "ChEMBL, a public database of medicines and the proteins they act on",
    "FDA labels and approvals": "the labels and approvals of the US Food and Drug Administration",
    "EMA assessment reports": "the assessment reports of the European Medicines Agency",
    "Every Cure MATRIX": "the scores of Every Cure's public drug-matching model",
    "the development list": "the answers of the list the methods were built on",
    "block B": "the answers of an earlier list",
}
# The same, as a short name for a list of inputs.
INPUT_WORDS = {"the development list": "answers of the list the methods were built on", "block B": "answers of an earlier list"}

FAMILY_WORDS = {
    "first_look": "the first look",
    "seen_before": "the lists seen before",
    "development": "the list the methods were built on",
}
# What a track is called in front of a reader. The code calls them drug and nutrient; neither word belongs on a page on its own.
TRACK_WORDS = {"drug": "approved medicines", "nutrient": "nutrients and supplements"}
TRACK_SHORT = {"drug": "Medicines", "nutrient": "Nutrients"}
TRACK_NOUN = {"drug": "medicine", "nutrient": "nutrient"}

# What is in each published table, in words, for a link that must not be named by its file. The name of the file is in the address and nowhere a reader looks.
TABLE_SAYS = {
    "approved_drug_leads": "every approved medicine proposed for every gene, with its reason and what its kind of lead has done",
    "nutrient_leads": "every nutrient and supplement proposed for every gene, with its reason and what its kind of lead has done",
    "other_published_records": "everything published for a gene that is no item of either list, such as a gene therapy or a diet",
    "removed_candidates": "every candidate a rule removed, with the rule and the reason",
    "tried_or_avoid": "every pair recorded as tried without benefit, harmful or to be avoided, which is never proposed",
    "gene_summary": "one line for each gene: what it does, and how much is here for it",
    "method_report_card": "one line for each method and each list, with the counts behind its record",
    "kinds_of_lead": "one line for each kind of lead and each list, with its counts, range and lift over chance",
    "rule_register": "every rule, what it does to a candidate, and whether it was written after seeing a known answer",
    "evidence_sources": "every paper and trial cited, and whether it was found where it says it is",
    "lead_trails": "every step behind the reason of every lead: the record it rests on, the source it comes from and an address that opens it, or a step the method took itself",
    "metabolic_maps": "the maps of the chemistry that the leads of the metabolic methods are drawn from: the compounds, the enzymes and the reactions of Human-GEM, with the genes that run each",
}
# Where a reader can look up what a medicine is for and what to watch for. The page does not summarise any of it: it opens the public reference, by the name or by the ChEMBL identifier of the medicine.
# The first two are a search by name, so a medicine that is sold in few places may find nothing there, and the note says so.
LOOKUP_HEADING = "What it is for, and its safety"
LOOKUP_LINKS = (
    ("US label: uses and warnings", "https://dailymed.nlm.nih.gov/dailymed/search.cfm?labeltype=all&query={name}"),
    ("Plain-language summary", "https://vsearch.nlm.nih.gov/vivisimo/cgi-bin/query-meta?v%3Aproject=medlineplus&query={name}"),
    ("ChEMBL: uses and warnings", "https://www.ebi.ac.uk/chembl/explore/compound/CHEMBL{id}"),
)
LOOKUP_NOTE = "These open public references, and this page does not summarise them. The first two search by name, so a medicine that has another name in the US, or is sold in few places, may find nothing. None of it is advice for a patient."
TRAIL_HEADING = "Where this comes from"
TRAIL_LEGEND = (
    "The reason above, taken apart. Each step is a record that somebody made, with the source it comes from and a link that opens it, "
    "a record that was kept with no address to open, or a step this method took itself, which no source holds."
)


def plainly(text: str) -> str:
    """One piece of text with every identifier and every name that only the package uses said in words."""
    def in_words(match: re.Match) -> str:
        count = int(match.group(1))
        return f"({count} reaction{'' if count == 1 else 's'} in the model of the cell's chemistry)"

    out = ANY_REACTION.sub("a reaction in the model of the cell's chemistry", MODEL_REACTION.sub(in_words, text or ""))
    for pattern, said in THE_WORDS:
        out = pattern.sub(said, out)
    return INSIDE_A_NAME.sub(" ", out)       # the name of a data set is written with an underscore in a table, and with a space in a sentence


def input_name(name: str) -> str:
    return INPUT_WORDS.get(name, name)


def resource_in_words(resource: str) -> str:
    if resource not in RESOURCE_WORDS:
        raise KeyError(f"no plain words for the resource {resource!r}: add them to RESOURCE_WORDS before a page can name it")
    return RESOURCE_WORDS[resource]


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Figures, said the way a reader says them
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def percent(value) -> str:
    """A share as a percentage a reader can picture: 0.009088 is 0.91%, and 0.266667 is 27%."""
    return share(float(value))


def times(value) -> str:
    """How many times as often: 7.935 is 7.9 times, 14.18 is 14 times, 165.04 is 165 times, and 1 is 1 time."""
    value = float(value)
    if value >= 10:
        return f"{value:,.0f} times"
    if value == 1:
        return "1 time"
    return f"{value:.1f} times"


def times_range(low, high) -> str:
    """The two ends of a range of lifts as `times` says each, with the unit said once by the words beside it: 4.2 and 14.18 are 4.2 to 14."""
    return f"{times(low).rsplit(' ', 1)[0]} to {times(high).rsplit(' ', 1)[0]}"


def plural(count: int, one: str, many: str | None = None) -> str:
    return f"{number(count)} {one if count == 1 else (many or one + 's')}"


def status_words(family: str, held: dict) -> str:
    """How far a reader may trust a figure counted on a list, in words: only the list built after the methods were frozen can be blind, and only on a track where it is large enough."""
    if family == "first_look":
        return "blind" if held["can_be_called_blind"] else "too small to call blind"
    return "an upper limit"


def one_in(p: float) -> str:
    """How often chance alone would do as much, as a reader says it: 0.1116 is about 1 time in 9, and 0.0002 is less than 1 time in 1,000."""
    p = float(p)
    if p >= 0.5:
        return "more than half the time"
    if p < 0.001:
        return "less than 1 time in 1,000"
    return f"about 1 time in {round(1 / p):,}"


def points(value: float) -> str:
    """A gap in genes as points of a hundred, without a sign: 0.281 is 28 points and 0.0 is 0 points."""
    gap = 100.0 * abs(float(value))
    return f"{gap:.1f} points" if gap < 10 else f"{gap:.0f} points"


def counts_sentence(found: dict, told: bool = True) -> str:
    """What a kind of lead or a method did, in one sentence of counts with what picking at random would have done beside it, or the plain statement that there were too few to tell.

    `found` is a figure of the score: leads, hits, groups, and the rate, range, chance and lift where there were enough leads to give them. `told` is whether the list it was counted on is one that
    can be read (see `report_card.headline`): when it is not, the counts are given and nothing else, as the tables beside it do.
    """
    leads, hits, groups = found["leads"], found["hits"], found["groups"]
    if leads == 0:
        return "no lead of this kind was shown for a test gene"
    head = f"{number(hits)} of {plural(leads, 'lead')} {'was a known treatment' if hits == 1 or leads == 1 else 'were known treatments'}, from {plural(groups, 'disease group')}"
    if not told or not found["enough_to_tell"] or found["rate"] is None:
        return head + "; that is too few to tell"
    return (f"{head}: {percent(found['rate'])}, which the counts allow to be anywhere from {percent(found['low'])} to {percent(found['high'])}. "
            f"Picking the same number at random would find {percent(found['chance_rate'])}, so this is {times(found['lift'])} as often as chance "
            f"(from {times(found['lift_low'])} to {times(found['lift_high'])})")


def share_of_answers(entry: dict) -> float:
    """The share of the known treatments on a list that come from a source a method reads, which is nothing on a list that holds none, so that no list can be divided by nothing."""
    return entry["answers_from_it"] / entry["answers"] if entry["answers"] else 0.0


def leakage_words(entry: dict) -> str:
    """One possible overlap between what a method was given and a list of answers, in words, from its counts and not from the scorer's own sentence, which names the package's own lists."""
    shown = percent(share_of_answers(entry))
    resource = resource_in_words(entry["resource"])
    if entry["reads_the_list_itself"]:
        return (f"It copies treatments from {resource} to the genes nearest the one asked about, and those are {entry['answers_from_it']} of the {entry['answers']} known treatments on this list ({shown}). "
                "The disease being asked about is always left out when it is measured, and what it shows here is an upper limit.")
    return (f"Its inputs include {resource}, and {entry['answers_from_it']} of the {entry['answers']} known treatments on this list ({shown}) were taken from it or from sources that draw on it, "
            "so some of what it finds here it may have been given.")


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The lift plot
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

LOWEST = 0.1       # the left edge of the plot, in times chance


def decades_for(values) -> tuple[float, float]:
    """The two ends of the scale a lift plot is drawn on: a tenth of chance, and the next power of ten above the largest value, so that every kind of one track is on the same scale."""
    top = max([v for v in values if v] or [1.0])
    return LOWEST, 10.0 ** max(1, math.ceil(math.log10(top * 1.05)))


def position(value, lowest: float, highest: float) -> float:
    """Where a value stands on the log scale, in percent of the width: nothing and anything under the left edge stand at the left edge."""
    if not value or value <= lowest:
        return 0.0
    return max(0.0, min(100.0, 100.0 * (math.log10(value) - math.log10(lowest)) / (math.log10(highest) - math.log10(lowest))))


# The genes offered as examples under both search bars, in the order they are shown. One list serves the start page and the overview of the gene browser, and a test holds each of them to the data.
EXAMPLE_GENES = ("PMM2", "MPI", "PGM1", "SLC35A2", "SLC35C1", "ALG1", "CAD", "NGLY1", "DHDDS")

# What an answer of the benchmark is, why no CDG gene is one, and what each family of lists was made from: the answer to "what is it based on, if it is not CDG?".
# It is said in these words wherever the lists are shown. The names of the sources are held to the files of the answers, in both directions, by `tests/test_v8_inputs.py`:
# every kind of source a family's files hold is named, and no kind is named that they do not hold.
WHAT_AN_ANSWER_IS = ("An answer is a gene behind a genetic disease other than CDG, paired with a treatment that a published source records for that disease, "
                     "such as an expert review, a medicine label or a public table of medicines and diseases. "
                     "A method is shown the gene and never the treatment, and its leads are counted as right where they include it.")
WHAT_A_DISEASE_GROUP_IS = "A disease group is the genes behind one disease, or in one protein complex."
WHY_NO_CDG_GENE = ("No CDG gene is on any list, so that a method is never scored on the genes it proposes for, and every answer was written down by somebody else. "
                   "What is known about the CDG genes themselves is checked on its own, on the card of each method, and that check is not blind.")
HOW_THE_OLDER_LISTS_WERE_MADE = ("The older lists were put together from these sources by AI assistants and scripts working to written rules, and no clinician has read them. "
                                 "Most of their answers rest on expert opinion and case reports, not on trials.")
# How a page names each kind of source, and the kinds each family of lists was made from, in the order they are said.
SOURCE_NAMES = {
    "GeneReviews": "GeneReviews", "table": "a published table", "FDA": "FDA labels", "EMA": "EMA reports", "CPIC": "a dosing guideline",
    "ChEMBL": "ChEMBL", "papers": "papers", "DDIEM": "DDIEM", "DrugCentral": "DrugCentral", "MeDIC": "MeDIC",
}
SOURCES_OF = {
    "development": ("GeneReviews", "table", "FDA", "ChEMBL", "papers"),
    "seen_before": ("GeneReviews", "table", "FDA", "EMA", "CPIC", "papers", "DDIEM"),
    "first_look": ("DrugCentral", "MeDIC"),
}
ABOUT_THE_DISEASES = {
    "development": "The diseases are treatable inherited metabolic diseases.",
    "seen_before": "The diseases are inherited metabolic diseases and rarer ones from other parts of medicine.",
    "first_look": "Each disease is matched to the gene that causes it. They are rare inherited diseases from every part of medicine, and most are not metabolic.",
}


def sources_line(family: str) -> str:
    """The sources a family of lists was made from, as one phrase: `GeneReviews, a published table and papers`."""
    names = [SOURCE_NAMES[kind] for kind in SOURCES_OF[family]]
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + " and " + names[-1]


def made_from(family: str) -> str:
    """What a list is made from and about, in one sentence of sources and one of diseases, for the row of that list."""
    return f"Made from {sources_line(family)}. {ABOUT_THE_DISEASES[family]}"


# The caution beside a figure that was counted on a list whose answers the method's own inputs may have drawn on. It is said in the same words on every page, so that a reader who meets it once knows it everywhere.
OVERLAP_TAG = "possible overlap"
OVERLAP_TITLE = "What a method reads is also a source of the list this figure was counted on, so part of the figure may be what the method was given."
OVERLAP_NOTE = "Possible overlap: some answers may be what a method was given."


def lift_plot(rows: list[dict], *, scale: tuple[float, float], right_heading: str = "What the counts are", legend: bool = True, note: str = OVERLAP_NOTE) -> str:
    """One row for each thing measured: a name, a track with a dot and its range and a line at 1 (what picking at random does), and the counts behind the dot.

    `rows` carry `name`, `sub`, `lift`, `low`, `high`, `says` and `tag`, and `caution` where the figure may be partly what the method was given. A row with no lift draws no dot, because a figure that
    cannot be given is not drawn at zero. `note` is said once under the plot when a row carries the caution; a page that says it in a place of its own passes an empty one.
    """
    lowest, highest = scale
    at_chance = position(1.0, lowest, highest)
    grid = 100.0 / (math.log10(highest) - math.log10(lowest))      # a line at every power of ten
    out = ['<div class="plot-head"><span class="muted"><b>What was measured</b></span>'
           '<span class="muted"><b>How many times better than picking at random</b></span>'
           f'<span class="muted"><b>{esc(right_heading)}</b></span></div><div class="plot-rows">']
    for row in rows:
        whisk = dot = ""
        if row.get("lift") is not None:
            low, high = row.get("low"), row.get("high")
            if low is not None and high is not None:
                left, right = position(low, lowest, highest), position(high, lowest, highest)
                whisk = f'<span class="plot-whisk" style="left:{left:.2f}%;width:{max(0.4, right - left):.2f}%"></span>'
            dot = f'<span class="plot-dot" style="left:{position(row["lift"], lowest, highest):.2f}%" title="{esc(times(row["lift"]))}"></span>'
        tag = f' <span class="tag {esc(row["tag"][0])}">{esc(row["tag"][1])}</span>' if row.get("tag") else ""
        if row.get("caution"):
            tag += f' <span class="tag tag-flag" title="{esc(OVERLAP_TITLE)}">{esc(row["caution"])}</span>'
        out.append(
            f'<div class="plot-row"><span class="nm"><b>{esc(row["name"])}</b>{tag}'
            + (f'<span class="sub">{esc(row["sub"])}</span>' if row.get("sub") else "")
            + f'</span><span class="plot-track" style="background-size:{grid:.3f}% 100%"><span class="plot-chance" style="left:{at_chance:.2f}%"></span>{whisk}{dot}</span>'
            f'<span class="muted">{esc(row["says"])}</span></div>'
        )
    out.append("</div>")
    ticks, power = [], lowest
    while power <= highest * 1.0001:
        label = f"{power:g}x" if power < 1 else f"{power:,.0f}x"
        ticks.append(f'<span style="left:{position(power, lowest, highest):.2f}%">{label}</span>')
        power *= 10
    out.append(f'<div class="plot-axis"><span></span><span class="ticks">{"".join(ticks)}</span><span></span></div>')
    if legend:
        out.append(LIFT_LEGEND)
    if note and any(row.get("caution") for row in rows):
        out.append(f'<p class="small muted" style="margin-top:8px">{esc(note)}</p>')
    return "".join(out)


LIFT_LEGEND = ('<div class="legend"><span><i></i>how many times better than picking at random, with the range the counts allow</span>'
               '<span><i class="line"></i>1x: what picking the same number of leads at random does</span></div>')


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# The gap plot
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

def gap_scale(values) -> float:
    """The widest gap a gap plot has to hold, in shares of genes, rounded up to a round number, so that every row of one track is on the same scale. Never under 0.1, never over 1."""
    top = max([abs(v) for v in values if v is not None] or [0.1])
    step = 0.1 if top <= 0.5 else 0.25
    scaled = step
    while scaled < top * 1.05:
        scaled += step
    return min(1.0, scaled)


def gap_plot(rows: list[dict], *, scale: float, top: int, right_heading: str = "What the counts are", legend: bool = True) -> str:
    """One row for each comparison: a name, a track from minus the scale to plus the scale with a line at zero, a dot for the gap and the range the counts allow, and the counts behind it.

    `rows` carry `name`, `sub`, `value`, `low`, `high` and `says`; a gap is a share of the genes asked about, and above zero means the method found more than the common list did.
    `top` is how many leads of each gene were counted, from the facts.
    """
    def pos(value: float) -> float:
        return max(0.0, min(100.0, 50.0 + 50.0 * value / scale))

    out = ['<div class="plot-head"><span class="muted"><b>What was compared</b></span>'
           f'<span class="muted"><b>How many more genes had a known treatment among the first {number(top)}</b></span>'
           f'<span class="muted"><b>{esc(right_heading)}</b></span></div><div class="plot-rows">']
    for row in rows:
        whisk = ""
        if row.get("low") is not None and row.get("high") is not None:
            whisk = f'<span class="plot-whisk" style="left:{pos(row["low"]):.2f}%;width:{max(0.4, pos(row["high"]) - pos(row["low"])):.2f}%"></span>'
        out.append(
            f'<div class="plot-row"><span class="nm"><b>{esc(row["name"])}</b>'
            + (f'<span class="sub">{esc(row["sub"])}</span>' if row.get("sub") else "")
            + f'</span><span class="plot-track" style="background-size:25% 100%"><span class="plot-chance" style="left:50%"></span>{whisk}'
            f'<span class="plot-dot" style="left:{pos(row["value"]):.2f}%" title="{esc(signed_share(row["value"]))}"></span></span>'
            f'<span class="muted">{esc(row["says"])}</span></div>'
        )
    out.append("</div>")
    ticks = "".join(f'<span style="left:{50 + 50 * step}%">{esc(signed_share(scale * step) if step else "none")}</span>' for step in (-1, -0.5, 0, 0.5, 1))
    out.append(f'<div class="plot-axis"><span></span><span class="ticks">{ticks}</span><span></span></div>')
    if legend:
        out.append('<div class="legend"><span><i></i>the gap, with the range the counts allow</span><span><i class="line"></i>no gap: the same number of genes as the common list</span></div>')
    return "".join(out)


def signed_share(value: float, exact: bool = False) -> str:
    """A gap in genes as a signed percentage of the genes asked about: +17.6 points, -3.7 points. A figure of ten points or more is rounded to a whole number unless it is asked for exactly.

    A gap that rounds to nothing carries no sign, because it is neither above nor below: 0.0004 is 0.0 points.
    """
    gap = 100.0 * float(value)
    digits = 1 if exact or abs(gap) < 10 else 0
    rounded = round(gap, digits)
    return f"{0:.{digits}f} points" if rounded == 0 else f"{rounded:+.{digits}f} points"


def signed_range(low: float, high: float) -> str:
    """The two ends of a range of gaps with the unit said once: -0.037 and 0.317 are '-3.7 to +31.7 points'."""
    return f"{signed_share(low, exact=True).removesuffix(' points')} to {signed_share(high, exact=True)}"


def swap_counts(swap: dict) -> str:
    """What swapping the best leads into the common list did, in genes: '5 genes gained a known treatment and 1 lost one, of 34'."""
    gained = "no gene" if swap["gained"] == 0 else plural(swap["gained"], "gene")
    lost = "none" if swap["lost"] == 0 else number(swap["lost"])
    return f"{gained} gained a known treatment and {lost} lost one, of {number(swap['genes'])}"


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------
# Small pieces
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------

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


def credit_list(facts: dict) -> str:
    """Where what is shown comes from, with what each licence asks to be printed: one entry for each source, in the order the data came in, and the same list on every page that gives credit.

    The acknowledgement of the Human Phenotype Ontology is an entry of this list and is printed whole, as the licence words it: the statement, the release and the citation.
    """
    credits = facts["credits"]
    items = []
    for key in ("drugcentral", "medic", "orphanet", "mondo", "hgnc"):
        found = credits[key]
        items.append(f"<li><b>{esc(found['source'])}.</b> {esc(found['release'])}, taken on {esc(facts_module.on(found['retrieved']))}. Licence: {esc(found['licence'])}.</li>")
    cure = credits["every_cure_graph"]
    items.append(f"<li><b>{esc(cure['source'])}.</b> {esc(cure['release'])}, taken on {esc(facts_module.on(cure['retrieved']))}. Licence: {esc(cure['licence'])}. "
                 f"It is read for the possible links shown beside the leads of MATRIX, which are possible connections and not the reasoning of the model.</li>")
    hpo = credits["hpo"]
    items.append(f"<li><b>Human Phenotype Ontology.</b> {esc(hpo['statement'])}<br>"
                 f'<span class="small muted">To cite it: {esc(hpo["citation"])} Taken on {esc(facts_module.on(hpo["retrieved"]))}. {esc(hpo["licence"][:1].upper() + hpo["licence"][1:])}.</span></li>')
    return '<ul class="clean">' + "".join(items) + "</ul>"


def kpi(value: str, says: str, limit: str) -> str:
    return (f'<div class="kpi"><span class="val">{esc(value)}</span><span class="lbl">{esc(says)}</span>'
            f'<span class="sub"><b>What limits it:</b> {esc(limit)}</span></div>')


def label_tag(label: str, tags: dict[str, str]) -> tuple[str, str]:
    """The class and the words of the tag beside a kind of lead or a method: the scorer's own label, which is already in plain words, and the colour the report card gives it."""
    return tags[label], label
