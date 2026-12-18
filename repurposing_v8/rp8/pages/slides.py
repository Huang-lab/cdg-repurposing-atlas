#!/usr/bin/env python3
"""The slides themselves: one message for each, a picture first and a short plain sentence under it.

A slide is read by a lay reader and by an expert, and both are served the same way. The picture and the sentence carry the message in plain words, and the figure that an expert needs is in the picture
(a count beside a dot, a number on a bar), so nobody has to read a paragraph to find it. How a figure is counted is not on the slide where it is used: the last slides say it once, exactly.

Every figure comes from the facts, and what a result is called (a clear gain, no clear gain, behind) is decided by `verdict.py`, which also makes the sentences of the start page and the report, so a slide cannot
say something the pages and the tables do not.
"""
from __future__ import annotations

from ..benchmark import report_card
from ..tables import build as tables
from . import diagrams as dg, facts as facts_module, figures, parts, verdict
from .parts import TRACK_WORDS, percent, points, signed_share, times
from .shell import credit, esc, number

TRACKS = report_card.TRACKS
FAMILIES = report_card.FAMILIES
BLIND = verdict.BLIND


class Slides:
    """The slides in order, and where each section of the talk starts."""

    def __init__(self) -> None:
        self.slides: list[tuple[str, str, str]] = []
        self.sections: list[tuple[int, str]] = []

    def section(self, name: str) -> None:
        self.sections.append((len(self.slides), name))

    def add(self, slide_id: str, title: str, theme: str, head: str, body: str, source: str = "") -> None:
        foot = f'<p class="src">{esc(source)}</p>' if source else ""
        middle = body if theme == "dark" else f'<div class="fill">{body}</div>'
        self.slides.append((slide_id, title, f'<section class="{theme}">{head}{middle}{foot}<p class="pg"></p></section>'))


def _eyebrow(section: str, text: str, tone: str = "") -> str:
    return f'<div class="head"><div class="eyebrow{(" " + tone) if tone else ""}">{esc(section)}</div><h2>{esc(text)}</h2></div>'


def _capital(text: str) -> str:
    return text[:1].upper() + text[1:]


def _cap(text: str, tone: str = "") -> str:
    return f'<p class="cap{(" " + tone) if tone else ""}">{esc(text)}</p>'


def _stat(big: str, small: str, tone: str = "") -> str:
    return f'<div class="stat{(" " + tone) if tone else ""}"><span class="big">{esc(big)}</span><span class="small">{esc(small)}</span></div>'


def _status_chip(words: str) -> str:
    tone = {"blind": "good", "too small to call blind": "thin"}.get(words, "fair")
    return dg.chip(words, tone)


def _short_licence(text: str) -> str:
    """The name of a licence as a few words: what comes before the address or the explanation that follows it in the record."""
    for stop in (" (", " at ", ", "):
        text = text.split(stop)[0]
    return text


def _rowlab(name: str, says: str, tag: str = "") -> str:
    return f'<div class="rowlab"><b>{esc(name)}</b> <span>{esc(says)}</span>{(" " + tag) if tag else ""}</div>'


# What each of the limits says, in a few words for a slide, in the order of `benchmark.limits` and then the one that this package adds itself.
# The full sentences are on the report page; a test holds each of these to the sentence it stands for.
SHORT_LIMITS = (
    ("map", "Nothing measured here is about CDG itself: every figure comes from other genetic diseases."),
    ("lock", "Only the first look can be blind, and only where it is big enough. Every other figure is an upper limit."),
    ("book", "A list of answers holds only what somebody has written down, so a lead missing from it is not known to be wrong."),
    ("scale", "Most known treatments serve more than one disease, so a list of common treatments does well on its own."),
    ("clock", "The standard was written after the result of version 7 was known, and registered before this version was scored."),
    ("overlap", "Most first-look hits come from three methods. The others together cannot be told from guessing."),
    ("stop", "Some first-look answers are medicines the rules never offer, so no method could find them, and chance still counts them."),
    ("warning", "A review after the score found mistakes. They are listed, not corrected: a list is scored once."),
    ("flask", "Nothing was tested at a bench by this project, and no clinician or glycosylation biochemist has read these lists."),
)
# A word that each of the full sentences contains and that its short form must keep, so that the short form is still about the same thing.
LIMIT_ANCHORS = ("about CDG", "blind", "written down", "common", "version 7", "three methods", "never offer", "review")


def build_slides(facts: dict) -> Slides:
    genes, leads, methods = facts["genes"], facts["leads"], facts["methods"]
    bench, rules, guards, when = facts["benchmark"], facts["rules"], facts["safeguards"], facts["when"]
    cards = {card["method"]: card for card in facts["report"]["cards"]}
    said = verdict.lines(facts)
    constants = bench["constants"]
    top, swap_k = number(constants["top"]), number(constants["slot_swap_k"])
    lift_scale, gap_scale = figures.lift_scale(facts), figures.gap_limits(facts)
    blind = verdict.blind_tracks(facts)
    shown = leads["shown_first_by_method"]
    biggest = max(shown, key=shown.get)
    deck = Slides()

    # ------------------------------------------------------------------------------------------------------------------------------------------------ what this is
    deck.section("What this is")
    if blind:
        first_track = blind[0]
        counts = methods["answers_to_question_one"][BLIND][first_track]
        result = (f"{number(counts.get('better than guessing', 0))} of {number(sum(counts.values()))}",
                  f"methods that can be tested were clearly better than picking at random on the first look at {TRACK_WORDS[first_track]}")
    else:
        result = ("none", "of the lists was big enough to call blind, so every figure is an upper limit")
    deck.add("cover", "Treatment hypotheses for the genes behind CDG", "dark", "", f"""
      <div class="col" style="gap:22px">
        <div class="eyebrow lt">Congenital disorders of glycosylation</div>
        <h1>Treatment hypotheses for the {number(genes['all'])} genes behind CDG</h1>
        <p class="lead" style="color:#DCEAF0;max-width:1400px">Ideas to try at a laboratory bench, each with the reason for it and how often that kind of reasoning has worked on other genetic diseases.</p>
      </div>
      <div class="row" style="gap:22px">
        <div class="dcard f1"><div class="dcnt">{number(genes['with_a_published_record'])}</div><div class="dtxt">genes already have something published for them</div></div>
        <div class="dcard f1"><div class="dcnt">{number(leads['shown_first'])}</div><div class="dtxt">leads are shown first, of {number(leads['all'])} in the tables</div></div>
        <div class="dcard f1"><div class="dcnt">{number(methods['all'])}</div><div class="dtxt">methods propose them, each judged on its own</div></div>
        <div class="dcard f1"><div class="dcnt">{esc(result[0])}</div><div class="dtxt">{esc(result[1])}</div></div>
      </div>
      <div class="cover-foot"><b>For non-commercial research use only.</b> Every lead is a hypothesis for a laboratory, never a clinical recommendation.
      Nothing here was tested at a bench by this project.
      <div class="credit">{credit()}</div></div>
    """)

    example = f"""
      <div class="mock">
        <div class="mock-h"><span class="rank">1</span><b>A medicine or a nutrient</b><span class="tag tag-soft">the method's short name</span></div>
        <div class="mock-p">Proposing method's performance: {figures.tag('better than guessing')}</div>
        <div class="mock-w">The reason it was proposed, in one sentence.</div>
      </div>"""
    nots = "".join(f'<div class="not">{dg.icon("x")}<span>{esc(text)}</span></div>' for text in (
        "Not a treatment, a dose or advice.", "Not the chance that it works.", "Not measured on CDG: every figure comes from other diseases."))
    deck.add("what-a-lead-is", "What a lead is, and what it is not", "light",
             _eyebrow("What this is", "A lead is a thing to try at a bench, with a reason attached"), f"""
      {dg.flow([dg.node("gene", "A gene behind CDG", "one of the genes in the lists"),
                dg.node("gear", "A method reasons about it", "each method is judged on its own"),
                dg.node("flask", "A lead", "a medicine or a nutrient to try, and why")])}
      <div class="row" style="gap:36px;align-items:stretch">
        <div class="col f1" style="gap:10px">{example}{_cap("What a lead looks like on a gene page.", "muted")}</div>
        <div class="col f1" style="gap:14px;justify-content:center">{nots}</div>
      </div>
    """)

    candidates = leads["all"] + leads["removed_by_a_rule"]
    steps = parts.funnel([
        ("Candidates the methods proposed", candidates, number(candidates), ""),
        ("Removed by a rule", leads["removed_by_a_rule"], number(leads["removed_by_a_rule"]), "neg"),
        ("Leads in the published tables", leads["all"], number(leads["all"]), ""),
        ("Shown first on a gene page", leads["shown_first"], number(leads["shown_first"]), ""),
    ])
    deck.add("how-leads-are-made", "How the leads are made", "light",
             _eyebrow("What this is", "From the methods to what a reader sees first"), f"""
      {dg.flow([dg.node("gear", f"{number(methods['all'])} methods", "each proposes on its own"),
                dg.node("funnel", f"{number(rules['all'])} rules", "remove, lower or flag a candidate"),
                dg.node("book", "Gene pages", "the best leads first")])}
      <div class="card">{steps}</div>
      {_cap("A cap decides only what is seen first. Every lead that survived the rules is in the published tables.", "muted")}
    """)

    rows = []
    for card in facts["report"]["cards"]:
        if card["can_be_tested"]:
            tags = "".join(f'<div class="cell">{figures.tag(card["headline"][track]["figures"]["label"])}</div>' for track in TRACKS)
        else:
            tags = "".join(f'<div class="cell">{figures.tag("cannot be tested")}</div>' for _ in TRACKS)
        rows.append(f'<div class="cell name"><b>{esc(card["title"])}</b><span class="kind">{esc(card["short"])}</span></div>{tags}')
    heads = "".join(f'<div class="h">{esc(parts.TRACK_SHORT[track])}</div>' for track in TRACKS)
    deck.add("methods", f"The {methods['all']} methods", "light",
             _eyebrow("What this is", f"{number(methods['all'])} ways of proposing something, each judged on its own"), f"""
      <div class="mx"><div class="h">Method, and the short name it carries on a lead</div>{heads}{''.join(rows)}</div>
    """, source="Each tag is the proposing method's performance on other genetic diseases, set against picking at random. The slides after next say how to read it.")

    spread_of = parts.funnel([(cards[method]["title"], count, f"{number(count)} leads", "") for method, count in sorted(shown.items(), key=lambda pair: -pair[1])])
    deck.add("where-leads-come-from", "Where the leads a reader sees come from", "light",
             _eyebrow("What this is", "One method makes most of the leads shown first", "neg"), f"""
      <div class="card">{spread_of}</div>
      {_cap(f"{percent(shown[biggest] / leads['shown_first'])} of the leads shown first ({number(shown[biggest])} of {number(leads['shown_first'])}) come from one method: {cards[biggest]['title'][:1].lower() + cards[biggest]['title'][1:]}. "
            "Every lead says which method made it, and the report says how well that method does.")}
    """)

    def band(position: int, glyph: str, title: str, says: str, tone: str) -> str:
        return f'<div class="band {tone}"><span class="bn">{position}</span>{dg.icon(glyph)}<div><b>{esc(title)}</b><span class="say">{esc(says)}</span></div></div>'

    deck.add("order", "The order on a gene page", "light",
             _eyebrow("What this is", "The order on a gene page: what is known comes first"), f"""
      <div class="col" style="gap:14px">
        {band(1, "book", "Already published for this gene", "papers and trials, with the source beside each", "ok")}
        {band(2, "check", "The main list", f"kinds of lead clearly better than guessing; the first {number(leads['most_in_the_main_list'])} are open", "blue")}
        {band(3, "list", "Reports of symptom relief", "seen in patients, aimed at a symptom and kept apart", "grey")}
        {band(4, "dice", "Exploratory leads", f"grouped by method, the best {number(leads['most_from_each_exploratory_method'])} of each; all of them are in the tables", "amber")}
        {band(5, "stop", "Tried without benefit, or to avoid", "listed in full, and never proposed", "rust")}
      </div>
    """)

    # ------------------------------------------------------------------------------------------------------------------------------------------------ how it was judged
    deck.section("How it was judged")
    deck.add("how-tested", "How it was tested", "light",
             _eyebrow("How it was judged", "Written down after version 7, frozen first, scored once"), f"""
      {dg.timeline([("book", "Version 7 was scored", "its comparison was judged too strict", ""),
                    ("pencil", "A new standard was written", "two questions for each method", ""),
                    ("lock", "Every method and rule was frozen", f"{when['frozen_on']} (UTC)", "warm"),
                    ("eye", "A new list of answers was built", "after the freeze, never opened before", ""),
                    ("check", "Everything was scored once", f"{when['scored_on']} (UTC)", "good")])}
      {_cap("After the freeze nothing that decides a score could change, and the standard says openly that it came second.")}
    """)

    total_answers = sum(found["answer_key"]["answers"] for found in bench["lists"].values())

    def list_card(family: str, glyph: str, name: str, says: str) -> str:
        key = bench["lists"][family]["answer_key"]
        lines = "".join(
            f'<div class="ln"><span class="tn">{esc(parts.TRACK_SHORT[track])}</span><b>{number(key["genes"][track])} genes, {number(key["disease_groups"][track])} groups</b>'
            f'{_status_chip(parts.status_words(family, bench["headline"][family][track]))}</div>' for track in TRACKS)
        return (f'<div class="card listcard">{dg.icon(glyph, "lg")}<h3>{esc(name)}</h3><p class="says">{esc(says)}</p>'
                f'<p class="made">From {esc(parts.sources_line(family))}</p>'
                f'<p class="figs">{number(key["answers"])} answers</p>{lines}</div>')

    deck.add("what-an-answer-is", "What an answer is, and where it comes from", "light",
             _eyebrow("How it was judged", "Every answer is a gene behind another disease, with a recorded treatment"), f"""
      {dg.flow([dg.node("book", "A published source", "a review, a label or a table of medicines and diseases"),
                dg.node("gene", "A gene", "behind another disease, never a CDG gene", "warm"),
                dg.node("eye", "A method is shown", "the gene, and never the treatment"),
                dg.node("check", "Its leads are counted", "as right where they include that treatment", "good")])}
      {_cap("So a figure says how often a kind of reasoning was right where the answer was already written down. It does not say how often it is right for CDG.")}
    """)

    deck.add("measured-against", "What it was measured against", "light",
             _eyebrow("How it was judged", f"{number(total_answers)} recorded answers, all for other diseases, on three kinds of list"), f"""
      <div class="grid3">
        {list_card("development", "pencil", "Built on", "The list the methods were built on")}
        {list_card("seen_before", "eye", "Seen before", "Lists opened in earlier versions")}
        {list_card(BLIND, "lock", "First look", "Built after the freeze, never opened before")}
      </div>
      {_cap("Only the first look can be blind. The methods may have been shaped to the others, so every figure on them is an upper limit.")}
      {_cap(parts.WHAT_A_DISEASE_GROUP_IS, "muted")}
    """)

    deck.add("two-questions", "The two questions", "light",
             _eyebrow("How it was judged", "Every method is asked two questions"), f"""
      <div class="grid2">
        <div class="card q">{dg.icon("dice", "lg")}<h3>One: is it better than picking at random?</h3>
          <p class="body">Of the leads it showed for other diseases, how many turned out to be known treatments, against picking the same number at random.</p></div>
        <div class="card q">{dg.icon("overlap", "lg")}<h3>Two: does it add anything a plain list of common treatments lacks?</h3>
          <p class="body">Give {esc(swap_k)} of that list's first {esc(top)} places to the method's best {esc(swap_k)}: do more genes gain a known treatment?
          And does it find a known treatment that only one disease uses, which a common list cannot hold?</p></div>
      </div>
      {_cap("Neither question removes a method. The answers only decide where its leads sit. How each is counted is on the last slides.", "muted")}
    """)

    meaning = {
        "better than guessing": "The whole range is above picking at random.",
        "not distinguishable from guessing": "The range crosses picking at random, so it could be chance.",
        "worse than guessing": "The whole range is below picking at random.",
        "too few to tell": f"Fewer than {number(constants['enough_leads'])} leads, or fewer than {number(constants['enough_groups'])} disease groups, so no dot is drawn.",
        "cannot be tested": "The method cannot be counted this way.",
    }
    key = [(label, *parts.label_tag(label, report_card.LABEL_TAG), meaning[label]) for label in dg.KEY_POSITIONS]
    deck.add("tags", "How to read a tag", "light",
             _eyebrow("How it was judged", "A tag is the proposing method's performance"), f"""
      <div class="card">{dg.key_rows(key)}</div>
      {_cap("The dashed line is picking at random. The line around a dot is the range the counts allow. A tag describes the method, and never one lead.")}
    """)

    # ------------------------------------------------------------------------------------------------------------------------------------------------ how well it works
    deck.section("How well it works")
    for track in blind:
        held = bench["headline"][BLIND][track]
        found = held["together"]
        tells, label = found["enough_to_tell"], found["label"]
        better = tells and label == "better than guessing"
        # The title says what the label says, as the sentence of the verdict does, and a figure that cannot be told is not drawn.
        if not tells:
            title_of_it = f"On {TRACK_WORDS[track]}, the methods together had too few leads to tell"
        elif better:
            title_of_it = f"On {TRACK_WORDS[track]}, {times(found['lift'])} as often as picking at random"
        else:
            title_of_it = f"On {TRACK_WORDS[track]}, the methods together were {label}"
        counted = f"{number(found['hits'])} of {number(found['leads'])} leads, from {number(found['groups'])} disease groups, counted on the first look."
        overlapping = bool(report_card.methods_that_overlap(facts["report"]["cards"], BLIND, track))
        said_overlap = (" " + parts.OVERLAP_NOTE) if overlapping else ""
        if tells:
            per_thousand = lambda share: round(1000 * share)  # noqa: E731
            methods_grid = dg.grid_of_squares(1000, per_thousand(found["rate"]), columns=40, cell=12, gap=3)
            chance_grid = dg.grid_of_squares(1000, per_thousand(found["chance_rate"]), columns=40, cell=12, gap=3)
            stats = _stat(parts.times_range(found["lift_low"], found["lift_high"]), "times as often as picking at random: the range the counts allow", "good" if better else "")
            if found["rate"]:
                stats += _stat(f"1 in {number(round(1 / found['rate']))}", "of the leads was a known treatment: still a low rate in plain terms")
            body = f"""
        <div class="row" style="gap:24px;align-items:stretch">
          <div class="card pictcard f1">{methods_grid}<p class="cap">The methods' leads: about {number(per_thousand(found['rate']))} in every thousand were known treatments</p></div>
          <div class="card pictcard f1">{chance_grid}<p class="cap">Picking at random: about {number(per_thousand(found['chance_rate']))} in every thousand</p></div>
          <div class="statcol">{stats}{dg.chip('blind', 'good')}{dg.chip(parts.OVERLAP_TAG, 'flag') if overlapping else ''}</div>
        </div>"""
            source = counted + " Each square stands for a thousandth of the leads." + said_overlap
        else:
            body = f'<div class="card"><p class="strong">{number(found["hits"])} of {number(found["leads"])} leads were known treatments.</p>{_cap("That is too few to tell, so no rate is given.", "muted")}</div>'
            source = counted + said_overlap
        deck.add(f"question-one-{track}", f"Question one on {TRACK_WORDS[track]}", "light",
                 _eyebrow("How well it works", title_of_it, "" if better else "neg"), body, source=source)

        for family, rows_of in figures.method_groups(facts, track).items():
            status = parts.status_words(family, bench["headline"][family][track])
            tone = "" if status == "blind" else "neg"
            deck.add(f"methods-{track}-{family.replace('_', '-')}", f"Each method on {TRACK_WORDS[track]}, counted on {parts.FAMILY_WORDS[family]}", "light",
                     _eyebrow("How well it works", f"Each method on {TRACK_WORDS[track]}, counted on {parts.FAMILY_WORDS[family]} ({status})", tone), f"""
          <div class="card">{parts.lift_plot(rows_of, scale=lift_scale, right_heading="What the counts are", legend=False, note="")}</div>
          {_cap("A line that crosses the dashed line could be chance." + ("" if family == BLIND else " Every figure on this list is an upper limit.")
                + (" " + parts.OVERLAP_NOTE if any(row["caution"] for row in rows_of) else ""), "muted")}
        """, source=verdict.question_one_counts(facts, family, track))

        swap, particular, ours = found["slot_swap"], found["particular"], held["common"]["particular"]
        stands = verdict.how_it_stands(swap)
        said_title = {"ahead": "a clear gain", "none": "no clear gain", "behind": "a loss"}[stands]
        deck.add(f"question-two-swap-{track}", f"Question two, the swap, on {TRACK_WORDS[track]}", "light",
                 _eyebrow("How well it works", f"On {TRACK_WORDS[track]}, swapping in the methods' best {swap_k} leads: {said_title}", "" if stands == "ahead" else "neg"), f"""
        <div class="col" style="gap:16px">
          {_rowlab("Every method together", f"{number(swap['genes'])} genes, one square for each", figures.swap_tag(stands))}
          {dg.squares_two(swap['genes'], swap['gained'], swap['lost'])}
          {dg.key_squares([("gain", "gained a known treatment"), ("lost", "lost one"), ("", "no change")])}
        </div>
        <div class="statrow">
          {_stat(signed_share(swap['net_share'], exact=True), 'the net change in genes with a known treatment')}
          {_stat(parts.signed_range(swap['low'], swap['high']).removesuffix(' points'), 'points: the range the counts allow')}
          {_stat(points(swap['smallest_gap_detectable']), 'the smallest gap this many genes could have shown')}
        </div>
      """, source=f"The last {swap_k} of the common list's first {top} places for each gene went to the methods' best {swap_k} leads. {_capital(parts.swap_counts(swap))}.")

        found_some = verdict.particular_stands(particular)
        deck.add(f"question-two-particular-{track}", f"Question two, answers only one disease uses, on {TRACK_WORDS[track]}", "light",
                 _eyebrow("How well it works", f"On {TRACK_WORDS[track]}, the methods " + ("found some answers that a common list cannot hold" if found_some == "found" else "could not be shown to find answers that a common list cannot hold"),
                          "" if found_some == "found" else "neg"), f"""
        <div class="col" style="gap:16px">
          {_rowlab("Every method together", f"{number(particular['found'])} of {number(particular['genes'])} genes had it in the first {top} leads", figures.particular_tag(found_some))}
          {dg.squares_row(particular['genes'], particular['found'])}
          {_rowlab("A list of common treatments", f"{number(ours['found'])} of {number(ours['genes'])}: it cannot hold an answer that no other disease uses")}
          {dg.squares_row(ours['genes'], ours['found'])}
        </div>
        <div class="statrow">
          {_stat(percent(particular['share']), "of these genes had their disease's own known treatment among the methods' first leads")}
          {_stat(f"{percent(particular['low'])} to {percent(particular['high'])}", 'the range the counts allow')}
          {_stat(points(particular['smallest_gap_detectable']), 'the smallest gap this many genes could have shown')}
        </div>
      """, source=f"These are the genes whose known treatment is used by no other disease group: {number(particular['genes'])} genes from {number(particular['groups'])} disease groups.")

    for track in said["too_small"]:
        floor = bench["headline"][BLIND][track]["floor"]
        deck.add(f"too-small-{track}", f"Why nothing on {TRACK_WORDS[track]} is called blind", "light",
                 _eyebrow("How well it works", f"On {TRACK_WORDS[track]} the first look is too small to call blind", "neg"), f"""
        <div class="card">
          {dg.gauge("Genes", floor['genes'], floor['needs_genes'], f"{number(floor['genes'])} of the {number(floor['needs_genes'])} needed")}
          {dg.gauge("Disease groups", floor['groups'], floor['needs_groups'], f"{number(floor['groups'])} of the {number(floor['needs_groups'])} needed")}
        </div>
        <div class="card">{parts.lift_plot(figures.together_rows(facts, track), scale=lift_scale, right_heading="What the counts are", legend=False, note="")}</div>
        {_cap("So the figures here are counted on lists that were seen before. They are upper limits, and none of them is blind."
              + (" " + parts.OVERLAP_NOTE if any(row["caution"] for row in figures.together_rows(facts, track)) else ""), "muted")}
      """, source=verdict.question_one_counts(facts, "seen_before", track))

    if said["standout"] or "silent" in said:
        blocks = []
        standout_methods = set()
        for track in said["standout"]:
            found = methods["standing"][BLIND][track]
            standout_methods.add(found["method"])
            blocks.append(f"""
          <div class="card ok-left"><h3>The highest figure, on {TRACK_WORDS[track]}</h3>
            <p class="strong">{esc(verdict.title_of(facts, found['method']))}</p>
            <div class="statrow tight">{_stat(f"{number(found['hits'])} of {number(found['leads'])}", 'leads were known treatments')}
              {_stat(times(found['lift']), f"as often as chance, from {times(found['lift_low'])} to {times(found['lift_high'])}")}</div></div>
          <div class="card warn-left"><h3>But it rests on few disease groups</h3>
            <div class="statrow tight">{_stat(number(found['groups']), 'disease groups carry it')}
              {_stat(percent(found['group_balanced']), 'when every group weighs the same')}
              {_stat(percent(found['low']), 'the low end of the range')}</div></div>""")
        extra = []
        if "silent" in said:
            names = methods["that_speak_for_no_cdg_gene"]
            of = facts["report"]["cards"][0]["of_cdg_genes"]
            both = " and ".join(f'"{verdict.title_of(facts, name)}"' for name in names)
            tie = f' <b>{esc("The method with the highest figure is one of them.")}</b>' if standout_methods & set(names) else ""
            extra.append(f'<div class="card warn-left"><h3>Nothing for the CDG genes</h3><p class="sm">{esc(both)}: no lead for any of the {number(of)} genes behind CDG, '
                         f"so what they scored on other diseases says nothing about CDG.{tie}</p></div>")
        deck.add("highest-figure", "The highest figure, and what to read beside it", "light",
                 _eyebrow("How well it works", "One figure stands out, and what to read beside it" if said["standout"] else "What to read beside the figures", "neg"), f"""
        <div class="grid2">{''.join(blocks)}</div>
        <div class="grid2">{''.join(extra)}</div>
      """, source="Every figure on the other lists is an upper limit.")

    if said["flagged"]:
        cards = []
        for card, track, entries in verdict.overlaps(facts):      # the same list the sentences are made from, so that no method or track is left out
            bars = "".join(f'<div class="ovl"><span>{esc(entry["resource"])}</span><span class="track"><span class="bar" style="width:{100.0 * parts.share_of_answers(entry):.1f}%"></span></span>'
                           f'<b>{number(entry["answers_from_it"])} of {number(entry["answers"])}</b></div>' for entry in entries)
            cards.append(f'<div class="card warn-left"><h3>{esc(card["title"])}</h3><p class="sm muted">On {esc(TRACK_WORDS[track])}, the known treatments on the first look that also come from a source it reads:</p>{bars}</div>')
        deck.add("overlap", "Where what a method reads meets the answers", "light",
                 _eyebrow("How well it works", "Some answers come from sources a method reads", "neg"), f"""
        <div class="grid2">{''.join(cards)}</div>
        {_cap("Where a method reads the same source as an answer, some of what it finds there it may have been given.", "muted")}
      """, source="Every figure for a method that reads one of these sources is an upper limit.")

    cdg = facts["report"]["cards"][0]["cdg_check"]
    cdg_size = min(dg.fitted(cdg[track]["genes"], 780, 6, 40) for track in TRACKS)

    def cdg_card(track: str) -> str:
        check = cdg[track]
        return (f'<div class="card"><h3>Genes with a published {parts.TRACK_NOUN[track]}: was it in the first {esc(top)} leads?</h3>'
                f'{_rowlab("Every method together", f"{number(check['every_method_together_genes_with_one'])} of {number(check['genes'])}")}'
                f'{dg.squares_row(check["genes"], check["every_method_together_genes_with_one"], size=cdg_size, gap=6)}'
                f'{_rowlab("A list of common treatments", f"{number(check['common_list_genes_with_one'])} of {number(check['genes'])}")}'
                f'{dg.squares_row(check["genes"], check["common_list_genes_with_one"], size=cdg_size, gap=6)}</div>')

    deck.add("cdg-records", "What the published records of the CDG genes say", "light",
             _eyebrow("How well it works", "The only records about CDG itself, and not blind", "neg"), f"""
      <div class="grid2">{''.join(cdg_card(track) for track in TRACKS)}</div>
      {_cap("One square for each gene with a published record. These records are few, and some of the rules were written after they were read, so this shows what the gene pages would have said and does not predict a gene nobody has written about.", "muted")}
    """)

    def cell(tag: str, words: str, line: str, status: str) -> str:
        return f'<div class="card sc"><div>{tag}</div><p class="strong">{esc(words)}</p><p class="sm muted">{esc(line)}</p>{_status_chip(status)}</div>'

    first, seen = bench["headline"][BLIND], bench["headline"]["seen_before"]

    def first_or_seen(track: str) -> tuple[dict, str]:
        """The most trusted list that can be called blind on a track, and otherwise the lists seen before, which is then said to be an upper limit."""
        if first[track]["can_be_called_blind"]:
            return first[track], "blind"
        return seen[track], "an upper limit"

    questions = (("dice", "Is it better than picking at random?"), ("overlap", "Does swapping in its best leads help a list of common treatments?"),
                 ("target", "Does it find what a list of common treatments cannot?"))
    rows_of_cells = []
    for number_of, (glyph, name) in enumerate(questions):
        cells = []
        for track in TRACKS:
            held, status = first_or_seen(track)
            found = held["together"]
            if number_of == 0:
                said_of_it = f"{times(found['lift'])} as often as picking at random" if found["enough_to_tell"] else "too few leads to tell"
                cells.append(cell(figures.tag(found["label"]), said_of_it, f"{number(found['hits'])} of {number(found['leads'])} leads were known treatments", status))
            elif number_of == 1:
                swap = found["slot_swap"]
                cells.append(cell(figures.swap_tag(verdict.how_it_stands(swap)), f"{signed_share(swap['net_share'], exact=True)} net", parts.swap_counts(swap), status))
            else:
                particular = found["particular"]
                cells.append(cell(figures.particular_tag(verdict.particular_stands(particular)), f"{number(particular['found'])} of {number(particular['genes'])} genes",
                                  "had a known treatment that only one disease uses; a common list has none", status))
        rows_of_cells.append(f'<div class="scrow"><div class="sq-q">{dg.icon(glyph, "lg")}<b>{esc(name)}</b></div>{"".join(cells)}</div>')
    deck.add("verdict", "What the result says, in one picture", "light",
             _eyebrow("How well it works", "The result in one picture"), f"""
      <div class="scrow head"><div></div>{''.join(f'<b>{esc(_capital(TRACK_WORDS[track]))}</b>' for track in TRACKS)}</div>
      {''.join(rows_of_cells)}
    """, source=verdict.upper_limits_short(facts))

    # ------------------------------------------------------------------------------------------------------------------------------------------------ safeguards
    deck.section("Safeguards")
    deck.add("never-proposed", "What is never proposed", "light",
             _eyebrow("Safeguards", "Recorded as tried without benefit, harmful, or to be avoided"), f"""
      {dg.boxes([dg.node("stop", "pairs of a gene and an intervention are on that list", "", "warm", figure=number(guards['pairs'])),
                 dg.node("gene", "genes have a pair on that list", "", "", figure=number(guards['genes'])),
                 dg.node("x", "of the pairs are things a method could otherwise have proposed", "none is ever shown", "warm", figure=number(guards['a_method_could_have_proposed']))])}
      <div class="col" style="gap:12px">
        {dg.squares_row(guards['pairs'], guards['a_method_could_have_proposed'], tone="stop")}
        {dg.key_squares([("on stop", "a pair a method could otherwise have proposed"), ("", "a pair no method would have proposed anyway")])}
      </div>
      {_cap(guards['limit'], "muted")}
    """)

    removals = sorted(rules["removals_by_rule"].items(), key=lambda pair: -pair[1])[:6]
    names = {row["rule"]: row["name"] for row in _register()}
    bars = parts.funnel([(names.get(rule, rule), count, number(count), "neg") for rule, count in removals])
    deck.add("graded-not-deleted", "Graded, not deleted", "light",
             _eyebrow("Safeguards", f"{number(rules['all'])} rules decide what becomes of a candidate, and nothing else does"), f"""
      {dg.boxes([dg.node("x", "remove the candidate", "only for harm, a known artefact or when nobody can obtain it", "warm", figure=number(rules['that_remove'])),
                 dg.node("down", "lower it", "it stays visible one grade down, with the reason", "", figure=number(rules['that_lower'])),
                 dg.node("flag", "mark it", "a caution is printed on every lead it touches", "", figure=number(rules['that_mark']))])}
      <div class="card"><h3>What the removals took out</h3>{bars}</div>
      {_cap(f"{number(rules['written_after_seeing_a_known_answer'])} of the {number(rules['all'])} rules were written after somebody had seen a known treatment, so each says so in the published register, and the methods are not credited for what they produce.", "muted")}
    """, source=f"{number(leads['removed_by_a_rule'])} candidates were removed in all, and each removal is in a published table with the rule that made it.")

    # ------------------------------------------------------------------------------------------------------------------------------------------------ limits, sources and the bench
    deck.section("Limits and the bench")
    full = list(bench["limits"])
    tiles = "".join(f'<div class="tile lim">{dg.icon(glyph)}<span>{esc(text)}</span></div>' for glyph, text in SHORT_LIMITS)
    deck.add("limits", "What this cannot tell you", "light",
             _eyebrow("Limits and the bench", f"{number(len(SHORT_LIMITS))} limits that no number here gets around", "neg"), f"""
      <div class="tilegrid two">{tiles}</div>
    """, source=f"The full wording of the first {number(len(full))} is on the report page.")

    credits = facts["credits"]
    hpo = credits["hpo"]
    sources = "".join(
        f'<div class="tile src-t"><b>{esc(credits[key]["source"].split(",")[0])}</b><span class="say">taken on {esc(facts_module.on(credits[key]["retrieved"]))}</span>'
        f'{dg.chip(_short_licence(credits[key]["licence"]), "fair")}</div>' for key in ("drugcentral", "medic", "orphanet", "mondo", "hgnc"))
    deck.add("sources", "What this builds on", "light",
             _eyebrow("Limits and the bench", "Sources, and what their licences ask to be shown"), f"""
      <div class="tilegrid five">{sources}</div>
      <div class="tile src-t hpo"><b>Human Phenotype Ontology</b><span class="say">{esc(hpo["statement"])}</span><span class="say">{esc(hpo["citation"])}</span></div>
      {_cap("The full licence of each source, and the other databases that were read, are on the report page.", "muted")}
    """, source=f"Each source was taken on {facts_module.on(hpo['retrieved'])}; the record of where each file came from is published with the inputs.")

    deck.add("at-the-bench", "Using it at a bench", "dark", "", f"""
      <div class="col" style="gap:18px">
        <div class="eyebrow lt">Limits and the bench</div>
        <h2>From a list on a screen to an experiment worth running</h2>
      </div>
      <div class="row" style="gap:20px">
        <div class="dcard f1">{dg.icon("book", "lg")}<div class="dtxt"><b>Read what is published first</b></div><div class="dcap">Then the list of what was tried or must be avoided.</div></div>
        <div class="dcard f1">{dg.icon("gene", "lg")}<div class="dtxt"><b>Match the lead to the allele</b></div><div class="dcap">Some leads need an enzyme with some activity left.</div></div>
        <div class="dcard f1">{dg.icon("target", "lg")}<div class="dtxt"><b>Take the figure for what it is</b></div><div class="dcap">How often that kind of reasoning worked elsewhere, and not the chance it works here.</div></div>
        <div class="dcard f1">{dg.icon("warning", "lg")}<div class="dtxt"><b>Check the cautions on the row</b></div><div class="dcap">A lowered or flagged lead says why.</div></div>
      </div>
      <div class="row" style="gap:18px;align-items:center">
        <a class="cta" href="explorer.html">Open the genes</a>
        <a class="cta sec" href="benchmark.html">See how well it works, in counts</a>
        <a class="cta sec" href="index.html">Start page: look up a gene</a>
      </div>
      <div class="cover-foot"><b>For non-commercial research use only.</b> Every lead is a hypothesis for laboratory evaluation and never a clinical recommendation.
      No dose, route or schedule is given or implied anywhere.
      <div class="credit">{credit()}</div></div>
    """)

    # ------------------------------------------------------------------------------------------------------------------------------------------------ for experts
    deck.section("For experts")
    deck.add("how-counted", "How a figure is counted", "light",
             _eyebrow("For experts", "How a figure is counted"), f"""
      {dg.flow([dg.node("list", "Every lead shown for a test gene", "nothing dropped and no cap"),
                dg.node("check", "Is it a known treatment?", "the gene's own disease group is held out"),
                dg.node("target", "The share that were", "the base rate of that kind of lead"),
                dg.node("dice", f"Resample whole disease groups {number(constants['draws'])} times", f"the middle {number(constants['range_percent'])}% of the draws is the range"),
                dg.node("scale", "Divide by chance", "answers per gene over the catalogue: how many times as often")])}
      {_cap(f"Fewer than {number(constants['enough_leads'])} leads, or fewer than {number(constants['enough_groups'])} disease groups, is shown as too few to tell, with no rate, range or dot. Two genes of one disorder are not two independent facts, which is why whole groups are resampled.", "muted")}
    """, source=f"The resampling is fixed by one seed, {constants['seed']}, so that a run can be repeated exactly.")

    deck.add("how-asked", "How question two is asked", "light",
             _eyebrow("For experts", "How question two is asked"), f"""
      <div class="col" style="gap:14px">
        {_rowlab("The common list", f"its first {top} leads for a gene")}
        {dg.slots(constants['top'], 0)}
        {_rowlab("The swap", f"the last {swap_k} places go to the method's best {swap_k} that are not already there")}
        {dg.slots(constants['top'], constants['slot_swap_k'])}
      </div>
      {_cap(f"The swap counts the genes that gain a known treatment against those that lose one, with a range from resampling disease groups. The second measure counts the genes whose known treatment is used by no other disease group "
            f"and asks how many have it in the method's first {top}. Beside every comparison is the smallest gap the data could have shown, at {number(constants['power_percent'])}% power: "
            "a result of no clear difference from a test that could not have seen the gap that matters says nothing about the method.", "muted")}
    """)

    for track in blind:
        deck.add(f"question-two-lists-{track}", f"The swap on every kind of list, on {TRACK_WORDS[track]}", "light",
                 _eyebrow("For experts", f"The swap on every kind of list, on {TRACK_WORDS[track]}"), f"""
        <div class="card">{parts.gap_plot(figures.gap_rows(facts, track), scale=gap_scale, top=constants['top'])}</div>
        {_cap("Each row is the same swap counted on one kind of list. How often chance alone would do as much comes from a sign-flip test across disease groups. It is printed as context and decides nothing.", "muted")}
      """, source=f"The last {swap_k} of the common list's first {top} places for each gene go to the method's best {swap_k} that are not already there.")

        held = bench["headline"][BLIND][track]
        methods_first, common_first = held["together"]["in_the_first_ten"], held["common"]["in_the_first_ten"]
        against = held["together"]["against_the_common_list"]
        deck.add(f"plain-comparison-{track}", f"The comparison version 7 made, on {TRACK_WORDS[track]}", "light",
                 _eyebrow("For experts", f"The comparison version 7 made, kept as context, on {TRACK_WORDS[track]}"), f"""
        <div class="col" style="gap:16px">
          {_rowlab("Every method together", f"{number(methods_first['genes_with_one'])} of {number(methods_first['genes'])} genes have a known treatment in the first {top} leads")}
          {dg.squares_row(methods_first['genes'], methods_first['genes_with_one'])}
          {_rowlab("A list of common treatments", f"{number(common_first['genes_with_one'])} of {number(common_first['genes'])} genes")}
          {dg.squares_row(common_first['genes'], common_first['genes_with_one'])}
        </div>
        <div class="statrow">
          {_stat(signed_share(against['difference'], exact=True), 'the gap between them')}
          {_stat(parts.signed_range(against['low'], against['high']).removesuffix(' points'), 'points: the range the counts allow')}
          {_stat(parts.one_in(against['p']), 'how often chance alone would make a gap this large')}
        </div>
      """, source="One square for each gene tested. A filled square is a gene with a known treatment among the first leads. This comparison is context and decides nothing.")
    return deck


def _register() -> list[dict]:
    return tables.read_rows("rule_register")
