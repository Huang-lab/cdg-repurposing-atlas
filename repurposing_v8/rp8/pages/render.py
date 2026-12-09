#!/usr/bin/env python3
"""The four pages: where to start, the genes, how well it works, and the slides.

Every figure comes from `outputs/facts/facts.json`, and every headline figure is printed with the sentence that says what limits it, immediately after it.
A number without its limit is the thing this package most wants to avoid putting in front of a reader.

This file builds the two pages that are read straight through. The gene browser and the slides are large enough to be worth their own files, and the sentences that tell the result are made once, in `verdict.py`,
so that the start page, the report card and the slides cannot tell it three ways.
"""
from __future__ import annotations

import json

from .. import io, paths
from ..benchmark import report_card
from ..tables import build as tables
from . import deck, explorer, figures, parts, verdict
from .figures import tag as _tag
from .parts import TRACK_WORDS, percent, points, times
from .shell import esc, number, page

TRACKS = report_card.TRACKS
FAMILIES = report_card.FAMILIES
BLIND = verdict.BLIND
TIERS = ("one", "two or three", "four or more")


def _facts() -> dict:
    return json.loads(paths.FACTS_FILE.read_text(encoding="utf-8"))


def _capital(text: str) -> str:
    return text[:1].upper() + text[1:]


def _table_links(facts: dict) -> str:
    """The published tables, named by what is in them and never by the name of the file; a table in parts has one link for each part."""
    items = []
    for entry in facts["tables"]:
        says, files, rows = parts.TABLE_SAYS[entry["name"]], entry["files"], entry["rows"]
        if len(files) == 1:
            items.append(f'<li><a href="tables/{esc(files[0])}" download>{esc(_capital(says))}</a> <span class="muted">({number(rows)} rows)</span></li>')
        else:
            links = ", ".join(f'<a href="tables/{esc(name)}" download>part {number(i)} of {number(len(files))}</a>' for i, name in enumerate(files, 1))
            items.append(f'<li><span>{esc(_capital(says))}: <span class="parts">{links}</span></span> <span class="muted">({number(rows)} rows)</span></li>')
    return '<ul class="dl-list">' + "".join(items) + "</ul>"


# ----------------------------------------------------------------------------------------------- where to start
def _verdict_card(facts: dict) -> str:
    """The result in a few plain sentences, each one a statement of `verdict.py`, with what limits it in the sentence beside it."""
    said = verdict.lines(facts)
    items = []
    for track in said["together"]:
        items.append(f"<li><b>The methods together, on the one list nobody had seen.</b> {esc(said['together'][track])}</li>")
        items.append(f"<li><b>Against a plain list of common treatments.</b> {esc(said['adds_to_the_common_list'][track])}</li>")
        if track in said["standout"]:
            items.append(f"<li><b>The highest figure.</b> {esc(said['standout'][track])}</li>")
    for track in said["too_small"]:
        items.append(f"<li><b>Nutrients.</b> {esc(said['too_small'][track])}</li>")
    for line in said["flagged"]:
        items.append(f"<li><b>A possible overlap with the answers.</b> {esc(line)}</li>")
    items.append(f"<li><b>Every other list.</b> {esc(said['upper_limits'])}</li>")
    items.append(f"<li><b>The published records of the CDG genes.</b> {esc(said['published_records'])}</li>")
    if "silent" in said:
        items.append(f"<li><b>Methods that say nothing about CDG.</b> {esc(said['silent'])}</li>")
    counts = " ".join(said["counts_of_the_labels"].values())
    return f"""
<section class="card trust" aria-labelledby="test-h">
  <h2 id="test-h">How well this works, in plain words</h2>
  <p>{esc(said['standard'])}</p>
  <ul class="clean">{''.join(items)}</ul>
  <p class="small muted" style="margin-top:10px">{esc(counts)} {esc(facts['benchmark']['limit'])}</p>
  <p style="margin-top:12px"><a class="btn primary" href="benchmark.html">See what every method did, in counts</a></p>
</section>
"""


def landing(facts: dict) -> str:
    genes, leads, rules, guards, records = facts["genes"], facts["leads"], facts["rules"], facts["safeguards"], facts["records"]
    options = "".join(f'<option value="{esc(row["gene"])}">' for row in tables.read_rows("gene_summary"))
    examples = "".join(f'<a class="chip" href="explorer.html#/gene/{esc(gene)}">{esc(gene)}</a> ' for gene in parts.EXAMPLE_GENES)
    outside = records["published_outside_the_lists"] + records["symptom_reports_outside_the_lists"]

    body = f"""
<div class="starttop">
  <section class="card accent-left findgene" aria-labelledby="find-h">
    <h2 id="find-h">Look up a gene</h2>
    <p class="muted">Type the gene behind the disorder you are reading about, and open its page.</p>
    <div class="row">
      <label class="sr-only" for="gene">Gene name, from the {esc(number(genes["all"]))} genes behind these disorders</label>
      <input id="gene" list="genes" type="search" placeholder="for example PMM2, MPI or PGM1" autocomplete="off" enterkeyhint="go">
      <a class="btn primary" id="go" href="explorer.html">Open the gene</a>
    </div>
    <datalist id="genes">{options}</datalist>
    <p class="msg small muted" id="msg" role="status" aria-live="polite"></p>
    <p class="small"><span class="muted">For example:</span> {examples}</p>
  </section>
  <section class="card" aria-labelledby="what-h">
    <h2 id="what-h">What a lead is, and what it is not</h2>
    <p>A lead is a thing somebody could try at a laboratory bench, with a reason attached and a measure of how often that kind of lead turned out to be a known treatment on other genetic diseases,
    beside what picking at random would have found.</p>
    <ul class="clean">
      <li>It is <b>not</b> a treatment, a dose, a schedule or advice.</li>
      <li>Some rows are not leads at all but <b>records</b>: something already published for that gene. Those are marked and come first.</li>
      <li>Every number beside a lead is a count on <b>other</b> diseases, never on these ones.</li>
    </ul>
  </section>
</div>

<section aria-labelledby="num-h">
  <h2 id="num-h">What is here, in numbers</h2>
  <p class="muted">Every figure is counted from the published tables, and each one carries the sentence that says what limits it.</p>
  <div class="kpis sixfold">
    {parts.kpi(number(genes["with_anything"]) + " of " + number(genes["all"]), "genes have a published record or at least one lead", genes["limit"])}
    {parts.kpi(number(genes["with_a_published_record"]), "genes have something already published for them", records["limit"])}
    {parts.kpi(number(outside), "published records and reports of symptom relief are no item of either list, such as a gene therapy or a diet, and are shown all the same",
               "They cannot be compared with a lead, because nothing in the lists of answers speaks for them.")}
    {parts.kpi(number(leads["shown_first"]), "leads are shown first, of " + number(leads["all"]) + " in all", "A cap governs what is seen first and never what exists; every one is in the tables.")}
    {parts.kpi(number(leads["removed_by_a_rule"]), "candidates a rule removed before anybody saw them", rules["limit"])}
    {parts.kpi(number(guards["pairs"]) + " pairs", "are recorded as tried without benefit, harmful or to be avoided, and are never proposed", guards["limit"])}
  </div>
</section>

{_verdict_card(facts)}

<div class="cols2">
  <section class="card" aria-labelledby="graded-h">
    <h2 id="graded-h">Graded, not deleted</h2>
    <p>{esc(number(rules["all"]))} rules decide what becomes of a candidate: {esc(number(rules["that_remove"]))} remove it, {esc(number(rules["that_lower"]))} lower it,
    {esc(number(rules["that_mark"]))} mark it with a caution that is then printed beside it.</p>
    <p>{esc(rules["limit"])}</p>
    <p class="small muted">{esc(number(rules["written_after_seeing_a_known_answer"]))} of the {esc(number(rules["all"]))} rules were written after somebody had seen a treatment that is
    already known. A rule of that kind cannot also be evidence that a method found the answer, and each one says so.</p>
  </section>
  <section class="card trust" aria-labelledby="guard-h">
    <h2 id="guard-h">What is never proposed</h2>
    <p>{esc(number(guards["pairs"]))} pairs of a gene and an intervention, across {esc(number(guards["genes"]))} genes, are recorded as tried without benefit, harmful,
    or to be avoided. {esc(number(guards["a_method_could_have_proposed"]))} of them are things a method here could otherwise have proposed, and none of those is ever shown.</p>
    <p class="small muted">{esc(guards["limit"])}</p>
    <p style="margin-top:10px"><a class="btn" href="explorer.html#/avoid">See that list</a></p>
  </section>
</div>

<section aria-labelledby="go-h">
  <h2 id="go-h">Where to go next</h2>
  <div class="cols3">
    <article class="card">
      <h3>The genes</h3>
      <p>One page for each of the {esc(number(genes["all"]))} genes: what is already published, what is proposed and why, what was recorded as tried or to be avoided,
      and how much a rule removed.</p>
      <p style="margin-top:10px"><a class="btn primary" href="explorer.html">Browse the genes</a></p>
    </article>
    <article class="card">
      <h3>How well it works</h3>
      <p>The standard, the lists of answers and where they come from, both questions asked of every method, and one card for each method, in counts.</p>
      <p style="margin-top:10px"><a class="btn" href="benchmark.html">Open the report card</a></p>
    </article>
    <article class="card">
      <h3>The slides</h3>
      <p>The whole thing in order, for reading through rather than looking up: what a lead is, the methods, the test, the safeguards and the limits.</p>
      <p style="margin-top:10px"><a class="btn" href="deck.html">Open the slides</a></p>
    </article>
    <article class="card wide">
      <h3>The tables</h3>
      <p>Everything on these pages is in these files, uncapped, with one row for every candidate that was proposed.</p>
      {_table_links(facts)}
    </article>
  </div>
</section>

<section class="card" aria-labelledby="limits-h">
  <h2 id="limits-h">What limits all of this</h2>
  <ul class="clean">
    {''.join(f'<li>{esc(line)}</li>' for line in facts["benchmark"]["limits"])}
    <li>Nothing here was tested at a bench by this project, and no clinical specialist and no glycosylation biochemist has read these lists.</li>
    <li>Every lead is a hypothesis for a laboratory. No dose, route or schedule is given or implied anywhere.</li>
  </ul>
</section>
"""
    script = """
(function () {
  var box = document.getElementById('gene'), go = document.getElementById('go'), msg = document.getElementById('msg');
  var known = {};
  // A symbol is looked up without regard to case, and the gene is then named as the data names it: C18orf32 is not C18ORF32.
  Array.prototype.forEach.call(document.querySelectorAll('#genes option'), function (o) { known[o.value.toUpperCase()] = o.value; });
  function typed() { return (box.value || '').trim(); }
  function real() { return known[typed().toUpperCase()] || ''; }
  function target() { var g = real() || typed(); return 'explorer.html' + (g ? '#/gene/' + encodeURIComponent(g) : ''); }
  function update() {
    var g = typed();
    go.setAttribute('href', target());
    msg.textContent = (g && !real()) ? 'No gene of that name is in these lists.' : '';
  }
  box.addEventListener('input', update);
  box.addEventListener('keydown', function (e) { if (e.key === 'Enter') { e.preventDefault(); location.href = target(); } });
  update();
})();
"""
    return page(
        title="Treatment hypotheses for the CDG genes",
        description=("Treatment hypotheses for every gene behind a congenital disorder of glycosylation, each with a measure of how often that kind of "
                     "reasoning has turned out right on other genetic diseases. For non-commercial research use only."),
        heading="Treatment hypotheses for the genes behind CDG",
        lede=("Congenital disorders of glycosylation are caused by faults in single genes. This site lists, for each of those genes, things that might be "
              "worth trying at a laboratory bench, and says for every one of them how often that kind of reasoning has turned out right on other genetic diseases."),
        banner=("Every lead is a hypothesis for laboratory testing, never a clinical recommendation, a dose or a schedule. "
                "Published reports for a gene come first and are marked as records; everything else is proposed by a method and carries what that kind of method has done."),
        body=body,
        here="index.html",
        script=script,
    )


# ----------------------------------------------------------------------------------------------- how well it works
def _list_row(facts: dict, family: str) -> str:
    found = facts["benchmark"]["lists"][family]
    key = found["answer_key"]
    used = " and ".join(found["how_each_list_was_used"].values())
    cells = []
    for track in TRACKS:
        held = facts["benchmark"]["headline"][family][track]
        cells.append(f'<td class="num" data-label="{esc(_capital(TRACK_WORDS[track]))}">{number(key["genes"][track])} genes in {number(key["disease_groups"][track])} groups<br><span class="muted">{esc(parts.status_words(family, held))}</span></td>')
    return (f'<tr><td><b>{esc(_capital(parts.FAMILY_WORDS[family]))}</b><br><span class="muted">{esc(_capital(used))}</span></td>'
            f'<td>{esc(found["says"])}<br><span class="muted">{esc(parts.made_from(family))}</span></td>'
            f'<td class="num" data-label="Answers">{number(key["answers"])}</td>{"".join(cells)}</tr>')


def _lists_section(facts: dict) -> str:
    lists = facts["benchmark"]["lists"]
    total = sum(found["answer_key"]["answers"] for found in lists.values())
    first = lists[BLIND]["answer_key"]
    tier_rows = "".join(
        f'<tr><td>{esc(_capital(tier))} {"disease group" if tier == "one" else "disease groups"}</td>'
        + "".join(f'<td class="num">{number(lists[family]["answer_key"]["by_tier"][track][tier])}</td>' for family in FAMILIES for track in TRACKS) + "</tr>"
        for tier in TIERS
    )
    heads = "".join(f'<th class="num" colspan="2">{esc(_capital(parts.FAMILY_WORDS[family]))}</th>' for family in FAMILIES)
    subheads = "".join(f'<th class="num">{esc(parts.TRACK_SHORT[track])}</th>' for _family in FAMILIES for track in TRACKS)
    return f"""
<section class="card" id="lists" aria-labelledby="lists-h">
  <h2 id="lists-h">What it was measured against</h2>
  <p>{esc(number(total))} recorded answers, in three families of lists, ordered by how far a figure counted on them can be trusted.</p>
  <p style="margin-top:8px"><b>What an answer is.</b> {esc(parts.WHAT_AN_ANSWER_IS)} {esc(parts.WHAT_A_DISEASE_GROUP_IS)}</p>
  <p style="margin-top:8px"><b>Why no CDG gene is one.</b> {esc(parts.WHY_NO_CDG_GENE)}</p>
  <div class="tablewrap"><table class="t wide lists stack">
    <thead><tr><th>The list</th><th>What it is</th><th class="num">Answers</th><th class="num">Approved medicines</th><th class="num">Nutrients and supplements</th></tr></thead>
    <tbody>{''.join(_list_row(facts, family) for family in (BLIND, *[f for f in FAMILIES if f != BLIND]))}</tbody>
  </table></div>
  <p class="small muted" style="margin-top:10px">{esc(parts.HOW_THE_OLDER_LISTS_WERE_MADE)}</p>
  <div class="kpis" style="margin-top:14px">
    {parts.kpi(number(first["known_treatments"]["drug"]) + " and " + number(first["known_treatments"]["nutrient"]), "known medicines and known nutrients on the first look, over "
               + number(first["genes"]["drug"]) + " and " + number(first["genes"]["nutrient"]) + " genes",
               "An answer list holds only what somebody wrote down, so a lead that is not on it is not known to be wrong.")}
    {parts.kpi(number(first["particular_to_their_disease"]["drug"]) + " and " + number(first["particular_to_their_disease"]["nutrient"]), "of those are used by no other disease group, which a list of common treatments cannot find",
               "On that harder measure the numbers are small, and each card below gives them.")}
  </div>
  <h3 style="margin-top:16px">How common each known treatment is</h3>
  <p class="small muted">Every answer is sorted by how many disease groups use it, its own included. Most known treatments are used by more than one group, which is why a plain list of the common ones is a strong rival.</p>
  <div class="tablewrap"><table class="t wide">
    <thead><tr><th rowspan="2">Used by</th>{heads}</tr><tr>{subheads}</tr></thead>
    <tbody>{tier_rows}</tbody>
  </table></div>
</section>
"""


def _how_section(facts: dict) -> str:
    constants = facts["benchmark"]["constants"]
    said = verdict.standard(facts)
    guessing = "".join(
        f'<p><b>{esc(_capital(TRACK_WORDS[track]))}.</b> {esc(facts["benchmark"]["headline"][BLIND][track]["what_guessing_means"])}</p>' for track in TRACKS
    )
    return f"""
<section class="card trust" id="how" aria-labelledby="how-h">
  <h2 id="how-h">How this was tested, and when</h2>
  <p>{esc(said)}</p>
  <p>Two questions are asked of every method, and the answers are published as they came.</p>
  <ol class="clean">
    <li><b>Is it better than picking at random?</b> Every lead the method showed for another genetic disease is counted, with the disease it was shown for held out, and the share that turned out to be
    a known treatment is set beside what picking the same number at random would have found. The range comes from drawing the disease groups again {esc(number(constants["draws"]))} times,
    because a few diseases can carry a result. A method is called better than guessing only if the whole range is above chance.</li>
    <li><b>Does it add anything to a plain list of the treatments that other diseases use?</b> For each gene, the first {esc(number(constants["top"]))} of that list is compared with its first
    {esc(number(constants["top"] - constants["slot_swap_k"]))} plus the method's best {esc(number(constants["slot_swap_k"]))} that are not already there, and the genes that gained a known treatment are counted against the genes that lost one.
    The smallest gap the data could have shown is printed beside every comparison, so that a result that is not clear is not read as a result of nothing.</li>
  </ol>
  <p class="small muted">The answer to question one decides which section a lead sits in, and never whether a method is shown. A kind of lead that could not be shown to be better than guessing is still shown, in the exploratory section of a gene's page, with the figure that says so.</p>
  <details class="plain" style="margin-top:10px"><summary>What picking at random means here</summary>{guessing}</details>
</section>
"""


def _label_counts_table(facts: dict) -> str:
    rows = "".join(
        f'<tr><td><b>{esc(_capital(parts.FAMILY_WORDS[family]))}</b></td>'
        + "".join(f'<td data-label="{esc(_capital(TRACK_WORDS[track]))}">{esc(_capital(verdict.counts_of_labels(facts["methods"]["answers_to_question_one"][family][track])))}.</td>' for track in TRACKS) + "</tr>"
        for family in FAMILIES
    )
    heads = "".join(f"<th>{esc(_capital(TRACK_WORDS[track]))}</th>" for track in TRACKS)
    return f'<div class="tablewrap"><table class="t wide stack"><thead><tr><th>The list</th>{heads}</tr></thead><tbody>{rows}</tbody></table></div>'


def _one_section(facts: dict, scale: tuple[float, float]) -> str:
    drawn = [row["lift"] for track in TRACKS for row in figures.together_rows(facts, track) + figures.method_rows(facts, track) if row.get("lift")]
    marked = any(row["caution"] for track in TRACKS for row in figures.together_rows(facts, track) + figures.method_rows(facts, track))
    overlap_note = f'<p class="small muted">{esc(parts.OVERLAP_NOTE)} The card of each method, further down this page, says which source.</p>' if marked else ""
    why_by_tens = (f"The scale goes up by tens, because the lowest figure here is {times(min(drawn))} as often as chance and the highest is {times(max(drawn))} as often." if drawn
                   else "The scale goes up by tens.")
    blocks = []
    for track in TRACKS:
        held = facts["benchmark"]["headline"][BLIND][track]
        note = "" if held["can_be_called_blind"] else f'<p class="small muted">{esc(verdict.too_small(facts, track))}</p>'
        blocks.append(
            f'<h3 style="margin-top:18px">{esc(_capital(TRACK_WORDS[track]))}</h3>{note}'
            f"{parts.lift_plot(figures.together_rows(facts, track), scale=scale, right_heading='What the counts are', note='')}"
            f'<h4 style="margin-top:16px">Each method on its own, on the most trusted list that has enough leads to tell</h4>'
            f"{parts.lift_plot(figures.method_rows(facts, track), scale=scale, right_heading='What the counts are', legend=False, note='')}"
        )
    return f"""
<section class="card" id="one" aria-labelledby="one-h">
  <h2 id="one-h">Question one: is it better than picking at random?</h2>
  <p>A dot is how many times as often as picking at random a method's leads turned out to be a known treatment, and the line around it is the range the counts allow.
  The dashed line at 1 is what picking at random does, so a line that crosses it could be chance. {esc(why_by_tens)}</p>
  <p class="small muted">{esc(facts["methods"]["limit"])}</p>
  {overlap_note}
  {_label_counts_table(facts)}
  {''.join(blocks)}
</section>
"""


PLAIN_HEADS = ("Genes asked about", "Methods together", "Common list", "The gap", "How often chance alone would do this", "The smallest gap the test could see")
PARTICULAR_HEADS = ("Genes with such an answer", "Methods together found", "Common list found")
ADDS_HEADS = ("The swap", "Particular to one disease", "Used by one group", "Used by two or three", "Used by four or more")


def _heads(names: tuple[str, ...]) -> str:
    """The heads of figure columns."""
    return "".join(f'<th class="num">{esc(name)}</th>' for name in names)


def _cells(names: tuple[str, ...], values: list[str]) -> str:
    """The cells of figure columns, each with the name of its column, which is what a narrow screen prints in front of it when the table stacks. The values are already safe to print."""
    return "".join(f'<td class="num" data-label="{esc(name)}">{value}</td>' for name, value in zip(names, values, strict=True))


def _compare_tables(facts: dict, track: str) -> str:
    """Two small tables for one track: the plain comparison, and the answers that only one disease group uses."""
    plain, particular_rows = [], []
    for family in FAMILIES:
        held = facts["benchmark"]["headline"][family][track]
        methods, common = held["together"]["in_the_first_ten"], held["common"]["in_the_first_ten"]
        against, particular, ours = held["together"]["against_the_common_list"], held["together"]["particular"], held["common"]["particular"]
        which = f'<td><b>{esc(_capital(parts.FAMILY_WORDS[family]))}</b><br><span class="muted">{esc(parts.status_words(family, held))}</span></td>'
        plain.append(f"<tr>{which}" + _cells(PLAIN_HEADS, [number(methods["genes"]), number(methods["genes_with_one"]), number(common["genes_with_one"]),
                                                       esc(parts.signed_share(against["difference"], exact=True)), esc(parts.one_in(against["p"])),
                                                       esc(points(against["smallest_gap_detectable"]))]) + "</tr>")
        particular_rows.append(f"<tr>{which}" + _cells(PARTICULAR_HEADS, [number(particular["genes"]), number(particular["found"]), number(ours["found"])]) + "</tr>")
    top = esc(number(facts["benchmark"]["constants"]["top"]))
    context = verdict.lines(facts).get("plain_comparison", {}).get(track, "")
    note = f'<p class="small muted">{esc(context)}</p>' if context else ""
    return (
        '<h4 style="margin-top:16px">The plain comparison</h4>'
        f"{note}"
        f'<div class="tablewrap"><table class="t wide stack"><caption>Genes with a known treatment among the first {top}</caption>'
        f'<thead><tr><th>The list</th>{_heads(PLAIN_HEADS)}</tr></thead>'
        f'<tbody>{"".join(plain)}</tbody></table></div>'
        f'<h4 style="margin-top:16px">The answers a list of common treatments cannot find</h4>'
        f'<div class="tablewrap"><table class="t wide stack"><caption>Genes with a known treatment that only one disease group uses, and how many of them had it among the first {top}</caption>'
        f'<thead><tr><th>The list</th>{_heads(PARTICULAR_HEADS)}</tr></thead>'
        f'<tbody>{"".join(particular_rows)}</tbody></table></div>'
    )


def _two_section(facts: dict) -> str:
    constants = facts["benchmark"]["constants"]
    scale = figures.gap_limits(facts)
    blocks = []
    for track in TRACKS:
        blocks.append(
            f'<h3 style="margin-top:18px">{esc(_capital(TRACK_WORDS[track]))}</h3>'
            f"{parts.gap_plot(figures.gap_rows(facts, track), scale=scale, top=constants['top'])}"
            f"{_compare_tables(facts, track)}"
        )
    return f"""
<section class="card" id="two" aria-labelledby="two-h">
  <h2 id="two-h">Question two: does it add anything to a plain list of common treatments?</h2>
  <p>A list that simply knows which treatments other diseases use is a strong rival, because most known treatments are used by more than one disease. So the methods are also asked whether they add to it.
  For each gene, the common list's first {esc(number(constants["top"]))} is compared with its first {esc(number(constants["top"] - constants["slot_swap_k"]))} plus the method's best {esc(number(constants["slot_swap_k"]))} that are not already there.
  A dot to the right of the line means more genes had a known treatment after the swap, and the line around it is the range the counts allow.</p>
  <p class="small muted">The common list scores nothing on an answer that only one disease group uses, because it knows only what others use. That is the part a method can add, and the second table of each pair counts it.</p>
  {''.join(blocks)}
</section>
"""


def _adds_table(card: dict) -> str:
    rows = []
    for track in TRACKS:
        for family in FAMILIES:
            found = card["by_list"][family][track]
            if not found["leads"]:
                continue
            swap, particular = found["slot_swap"], found["particular"]
            rows.append(
                f'<tr><td>{esc(_capital(TRACK_WORDS[track]))}, {esc(parts.FAMILY_WORDS[family])}</td>'
                + _cells(ADDS_HEADS, [f'{number(swap["gained"])} gained, {number(swap["lost"])} lost, of {number(swap["genes"])}',
                                      f'{number(particular["found"])} of {number(particular["genes"])}',
                                      *(f'{number(found["tiers"][tier]["found"])} of {number(found["tiers"][tier]["genes"])}' for tier in TIERS)]) + "</tr>"
            )
    if not rows:
        return ""
    return (
        '<details class="plain" style="margin-top:12px"><summary>Does it add anything to the common list, and for which answers?</summary>'
        '<p class="small muted">The swap of its best leads into the common list, the answers that only one disease group uses, and the genes whose known treatment is used by one, by two or three, or by four or more disease groups.</p>'
        f'<div class="tablewrap"><table class="t wide stack"><thead><tr><th>Where</th>{_heads(ADDS_HEADS)}</tr></thead>'
        f'<tbody>{"".join(rows)}</tbody></table></div></details>'
    )


def _kinds_table(card: dict) -> str:
    rows = []
    for kind in card["kinds_of_lead"]:
        cells = []
        for track in TRACKS:
            chosen = kind["headline"][track]
            found = chosen["figures"]
            told = chosen["family"] is not None
            counted = (f'<br><span class="muted">counted on {esc(parts.FAMILY_WORDS[chosen["counted_on"]])}'
                       f'{" (blind)" if chosen["family"] == BLIND else ""}</span>') if chosen["counted_on"] else ""
            says = figures.short_counts(found if told else {**found, "enough_to_tell": False})
            cells.append(f'<td data-label="On {esc(parts.TRACK_SHORT[track].lower())}">{_tag(found["label"])}<br>{esc(says)}{counted}</td>')
        rows.append(f'<tr><td>{esc(_capital(kind["means"]))}</td><td data-label="Medicines sit in">{esc(_capital(kind["section"]["drug"]))}</td>'
                    f'<td data-label="Nutrients sit in">{esc(_capital(kind["section"]["nutrient"]))}</td>{"".join(cells)}</tr>')
    return (
        '<details class="plain"><summary>How each kind of lead from this method did</summary>'
        '<p class="small muted">Counting every lead of that kind shown for the other diseases. The section says where its leads sit on a gene page.</p>'
        '<div class="tablewrap"><table class="t kinds stack"><thead><tr><th>What the lead says</th><th>Medicines sit in</th><th>Nutrients sit in</th>'
        '<th>On medicines</th><th>On nutrients</th></tr></thead>'
        f'<tbody>{"".join(rows)}</tbody></table></div></details>'
    )


def _cdg_line(card: dict, top: int) -> str:
    said = []
    for track in TRACKS:
        check = card["cdg_check"][track]
        said.append(f"{number(check['genes_with_one_in_the_first_ten'])} of the {number(check['genes'])} genes with a published {parts.TRACK_NOUN[track]}")
    return (f'<p class="small"><b>On the published records of the CDG genes</b> (not blind): it had the published item in its first {number(top)} for {said[0]}, and for {said[1]}.</p>')


def _method_card(facts: dict, card: dict, scale: tuple[float, float]) -> str:
    key = card["method"]
    rows = [figures.lift_row(parts.TRACK_SHORT[track], figures.status_sub(family, facts["benchmark"]["headline"][family][track]), card["by_list"][family][track]["base_rate"],
                             caution=bool(report_card.overlap_on(card, family, track)))
            for track in TRACKS for family in FAMILIES if card["by_list"][family][track]["leads"]]
    plot = parts.lift_plot(rows, scale=scale, legend=False, note="") if card["can_be_tested"] and rows else ""
    head = card["headline"]
    tags = "".join(" " + _tag(head[track]["figures"]["label"], parts.TRACK_SHORT[track] + ": ") for track in TRACKS) if card["can_be_tested"] else ' <span class="tag tag-soft">cannot be tested</span>'
    said = []
    for track in TRACKS:
        chosen = head[track]
        if not card["can_be_tested"] or chosen["counted_on"] is None:
            continue
        told = chosen["family"] is not None
        status = parts.status_words(chosen["counted_on"], facts["benchmark"]["headline"][chosen["counted_on"]][track])
        said.append(f"<p>On <b>{esc(TRACK_WORDS[track])}</b>, {esc(parts.counts_sentence(chosen['figures'], told=told))}. "
                    f"That was counted on {esc(parts.FAMILY_WORDS[chosen['counted_on']])} ({esc(status)}).</p>")
    flags = []
    for track in TRACKS:
        for family in FAMILIES:
            for entry in card["by_list"][family][track]["leakage"]:
                flags.append(f"<li><b>Possible overlap, on {esc(TRACK_WORDS[track])}, counted on {esc(parts.FAMILY_WORDS[family])}.</b> {esc(parts.leakage_words(entry))}</li>")
    inputs = ", ".join(parts.input_name(name) for name in card["inputs"])
    harm = []
    for track in TRACKS:
        # on the most trusted list that holds any pair known to be harmful or to have failed: the list built after the freeze holds none, and "0 of 0" says nothing
        for family in FAMILIES:
            found = card["by_list"][family][track]
            if found["leads"] and found["harmful_pairs"]:
                harm.append(f"on {TRACK_WORDS[track]} {number(found['harmful_shown_in_the_first_ten'])} of the {number(found['harmful_pairs'])}, counted on {parts.FAMILY_WORDS[family]} "
                            f"({parts.status_words(family, facts['benchmark']['headline'][family][track])})")
                break
    top = number(facts["benchmark"]["constants"]["top"])
    harm_line = (f'<p class="small muted" style="margin-top:6px">Of the pairs known to be harmful or to have failed, this method put {esc("; ".join(harm))} among the first {top} leads of a gene.</p>' if harm else "")
    why_not = f'<p class="small muted">{esc(card["why_not"])}</p>' if card["why_not"] else ""
    cannot = f'<p class="small"><b>What it cannot do:</b> {esc(parts.plainly(card["cannot"]))}.</p>' if card["cannot"] else ""
    acknowledgement = (f'<p class="small"><b>Acknowledgement.</b> {esc(facts["credits"]["hpo"]["statement"])}<br>{esc(facts["credits"]["hpo"]["citation"])}</p>' if key == "phenotype" else "")
    overlap = (f'<p><span class="tag tag-flag">{esc(parts.OVERLAP_TAG)}</span> <span class="small muted">What this method reads may overlap with a list of answers it is counted on, so those figures are upper limits. '
               'The rows of the chart that carry the tag are the ones this applies to, and the detail is under "For experts".</span></p>') if flags else ""
    expert = (f'<details class="plain" style="margin-top:8px"><summary>For experts: the exact counts, what it was learned on, and what limits it</summary><div class="inner">'
              f'{"".join(said)}<p class="small"><b>What it was learned on:</b> {esc(parts.plainly(card["learned_on"]))}.</p>{cannot}'
              f'<p class="small"><b>What it reads:</b> {esc(inputs)}.</p>'
              f'{f"<ul class=\"cavlist\">{"".join(flags)}</ul>" if flags else ""}{harm_line}</div></details>') if card["can_be_tested"] else (
              f'<details class="plain" style="margin-top:8px"><summary>For experts: what it was learned on, and what limits it</summary><div class="inner">'
              f'<p class="small"><b>What it was learned on:</b> {esc(parts.plainly(card["learned_on"]))}.</p>{cannot}<p class="small"><b>What it reads:</b> {esc(inputs)}.</p></div></details>')
    return f"""
<section class="card meth" id="method-{esc(key)}" aria-labelledby="h-{esc(key)}">
  <h3 id="h-{esc(key)}">{esc(card['title'])}</h3>
  <p class="perf">This method's performance:{tags}</p>
  <p>{esc(card['what_it_does'])}</p>
  <p class="muted">It made leads for <b>{number(card['speaks_for_cdg_genes'])}</b> of the {number(card['of_cdg_genes'])} genes behind these disorders.</p>
  {plot}
  {why_not}
  {overlap}
  {acknowledgement}
  {_cdg_line(card, facts['benchmark']['constants']['top'])}
  {_kinds_table(card) if card['can_be_tested'] else ''}
  {_adds_table(card) if card['can_be_tested'] else ''}
  {expert}
</section>
"""


def _cdg_section(facts: dict) -> str:
    cards = facts["report"]["cards"]
    rows = []
    for card in sorted(cards, key=lambda c: -(c["cdg_check"]["nutrient"]["genes_with_one_in_the_first_ten"] + c["cdg_check"]["drug"]["genes_with_one_in_the_first_ten"])):
        rows.append(f'<tr><td>{esc(card["title"])}</td>' + "".join(
            f'<td class="num">{number(card["cdg_check"][track]["genes_with_one_in_the_first_ten"])} of {number(card["cdg_check"][track]["genes"])}</td>' for track in TRACKS) + "</tr>")
    together = cards[0]["cdg_check"]
    rows.append('<tr><td><b>Every method together</b></td>' + "".join(
        f'<td class="num"><b>{number(together[track]["every_method_together_genes_with_one"])} of {number(together[track]["genes"])}</b></td>' for track in TRACKS) + "</tr>")
    rows.append('<tr><td><b>A plain list of common treatments</b></td>' + "".join(
        f'<td class="num"><b>{number(together[track]["common_list_genes_with_one"])} of {number(together[track]["genes"])}</b></td>' for track in TRACKS) + "</tr>")
    return f"""
<section class="card trust" id="cdg" aria-labelledby="cdg-h">
  <h2 id="cdg-h">What the published records of the CDG genes say</h2>
  <p>{esc(verdict.published_records(facts))}</p>
  <p>For each CDG gene that has a published benefit or rescue, this counts whether a method listed that item in its first {esc(number(facts['benchmark']['constants']['top']))} leads, with the overlay of what is already published switched off
  and the gene's own disease group held out. These are the only records about CDG itself, and they are few.</p>
  <p class="small muted">{esc(facts['benchmark']['records_of_cdg']['label'])}</p>
  <div class="tablewrap"><table class="t">
    <thead><tr><th>The method</th><th class="num">Genes with a published medicine, found</th><th class="num">Genes with a published nutrient, found</th></tr></thead>
    <tbody>{''.join(rows)}</tbody>
  </table></div>
</section>
"""


def _credit_section(facts: dict) -> str:
    also = ", ".join(esc(item["source"] + (f" {item['release']}" if item["release"] else "")) for item in facts["credits"]["also_read"])
    return f"""
<section class="card" id="credits" aria-labelledby="credits-h">
  <h2 id="credits-h">What this builds on</h2>
  <p class="small muted">The licence of each source asks for what is printed here, and it is printed from the record that says where each file came from and when.</p>
  {parts.credit_list(facts)}
  <p class="small muted">Also read, with the terms that each publishes itself: {also}.</p>
</section>
"""


def benchmark(facts: dict) -> str:
    scale = figures.lift_scale(facts)
    shown = facts["leads"]["shown_first_by_method"]
    titles = {card["method"]: card["title"] for card in facts["report"]["cards"]}
    biggest = max(shown.values())
    spread = parts.funnel([(titles[method], count, f"{number(count)} leads", "") for method, count in sorted(shown.items(), key=lambda pair: -pair[1])])
    share_of_biggest = max(shown, key=shown.get)
    body = f"""
{_how_section(facts)}

{_lists_section(facts)}

{_one_section(facts, scale)}

{_two_section(facts)}

<section id="methods" aria-labelledby="methods-h">
  <h2 id="methods-h">The methods, one at a time</h2>
  <p class="muted">{esc(facts['methods']['limit'])}</p>
  <div class="card">{parts.LIFT_LEGEND}</div>
  {''.join(_method_card(facts, card, scale) for card in facts['report']['cards'])}
  <div class="card" id="spread">
    <h3>Where the leads a reader sees first actually come from</h3>
    <p>Of the {esc(number(facts['leads']['shown_first']))} leads shown first across every gene, this is how many each method proposed.</p>
    {spread}
    <p class="small muted" style="margin-top:12px">{esc(number(biggest))} of them, {esc(percent(biggest / facts['leads']['shown_first']))}, come from {esc(verdict.named(facts, share_of_biggest))}.
    Every lead says which method proposed it and what that kind of lead has done, so a reader can weigh it.</p>
  </div>
</section>

{_cdg_section(facts)}

<section class="card trust" id="limits" aria-labelledby="limits-h">
  <h2 id="limits-h">What none of this can tell you</h2>
  <ul class="clean">{''.join(f'<li>{esc(line)}</li>' for line in facts['benchmark']['limits'])}</ul>
</section>

{_credit_section(facts)}
"""
    tabs = (
        ("how", "#how", "How it was tested"),
        ("lists", "#lists", "What it was measured against"),
        ("one", "#one", "Question one"),
        ("two", "#two", "Question two"),
        ("methods", "#methods", "The methods"),
        ("cdg", "#cdg", "The CDG records"),
        ("limits", "#limits", "What it cannot tell you"),
        ("credits", "#credits", "What this builds on"),
    )
    script = """
(function () {
  var marks = Array.prototype.slice.call(document.querySelectorAll('nav.tabs a[data-tab]'));
  var parts = marks.map(function (a) { return document.getElementById(a.getAttribute('data-tab')); });
  function here() {
    // The section a reader is looking at is the last one whose top has passed the upper part of the window, not the last one that has merely scrolled past the bar.
    var line = Math.max(140, window.innerHeight * 0.4);
    var best = 0;
    parts.forEach(function (el, i) { if (el && el.getBoundingClientRect().top <= line) best = i; });
    marks.forEach(function (a, i) { if (i === best) { a.setAttribute('aria-current', 'page'); } else { a.removeAttribute('aria-current'); } });
  }
  window.addEventListener('scroll', here, { passive: true });
  window.addEventListener('resize', here);
  here();
})();
"""
    blind = [track for track in verdict.blind_tracks(facts)]
    only = " and ".join(TRACK_WORDS[track] for track in blind) if blind else "no track"
    return page(
        title="How well this works, in counts",
        description=("A report card for every method behind the CDG treatment hypotheses: what each one did on other genetic diseases, in counts, "
                     "beside what guessing would have done. For non-commercial research use only."),
        heading="How well this works, in counts",
        lede=("Every number on this page was measured on other genetic diseases, with the disease being asked about held out of the measurement. "
              "None of it is about CDG, and only one list can be called blind."),
        banner=(f"Only the list built after the methods were frozen can be called blind, and only on {only}, where it is large enough. "
                "Every figure counted on any other list is an upper limit on what these methods would do on something new."),
        body=body,
        here="benchmark.html",
        tabs=tabs,
        script=script,
    )


def run() -> dict:
    facts = _facts()
    written = {}
    for name, builder in (("index.html", landing), ("benchmark.html", benchmark), ("explorer.html", explorer.build), ("deck.html", deck.build)):
        text = builder(facts)
        written[name] = len(io.write_text(paths.PUBLIC / name, text).read_bytes())
    # `public/` is the whole of what is served, so the two small files a served folder needs are written here too.
    io.write_text(paths.PUBLIC / "robots.txt", "User-agent: *\nDisallow: /\n")
    when = facts["when"]
    io.write_json(paths.PUBLIC / "release.json", {"name": facts["release"]["name"], "version": facts["release"]["version"], "terms": facts["release"]["terms"],
                                                  "benchmark_frozen": when["frozen_on"], "benchmark_scored": when["scored_on"]})
    return {"pages": len(written), "files": sum(1 for _ in paths.PUBLIC.rglob("*") if _.is_file()), **{name: f"{size:,} bytes" for name, size in sorted(written.items())}}
