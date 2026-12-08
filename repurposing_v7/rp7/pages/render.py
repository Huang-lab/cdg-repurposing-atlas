#!/usr/bin/env python3
"""The four pages: where to start, the genes, how well it works, and the slides.

Every figure comes from `outputs/facts/facts.json`, and every headline figure is printed with the sentence that says what limits it, immediately after it.
A number without its limit is the thing this package most wants to avoid putting in front of a reader.

This file builds the two pages that are read straight through. The gene browser and the slides are large enough to be worth their own files.
"""
from __future__ import annotations

import csv
import json

from .. import io, paths
from . import parts
from .shell import esc, number, page, share


# What a track is called in front of a reader. The code calls them drug and nutrient; neither word belongs on a page on its own.
TRACK = {"drug": "approved medicines", "nutrient": "nutrients and supplements"}


def _facts() -> dict:
    return json.loads(paths.FACTS_FILE.read_text(encoding="utf-8"))


def _rows(name: str) -> list[dict]:
    with open(paths.PUBLIC / "tables" / f"{name}.csv", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _table_links(facts: dict) -> str:
    """The published tables, named by what is in them and never by the name of the file."""
    says = {
        "approved_drug_leads.csv": "every approved medicine proposed for every gene, with its reason and its track record",
        "nutrient_leads.csv": "every nutrient and supplement proposed for every gene, with its reason and its track record",
        "tried_or_avoid.csv": "every pair recorded as tried without benefit, harmful or to be avoided, which is never proposed",
        "gene_summary.csv": "one line for each gene: what it does, and how much is here for it",
        "method_report_card.csv": "one line for each method and each kind of lead, with the counts behind its track record",
        "rule_register.csv": "every rule, what it does to a candidate, and whether it was written after seeing a known answer",
        "evidence_sources.csv": "every paper and trial cited, and whether it was found where it says it is",
    }
    return '<ul class="dl-list">' + "".join(
        f'<li><a href="tables/{esc(name)}" download>{esc(says.get(name, name))}</a></li>' for name in facts["tables"]
    ) + "</ul>"


def _used_by_another(key: dict, track: str) -> str:
    """The share of the known treatments on a track that some other disease group uses too, worked out from the counts of the key and never typed."""
    return share((key["known_treatments"][track] - key["particular_to_their_disease"][track]) / key["known_treatments"][track])


def _best_and_worst(methods: dict) -> tuple[dict, dict]:
    judged = [kind for card in methods["cards"] for kind in card["kinds_of_lead"] if kind["enough_to_tell"]]
    return min(judged, key=parts.kind_order), max(judged, key=parts.kind_order)


def _verdict(bench: dict) -> str:
    passed = [track for track, yes in bench["passed"].items() if yes]
    if not passed:
        return "On neither track did the methods together clearly beat a plain list of the treatments that other diseases use."
    return "The methods beat that list on the " + " and ".join(passed) + " track."


# ----------------------------------------------------------------------------------------------- where to start
def landing(facts: dict) -> str:
    genes, leads, methods, bench = facts["genes"], facts["leads"], facts["methods"], facts["benchmark"]
    rules, guards = facts["rules"], facts["safeguards"]
    best, worst = _best_and_worst(methods)
    options = "".join(f'<option value="{esc(row["gene"])}">' for row in _rows("gene_summary"))
    examples = "".join(
        f'<a class="chip" href="explorer.html#/gene/{esc(gene)}">{esc(gene)}</a> '
        for gene in ("PMM2", "MPI", "PGM1", "SLC35C1", "ALG1", "CAD", "NGLY1", "DHDDS")
    )

    body = f"""
<div class="starttop">
  <section class="card accent-left findgene" aria-labelledby="find-h">
    <h2 id="find-h">Look up a gene</h2>
    <p class="muted">Type the gene behind the disorder you are reading about, and open its page.</p>
    <div class="row">
      <label class="sr-only" for="gene">Gene name, from the {esc(genes["all"])} genes behind these disorders</label>
      <input id="gene" list="genes" type="search" placeholder="for example PMM2, MPI or PGM1" autocomplete="off" enterkeyhint="go">
      <a class="btn primary" id="go" href="explorer.html">Open the gene</a>
    </div>
    <datalist id="genes">{options}</datalist>
    <p class="msg small muted" id="msg" role="status" aria-live="polite"></p>
    <p class="small"><span class="muted">For example:</span> {examples}</p>
  </section>
  <section class="card" aria-labelledby="what-h">
    <h2 id="what-h">What a lead is, and what it is not</h2>
    <p>A lead is a thing somebody could try at a laboratory bench, with a reason attached and a measure of how often that kind of
    reasoning has turned out right on other genetic diseases.</p>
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
  <div class="kpis">
    {parts.kpi(number(genes["with_anything"]) + " of " + number(genes["all"]), "genes have a published record or at least one lead", genes["limit"])}
    {parts.kpi(number(genes["with_a_published_record"]), "genes have something already published for them",
               "A published record is a report somebody wrote, and only says it was a trial where it says so.")}
    {parts.kpi(number(leads["shown_first"]), "leads are shown first, of " + number(leads["all"]) + " in all",
               "A cap governs what is seen first and never what exists; every one is in the tables.")}
    {parts.kpi(number(leads["removed_by_a_rule"]), "candidates a rule removed before anybody saw them", rules["limit"])}
    {parts.kpi(number(guards["pairs"]) + " pairs", "are recorded as tried without benefit, harmful or to be avoided, and are never proposed", guards["limit"])}
    {parts.kpi(number(genes["with_nothing"]) + " of " + number(genes["all"]), "genes have nothing at all, not even one lead",
               "Nothing passed the rules from the sources read here, which is not the same as nothing being possible.")}
  </div>
</section>

<section class="card trust" aria-labelledby="test-h">
  <h2 id="test-h">How well this works, and why none of it is blind</h2>
  <p>Before anything was scored, one test was written down for each of the two tracks: do the methods together put a known treatment in the first ten leads
  for more genes than a plain list of the treatments that other diseases use? That list knows nothing about the disease in front of it, and it is a strong one.</p>
  <p><b>{esc(_verdict(bench))}</b> {esc(methods["with_a_track_record"])} of the {esc(methods["all"])} methods have a measured track record,
  {esc(methods["with_a_weak_record"])} has a weak one, and {esc(methods["that_cannot_be_tested"])} cannot be tested here at all.</p>
  <ul class="clean">
    <li>The best kind of lead is right <b>{esc(parts.kind_rate(best))}</b>: {esc(best["means"])}.</li>
    <li>The weakest kind that can be judged at all is right <b>{esc(parts.kind_rate(worst))}</b>: {esc(worst["means"])}.</li>
  </ul>
  <p class="small muted" style="margin-top:10px">{esc(bench["rate_correction"]["now_counts_every_lead"])} {esc(bench["limit"])}</p>
  <p style="margin-top:12px"><a class="btn primary" href="benchmark.html">See what every method is worth, in counts</a></p>
</section>

<div class="cols2">
  <section class="card" aria-labelledby="graded-h">
    <h2 id="graded-h">Graded, not deleted</h2>
    <p>{esc(rules["all"])} rules decide what becomes of a candidate: {esc(rules["that_remove"])} remove it, {esc(rules["that_lower"])} lower it,
    {esc(rules["that_mark"])} mark it with a caution that is then printed beside it.</p>
    <p>A candidate is removed only for harm, for a known artefact of the reasoning, or because nobody can obtain the thing.
    Everything else stays visible one grade down, with the reason beside it.</p>
    <p class="small muted">{esc(rules["written_after_seeing_a_known_answer"])} of the {esc(rules["all"])} rules were written after somebody had seen a treatment that is
    already known. A rule of that kind cannot also be evidence that a method found the answer, and each one says so.</p>
  </section>
  <section class="card trust" aria-labelledby="guard-h">
    <h2 id="guard-h">What is never proposed</h2>
    <p>{esc(guards["pairs"])} pairs of a gene and an intervention, across {esc(guards["genes"])} genes, are recorded as tried without benefit, harmful,
    or to be avoided. {esc(guards["a_method_could_have_proposed"])} of them are things a method here could otherwise have proposed, and none of those is ever shown.</p>
    <p class="small muted">{esc(guards["limit"])}</p>
    <p style="margin-top:10px"><a class="btn" href="explorer.html#/avoid">See that list</a></p>
  </section>
</div>

<section aria-labelledby="go-h">
  <h2 id="go-h">Where to go next</h2>
  <div class="cols2">
    <article class="card">
      <h3>The genes</h3>
      <p>One page for each of the {esc(genes["all"])} genes: what is already published, what is proposed and why, what was recorded as tried or to be avoided,
      and how much a rule removed.</p>
      <p style="margin-top:10px"><a class="btn primary" href="explorer.html">Browse the genes</a></p>
    </article>
    <article class="card">
      <h3>How well it works</h3>
      <p>One card for each method, in counts: what it did on other genetic diseases, what guessing would have done, and how often each kind of lead
      turned out to be a known treatment.</p>
      <p style="margin-top:10px"><a class="btn" href="benchmark.html">Open the report card</a></p>
    </article>
    <article class="card">
      <h3>The slides</h3>
      <p>The whole thing in order, for reading through rather than looking up: what a lead is, the methods, the test, the safeguards and the limits.</p>
      <p style="margin-top:10px"><a class="btn" href="deck.html">Open the slides</a></p>
    </article>
    <article class="card">
      <h3>The tables</h3>
      <p>Everything on these pages is in these files, uncapped, with one row for every candidate that was proposed.</p>
      {_table_links(facts)}
    </article>
  </div>
</section>

<section class="card" aria-labelledby="limits-h">
  <h2 id="limits-h">What limits all of this</h2>
  <ul class="clean">
    {''.join(f'<li>{esc(line)}</li>' for line in bench["limits"])}
    <li>Nothing here was tested at a bench by this project, and no clinical specialist and no glycosylation biochemist has read these lists.</li>
    <li>Every lead is a hypothesis for a laboratory. No dose, route or schedule is given or implied anywhere.</li>
  </ul>
</section>
"""
    script = """
(function () {
  var box = document.getElementById('gene'), go = document.getElementById('go'), msg = document.getElementById('msg');
  var known = {};
  Array.prototype.forEach.call(document.querySelectorAll('#genes option'), function (o) { known[o.value] = 1; });
  function typed() { return (box.value || '').trim().toUpperCase(); }
  function target() { var g = typed(); return 'explorer.html' + (g ? '#/gene/' + encodeURIComponent(g) : ''); }
  function update() {
    var g = typed();
    go.setAttribute('href', target());
    msg.textContent = (g && !known[g]) ? 'No gene of that name is in these lists.' : '';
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
                "Published reports for a gene come first and are marked as records; everything else is proposed by a method and carries that method's measured track record."),
        body=body,
        here="index.html",
        script=script,
    )


# ----------------------------------------------------------------------------------------------- how well it works
def _registered_test(bench: dict) -> str:
    rows = []
    for track, found in bench["registered_test"].items():
        outcome = ("the methods are ahead" if found["difference"] > 0 and found["p"] < 0.025
                   else ("the methods are behind" if found["difference"] < 0 and found["p"] < 0.025 else "no clear difference"))
        rows.append(
            f"<tr><td>{esc(TRACK[track])}</td>"
            f"<td class=\"num\">{found['difference'] * 100:+.1f} in every 100 genes</td>"
            f"<td class=\"num\">{found['p']:.2f}</td><td>{esc(outcome)}</td></tr>"
        )
    return "".join(rows)


def _method_card(card: dict, scale: float) -> str:
    label_tag = parts.LABEL_TAG[card["label"]]
    rows, sentences = [], []
    for track, found in card["by_track"].items():
        if not found["leads_shown"]:
            continue
        shown = found["leads_shown"]
        sentences.append(f'<p>On the <b>{esc(TRACK[track])}</b> list, {esc(parts.counts_sentence(found))}</p>')
        rows.append({
            "name": TRACK[track],
            "value": found["share_of_genes"], "low": found["share_low"], "high": found["share_high"],
            "marks": [(found["share_for_the_common_treatments"], "a list of the treatments other diseases use")],
            "says": parts.known_among(shown, found["leads_that_are_known_treatments"], found["treatments_no_other_disease_uses"]),
        })
    plot = parts.rate_plot(rows, scale=scale, right_heading="Of the leads it showed") if rows else ""

    # The figure and what a random pick would get sit beside the sentence, so that a narrow screen shows them without scrolling; the counts they rest on follow.
    kinds = "".join(
        f"<tr><td>{esc(kind['means'])}</td>"
        f"<td class=\"num\"><b>{esc(parts.kind_rate(kind))}</b></td><td class=\"num\">{esc(parts.kind_rate_by_chance(kind))}</td>"
        f"<td class=\"num\">{number(kind['every_lead']['leads'])}</td><td class=\"num\">{number(kind['every_lead']['known_treatments'])}</td>"
        f"<td class=\"num\">{number(kind['disease_groups'])}</td>"
        f"<td class=\"num muted\">{esc(parts.kind_rate_as_first_published(kind))}</td></tr>"
        for kind in card["kinds_of_lead"]
    )
    harm = []
    for track, found in card["by_track"].items():
        if found["leads_shown"]:
            harm.append(f"{number(found['harmful_pairs_shown'])} of the {number(found['harmful_pairs'])} pairs known to be harmful or to have failed "
                        f"on the {esc(TRACK[track])} list")
    why_not = f'<p class="small muted">{esc(card["why_not"])}</p>' if card["why_not"] else ""

    return f"""
<section class="card" id="method-{esc(card['method'])}" aria-labelledby="h-{esc(card['method'])}">
  <h3 id="h-{esc(card['method'])}">{esc(parts.method_title(card['method']))} <span class="tag {label_tag}">{esc(card['label_says'])}</span></h3>
  <p>{esc(card['what_it_does'])}</p>
  <p class="muted">It speaks for <b>{number(card['speaks_for_cdg_genes'])}</b> of the {number(card['of_cdg_genes'])} genes behind these disorders.</p>
  {''.join(sentences)}
  {plot}
  {why_not}
  <h4 style="margin-top:14px">How often each kind of lead from this method turned out to be a known treatment</h4>
  <p class="small muted">Counting every lead it showed for the other diseases, beside what picking the same number at random would have got, and the figure first published.</p>
  <div class="tablewrap"><table class="t kinds">
    <thead><tr><th>What the lead says</th><th class="num">So about</th><th class="num">A random pick would be right</th><th class="num">Judged</th><th class="num">Were known treatments</th><th class="num">From this many diseases</th><th class="num">First published as</th></tr></thead>
    <tbody>{kinds}</tbody>
  </table></div>
  <p class="small muted" style="margin-top:10px">It put {esc(' and '.join(harm) if harm else 'nothing it was asked about')} in front of a reader.</p>
</section>
"""


def benchmark(facts: dict) -> str:
    bench, methods = facts["benchmark"], facts["methods"]
    key = bench["answer_key"]
    scale = parts.scale_for([
        value
        for card in methods["cards"]
        for found in card["by_track"].values()
        for value in (found.get("share_high"), found.get("share_for_the_common_treatments"))
    ])
    block_rows = "".join(
        f"<tr><td>{esc(how[0].upper() + how[1:])}</td><td class=\"num\">{number(key['by_block'][name])}</td></tr>"
        for name, how in sorted(bench["blocks"].items(), key=lambda pair: -key["by_block"][pair[0]])
    )
    shown = facts["shown_first_by_method"]
    spread = parts.funnel([
        (parts.method_title(method), count, f"{number(count)} leads", "" if method != "transcription" else "alt")
        for method, count in sorted(shown.items(), key=lambda pair: -pair[1])
    ])

    body = f"""
<section class="card trust" id="test" aria-labelledby="test-h">
  <h2 id="test-h">The test that was written down before anything was run</h2>
  <p>One test for each track: do the methods together put a known treatment in the first ten leads for more genes than a plain list of the treatments
  that other diseases use? Three outcomes were named in advance, and all three would have been published exactly as they came.</p>
  <div class="tablewrap"><table class="t">
    <thead><tr><th>Track</th><th class="num">How much better the methods were</th><th class="num">How often chance alone would do this</th><th>Outcome</th></tr></thead>
    <tbody>{_registered_test(bench)}</tbody>
  </table></div>
  <p><b>{esc(_verdict(bench))}</b></p>
  <p class="small muted">What that means is that on these lists, knowing which treatments are commonly used is about as good as everything the methods do between them.
  What it does not mean is that the individual methods are worthless: the cards below give each method's own record.</p>
</section>

<section class="card" id="against" aria-labelledby="against-h">
  <h2 id="against-h">What it was measured against</h2>
  <p>{number(key['answers'])} recorded answers for other genetic diseases, gathered in four lists.</p>
  <div class="tablewrap"><table class="t">
    <thead><tr><th>How that list of answers was used</th><th class="num">Answers</th></tr></thead>
    <tbody>{block_rows}</tbody>
  </table></div>
  <div class="kpis" style="margin-top:14px">
    {parts.kpi(number(key['known_treatments']['drug']), "known medicines, over " + number(key['genes']['drug']) + " genes",
               _used_by_another(key, "drug") + " of them are also used by some other disease, which is why the bar is the common-treatments list and not chance.")}
    {parts.kpi(number(key['known_treatments']['nutrient']), "known nutrients, over " + number(key['genes']['nutrient']) + " genes",
               _used_by_another(key, "nutrient") + " of them are also used by some other disease. An answer key lists only what somebody wrote down, "
               "so a lead that is not in it is not known to be wrong.")}
    {parts.kpi(number(key['particular_to_their_disease']['drug']) + " and " + number(key['particular_to_their_disease']['nutrient']),
               "of those answers are used by no other disease, which is the part that cannot be got by knowing the common ones",
               "On that harder measure the numbers are small, and each card below gives them.")}
  </div>
  <p class="small muted" style="margin-top:12px">{esc(bench['limit'])}</p>
</section>

<section id="methods" aria-labelledby="methods-h">
  <h2 id="methods-h">The methods, one at a time</h2>
  <p class="muted">{esc(methods['limit'])}</p>
  <div class="card trust" id="correction" aria-labelledby="correction-h">
    <h3 id="correction-h">A correction to the figure for each kind of lead</h3>
    <p>{esc(bench['rate_correction']['what_happened'])}</p>
    <p>{esc(bench['rate_correction']['what_to_read'])}</p>
    <p class="small muted">{esc(bench['rate_correction']['what_does_not_change'])}</p>
  </div>
  <div class="card">{parts.LEGEND}</div>
  {''.join(_method_card(card, scale) for card in methods['cards'])}
</section>

<section class="card" id="spread" aria-labelledby="spread-h">
  <h2 id="spread-h">Where the leads a reader sees actually come from</h2>
  <p>Of the leads shown first across every gene, this is how many each method proposed.</p>
  {spread}
  <p class="small muted" style="margin-top:12px">More than nine in ten candidates come from the method with the weakest measured record.
  They are shown because deleting a whole method is how defensible leads were lost before, and because the figure beside each one says what it is worth.</p>
</section>

<section class="card trust" id="limits" aria-labelledby="limits-h">
  <h2 id="limits-h">What none of this can tell you</h2>
  <ul class="clean">{''.join(f'<li>{esc(line)}</li>' for line in bench['limits'])}</ul>
</section>
"""
    tabs = (
        ("test", "#test", "The registered test"),
        ("against", "#against", "What it was measured against"),
        ("methods", "#methods", "The methods"),
        ("spread", "#spread", "Where the leads come from"),
        ("limits", "#limits", "What it cannot tell you"),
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
    return page(
        title="How well this works, in counts",
        description=("A report card for every method behind the CDG treatment hypotheses: what each one did on other genetic diseases, in counts, "
                     "beside what guessing would have done. For non-commercial research use only."),
        heading="How well this works, in counts",
        lede=("Every number on this page was measured on other genetic diseases, with the disease being asked about held out of the measurement. "
              "None of it is about CDG, and none of it is blind."),
        banner=("No list of answers used here contains a gene behind one of these disorders, and every list had been opened before this release was "
                "designed. Every figure is therefore an upper limit on what these methods would do on something new."),
        body=body,
        here="benchmark.html",
        tabs=tabs,
        script=script,
    )


def run() -> dict:
    facts = _facts()
    written = {}
    for name, builder in (("index.html", landing), ("benchmark.html", benchmark)):
        text = builder(facts)
        io.write_text(paths.PUBLIC / name, text)
        written[name] = len(text)
    from . import deck, explorer

    written["explorer.html"] = len(io.write_text(paths.PUBLIC / "explorer.html", explorer.build(facts)).read_bytes())
    written["deck.html"] = len(io.write_text(paths.PUBLIC / "deck.html", deck.build(facts)).read_bytes())

    # `public/` is the whole of what is served, so the two small files a served folder needs are written here too.
    io.write_text(paths.PUBLIC / "robots.txt", "User-agent: *\nDisallow: /\n")
    io.write_json(paths.PUBLIC / "release.json", {k: v for k, v in facts["release"].items() if k != "comment"})
    return {"pages": len(written), "files": sum(1 for _ in paths.PUBLIC.rglob("*") if _.is_file()),
            **{name: f"{size:,} bytes" for name, size in sorted(written.items())}}
