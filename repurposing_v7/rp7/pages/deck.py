#!/usr/bin/env python3
"""The slides: the whole thing in order, for reading through rather than looking up.

Every figure comes from the facts file, so a slide cannot drift from the tables.
There is no slide about earlier versions and no comparison with them: this release describes itself.
"""
from __future__ import annotations

from .shell import esc, number, page


def _slide(number_of: int, title: str, body: str) -> str:
    return f'<section class="slide"><p class="quiet">Slide {number_of}</p><h2>{esc(title)}</h2>{body}</section>'


def build(facts: dict) -> str:
    genes, leads, methods, bench, rules_ = facts["genes"], facts["leads"], facts["methods"], facts["benchmark"], facts["rules"]
    best = max(
        (kind for card in methods["cards"] for kind in card["kinds_of_lead"] if kind["enough_to_tell"]),
        key=lambda k: -k["about_one_in"],
    )
    worst = min(
        (kind for card in methods["cards"] for kind in card["kinds_of_lead"] if kind["enough_to_tell"]),
        key=lambda k: -k["about_one_in"],
    )
    passed = [track for track, yes in bench["passed"].items() if yes]

    slides = [
        ("What this is", f"""
<p class="lede">Treatment hypotheses for the {number(genes['all'])} genes behind congenital disorders of glycosylation, each with a measure of how often that kind of reasoning
has turned out right on other genetic diseases.</p>
<p>{esc(facts['release']['terms'])}</p>"""),
        ("What a lead is, and what it is not", """
<p>A lead is a thing somebody could try at a bench, with a reason attached. It is not a treatment, not a dose, and not advice.</p>
<p>Some of what is listed here is not a lead at all but a record: something already published for that gene. Those are marked and come first.</p>"""),
        ("What is covered", f"""
<div class="cards">
<div class="card"><span class="figure">{number(genes['with_anything'])}</span>of {number(genes['all'])} genes have a published record or a lead</div>
<div class="card"><span class="figure">{number(genes['with_a_published_record'])}</span>genes have something already published</div>
<div class="card"><span class="figure">{number(leads['shown_first'])}</span>leads are shown first, of {number(leads['all'])} in all</div>
<div class="card"><span class="figure">{number(genes['with_nothing'])}</span>genes have nothing at all</div>
</div>
<p class="limit">{esc(genes['limit'])}</p>"""),
        ("How to read a gene page", """
<p>Published records first, then leads, then what was recorded as tried without benefit or to be avoided, then what a rule removed.</p>
<p>Every lead carries the method that proposed it, the reason in a sentence, and how often that kind of lead has turned out to be a known treatment.</p>"""),
        ("The methods", "".join(
            f"<p><strong>{esc(card['method'])}</strong>: {esc(card['what_it_does'])} Speaks for {number(card['speaks_for_cdg_genes'])} genes. "
            f"<span class=\"chip\">{esc(card['label_says'])}</span></p>" for card in methods["cards"])),
        ("What each kind of lead is worth", f"""
<p>The best kind of lead is right about 1 in {esc(best['about_one_in'])}: {esc(best['means'])}.</p>
<p>The weakest that can be judged at all is right about 1 in {esc(worst['about_one_in'])}: {esc(worst['means'])}.</p>
<p class="limit">{esc(methods['limit'])}</p>
<p class="go"><a class="chip" href="benchmark.html">Every method and every kind of lead, in counts</a></p>"""),
        ("How it was tested", f"""
<p>The same code that builds a gene page was scored, with the published records switched off and the disease being asked about held out.</p>
<p>It was scored against {number(bench['answer_key']['answers'])} recorded answers for other genetic diseases, from four lists.</p>
<p class="limit">{esc(bench['limit'])}</p>"""),
        ("The test that was registered in advance", f"""
<p>One test for each track, written down before anything was run: do the methods together put a known treatment in the first ten leads for more genes
than a plain list of the treatments that other diseases use?</p>
<p><strong>{esc('The methods beat that list on the ' + ' and '.join(passed) + ' track.' if passed else 'On neither track was there a clear difference.')}</strong></p>
<p class="limit">Three outcomes were named in advance, and all three would have been published as they came.</p>"""),
        ("Why that list is the bar, and not chance", """
<p>Most known treatments are used by more than one disease, so a list that simply knows which treatments are common does well while knowing nothing about the disease in front of it.</p>
<p>Beating chance is easy. Beating that list is the question worth asking.</p>"""),
        ("What is never proposed", f"""
<p>{number(facts['safeguards']['pairs'])} gene and intervention pairs across {number(facts['safeguards']['genes'])} genes are recorded as tried without benefit, harmful, or to be avoided.
{number(facts['safeguards']['a_method_could_have_proposed'])} of them are things a method here could otherwise have proposed, and none of those is ever shown.</p>
<p class="limit">{esc(facts['safeguards']['limit'])}</p>"""),
        ("Graded, not deleted", f"""
<p>{number(rules_['all'])} rules decide what becomes of a candidate: {number(rules_['that_remove'])} remove it, {number(rules_['that_lower'])} lower it, {number(rules_['that_mark'])} mark it.</p>
<p>A candidate is removed only for harm, for a known artefact of the reasoning, or because nobody can obtain the thing. Everything else is shown one grade down with the reason beside it.</p>
<p class="limit">{esc(rules_['limit'])}</p>"""),
        ("Rules written after seeing a known answer", f"""
<p>{number(rules_['written_after_seeing_a_known_answer'])} of the {number(rules_['all'])} rules were written after somebody had seen a treatment that is already known.</p>
<p>A rule of that kind cannot also be evidence that a method found the answer, so each one says so, in the published rule table.</p>"""),
        ("What this cannot tell you", "<ul>" + "".join(f"<li>{esc(line)}</li>" for line in bench["limits"]) + "</ul>"),
        ("Using it at a bench", """
<p>Start from the gene. Read what is already published before reading anything proposed.</p>
<p>Take the figure beside a lead for what it is: how often that kind of reasoning matched a known treatment in other diseases, not a probability that this lead works.</p>
<p>Check the tried-or-avoid list for that gene before planning anything.</p>"""),
        ("The tables", '<ul class="links">' + "".join(f'<li><a href="tables/{esc(name)}" download>{esc(name.replace(".csv", "").replace("_", " "))}</a></li>' for name in facts["tables"]) + "</ul>"),
    ]
    body = ('<h1>Treatment hypotheses for the CDG genes</h1>'
            '<p class="lede">The whole thing in order. Every figure comes from the published tables.</p>'
            + "".join(_slide(i, title, content) for i, (title, content) in enumerate(slides, 1)))
    style = "<style>.slide{border-top:1px solid var(--line);padding-top:1.1rem;margin-top:1.6rem}.slide h2{border:0;padding:0;margin:.1rem 0 .5rem}</style>"
    return page("Slides", style + body, "deck.html")
