#!/usr/bin/env python3
"""The four pages: where to start, the genes, how well it works, and the slides.

Every figure comes from `outputs/facts/facts.json`, and every headline figure is printed with the sentence that says what limits it, immediately after it.
A number without its limit is the thing this package most wants to avoid putting in front of a reader.
"""
from __future__ import annotations

import csv
import json

from .. import io, paths
from .shell import esc, number, page


def _facts() -> dict:
    return json.loads(paths.FACTS_FILE.read_text(encoding="utf-8"))


def _rows(name: str) -> list[dict]:
    with open(paths.PUBLIC / "tables" / f"{name}.csv", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _figure(value, says: str, limit: str = "") -> str:
    return (f'<div class="card"><span class="figure">{esc(value)}</span>{esc(says)}'
            + (f'<p class="limit">{esc(limit)}</p>' if limit else "") + "</div>")


# ----------------------------------------------------------------------------------------------- where to start
def landing(facts: dict) -> str:
    genes, leads, methods, bench = facts["genes"], facts["leads"], facts["methods"], facts["benchmark"]
    passed = [track for track, yes in bench["passed"].items() if yes]
    verdict = ("On neither track did the methods together clearly beat a list of the treatments that other diseases use."
               if not passed else f"The methods beat that list on the {' and '.join(passed)} track.")
    options = "".join(f'<option value="{esc(row["gene"])}">' for row in _rows("gene_summary"))
    body = f"""
<h1>Treatment hypotheses for the 198 genes behind CDG</h1>
<p class="lede">Congenital disorders of glycosylation are caused by faults in single genes. This page lists, for each of those genes, things that might be worth trying at a laboratory bench,
and says for every one of them how often that kind of reasoning has turned out right on other genetic diseases.</p>
<p><strong>Nothing here is a treatment or a recommendation.</strong> {esc(facts["release"]["terms"])}</p>

<h2>Look up a gene</h2>
<p><label for="gene">Type a gene name, then open its page.</label></p>
<p><input id="gene" list="genes" placeholder="for example PMM2" autocomplete="off"> <a class="chip" id="go" href="explorer.html">Open the gene page</a></p>
<datalist id="genes">{options}</datalist>

<h2>What is here, in numbers</h2>
<div class="cards">
{_figure(number(genes["with_anything"]) + " of " + number(genes["all"]), "genes with at least one published record or one lead", genes["limit"])}
{_figure(number(genes["with_a_published_record"]), "genes with something already published for them", "A published record is a report somebody wrote, not a trial result, unless it says so.")}
{_figure(number(leads["shown_first"]), "leads shown first across all genes", "The rest are in the tables; a cap governs what is seen first and never what exists.")}
{_figure(number(leads["removed_by_a_rule"]), "candidates a rule removed", facts["rules"]["limit"])}
</div>

<h2>How well it works</h2>
<p>{esc(verdict)} Three of the {esc(methods["all"])} methods have a measured track record, one is weak, and one cannot be tested here at all.</p>
<p class="limit">{esc(bench["limit"])}</p>
<p class="go"><a class="chip" href="benchmark.html">See what each method is worth, in counts</a></p>

<h2>The three pages</h2>
<div class="cards">
<div class="card"><h3><a href="explorer.html">The genes</a></h3><p>One page for each of the {esc(genes["all"])} genes: what is published, what is proposed, what was ruled out, and why.</p></div>
<div class="card"><h3><a href="benchmark.html">How well it works</a></h3><p>One card for each method, in counts, with what the measurement cannot tell you.</p></div>
<div class="card"><h3><a href="deck.html">The slides</a></h3><p>The whole thing in order, for reading through rather than looking up.</p></div>
</div>

<h2>The tables</h2>
<p>Everything on these pages is in these files, uncapped.</p>
<ul class="links">{''.join(f'<li><a href="tables/{esc(name)}" download>{esc(name.replace(".csv", "").replace("_", " "))}</a></li>' for name in facts["tables"])}</ul>

<h2>What this cannot tell you</h2>
<ul>{''.join(f'<li>{esc(line)}</li>' for line in bench["limits"])}</ul>
"""
    script = """
<script>
(function(){
  var box=document.getElementById('gene'), go=document.getElementById('go');
  function target(){ var g=(box.value||'').trim().toUpperCase(); return 'explorer.html'+(g?'#/gene/'+encodeURIComponent(g):''); }
  box.addEventListener('input', function(){ go.setAttribute('href', target()); });
  box.addEventListener('keydown', function(e){ if(e.key==='Enter'){ location.href=target(); } });
})();
</script>"""
    return page("Treatment hypotheses for the 198 CDG genes", body + script, "index.html")


# ----------------------------------------------------------------------------------------------- how well it works
def benchmark(facts: dict) -> str:
    bench, methods = facts["benchmark"], facts["methods"]
    key = bench["answer_key"]
    rows = []
    for track, found in bench["registered_test"].items():
        outcome = "better" if found["difference"] > 0 and found["p"] < 0.025 else ("no clear difference" if found["p"] >= 0.025 else "worse")
        rows.append(f"<tr><td>{esc(track)}</td><td>{found['difference']:+.3f}</td><td>{found['p']:.2f}</td><td>{esc(outcome)}</td></tr>")

    cards = []
    for card in methods["cards"]:
        kinds = "".join(
            f"<tr><td>{esc(kind['grade'])}</td><td>{esc(kind['means'])}</td><td>{number(kind['leads'])}</td>"
            f"<td>{number(kind['known_treatments_among_them'])}</td><td>{number(kind['disease_groups'])}</td>"
            f"<td>{('about 1 in ' + str(kind['about_one_in'])) if kind['enough_to_tell'] else 'too few to tell'}</td></tr>"
            for kind in card["kinds_of_lead"]
        )
        shape = {"tested": "good", "weak": "warn", "none": "warn", "untestable": "warn", "few": "warn"}[card["label"]]
        sentences = []
        for track, found in card["by_track"].items():
            if not found["leads_shown"]:
                continue
            sentences.append(
                f"On {number(found['genes_tested'])} other genetic diseases on the {track} list, it put a known treatment in the first ten leads for "
                f"{number(found['genes_with_one_in_the_first_ten'])} of them. Picking ten at random would do that for about "
                f"{found['share_by_chance'] * found['genes_tested']:.0f}, and a list of the treatments other diseases use for about "
                f"{found['share_for_the_common_treatments'] * found['genes_tested']:.0f}. "
                f"Of the leads it showed, at least {number(found['leads_that_are_known_treatments'])} of {number(found['leads_shown'])} were known treatments. "
                f"It found {number(found['treatments_no_other_disease_uses'])} treatments that no other disease uses, out of {number(found['genes_with_such_a_treatment'])} chances. "
                f"It put {number(found['harmful_pairs_shown'])} of the {number(found['harmful_pairs'])} pairs known to be harmful or to have failed into a first ten."
            )
        why_not = f'<p class="limit">{esc(card["why_not"])}</p>' if card["why_not"] else ""
        cards.append(f"""
<h3 id="method-{esc(card['method'])}">{esc(card['method'])} <span class="chip {shape}">{esc(card['label_says'])}</span></h3>
<p>{esc(card['what_it_does'])}</p>
<p>It speaks for <strong>{number(card['speaks_for_cdg_genes'])}</strong> of the {number(card['of_cdg_genes'])} CDG genes.</p>
{''.join(f'<p>{esc(s)}</p>' for s in sentences)}
{why_not}
<div class="scroll"><table><thead><tr><th>Kind of lead</th><th>What that means</th><th>Judged</th><th>Were known treatments</th><th>From this many diseases</th><th>So about</th></tr></thead>
<tbody>{kinds}</tbody></table></div>
""")

    body = f"""
<h1>How well this works, in counts</h1>
<p class="lede">Every number on this page was measured on <strong>other</strong> genetic diseases, with the disease being asked about held out.
None of it is about CDG, and none of it is blind.</p>

<h2>The test that was registered before any of it was run</h2>
<p>Before anything was scored, one test was written down for each track: that the methods together put a known treatment in the first ten leads for more genes
than a plain list of the treatments that other diseases use. That list knows nothing about the disease in front of it, and it is a strong one.</p>
<div class="scroll"><table><thead><tr><th>Track</th><th>Difference</th><th>How often chance alone would do this</th><th>Outcome</th></tr></thead><tbody>{''.join(rows)}</tbody></table></div>
<p class="limit">Three outcomes were named in advance and all three would have been published as they came. This is the one that came.</p>

<h2>What was it measured against</h2>
<p>{number(key['answers'])} recorded answers for other genetic diseases, from four lists:
{esc(', '.join(f"{name.replace('_', ' ')} ({how})" for name, how in bench['blocks'].items()))}.</p>
<p>That is {number(key['known_treatments']['drug'])} known drug treatments over {number(key['genes']['drug'])} genes,
and {number(key['known_treatments']['nutrient'])} known nutrient treatments over {number(key['genes']['nutrient'])} genes.</p>
<p class="limit">{esc(bench['limit'])}</p>

<h2>The methods, one at a time</h2>
{''.join(cards)}

<h2>What none of this can tell you</h2>
<ul>{''.join(f'<li>{esc(line)}</li>' for line in bench['limits'])}</ul>
"""
    return page("How well this works", body, "benchmark.html")


def run() -> dict:
    facts = _facts()
    written = {}
    for name, builder in (("index.html", landing), ("benchmark.html", benchmark)):
        text = builder(facts)
        io.write_text(paths.PUBLIC / name, text)
        written[name] = len(text)
    from . import explorer, deck

    written["explorer.html"] = len(io.write_text(paths.PUBLIC / "explorer.html", explorer.build(facts)).read_bytes())
    written["deck.html"] = len(io.write_text(paths.PUBLIC / "deck.html", deck.build(facts)).read_bytes())

    # `public/` is the whole of what is served, so the two small files a served folder needs are written here too.
    io.write_text(paths.PUBLIC / "robots.txt", "User-agent: *\nDisallow: /\n")
    io.write_json(paths.PUBLIC / "release.json", {k: v for k, v in facts["release"].items() if k != "comment"})
    return {"pages": len(written), "files": sum(1 for _ in paths.PUBLIC.rglob("*") if _.is_file()),
            **{name: f"{size:,} bytes" for name, size in sorted(written.items())}}
