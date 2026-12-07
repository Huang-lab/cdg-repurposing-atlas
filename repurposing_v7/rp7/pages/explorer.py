#!/usr/bin/env python3
"""The gene pages: one page for each of the 198 genes, in one offline file.

Everything is in the file, so it works with no connection, and a gene is reached by its own address (`#/gene/PMM2`), so a page can be linked to and bookmarked.

A gene page shows four things, in this order, because that is the order in which they deserve a reader's attention:

1. what has already been published for this gene, which is a record of something somebody saw;
2. what is proposed, each with the method that proposed it, the reason, and how often that kind of lead has turned out right;
3. what was recorded as tried without benefit, harmful or to be avoided, which is never proposed;
4. what a rule removed, with the rule, because a list with silent holes in it cannot be checked by anybody.

Addresses that earlier versions used still work and land in the right place, so a link somebody kept does not break.
"""
from __future__ import annotations

import csv
from collections import defaultdict

from .. import paths
from .shell import esc, number, page


def _rows(name: str) -> list[dict]:
    with open(paths.PUBLIC / "tables" / f"{name}.csv", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _per_gene() -> dict:
    """What a gene page shows, and nothing more.

    Only the leads that are shown first are carried in the page, with a count of the rest and a pointer to the table.
    Carrying every row would make a single file of more than five megabytes, most of it rows nobody reads before opening the table anyway.
    """
    summary = {row["gene"]: row for row in _rows("gene_summary")}
    leads: dict[str, dict[str, list]] = defaultdict(lambda: {"drug": [], "nutrient": []})
    more: dict[str, dict[str, int]] = defaultdict(lambda: {"drug": 0, "nutrient": 0})
    for track, name in (("drug", "approved_drug_leads"), ("nutrient", "nutrient_leads")):
        for row in _rows(name):
            if row["shown_first"] != "yes":
                more[row["gene"]][track] += 1
                continue
            leads[row["gene"]][track].append({
                "n": row["name"], "is": row["what_this_is"], "m": row["method"],
                "r": row["track_record"], "w": row["why"], "lo": row["lowered_because"], "with": row["shown_with"],
                "rec": row["records"], "q": row["quote"],
            })
    avoid: dict[str, list] = defaultdict(list)
    for row in _rows("tried_or_avoid"):
        avoid[row["gene"]].append({"n": row["intervention"], "why": row["why"], "could": row["could_a_method_propose_it"] == "yes"})
    return {
        gene: {
            "about": {k: summary[gene][k] for k in ("disorder", "disease_forms", "what_the_protein_does", "pathway")},
            "drug": leads[gene]["drug"], "nutrient": leads[gene]["nutrient"],
            "more": more[gene], "avoid": avoid.get(gene, []),
            "removed": int(summary[gene]["leads_removed_by_a_rule"]),
        }
        for gene in sorted(summary)
    }


def build(facts: dict) -> str:
    data = {"genes": _per_gene(), "facts": {
        "genes": {k: v for k, v in facts["genes"].items() if k != "limit"},
        "limits": facts["benchmark"]["limits"],
        "terms": facts["release"]["terms"],
    }}
    body = f"""
<h1>The genes</h1>
<p class="lede">One page for each of the {number(facts["genes"]["all"])} genes behind congenital disorders of glycosylation.
Choose a gene, or follow a link straight to one.</p>
<p><label for="pick">Gene</label> <select id="pick"></select> <span class="quiet" id="count"></span></p>
<p class="limit">{esc(facts["genes"]["limit"])}</p>
<div id="gene"></div>
"""
    script = """
<script>
(function(){
  var DATA = JSON.parse(document.getElementById('data').textContent);
  var genes = DATA.genes, names = Object.keys(genes).sort();
  var pick = document.getElementById('pick'), out = document.getElementById('gene');
  document.getElementById('count').textContent = names.length + ' genes';
  names.forEach(function(g){ var o=document.createElement('option'); o.value=g; o.textContent=g; pick.appendChild(o); });

  function esc(s){ return String(s==null?'':s).replace(/[&<>"]/g, function(c){ return {'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]; }); }

  function lead(l){
    var chips = '';
    if (l.is === 'published record') { chips += '<span class="chip good">already published</span>'; }
    else {
      chips += '<span class="chip">' + esc(l.m) + '</span>';
      chips += '<span class="chip">' + esc(l.r) + '</span>';
    }
    if (l.lo) { chips += '<span class="chip warn">lowered</span>'; }
    var extra = '';
    if (l.lo) { extra += '<p class="limit">Lowered because ' + esc(l.lo) + '</p>'; }
    if (l['with']) { extra += '<p class="limit">' + esc(l['with']) + '</p>'; }
    if (l.rec) { extra += '<p class="limit">Records: ' + esc(l.rec) + '</p>'; }
    if (l.q) { extra += '<p class="limit">&ldquo;' + esc(l.q) + '&rdquo;</p>'; }
    return '<div class="lead"><span class="name">' + esc(l.n) + '</span><div class="chips">' + chips + '</div>' +
           '<p class="why">' + esc(l.w) + '</p>' + extra + '</div>';
  }

  function section(title, items, more, table){
    var html = '<h3>' + esc(title) + '</h3>';
    if (!items.length) { html += '<p class="quiet">Nothing here for this gene.</p>'; }
    else { html += items.map(lead).join(''); }
    if (more) {
      html += '<p class="limit">' + more + ' more lead' + (more === 1 ? '' : 's') +
              ' for this gene are in <a href="tables/' + esc(table) + '" download>the full table</a>.</p>';
    }
    return html;
  }

  function show(g){
    var d = genes[g];
    if (!d) { out.innerHTML = '<p>No gene called ' + esc(g) + '.</p>'; return; }
    var a = d.about;
    var html = '<h2>' + esc(g) + (a.disorder ? ' &mdash; ' + esc(a.disorder) : '') + '</h2>';
    if (a.what_the_protein_does) { html += '<p>' + esc(a.what_the_protein_does) + '</p>'; }
    if (a.pathway) { html += '<p class="quiet">' + esc(a.pathway) + '</p>'; }
    html += section('Things to eat or take as a supplement', d.nutrient, d.more.nutrient, 'nutrient_leads.csv');
    html += section('Approved medicines', d.drug, d.more.drug, 'approved_drug_leads.csv');
    if (d.avoid.length) {
      html += '<h3>Tried without benefit, harmful, or to be avoided</h3>';
      html += '<p class="limit">None of these is ever proposed for this gene. Not being on this list does not mean a thing is safe.</p>';
      html += '<div class="scroll"><table><thead><tr><th>What</th><th>Why</th><th>Could a method have proposed it?</th></tr></thead><tbody>' +
        d.avoid.map(function(x){ return '<tr><td>' + esc(x.n) + '</td><td>' + esc(x.why) + '</td><td>' + (x.could ? 'yes' : 'no') + '</td></tr>'; }).join('') +
        '</tbody></table></div>';
    }
    if (d.removed) {
      html += '<h3>Removed by a rule</h3><p>' + d.removed + ' candidate' + (d.removed === 1 ? '' : 's') +
              ' for this gene were removed, each by a named rule. The rules are in <a href="tables/rule_register.csv" download>the rule table</a>.</p>';
    }
    html += '<div class="shelf"><p>' + esc(DATA.facts.terms) + '</p><ul>' +
      DATA.facts.limits.map(function(l){ return '<li>' + esc(l) + '</li>'; }).join('') + '</ul></div>';
    out.innerHTML = html;
  }

  var LEGACY = {'overview':'start','results':'start','tests':'methods','bench':'methods','confidence':'methods','sources':'tables'};
  function fromHash(){
    var h = (location.hash || '').replace(/^#\\/?/, '');
    var m = h.match(/^gene\\/(.+)$/);
    if (m) { return decodeURIComponent(m[1]).toUpperCase(); }
    var n = h.match(/^nutrient\\/(.+)$/);
    if (n) { return decodeURIComponent(n[1]).toUpperCase(); }
    if (LEGACY[h]) { return names[0]; }
    return names[0];
  }
  function go(){ var g = fromHash(); if (genes[g]) { pick.value = g; } show(pick.value); }
  pick.addEventListener('change', function(){ location.hash = '#/gene/' + pick.value; });
  window.addEventListener('hashchange', go);
  go();
})();
</script>"""
    return page("The genes", body + script, "explorer.html", data)
