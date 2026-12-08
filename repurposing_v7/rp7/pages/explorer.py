#!/usr/bin/env python3
"""The gene browser: one page for each gene, and four other sections, in one offline file.

Everything is in the file, so it works with no connection, and a gene has its own address (`#/gene/PMM2`), so a page can be linked to, bookmarked or cited.
Addresses that earlier releases published still work and land in the right place, so a link somebody kept does not become a dead end.

A gene page shows four things, in this order, because that is the order in which they deserve a reader's attention:

1. what has already been published for this gene, which is a record of something somebody saw;
2. what is proposed, each with the method that proposed it, the reason, and how often that kind of lead has turned out right;
3. what was recorded as tried without benefit, harmful or to be avoided, which is never proposed;
4. how much a rule removed, because a list with silent holes in it cannot be checked by anybody.

Only the leads that are shown first are carried in the page, with a count of the rest and a pointer to the table.
Carrying every row would make a single file of more than five megabytes, most of it rows nobody reads before opening the table anyway.
"""
from __future__ import annotations

import csv
import re
from collections import defaultdict

from .. import paths, relations
from . import parts
from .shell import number, page


def _rows(name: str) -> list[dict]:
    with open(paths.PUBLIC / "tables" / f"{name}.csv", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


# What a track is called in front of a reader. The code calls them drug and nutrient; neither word belongs on a page on its own.
TRACK = {"drug": "approved medicines", "nutrient": "nutrients and supplements"}


def _pathway(text: str) -> str:
    """Where in the cell this goes wrong, as a sentence rather than as a line out of a catalogue.

    The catalogue numbers its groups and separates them with a bar, neither of which means anything to somebody reading a gene page.
    """
    pieces = [re.sub(r"^\s*\d+(?:\.\d+)*\.?\s*", "", piece).strip() for piece in str(text or "").split("|")]
    return "; ".join(piece for piece in pieces if piece)


def _means(facts: dict) -> dict[str, dict[str, str]]:
    """What each kind of lead says, in words, keyed by the method and the kind. A reader never sees the short name of a kind."""
    return {card["method"]: {kind["grade"]: kind["means"] for kind in card["kinds_of_lead"]} for card in facts["methods"]["cards"]}


def _per_gene(facts: dict) -> dict:
    means = _means(facts)
    summary = {row["gene"]: row for row in _rows("gene_summary")}
    leads: dict[str, dict[str, list]] = defaultdict(lambda: {"drug": [], "nutrient": []})
    more: dict[str, dict[str, int]] = defaultdict(lambda: {"drug": 0, "nutrient": 0})
    for track, name in (("drug", "approved_drug_leads"), ("nutrient", "nutrient_leads")):
        for row in _rows(name):
            if row["shown_first"] != "yes":
                more[row["gene"]][track] += 1
                continue
            published = row["what_this_is"] == "published record"
            leads[row["gene"]][track].append({
                "k": row["rank"],
                "n": row["name"],
                "pub": 1 if published else 0,
                "m": row["method"],
                "says": means.get(row["method"], {}).get(row["kind_of_lead"], ""),
                "one": int(row["about_one_lead_in"]) if row["about_one_lead_in"] else None,
                "r": row["track_record"],
                "w": parts.plainly(row["why"]),
                "lo": row["lowered_because"],
                "mk": row["shown_with"],
                "rec": row["records"],
                "q": row["quote"],
            })
    avoid: dict[str, list] = defaultdict(list)
    for row in _rows("tried_or_avoid"):
        avoid[row["gene"]].append({"n": row["intervention"], "why": row["why"], "could": row["could_a_method_propose_it"] == "yes"})

    out = {}
    for gene, row in sorted(summary.items()):
        mine = leads[gene]
        methods = {lead["m"] for lead in mine["drug"] + mine["nutrient"] if lead["m"]}
        out[gene] = {
            "d": row["disorder"], "f": row["disease_forms"], "w": row["what_the_protein_does"],
            "p": _pathway(row["pathway"]),
            "pub": int(row["published_records"]), "sym": int(row["symptom_reports"]),
            "dn": int(row["drug_leads"]), "nn": int(row["nutrient_leads"]),
            "ds": int(row["drug_rows_shown_first"]), "ns": int(row["nutrient_rows_shown_first"]),
            "rm": int(row["leads_removed_by_a_rule"]),
            "drug": mine["drug"], "nutrient": mine["nutrient"], "more": more[gene],
            "avoid": avoid.get(gene, []),
            "only_weak": 1 if methods and methods <= {"transcription"} else 0,
        }
    return out


def _counts_sentence(kind: dict) -> str:
    """The sentence the tables print beside a lead, with every lead counted instead of the few the first-published figure kept from each disease."""
    every = kind["every_lead"]
    if not kind["enough_to_tell"]:
        return f"too few cases to tell ({number(every['known_treatments'])} of {number(every['leads'])} judged)"
    return f"{parts.kind_rate(kind)} ({number(every['known_treatments'])} of {number(every['leads'])} judged, from {number(kind['disease_groups'])} diseases)"


def _data(facts: dict) -> dict:
    register = {row["rule"]: row for row in _rows("rule_register")}
    removals = facts["rules"]["removals_by_rule"]
    rules = [
        {
            "n": row["name"], "does": row["does"], "track": TRACK.get(row["track"], row["track"]), "why": row["because"],
            "after": 1 if row["written_after_seeing_a_known_treatment"] == "yes" else 0,
            "took": removals.get(name, 0),
        }
        for name, row in sorted(register.items(), key=lambda pair: (pair[1]["does"], -removals.get(pair[0], 0), pair[0]))
    ]
    methods = [
        {
            "key": card["method"],
            "t": parts.method_title(card["method"]),
            "w": card["what_it_does"],
            "l": card["label_says"],
            "tag": parts.LABEL_TAG[card["label"]],
            "g": card["speaks_for_cdg_genes"],
            "shown": facts["shown_first_by_method"].get(card["method"], 0),
            # Every figure for a kind of lead counts every lead it showed. The table beside a lead holds the figure first published, which counted at most a few from any one disease.
            "kinds": [
                {"says": kind["means"], "one": kind["every_lead"]["about_one_in"] if kind["enough_to_tell"] else None,
                 "rate": parts.kind_rate(kind), "chance": parts.kind_rate_by_chance(kind), "first": parts.kind_rate_as_first_published(kind),
                 "counts": _counts_sentence(kind),
                 "n": kind["every_lead"]["leads"], "hit": kind["every_lead"]["known_treatments"], "from": kind["disease_groups"]}
                for kind in card["kinds_of_lead"]
            ],
            "why_not": card["why_not"],
        }
        for card in facts["methods"]["cards"]
    ]
    kinds = [(card["method"], kind["means"]) for card in facts["methods"]["cards"] for kind in card["kinds_of_lead"]]
    if len(kinds) != len(set(kinds)):
        raise ValueError("two kinds of lead of one method are said in the same words, so a lead cannot be matched to its figure by what it says")
    return {
        "genes": _per_gene(facts),
        "rules": rules,
        "methods": methods,
        # What one gene standing in for another means, taken from the module that decides it, so the page and the code cannot drift apart.
        "standing_in": [{"grade": grade, "says": says} for grade, says in relations.MEANING.items()],
        "tables": facts["tables"],
        "facts": {
            "genes": {k: v for k, v in facts["genes"].items() if k != "limit"},
            "leads": {k: v for k, v in facts["leads"].items() if k != "limit"},
            "rules": {k: v for k, v in facts["rules"].items() if k not in ("limit", "removals_by_rule")},
            "guards": facts["safeguards"],
            "limits": facts["benchmark"]["limits"],
            "correction": facts["benchmark"]["rate_correction"],
            "coverage_limit": facts["genes"]["limit"],
            "rules_limit": facts["rules"]["limit"],
            "track_limit": facts["methods"]["limit"],
        },
    }


SCRIPT = r"""
(function () {
  'use strict';
  var DATA = JSON.parse(document.getElementById('data').textContent);
  var GENES = DATA.genes, NAMES = Object.keys(GENES).sort(), F = DATA.facts;
  // The figure for each kind of lead counting every lead, found from the method and what the lead says. The table beside a lead holds the figure first published.
  var KIND = {};
  DATA.methods.forEach(function (m) { m.kinds.forEach(function (k) { KIND[m.key + '|' + k.says] = k; }); });
  var state = { tab: 'overview', gene: GENES.PMM2 ? 'PMM2' : NAMES[0], q: '', only: '', track: 'nutrient', avoidQ: '' };

  function $(id) { return document.getElementById(id); }
  function esc(s) { return String(s == null ? '' : s).replace(/[&<>"]/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]; }); }
  function n(v) { return Number(v).toLocaleString('en-US'); }
  function plural(count, one, many) { return count === 1 ? one : many; }

  function records(text) {
    var out = [];
    String(text || '').replace(/;/g, ' ').split(/\s+/).forEach(function (token) {
      token = token.replace(/,$/, '');
      if (token.indexOf('PMID:') === 0) { out.push('<a href="https://pubmed.ncbi.nlm.nih.gov/' + esc(token.slice(5)) + '/" target="_blank" rel="noopener noreferrer">paper ' + esc(token.slice(5)) + '</a>'); }
      else if (token.indexOf('NCT') === 0) {
        // The tables write a trial as NCT:NCT01234567, and a link to that whole token goes nowhere.
        var trial = token.replace(/^NCT:/, '');
        out.push('<a href="https://clinicaltrials.gov/study/' + esc(trial) + '" target="_blank" rel="noopener noreferrer">trial ' + esc(trial) + '</a>');
      }
    });
    return out.length ? '<div class="srcs">' + out.join('') + '</div>' : '';
  }

  function badgeClass(one) { return one == null ? 'r-thin' : (one <= 4 ? 'r-strong' : (one <= 20 ? 'r-fair' : 'r-thin')); }

  /* ---------- one lead ---------- */
  function leadCard(x, open) {
    var head, body;
    if (x.pub) {
      head = '<span class="rank r-known" title="already published for this gene">&#10003;</span>' +
        '<span class="head-row"><span class="nm">' + esc(x.n) + '</span><span class="tag tag-ok">already published for this gene</span></span>' +
        '<span class="rk">#' + esc(x.k) + '</span>' +
        '<span class="why">' + esc(x.w) + '</span>';
      body = (x.q ? '<blockquote class="quote">' + esc(x.q) + '</blockquote>' : '') + records(x.rec) +
        '<div class="kv"><div><b>What this is</b>A record of something somebody saw and wrote down, not a prediction of this package.</div></div>';
    } else {
      var kind = KIND[x.m + '|' + x.says];
      var one = kind ? kind.one : x.one;
      var rate = kind ? kind.rate : (x.one == null ? 'too few cases to tell' : 'about 1 in ' + x.one);
      head = '<span class="rank ' + badgeClass(one) + '" title="how often this kind of lead turned out to be a known treatment, counting every lead">' + esc(one == null ? '?' : '1/' + n(one)) + '</span>' +
        '<span class="head-row"><span class="nm">' + esc(x.n) + '</span>' +
        '<span class="tag tag-soft">' + esc(x.says || 'proposed by a method') + '</span>' +
        (x.lo ? '<span class="tag tag-caution">lowered</span>' : '') +
        (x.mk ? '<span class="tag tag-caution">read the caution</span>' : '') +
        '</span><span class="rk">#' + esc(x.k) + '</span>' +
        '<span class="why">' + esc(x.w) + '</span>';
      body = '<div class="kv">' +
        '<div><b>How often this kind of lead is right</b>' + esc(kind ? kind.counts : x.r) +
        (kind && kind.first !== kind.rate ? ' <span class="muted">First published as ' + esc(kind.first) + '.</span>' : '') + '</div>' +
        '<div><b>What the lead says</b>' + esc(x.says || 'proposed by a method') + '</div>' +
        '</div>' +
        (x.lo ? '<ul class="cavlist"><li>Lowered because ' + esc(x.lo) + '</li></ul>' : '') +
        (x.mk ? '<ul class="cavlist">' + x.mk.split(' | ').map(function (m) { return '<li>' + esc(m) + '</li>'; }).join('') + '</ul>' : '') +
        '<p class="small muted">' + esc(rate) + ' means that, counting every lead of this kind judged on other genetic diseases, that share turned out to be a known treatment. It is not the chance that this one works.</p>';
    }
    return '<details class="lead"' + (open ? ' open' : '') + '><summary>' + head + '</summary><div class="lbody">' + body + '</div></details>';
  }

  /* ---------- the gene page ---------- */
  function geneDetail() {
    var g = GENES[state.gene], el = $('g-main');
    if (!g || !el) { return; }
    var view = state.track;
    if (view === 'nutrient' && !g.nutrient.length && g.drug.length) { view = 'drug'; }
    if (view === 'drug' && !g.drug.length && g.nutrient.length) { view = 'nutrient'; }

    var h = '<div class="card accent-left"><h2>' + esc(state.gene) +
      (g.d ? ' <span class="muted" style="font-weight:400;font-size:0.68em">' + esc(g.d) + '</span>' : '') + '</h2>' +
      (g.w ? '<p class="muted" style="margin-top:4px">' + esc(g.w) + '</p>' : '') +
      '<dl class="facts">' +
      '<div><dt>Where in the cell this goes wrong</dt><dd>' + esc(g.p || 'not recorded') + '</dd></div>' +
      '<div><dt>Disease forms</dt><dd>' + esc(g.f || (state.gene + '-CDG')) + '</dd></div>' +
      '<div><dt>Already published</dt><dd>' + n(g.pub) + ' ' + plural(g.pub, 'record', 'records') +
      (g.sym ? ', and ' + n(g.sym) + ' about easing symptoms' : '') + '</dd></div>' +
      '<div><dt>Proposed in all</dt><dd>' + n(g.dn) + ' ' + plural(g.dn, 'medicine', 'medicines') + ', ' + n(g.nn) + ' ' + plural(g.nn, 'nutrient', 'nutrients') + '</dd></div>' +
      '<div><dt>On this page</dt><dd>' + n(g.ds) + ' ' + plural(g.ds, 'medicine', 'medicines') + ', ' + n(g.ns) + ' to eat or take</dd></div>' +
      '</dl></div>';

    if (g.avoid.length) {
      h += '<div class="card trust"><h3>Tried without benefit, harmful, or to be avoided for ' + esc(state.gene) + ' (' + g.avoid.length + ')</h3>' +
        '<p class="small muted">None of these is ever proposed for this gene. Not being on this list does not mean a thing is safe.</p>' +
        '<ul class="clean">' + g.avoid.map(function (a) {
          return '<li><b>' + esc(a.n) + '</b>: ' + esc(a.why) + (a.could ? ' <span class="tag tag-bad">a method here would otherwise have proposed it</span>' : '') + '</li>';
        }).join('') + '</ul></div>';
    }

    h += '<div class="seg" role="group" aria-label="Which list to show">' +
      '<button type="button" data-tr="nutrient" aria-pressed="' + (view === 'nutrient') + '"' + (g.nutrient.length ? '' : ' disabled') + '>Things to eat or take (' + g.nutrient.length + ')</button>' +
      '<button type="button" data-tr="drug" aria-pressed="' + (view === 'drug') + '"' + (g.drug.length ? '' : ' disabled') + '>Approved medicines (' + g.drug.length + ')</button>' +
      '</div>';

    var rows = g[view] || [];
    if (!g.drug.length && !g.nutrient.length) {
      h += '<div class="empty">Nothing is published for <b>' + esc(state.gene) + '</b> and no method proposed anything that survived the rules. ' +
        'That is a statement about what was read here, not about what is possible.</div>';
    } else {
      h += rows.map(function (x, i) { return leadCard(x, i === 0); }).join('');
      var rest = g.more[view] || 0;
      if (rest) {
        h += '<p class="small muted">' + n(rest) + ' further ' + plural(rest, 'lead', 'leads') + ' for this gene did not make the first page and ' +
          plural(rest, 'is', 'are') + ' in the published table of ' + (view === 'drug' ? 'medicines' : 'nutrients') + ', uncapped.</p>';
      }
    }
    if (g.rm) {
      h += '<div class="card"><h3>Removed by a rule</h3><p>' + n(g.rm) + ' ' + plural(g.rm, 'candidate', 'candidates') +
        ' for this gene ' + plural(g.rm, 'was', 'were') + ' removed, each by a named rule. ' +
        '<a href="#/rules">See what the rules are and what each one took out</a>.</p></div>';
    }
    el.innerHTML = h;
    Array.prototype.forEach.call(el.querySelectorAll('button[data-tr]'), function (b) {
      b.addEventListener('click', function () { state.track = b.getAttribute('data-tr'); geneDetail(); });
    });
  }

  function matching() {
    var q = state.q.trim().toLowerCase();
    return NAMES.filter(function (name) {
      var g = GENES[name];
      if (state.only === 'published' && !g.pub) { return false; }
      if (state.only === 'drug' && !g.drug.length) { return false; }
      if (state.only === 'nutrient' && !g.nutrient.length) { return false; }
      if (state.only === 'weak' && !g.only_weak) { return false; }
      if (state.only === 'none' && (g.drug.length || g.nutrient.length || g.pub)) { return false; }
      if (!q) { return true; }
      if (name.toLowerCase().indexOf(q) >= 0) { return true; }
      if ((g.d + ' ' + g.w + ' ' + g.p).toLowerCase().indexOf(q) >= 0) { return true; }
      return g.drug.concat(g.nutrient).some(function (x) { return x.n.toLowerCase().indexOf(q) >= 0; });
    });
  }

  function geneList() {
    var rows = matching(), ul = $('g-list');
    if (!ul) { return; }
    $('g-count').textContent = rows.length + ' of ' + NAMES.length + ' genes';
    if (!rows.length) {
      ul.innerHTML = '<li class="empty">No gene matches that.</li>';
      $('g-main').innerHTML = '<div class="empty">Clear the search, or widen the filter, to open a gene.</div>';
      return;
    }
    if (rows.indexOf(state.gene) < 0) { state.gene = rows[0]; }
    ul.innerHTML = rows.map(function (name) {
      var g = GENES[name];
      var badge = g.pub
        ? '<span class="count ev">' + g.pub + ' published</span>'
        : (g.drug.length + g.nutrient.length
          ? '<span class="count">' + (g.drug.length + g.nutrient.length) + ' leads</span>'
          : '<span class="count dim">nothing</span>');
      return '<li><a href="#/gene/' + encodeURIComponent(name) + '"' + (name === state.gene ? ' aria-current="true"' : '') + '>' +
        '<span><span class="sym">' + esc(name) + '</span><span class="sub">' + esc(g.d || g.w || '') + '</span></span>' + badge + '</a></li>';
    }).join('');
    geneDetail();
  }

  function genesPage() {
    $('view').innerHTML = '<div class="split">' +
      '<div class="side" role="group" aria-label="Find a gene">' +
      '<label class="sr-only" for="g-q">Search by gene, disorder or the name of a lead</label>' +
      '<input id="g-q" type="search" placeholder="Search gene, disorder or lead" autocomplete="off" value="' + esc(state.q) + '">' +
      '<label class="sr-only" for="g-only">Show only</label>' +
      '<select id="g-only">' +
      '<option value="">All ' + NAMES.length + ' genes</option>' +
      '<option value="published"' + (state.only === 'published' ? ' selected' : '') + '>Has something already published</option>' +
      '<option value="nutrient"' + (state.only === 'nutrient' ? ' selected' : '') + '>Has a nutrient lead</option>' +
      '<option value="drug"' + (state.only === 'drug' ? ' selected' : '') + '>Has a medicine lead</option>' +
      '<option value="weak"' + (state.only === 'weak' ? ' selected' : '') + '>Has leads only from the weakest method</option>' +
      '<option value="none"' + (state.only === 'none' ? ' selected' : '') + '>Has nothing at all</option>' +
      '</select>' +
      '<p class="small muted" id="g-count"></p>' +
      '<ul class="list" id="g-list"></ul></div>' +
      '<div class="main" id="g-main"></div></div>';
    $('g-q').addEventListener('input', function (e) { state.q = e.target.value; geneList(); });
    $('g-only').addEventListener('change', function (e) { state.only = e.target.value; geneList(); });
    geneList();
  }

  /* ---------- the other sections ---------- */
  function overviewPage() {
    var examples = ['PMM2', 'MPI', 'PGM1', 'SLC35C1', 'ALG1', 'CAD'].map(function (name) {
      return '<a class="chip" href="#/gene/' + name + '">' + name + '</a>';
    }).join(' ');
    $('view').innerHTML =
      '<div class="starttop">' +
      '<div class="card accent-left findgene"><h2>Open a gene</h2>' +
      '<p class="muted">Every one of the ' + n(F.genes.all) + ' genes has a page. Start from the gene behind the disorder you are reading about.</p>' +
      '<div class="row"><label class="sr-only" for="o-q">Gene name</label>' +
      '<input id="o-q" type="search" placeholder="for example PMM2" autocomplete="off" enterkeyhint="go">' +
      '<a class="btn primary" href="#/genes">Browse all genes</a></div>' +
      '<p class="msg small muted" id="o-msg" role="status" aria-live="polite"></p>' +
      '<p class="small"><span class="muted">For example:</span> ' + examples + '</p></div>' +
      '<div class="card"><h2>How to read a gene page</h2><ul class="clean">' +
      '<li><b>Records come first.</b> A row marked as already published is something somebody saw and wrote down, with the paper or the trial beside it.</li>' +
      '<li><b>Then leads.</b> Each one carries the reason it was proposed and how often that kind of reasoning turned out to be a known treatment on other diseases.</li>' +
      '<li><b>Then what to avoid.</b> Anything recorded as tried without benefit, harmful or to be avoided is listed and is never proposed.</li>' +
      '<li><b>The small square</b> on the left of a row is that figure at a glance: the lower the second number, the better the record behind it.</li>' +
      '</ul></div></div>' +
      '<div class="kpis">' +
      kpi(n(F.genes.with_anything) + ' of ' + n(F.genes.all), 'genes have a published record or at least one lead', F.coverage_limit) +
      kpi(n(F.genes.with_a_published_record), 'genes have something already published for them', 'A published record is a report somebody wrote, and only says it was a trial where it says so.') +
      kpi(n(F.leads.shown_first), 'leads are shown first, of ' + n(F.leads.all) + ' in all', 'A cap governs what is seen first and never what exists; every one is in the tables.') +
      kpi(n(F.leads.removed_by_a_rule), 'candidates a rule removed before anybody saw them', F.rules_limit) +
      kpi(n(F.guards.pairs) + ' pairs', 'are recorded as tried without benefit, harmful or to be avoided, and are never proposed', F.guards.limit) +
      kpi(n(F.genes.with_nothing) + ' of ' + n(F.genes.all), 'genes have nothing at all, not even one lead', 'Nothing passed the rules from the sources read here, which is not the same as nothing being possible.') +
      '</div>' +
      '<div class="card trust"><h2>What this cannot tell you</h2><ul class="clean">' +
      F.limits.map(function (l) { return '<li>' + esc(l) + '</li>'; }).join('') +
      '<li>Nothing here was tested at a bench by this project, and no clinical specialist and no glycosylation biochemist has read these lists.</li>' +
      '</ul></div>';
    var box = $('o-q'), msg = $('o-msg');
    function open() {
      var g = (box.value || '').trim().toUpperCase();
      if (!g) { return; }
      if (!GENES[g]) { msg.textContent = 'No gene of that name is in these lists.'; return; }
      location.hash = '#/gene/' + encodeURIComponent(g);
    }
    box.addEventListener('keydown', function (e) { if (e.key === 'Enter') { e.preventDefault(); open(); } });
    box.addEventListener('input', function () { msg.textContent = ''; });
  }

  function kpi(value, says, limit) {
    return '<div class="kpi"><span class="val">' + esc(value) + '</span><span class="lbl">' + esc(says) + '</span>' +
      '<span class="sub"><b>What limits it:</b> ' + esc(limit) + '</span></div>';
  }

  function avoidPage() {
    var all = [];
    NAMES.forEach(function (name) { GENES[name].avoid.forEach(function (a) { all.push({ g: name, n: a.n, why: a.why, could: a.could }); }); });
    var q = state.avoidQ.trim().toLowerCase();
    var rows = all.filter(function (r) { return !q || (r.g + ' ' + r.n + ' ' + r.why).toLowerCase().indexOf(q) >= 0; });
    $('view').innerHTML = '<div class="card trust"><h2>Tried without benefit, harmful, or to be avoided (' + all.length + ' pairs)</h2>' +
      '<p>Every pair here is withheld from everything the methods propose. ' + n(F.guards.a_method_could_have_proposed) +
      ' of them are things a method here could otherwise have proposed, and none of those is ever shown.</p>' +
      '<p class="small muted">' + esc(F.guards.limit) + '</p>' +
      '<div style="max-width:430px;margin-top:12px"><label class="sr-only" for="a-q">Filter this list</label>' +
      '<input id="a-q" type="search" placeholder="Filter by gene, thing or reason" value="' + esc(state.avoidQ) + '"></div></div>' +
      '<div class="card"><p class="small muted" id="a-count">' + rows.length + ' of ' + all.length + ' pairs</p>' +
      '<div class="tablewrap"><table class="t"><thead><tr><th>Gene</th><th>What</th><th>Why it is not proposed</th><th>Could a method have proposed it</th></tr></thead>' +
      '<tbody id="a-body">' + rows.map(avoidRow).join('') + '</tbody></table></div></div>';
    $('a-q').addEventListener('input', function (e) {
      state.avoidQ = e.target.value;
      var text = state.avoidQ.trim().toLowerCase();
      var keep = all.filter(function (r) { return !text || (r.g + ' ' + r.n + ' ' + r.why).toLowerCase().indexOf(text) >= 0; });
      $('a-body').innerHTML = keep.map(avoidRow).join('');
      $('a-count').textContent = keep.length + ' of ' + all.length + ' pairs';
    });
  }

  function avoidRow(r) {
    return '<tr><td><a href="#/gene/' + encodeURIComponent(r.g) + '">' + esc(r.g) + '</a></td><td>' + esc(r.n) + '</td><td>' + esc(r.why) + '</td>' +
      '<td>' + (r.could ? '<span class="tag tag-bad">yes, and it is blocked</span>' : '<span class="tag">no</span>') + '</td></tr>';
  }

  function rulesPage() {
    var groups = [['removes', 'Removes the candidate', 'A candidate is removed only for harm, for a known artefact of the reasoning, or because nobody can obtain the thing.'],
                  ['lowers', 'Lowers it, and it stays visible', 'It is shown one grade down, with the reason printed beside it.'],
                  ['marks', 'Marks it with a caution', 'The caution is printed on every lead the rule touches.']];
    var html = '<div class="card"><h2>What becomes of a candidate</h2>' +
      '<p>' + n(F.rules.all) + ' rules decide, and nothing else does. ' + n(F.rules.that_remove) + ' remove, ' + n(F.rules.that_lower) + ' lower, ' +
      n(F.rules.that_mark) + ' mark.</p><p class="small muted">' + esc(F.rules_limit) + '</p>' +
      '<p class="small muted">' + n(F.rules.written_after_seeing_a_known_answer) + ' of the ' + n(F.rules.all) +
      ' rules were written after somebody had seen a treatment that is already known. A rule of that kind cannot also be evidence that a method found the answer, and each one is marked below.</p></div>';
    groups.forEach(function (group) {
      var mine = DATA.rules.filter(function (r) { return r.does === group[0]; });
      html += '<div class="card"><h3>' + esc(group[1]) + ' (' + mine.length + ')</h3><p class="small muted">' + esc(group[2]) + '</p>' +
        '<div class="tablewrap"><table class="t"><thead><tr><th>The rule</th><th>Why</th><th>Which list</th><th class="num">Candidates it took out</th></tr></thead><tbody>' +
        mine.map(function (r) {
          return '<tr><td><b>' + esc(r.n) + '</b>' + (r.after ? ' <span class="tag tag-caution">written after seeing a known answer</span>' : '') + '</td>' +
            '<td>' + esc(r.why) + '</td><td>' + esc(r.track) + '</td><td class="num">' + (r.took ? n(r.took) : '-') + '</td></tr>';
        }).join('') + '</tbody></table></div></div>';
    });
    $('view').innerHTML = html;
  }

  function methodsPage() {
    var html = '<div class="card"><h2>The five methods</h2>' +
      '<p>Each proposes candidates on its own, grades its own leads, and leaves every removal to the rules. A lead carries the name of the method that proposed it.</p>' +
      '<p class="small muted">' + esc(F.track_limit) + '</p>' +
      '<p style="margin-top:12px"><a class="btn primary" href="benchmark.html">See every method in counts, with what it was measured against</a></p></div>' +
      '<div class="card trust"><h3>A correction to the figure for each kind of lead</h3><p>' + esc(F.correction.what_happened) + '</p><p>' + esc(F.correction.what_to_read) + '</p>' +
      '<p class="small muted">' + esc(F.correction.what_does_not_change) + '</p></div>';
    DATA.methods.forEach(function (m) {
      html += '<div class="card"><h3>' + esc(m.t) + ' <span class="tag ' + esc(m.tag) + '">' + esc(m.l) + '</span></h3>' +
        '<p>' + esc(m.w) + '</p>' +
        '<p class="muted">It speaks for <b>' + n(m.g) + '</b> genes, and ' + n(m.shown) + ' of the leads shown first came from it.</p>' +
        (m.why_not ? '<p class="small muted">' + esc(m.why_not) + '</p>' : '') +
        '<div class="tablewrap"><table class="t kinds"><thead><tr><th>What the lead says</th><th class="num">So about</th><th class="num">A random pick would be right</th><th class="num">Judged</th><th class="num">Were known treatments</th><th class="num">From this many diseases</th><th class="num">First published as</th></tr></thead><tbody>' +
        m.kinds.map(function (k) {
          return '<tr><td>' + esc(k.says) + '</td><td class="num"><b>' + esc(k.rate) + '</b></td><td class="num">' + esc(k.chance) + '</td>' +
            '<td class="num">' + n(k.n) + '</td><td class="num">' + n(k.hit) + '</td><td class="num">' + n(k.from) + '</td>' +
            '<td class="num muted">' + esc(k.first) + '</td></tr>';
        }).join('') + '</tbody></table></div></div>';
    });
    html += '<div class="card"><h3>What it means for one gene to stand in for another</h3>' +
      '<p>Two of the five methods lean on this: one raises a gene that could cover for the broken one, and one borrows a treatment from a gene close by. ' +
      'A gene is a backup for another when two ways of running the same reaction differ by exactly that one gene, when the two carry the same enzyme activities, ' +
      'or when they are two names for one protein. Nothing is deleted for being a weak backup; it is shown as a weak one.</p>' +
      '<ul class="clean">' + DATA.standing_in.map(function (s) {
        return '<li>' + esc(s.says.charAt(0).toUpperCase() + s.says.slice(1)) + '.</li>';
      }).join('') + '</ul>' +
      '<p class="small muted">Two genes that sit side by side in one machine and cannot run it alone are not backups for each other, whatever their family says, ' +
      'and raising one of them cannot cover for the other.</p></div>';
    html += '<div class="card"><h3>The tables behind every page</h3><p>Everything shown here is in these files, uncapped.</p><ul class="dl-list">' +
      DATA.tables.map(function (name) { return '<li><a href="tables/' + esc(name) + '" download>' + esc(TABLE_SAYS[name] || name) + '</a></li>'; }).join('') +
      '</ul></div>';
    $('view').innerHTML = html;
  }

  var TABLE_SAYS = {
    'approved_drug_leads.csv': 'every approved medicine proposed for every gene, with its reason and its track record',
    'nutrient_leads.csv': 'every nutrient and supplement proposed for every gene, with its reason and its track record',
    'tried_or_avoid.csv': 'every pair recorded as tried without benefit, harmful or to be avoided',
    'gene_summary.csv': 'one line for each gene: what it does, and how much is here for it',
    'method_report_card.csv': 'one line for each method and each kind of lead, with the counts behind its track record',
    'rule_register.csv': 'every rule, what it does to a candidate, and whether it was written after seeing a known answer',
    'evidence_sources.csv': 'every paper and trial cited, and whether it was found where it says it is'
  };

  /* ---------- moving between sections ---------- */
  var VIEWS = { overview: overviewPage, genes: genesPage, avoid: avoidPage, rules: rulesPage, methods: methodsPage };
  var DOWNLOAD = { genes: ['approved_drug_leads.csv', 'the medicines table'], avoid: ['tried_or_avoid.csv', 'the avoid table'],
                   rules: ['rule_register.csv', 'the rule table'], methods: ['method_report_card.csv', 'the report card'],
                   overview: ['gene_summary.csv', 'the gene summary'] };

  function show(which) {
    state.tab = VIEWS[which] ? which : 'overview';
    Array.prototype.forEach.call(document.querySelectorAll('nav.tabs a[data-tab]'), function (a) {
      if (a.getAttribute('data-tab') === state.tab) { a.setAttribute('aria-current', 'page'); } else { a.removeAttribute('aria-current'); }
    });
    var get = $('btn-csv');
    if (get) {
      var pick = DOWNLOAD[state.tab];
      if (state.tab === 'genes' && state.track === 'nutrient') { pick = ['nutrient_leads.csv', 'the nutrients table']; }
      get.setAttribute('href', 'tables/' + pick[0]);
      get.textContent = 'Download ' + pick[1];
    }
    VIEWS[state.tab]();
  }

  /* An address an earlier release published still lands where a reader expects. */
  var OLD = { overview: 'overview', start: 'overview', results: 'overview', 'key-results': 'overview', genes: 'genes', avoid: 'avoid',
              bench: 'methods', tests: 'methods', confidence: 'methods', safety: 'rules', methods: 'methods', sources: 'methods', rules: 'rules' };

  function fromHash() {
    var h = (location.hash || '').replace(/^#\/?/, '');
    var gene = h.match(/^(?:gene|nutrient|drug)\/(.+)$/);
    if (gene) {
      var name = decodeURIComponent(gene[1]).toUpperCase();
      if (GENES[name]) { state.gene = name; }
      if (gene[0].indexOf('nutrient/') === 0) { state.track = 'nutrient'; }
      if (gene[0].indexOf('drug/') === 0) { state.track = 'drug'; }
      return 'genes';
    }
    return OLD[h] || 'overview';
  }

  window.addEventListener('hashchange', function () { show(fromHash()); });
  show(fromHash());
})();
"""


def build(facts: dict) -> str:
    tabs = (
        ("overview", "#/overview", "Start here"),
        ("genes", "#/genes", f"Genes ({number(facts['genes']['all'])})"),
        ("avoid", "#/avoid", "Tried or avoid"),
        ("rules", "#/rules", "What is removed, and why"),
        ("methods", "#/methods", "The methods"),
    )
    return page(
        title="The genes, one page each",
        description=("One page for each gene behind a congenital disorder of glycosylation: what is already published, what is proposed and why, "
                     "and what is never proposed. For non-commercial research use only."),
        heading="The genes, one page each",
        lede=(f"One page for each of the {number(facts['genes']['all'])} genes behind congenital disorders of glycosylation. "
              "What has already been published comes first, then what is proposed and why, then what is recorded as tried without benefit or to be avoided."),
        banner=("Every lead is a hypothesis for laboratory testing, never a clinical recommendation, a dose or a schedule. "
                "The figure beside a lead says how often that kind of reasoning matched a known treatment on other genetic diseases, counting every lead, and never that this one works."),
        body='<div class="empty">Opening the gene browser.</div>',
        here="explorer.html",
        tabs=tabs,
        controls='<a class="btn" id="btn-csv" href="tables/gene_summary.csv" download>Download the table</a>',
        data=_data(facts),
        script=SCRIPT,
    )
