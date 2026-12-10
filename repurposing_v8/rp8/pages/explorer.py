#!/usr/bin/env python3
"""The gene browser: one page for each gene, and four other sections, in one offline file.

Everything is in the file, so it works with no connection, and a gene has its own address (`#/gene/PMM2`), so a page can be linked to, bookmarked or cited.

A gene page shows, in this order, because it is the order in which things deserve a reader's attention:

1. what has already been published for the gene, which is a record of something somebody saw. This is every record, including the ones that are no item of either list (a gene therapy, a diet, a
   medicine that is only in trials), because they are the ones a reader of a rare disease most wants to find;
2. the *main list*: the kinds of lead that were clearly better than guessing on the list the methods were built on, in the order fixed before any other list was opened. The first few are open, and the rest
   of that gene's main list is one click away;
3. the reports of symptom relief, kept apart from the rest;
4. the *exploratory* leads, open by default and grouped by method: the kinds that could not be shown to be better than guessing, each with the figure that says so. The best few of each method are carried in the
   page, and the rest are in the table, with a link to the file that holds this gene.

Beside every lead is what its kind of lead has done on other genetic diseases, counted on every lead and never on a handful, and the list that figure was counted on, so that a reader is told whether it
was a list that was blind or one that had been seen. A figure that cannot be given says so in words and is never drawn as zero.

**How the file stays small.** The reasons beside the leads are fifteen thousand sentences made from a few templates, so the file holds each phrase once and each reason as the list of phrases it is made of.
This is lossless: the reasons are joined back exactly as they were written, and a test puts every one of them back and compares it with the table.
"""
from __future__ import annotations

import re
from collections import defaultdict

from .. import relations
from ..benchmark import report_card
from ..tables import build as tables, trail, trail_graph, trail_map, trail_sources
from . import parts
from .shell import number, page

TRACKS = report_card.TRACKS
TRACK_WORDS = parts.TRACK_WORDS
TIERS = {"no disease group in the lists": 0, "one": 1, "two or three": 2, "four or more": 3}


class Phrases:
    """Each phrase of a reason, once, and each reason as the numbers of the phrases it is made of. A phrase ends where a comma or a semicolon and the space after it end, and nothing is lost in the cut."""

    CUT = re.compile(r"(?<=[,;] )")

    def __init__(self) -> None:
        self.words: list[str] = []
        self._index: dict[str, int] = {}

    def encode(self, text: str) -> list[int]:
        out = []
        for piece in self.CUT.split(text):
            if piece not in self._index:
                self._index[piece] = len(self.words)
                self.words.append(piece)
            out.append(self._index[piece])
        return out

    def decode(self, ids: list[int]) -> str:
        return "".join(self.words[i] for i in ids)


class Pool:
    """Each exact string once, and each use of it as its number, for the words of a step that are short and used again and again: a name, a relation, an address."""

    def __init__(self) -> None:
        self.items: list[str] = []
        self._index: dict[str, int] = {}

    def add(self, text: str) -> int:
        if text not in self._index:
            self._index[text] = len(self.items)
            self.items.append(text)
        return self._index[text]


# What the page may not print, which is the same as what no page of the package may print (`tests/test_v8_pages.py` holds every page to it): a record whose identifier is a code of the package or of
# the Human Phenotype Ontology, or one that the plain words say otherwise (a reaction of the metabolic model), is not carried, and the link that opens it is. The table has every record.
# The sources that have a page for one record, by the name a reader sees: the record is named beside the link that opens it. A source that has none (a score of a model, a record of the graph, a row of a table)
# is named, and its link opens the resource, so an identifier beside it would say nothing a reader can use.
HAS_A_PAGE_FOR_A_RECORD = frozenset(source.name for source in trail_sources.SOURCES.values() if source.has_a_page_for_each_record)
# An item of the list of medicines is a ChEMBL molecule, a ChEMBL molecule with the form it was found in after two colons (a salt, a brand), or a code of the lists' own with no ChEMBL record.
THE_CHEMBL_RECORD = re.compile(r"CHEMBL([0-9]+)(?:::|$)")
A_CODE_NO_READER_READS = re.compile(r"\bHP:\d|\b[A-Z]\d\b|\b[a-z]+_[a-z_]+\b")


# How a box and an arrow of a map is drawn: the class of the page's style sheet for each kind that `trail_map` has. A kind with no class would be drawn as nothing, so a test holds the two lists to each other.
BOX_CLASS = {trail_map.COMPOUND: "gmid", trail_map.ENZYME: "genz", trail_map.THE_GENES_PROTEIN: "gbrk", trail_map.REACTION: "grxn"}
ARROW_CLASS = {trail_map.REACTION_ARROW: "", trail_map.STOPPED: "stop", trail_map.BLOCKS: "tee", trail_map.LINK: "dash"}


def _maps(strings: Pool) -> tuple[list, dict[str, int]]:
    """Every map of the chemistry, once, and its place in the list by name.

    A map is `[side, [how the item joins, its words], [[box, name, note], ...], [[arrow, genes or words, direction], ...]]`: the side is 0 where the item joins the first box and 1 where it joins the last, a box or an arrow is the class that draws it,
    its words are numbers of the list of strings (a note that is not there is -1), and the direction of an arrow is 0 where it goes from the box on the left to the box on the right and 1 where it goes the other way.
    """
    rows: dict[str, list[dict]] = defaultdict(list)
    for row in tables.read_rows("metabolic_maps"):
        rows[row["map"]].append(row)
    names = sorted(rows)
    encoded = []
    for name in names:
        found = trail_map.Map.from_rows(rows[name])
        if found.name != name:
            raise ValueError(f"the map {name} of the table draws a map that is named {found.name}")
        said = lambda text: strings.add(parts.plainly(text))      # noqa: E731
        encoded.append([
            0 if found.side == trail_map.LEFT else 1, [strings.add(ARROW_CLASS[found.joins.kind]), said(found.joins.text)],
            [[strings.add(BOX_CLASS[box.kind]), said(box.text), said(box.note) if box.note else -1] for box in found.boxes],
            [[strings.add(ARROW_CLASS[arrow.kind]), said(arrow.text), 0 if arrow.points == trail_map.RIGHT else 1] for arrow in found.arrows],
        ])
    return encoded, {name: place for place, name in enumerate(names)}


def _trail_steps(phrases: Phrases) -> tuple[dict[tuple[str, str, str], list], dict]:
    """The steps behind every lead, by (gene, list, item): for each reason of the lead its method and its steps, and the pools the steps are made of.

    A step is `[branch, source, from, says, to, record, address, note]`: the branch the step is on (0 is the reasoning, 1 and up a possible link), the source and the address as numbers of the lists that
    are carried beside (0 for a step the method took itself, and -1 for a record that was kept with no address to open), the three words of the step as numbers of the list of strings, the record as one (0 for none) and the note as phrases. A record of the
    knowledge graph is a long pair of identifiers that is in the published table and not here, because the page names the source it came from and links to the graph.
    A reason that walks through the metabolic model also has the place of its map of the chemistry in the list of maps, as a third piece.
    """
    strings, sources, addresses = Pool(), Pool(), Pool()
    maps, place = _maps(strings)
    by_lead: dict[tuple[str, str, str], dict[int, dict]] = {}
    for row in tables.read_rows("lead_trails"):
        reason = by_lead.setdefault((row["gene"], row["track"], row["item"]), {}).setdefault(int(row["reason"]), {"m": row["method"], "s": []})
        if row["map"]:
            reason["p"] = place[row["map"]]
        own, unlinked = row["is_a"] == trail.THE_METHODS_OWN, row["is_a"] == trail.AN_UNLINKED_RECORD
        shown = (row["is_a"] == trail.A_RECORD and row["source"] in HAS_A_PAGE_FOR_A_RECORD and parts.plainly(row["record"]) == row["record"] and not A_CODE_NO_READER_READS.search(row["record"])
                 and row["record"] not in (row["from"], row["to"]))      # a record that is only the name the step already says (a clinical feature is cited by its name) is not said twice
        record = row["record"] if shown else ""
        reason["s"].append([
            int(row["branch"]), 0 if own else -1 if unlinked else sources.add(row["source"]) + 1,
            strings.add(parts.plainly(row["from"])), strings.add(parts.plainly(row["says"])), strings.add(parts.plainly(row["to"])),
            strings.add(record) + 1 if record else 0, 0 if own or unlinked else addresses.add(row["address"]) + 1,
            phrases.encode(parts.plainly(row["note"])) if row["note"] else [],
        ])
    leads = {key: [[found[number]["m"], found[number]["s"], *([found[number]["p"]] if "p" in found[number] else [])] for number in sorted(found)] for key, found in by_lead.items()}
    return leads, {"s": strings.items, "src": sources.items, "adr": addresses.items, "maps": maps}


def _pathway(text: str) -> str:
    """Where in the cell this goes wrong, as a sentence rather than as a line out of a catalogue: the catalogue numbers its groups and separates them with a bar, neither of which means anything to a reader."""
    pieces = [re.sub(r"^\s*\d+(?:\.\d+)*\.?\s*", "", piece).strip() for piece in str(text or "").split("|")]
    return "; ".join(piece for piece in pieces if piece)


def _by_gene(rows: list[dict]) -> dict[str, list[dict]]:
    found: dict[str, list[dict]] = defaultdict(list)
    for row in rows:
        found[row["gene"]].append(row)
    return found


def _kind_figures(facts: dict) -> tuple[list[str], dict]:
    """What each kind of lead has done on each track, in words, in the order of the methods: the figure that is read beside every lead of that kind, and what the three families of lists each found.

    The figure is the one the table beside it carries (see `tables.build._figure`): the most trusted list that has enough leads to tell, and a kind that no list can tell says so in words with its counts.
    """
    report = facts["report"]
    names: list[str] = []
    out: dict[str, dict] = {track: {} for track in TRACKS}
    for card in report["cards"]:
        for kind in card["kinds_of_lead"]:
            names.append(kind["kind"])
            for track in TRACKS:
                chosen = kind["headline"][track]
                told = chosen["family"] is not None
                figures = chosen["figures"]
                counted_on = chosen["counted_on"]
                out[track][kind["kind"]] = {
                    "says": kind["means"], "sec": kind["section"][track], "m": card["method"],
                    "tag": list(parts.label_tag(figures["label"], report_card.LABEL_TAG)),
                    "line": parts.counts_sentence(figures, told=told),
                    "from": parts.FAMILY_WORDS[counted_on] if counted_on else "no list, because no lead of this kind was shown for a test gene",
                    "blind": chosen["family"] == "first_look",
                    "leak": [parts.leakage_words(entry) for entry in report_card.overlap_on(card, counted_on, track)],
                    "fam": [[parts.FAMILY_WORDS[family], f"{number(kind['by_list'][family][track]['hits'])} of {number(kind['by_list'][family][track]['leads'])}", kind["by_list"][family][track]["label"]]
                            for family in report_card.FAMILIES],
                }
    return names, out


def _method_cards(facts: dict) -> list[dict]:
    """What the page says of each method: what it does, what it was learned on, what it cannot do, what it found on each track, and where its inputs overlap a list of answers."""
    report = facts["report"]
    out = []
    for card in report["cards"]:
        head, leak = {}, {}
        for track in TRACKS:
            chosen = card["headline"][track]
            told = chosen["family"] is not None
            figures = chosen["figures"]
            head[track] = {
                "tag": list(parts.label_tag(figures["label"], report_card.LABEL_TAG)), "line": parts.counts_sentence(figures, told=told) if card["can_be_tested"] else "it cannot be tested on other diseases",
                "from": parts.FAMILY_WORDS[chosen["counted_on"]] if chosen["counted_on"] else "", "blind": chosen["family"] == "first_look",
            }
            leak[track] = [[parts.FAMILY_WORDS[family], parts.leakage_words(entry)] for family in report_card.FAMILIES for entry in card["by_list"][family][track]["leakage"]]
        out.append({
            "key": card["method"], "t": card["title"], "s": card["short"], "w": card["what_it_does"], "g": card["speaks_for_cdg_genes"], "of": card["of_cdg_genes"],
            "test": card["can_be_tested"], "why_not": card["why_not"], "learned": parts.plainly(card["learned_on"]), "cannot": parts.plainly(card["cannot"]),
            "inputs": [parts.input_name(name) for name in card["inputs"]], "head": head, "leak": leak, "kinds": [kind["kind"] for kind in card["kinds_of_lead"]],
        })
    return out


def _records_of(gene: str, rows_by_track: dict, outside: list[dict], order: list[tuple[str, str]]) -> list[dict]:
    """Every published record and every report of symptom relief of a gene, once: the ones whose item a list holds come from the table of that track, and the rest from the table of other records.

    A record that two lists hold (mannose is a medicine and a nutrient) is one record. They are in the order the evidence gives them, the strongest first.
    """
    found: dict[tuple[str, str], dict] = {}
    for track in TRACKS:
        for row in rows_by_track[track].get(gene, ()):
            if row["what_this_is"] == "lead":
                continue
            key = (row["name"], row["why"])
            made = found.setdefault(key, {"n": row["name"], "s": 1 if row["section"] == tables.SYMPTOM else 0, "t": "", "w": row["why"], "r": row["records"], "q": row["quote"]})
            made.setdefault("in", []).append(track)
    for row in outside:
        found.setdefault((row["name"], row["why"]), {"n": row["name"], "s": 1 if row["section"] == tables.SYMPTOM else 0, "t": row["what_it_is"], "w": row["why"], "r": row["records"], "q": row["quote"]})
    place = {key: i for i, key in enumerate(order)}
    return sorted(found.values(), key=lambda record: (record["s"], place.get((record["n"], record["w"]), len(place)), record["n"]))


def _lead(row: dict, kind_place: dict[str, int], phrases: Phrases, trails: dict, track: str) -> dict:
    out = {"n": row["name"], "c": kind_place[f"{row['method']}/{row['kind_of_lead']}"], "w": phrases.encode(parts.plainly(row["why"])), "u": int(row["disease_groups_that_use_it"] or 0), "h": TIERS[row["how_common_it_is"]]}
    out["tr"] = trails[(row["gene"], track, row["item"])]
    chembl = THE_CHEMBL_RECORD.match(row["item"]) if track == "drug" else None
    if chembl:
        out["i"] = int(chembl.group(1))      # for the look-up links: the ChEMBL record of the medicine. A medicine that the lists name by a code of their own has none, and is looked up by its name alone.
    if row["lowered_because"]:
        out["l"] = parts.plainly(row["lowered_because"])
    if row["shown_with"]:
        out["k"] = [parts.plainly(mark) for mark in row["shown_with"].split(" | ")]
    if row["also_proposed_by"]:
        out["a"] = row["also_proposed_by"].split(";")
    if row["shown_first"] != "yes":
        out["x"] = 1                       # carried so that the main list can be opened to the end, and not one of the leads that are shown first
    return out


def _per_gene(facts: dict, kind_names: list[str], phrases: Phrases, trails: dict) -> dict:
    place = {name: i for i, name in enumerate(kind_names)}
    summary = {row["gene"]: row for row in tables.read_rows("gene_summary")}
    rows = {track: _by_gene(tables.read_rows(name)) for track, name in (("drug", "approved_drug_leads"), ("nutrient", "nutrient_leads"))}
    outside = _by_gene(tables.read_rows("other_published_records"))
    avoid: dict[str, list] = defaultdict(list)
    for row in tables.read_rows("tried_or_avoid"):
        avoid[row["gene"]].append({"n": row["intervention"], "why": row["why"], "could": 1 if row["could_a_method_propose_it"] == "yes" else 0})
    files = {track: {} for track in TRACKS}
    for track, name in (("drug", "approved_drug_leads"), ("nutrient", "nutrient_leads")):
        for path in tables.table_files(name):
            for gene in {row["gene"] for row in tables.read_file(path)}:
                files[track][gene] = path.name
    helps, eases = tables.evidence()

    out = {}
    for gene, row in sorted(summary.items()):
        order = [(e["intervention"], tables.why_of_a_record(e)) for e in helps.get(gene, []) + eases.get(gene, [])]
        by_track = {}
        for track in TRACKS:
            mine = [r for r in rows[track].get(gene, ()) if r["what_this_is"] == "lead"]
            main = [r for r in mine if r["section"] == tables.MAIN]
            groups: dict[str, list[dict]] = {}
            for r in mine:
                if r["section"] == tables.EXPLORATORY:
                    groups.setdefault(r["method"], []).append(r)
            by_track[track] = {
                "main": [_lead(r, place, phrases, trails, track) for r in main],
                "expl": [[method, [_lead(r, place, phrases, trails, track) for r in found if r["shown_first"] == "yes"], sum(1 for r in found if r["shown_first"] != "yes")] for method, found in groups.items()],
                "n": len(mine), "nm": len(main), "file": files[track].get(gene, ""),
            }
        out[gene] = {
            "d": row["disorder"], "f": row["disease_forms"], "w": row["what_the_protein_does"], "p": _pathway(row["pathway"]),
            "pub": int(row["published_records"]), "sym": int(row["symptom_reports"]), "rm": int(row["leads_removed_by_a_rule"]),
            "rec": _records_of(gene, rows, outside.get(gene, []), order), "t": by_track, "avoid": avoid.get(gene, []),
        }
    return out


def _data(facts: dict) -> dict:
    register = {row["rule"]: row for row in tables.read_rows("rule_register")}
    removals = facts["rules"]["removals_by_rule"]
    rules = [
        {"n": row["name"], "does": row["does"], "track": TRACK_WORDS.get(row["track"], "both lists"), "why": row["because"],
         "after": 1 if row["written_after_seeing_a_known_treatment"] == "yes" else 0, "took": removals.get(name, 0)}
        for name, row in sorted(register.items(), key=lambda pair: (pair[1]["does"], -removals.get(pair[0], 0), pair[0]))
    ]
    kind_names, kinds = _kind_figures(facts)
    phrases = Phrases()
    trails, pools = _trail_steps(phrases)
    genes = _per_gene(facts, kind_names, phrases, trails)
    return {
        "genes": genes, "trail": {**pools, "heading": parts.TRAIL_HEADING, "legend": parts.TRAIL_LEGEND, "links": trail_graph.ABOUT_THE_LINKS, "links_heading": trail_graph.LINKS_HEADING,
                              "short": trail_graph.picture_words(), "warn": trail_graph.SAYS["contraindicated_in"], "columns": list(trail_graph.PICTURE_COLUMNS), "about": trail_graph.PICTURE_ABOUT, "warning": trail_graph.PICTURE_WARNING,
                              "swipe": trail_graph.PICTURE_SWIPE, "records": trail_graph.RECORDS_HEADING, "label": trail_graph.PICTURE_LABEL,
                              "chem": {"heading": trail_map.HEADING, "about": trail_map.ABOUT, "stopped": trail_map.STOPPED_WORDS, "records": trail_map.RECORDS_HEADING, "label": trail_map.LABEL, "item": trail_map.THE_ITEM}},
        "lookup": {"heading": parts.LOOKUP_HEADING, "links": [list(pair) for pair in parts.LOOKUP_LINKS], "note": parts.LOOKUP_NOTE}, "kinds": kinds, "kind_names": kind_names, "words": phrases.words, "rules": rules, "methods": _method_cards(facts),
        # What one gene standing in for another means, taken from the module that decides it, so the page and the code cannot drift apart.
        "standing_in": [{"grade": grade, "says": says} for grade, says in relations.MEANING.items()],
        "tables": [{"name": entry["name"], "files": entry["files"], "rows": entry["rows"], "says": parts.TABLE_SAYS[entry["name"]]} for entry in facts["tables"]],
        "tracks": TRACK_WORDS,
        "overlap": {"tag": parts.OVERLAP_TAG, "title": parts.OVERLAP_TITLE},
        "examples": list(parts.EXAMPLE_GENES),
        "hpo": {"statement": facts["credits"]["hpo"]["statement"], "citation": facts["credits"]["hpo"]["citation"]},
        "credits": parts.credit_list(facts),
        "facts": {
            "genes": {k: v for k, v in facts["genes"].items() if k != "limit"}, "leads": {k: v for k, v in facts["leads"].items() if k != "limit"},
            "records": {k: v for k, v in facts["records"].items() if k != "limit"},
            "rules": {k: v for k, v in facts["rules"].items() if k not in ("limit", "removals_by_rule")}, "guards": facts["safeguards"],
            "limits": facts["benchmark"]["limits"], "coverage_limit": facts["genes"]["limit"], "rules_limit": facts["rules"]["limit"], "track_limit": facts["methods"]["limit"],
            "sections_limit": facts["leads"]["sections_limit"], "published_limit": facts["records"]["limit"], "benchmark_limit": facts["benchmark"]["limit"],
            "frozen_on": facts["when"]["frozen_on"], "scored_on": facts["when"]["scored_on"],
        },
    }


SCRIPT = r"""
(function () {
  'use strict';
  var DATA = JSON.parse(document.getElementById('data').textContent);
  var GENES = DATA.genes, NAMES = Object.keys(GENES).sort(), F = DATA.facts, K = DATA.kinds, KN = DATA.kind_names, WORDS = DATA.words, OVERLAP = DATA.overlap;
  var BY_METHOD = {};
  DATA.methods.forEach(function (m) { BY_METHOD[m.key] = m; });
  var state = { tab: 'overview', gene: GENES.PMM2 ? 'PMM2' : NAMES[0], q: '', only: '', track: 'drug', avoidQ: '', method: '' };
  var shownGene = '';      // the gene whose page is drawn now: the list is redrawn on every key of the search, and the page of a gene (the trails and the maps of every lead) only when the gene is another one
  // A symbol is looked up without regard to case, and the gene is then named as the data names it: C18orf32 is not C18ORF32.
  var UPPER = {};
  NAMES.forEach(function (name) { UPPER[name.toUpperCase()] = name; });

  function $(id) { return document.getElementById(id); }
  function esc(s) { return String(s == null ? '' : s).replace(/[&<>"]/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]; }); }
  function n(v) { return Number(v).toLocaleString('en-US'); }
  function plural(count, one, many) { return count === 1 ? one : many; }
  function why(ids) { return ids.map(function (i) { return WORDS[i]; }).join(''); }
  function tableLinks(name) {
    var t = DATA.tables.filter(function (x) { return x.name === name; })[0];
    return t ? t.files.map(function (f) { return '<a href="tables/' + esc(f) + '" download>' + esc(f.replace(/\.csv$/, '').replace(/_/g, ' ')) + '</a>'; }).join(', ') : '';
  }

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

  var COMMON = [
    'No disease group in the lists of answers uses it, so a list that simply knows the common treatments would never find it.',
    'One disease group in the lists of answers uses it.',
    'Two or three disease groups in the lists of answers use it.',
    'Four or more disease groups in the lists of answers use it, so a list of the common treatments would find it without any method.'
  ];

  /* ---------- one record, and one lead ---------- */
  function recordCard(r, open) {
    var what = r.s ? 'reported to ease a symptom' : 'already published for this gene';
    var head = '<span class="rank r-known" title="' + esc(what) + '">&#10003;</span>' +
      '<span class="head-row"><span class="nm">' + esc(r.n) + '</span><span class="tag ' + (r.s ? 'tag-soft' : 'tag-ok') + '">' + esc(what) + '</span>' +
      (r.t ? '<span class="tag">' + esc(r.t) + '</span>' : '') + '</span><span class="rk"></span>' +
      '<span class="why">' + esc(r.w) + '</span>';
    var body = (r.q ? '<blockquote class="quote">' + esc(r.q) + '</blockquote>' : '') +
      (/^no source was kept/.test(r.r) ? '<p class="small muted">' + esc(r.r) + '.</p>' : records(r.r)) +
      '<p class="small muted">A record of something somebody saw and wrote down, and not a prediction of this package.' +
      (r.in ? '' : ' It is not an item of the list of medicines or of the list of nutrients, so no lead can be compared with it.') + '</p>';
    return '<details class="lead"' + (open ? ' open' : '') + '><summary>' + head + '</summary><div class="lbody">' + body + '</div></details>';
  }

  /* ---------- the possible links of the graph, drawn ---------- */
  // One row for each chain of links (the drug, what it is linked to, the gene or its disease): the drug is one tall box on the left, a box on the right is shared by the rows that reach the same end, and
  // an arrow between two boxes carries the relation in a few words and points the way the graph records it. The rows are straight, so the picture needs no measuring and no script after it is made.
  function picture(x, chains) {
    var T = DATA.trail, S = T.s;
    function side(step, left) { return S[step[2]] === left || (S[step[4]] !== left); }       // true when the step is recorded from the box on the left to the box on the right
    var rows = [], ends = [], by = {};
    chains.forEach(function (steps) {
      var one = steps[0], two = steps[1], first = side(one, x.n), middle = first ? S[one[4]] : S[one[2]], row;
      if (two) {
        var second = side(two, middle);
        row = { a: [S[one[3]], first], m: middle, b: [S[two[3]], second], e: second ? S[two[4]] : S[two[2]] };
      } else { row = { a: [S[one[3]], first], e: middle }; }
      if (!by[row.e]) { by[row.e] = []; ends.push(row.e); }
      if (!by[row.e].some(function (r) { return r.m === row.m && r.a[0] === row.a[0] && r.a[1] === row.a[1] && (!r.b || (r.b[0] === row.b[0] && r.b[1] === row.b[1])); })) { by[row.e].push(row); }
    });
    ends.forEach(function (e) { rows = rows.concat(by[e]); });
    function edge(link, col, to) {
      var said = T.short[link[0]] || link[0], warn = link[0] === T.warn;
      return '<span class="gedge ' + (link[1] ? 'fwd' : 'rev') + (warn ? ' warn' : '') + '" style="grid-column:' + col + ';grid-row:' + to + '"><span class="glab">' + esc(said) + '</span><span class="gline"></span></span>';
    }
    var longest = Math.max.apply(null, x.n.split(/\s+/).map(function (w) { return w.length; }));       // the drug column is as wide as the longest word of the name, so that a name is never broken in the middle of a word
    var h = '<div class="gpic" role="img" tabindex="0" aria-label="' + esc(T.label) + '"><div class="graph" style="--gd:' + longest + '">' +
      T.columns.map(function (c, i) { return '<span class="ghead" style="grid-column:' + (1 + 2 * i) + '">' + esc(c) + '</span>'; }).join('') +
      '<span class="gnode gdrug" style="grid-column:1;grid-row:2 / span ' + rows.length + '">' + esc(x.n) + '</span>', at = 2;
    ends.forEach(function (e) {
      by[e].forEach(function (row, i) {
        var r = at + i;
        h += row.b ? edge(row.a, 2, r) + '<span class="gnode gmid" style="grid-column:3;grid-row:' + r + '">' + esc(row.m) + '</span>' + edge(row.b, 4, r) : edge(row.a, '2 / 5', r);
      });
      h += '<span class="gnode gend" style="grid-column:5;grid-row:' + at + ' / span ' + by[e].length + '">' + esc(e) + '</span>';
      at += by[e].length;
    });
    var warns = rows.some(function (r) { return r.a[0] === T.warn || (r.b && r.b[0] === T.warn); });
    return h + '</div></div><p class="small muted">' + esc(T.about) + (warns ? ' ' + esc(T.warning) : '') + ' <span class="swipe">' + esc(T.swipe) + '</span></p>';
  }

  /* ---------- the chemistry behind a lead, drawn ---------- */
  // One lane of boxes with an arrow between every two, read from left to right: the box that is the protein of this gene is in orange, a reaction of the model is a solid arrow with the genes that can run it written on it,
  // and a link that no reaction records is dashed. The lead's own item (the drug or the nutrient) sits above the end of the lane that the walk reaches it from, with a short arrow down into it. Like the graph above, it is
  // plain boxes and lines, so that nothing is measured: a column is as wide as the longest word that goes in it, so that a name is never broken in the middle of a word. Every cell says its own place (--c, --r), so that on
  // a phone the style sheet can stack them in the order they are written, which is the order they are read: the lane from the top down, and an item that joins the last box under it, with its arrow going up.
  function chemistry(x, track, m) {
    var C = DATA.trail.chem, S = DATA.trail.s, boxes = m[2], arrows = m[3], stopped = false, lane = '', template = [], last = 2 * boxes.length - 1;
    function longest(text) { return Math.max.apply(null, text.split(/[\s\/,-]+/).map(function (w) { return w.length; })); }
    var first = m[0] === 0, at = first ? 1 : last, itemWidth = longest(x.n);
    function cell(cls, c, r, inside) { return '<span class="' + cls + '" style="--c:' + c + ';--r:' + r + '">' + inside + '</span>'; }
    boxes.forEach(function (b, i) {
      var col = 2 * i + 1, name = S[b[1]], note = b[2] < 0 ? '' : S[b[2]], need = Math.max(longest(name), note ? longest(note) : 0, col === at ? itemWidth : 0);
      template.push('minmax(calc(' + Math.ceil(need * 1.12) + 'ch + 24px), 1fr)');
      lane += cell('gnode gx ' + S[b[0]], col, 3, '<span class="gname">' + esc(name) + '</span>' + (note ? '<span class="gnote">' + esc(note) + '</span>' : ''));
      if (i < arrows.length) {
        var a = arrows[i], said = S[a[1]], cls = S[a[0]];
        stopped = stopped || cls === 'stop';
        template.push(said ? 'minmax(84px, .8fr)' : 'minmax(48px, .4fr)');
        lane += cell('gedge ' + (a[2] === 0 ? 'fwd' : 'rev') + (cls ? ' ' + cls : ''), col + 1, 3, '<span class="glab">' + esc(said) + '</span><span class="gline"></span>');
      }
    });
    var itemBox = cell('gnode gx gdrug', at, 1, '<span class="gname">' + esc(x.n) + '</span><span class="gnote">' + esc(C.item[track]) + '</span>'),
      join = cell('gvert ' + S[m[1][0]] + (first ? '' : ' up') + (at === last && last > 1 ? ' end' : ''), at, 2, '<span class="glab">' + esc(S[m[1][1]]) + '</span><span class="gvline"></span>');
    return '<div class="gpic" role="img" tabindex="0" aria-label="' + esc(C.label) + '"><div class="graph chem" style="--cols:' + template.join(' ') + '">' + (first ? itemBox + join + lane : lane + join + itemBox) + '</div></div>' +
      '<p class="small muted">' + esc(C.about) + (stopped ? ' ' + esc(C.stopped) : '') + '</p>';
  }

  /* ---------- where a lead comes from ---------- */
  function trailHtml(x, track) {
    if (!x.tr || !x.tr.length) { return ''; }
    var T = DATA.trail;
    function word(i) { return esc(T.s[i]); }
    function step(st) {
      var own = st[1] === 0, unlinked = st[1] < 0;
      var said = '<span class="tx"><b>' + word(st[2]) + '</b> ' + word(st[3]) + ' <b>' + word(st[4]) + '</b></span>';
      var source = own ? '<span class="town">the method\'s own step</span>' : unlinked ? '<span class="town">a record with no address to open</span>' :
        '<a class="tsrc" href="' + esc(T.adr[st[6] - 1]) + '" target="_blank" rel="noopener noreferrer">' + esc(T.src[st[1] - 1]) + (st[5] ? ' <span class="trec">' + word(st[5] - 1) + '</span>' : '') + '</a>';
      var note = st[7].length ? '<span class="tnote">' + esc(why(st[7])) + '</span>' : '';
      return '<li class="tstep ' + (own ? 'own' : 'rec') + '">' + said + source + note + '</li>';
    }
    return '<div class="trail"><h4>' + esc(T.heading) + '</h4><p class="small muted">' + esc(T.legend) + '</p>' + x.tr.map(function (reason, i) {
      var steps = reason[1], branches = {};
      steps.forEach(function (s) { if (s[0] > 0) { (branches[s[0]] = branches[s[0]] || []).push(s); } });
      var keys = Object.keys(branches).sort(function (a, b) { return a - b; });
      return '<section class="treason">' +
        (x.tr.length > 1 ? '<p class="treason-head">Reason ' + (i + 1) + ' of ' + x.tr.length + ': ' + esc(BY_METHOD[reason[0]].t) + '</p>' : '') +
        (reason[2] !== undefined ? '<p class="treason-head">' + esc(T.chem.heading) + '</p>' + chemistry(x, track, T.maps[reason[2]]) + '<p class="treason-head">' + esc(T.chem.records) + '</p>' : '') +
        '<ol class="tsteps">' + steps.filter(function (s) { return s[0] === 0; }).map(step).join('') + '</ol>' +
        (keys.length ? '<p class="treason-head">' + esc(T.links_heading) + '</p><p class="small muted">' + esc(T.links) + '</p>' + picture(x, keys.map(function (k) { return branches[k]; })) + '<p class="treason-head">' + esc(T.records) + '</p>' +
          '<ol class="tlinks">' + keys.map(function (k) { return '<li><ol class="tsteps">' + branches[k].map(step).join('') + '</ol></li>'; }).join('') + '</ol>' : '') +
        '</section>';
    }).join('') + '</div>';
  }

  function leadCard(x, track, place) {
    var kn = KN[x.c], k = K[track][kn], m = BY_METHOD[k.m];
    var head = '<span class="rank r-thin" title="its place in the list">' + place + '</span>' +
      '<span class="head-row"><span class="nm">' + esc(x.n) + '</span>' +
      '<span class="tag tag-soft">' + esc(m.s) + '</span>' +
      (x.l ? '<span class="tag tag-caution">lowered</span>' : '') + (x.k ? '<span class="tag tag-caution">read the caution</span>' : '') +
      '</span><span class="rk">' + esc(m.t) + '</span>' +
      '<span class="perf">Proposing method\'s performance: <span class="tag ' + esc(k.tag[0]) + '">' + esc(k.tag[1]) + '</span>' +
      (k.leak.length ? ' <span class="tag tag-flag" title="' + esc(OVERLAP.title) + '">' + esc(OVERLAP.tag) + '</span>' : '') + '</span>' +
      '<span class="why">' + esc(k.says) + '</span>';
    var look = track === 'drug' ? '<div class="look"><b>' + esc(DATA.lookup.heading) + '</b><span class="looks">' + DATA.lookup.links.filter(function (l) { return x.i || l[1].indexOf('{id}') < 0; }).map(function (l) {
      return '<a href="' + esc(l[1].replace('{name}', encodeURIComponent(x.n)).replace('{id}', x.i)) + '" target="_blank" rel="noopener noreferrer">' + esc(l[0]) + '</a>';
    }).join('') + '</span><span class="small muted">' + esc(DATA.lookup.note) + '</span></div>' : '';
    var also = (x.a || []).map(function (a) { var b = BY_METHOD[a.split('/')[0]]; return b ? b.t : a; });
    var body = '<p>' + esc(why(x.w)) + '</p>' + look + trailHtml(x, track) +
      '<div class="kv">' +
      '<div><b>What kinds of lead like this have done</b>' + esc(k.line) + '</div>' +
      '<div><b>Counted on</b>' + esc(k.from) + (k.blind ? ' (blind)' : ' (not blind: every figure on a list that was seen before is an upper limit)') + '</div>' +
      '<div><b>On each list</b>' + k.fam.map(function (f) { return esc(f[0]) + ': ' + esc(f[1]) + ' (' + esc(f[2]) + ')'; }).join('<br>') + '</div>' +
      '<div><b>How common the treatment is</b>' + esc(COMMON[x.h]) + (x.u ? ' It is used by ' + n(x.u) + ' ' + plural(x.u, 'group', 'groups') + '.' : '') + '</div>' +
      (also.length ? '<div><b>Also proposed by</b>' + esc(also.join(', ')) + '</div>' : '') +
      '</div>' +
      (k.leak.length ? '<ul class="cavlist">' + k.leak.map(function (l, i) { return '<li>' + (i ? '' : '<b>Possible overlap, counted on ' + esc(k.from) + '.</b> ') + esc(l) + '</li>'; }).join('') + '</ul>' : '') +
      (x.l ? '<ul class="cavlist"><li>Lowered because ' + esc(x.l) + '</li></ul>' : '') +
      (x.k ? '<ul class="cavlist">' + x.k.map(function (c) { return '<li>' + esc(c) + '</li>'; }).join('') + '</ul>' : '') +
      '<p class="small muted">This says how often leads of this kind turned out to be a known treatment on other genetic diseases. It is not the chance that this one works.</p>';
    return '<details class="lead"><summary>' + head + '</summary><div class="lbody">' + body + '</div></details>';
  }

  /* ---------- the gene page ---------- */
  function geneDetail() {
    var g = GENES[state.gene], el = $('g-main');
    if (!g || !el) { return; }
    shownGene = state.gene;
    var view = state.track, t = g.t[view], other = g.t[view === 'drug' ? 'nutrient' : 'drug'];
    if (!t.n && other.n) { view = view === 'drug' ? 'nutrient' : 'drug'; t = g.t[view]; }

    var h = '<div class="card accent-left"><h2>' + esc(state.gene) +
      (g.d ? ' <span class="muted" style="font-weight:400;font-size:0.68em">' + esc(g.d) + '</span>' : '') + '</h2>' +
      (g.w ? '<p class="muted" style="margin-top:4px">' + esc(g.w) + '</p>' : '') +
      '<dl class="facts">' +
      '<div><dt>Where in the cell this goes wrong</dt><dd>' + esc(g.p || 'not recorded') + '</dd></div>' +
      '<div><dt>Disease forms</dt><dd>' + esc(g.f || (state.gene + '-CDG')) + '</dd></div>' +
      '<div><dt>Already published</dt><dd>' + n(g.pub) + ' ' + plural(g.pub, 'record', 'records') + (g.sym ? ', and ' + n(g.sym) + ' about easing symptoms' : '') + '</dd></div>' +
      '<div><dt>Proposed in all</dt><dd>' + n(g.t.drug.n) + ' ' + plural(g.t.drug.n, 'medicine', 'medicines') + ', ' + n(g.t.nutrient.n) + ' ' + plural(g.t.nutrient.n, 'nutrient', 'nutrients') + '</dd></div>' +
      '</dl></div>';

    var published = g.rec.filter(function (r) { return !r.s; }), reports = g.rec.filter(function (r) { return r.s; });
    if (published.length) {
      h += '<section class="sect"><h3>Already published for ' + esc(state.gene) + ' (' + published.length + ')</h3>' +
        '<p class="small muted">' + esc(F.published_limit) + '</p>' + published.map(function (r, i) { return recordCard(r, i === 0); }).join('') + '</section>';
    } else {
      h += '<section class="sect"><h3>Already published for ' + esc(state.gene) + '</h3><div class="empty">No record of a benefit or a rescue is published for this gene in what was read here. That is a statement about what was read, and not about what is possible.</div></section>';
    }

    h += '<div class="seg" role="group" aria-label="Which list to show">' +
      ['drug', 'nutrient'].map(function (tr) {
        var count = g.t[tr].n;
        return '<button type="button" data-tr="' + tr + '" aria-pressed="' + (view === tr) + '"' + (count ? '' : ' disabled') + '>' + esc(DATA.tracks[tr].replace(/^./, function (c) { return c.toUpperCase(); })) + ' (' + n(count) + ')</button>';
      }).join('') + '</div>';

    var reportsHtml = reports.length ?
      '<section class="sect"><h3>Reported to ease a symptom (' + reports.length + ')</h3><p class="small muted">Kept apart from everything else: these were seen in patients with the gene, aimed at a symptom and not at the cause.</p>' +
      reports.map(function (r) { return recordCard(r, false); }).join('') + '</section>' : '';
    if (!t.n) {
      h += '<div class="empty">No method proposed anything for <b>' + esc(state.gene) + '</b> that survived the rules. That is a statement about what was read here, not about what is possible.</div>' + reportsHtml;
    } else {
      var shownMain = t.main.filter(function (x) { return !x.x; }), restMain = t.main.filter(function (x) { return x.x; });
      h += '<section class="sect"><h3>The main list (' + n(t.nm) + ')</h3><p class="small muted">' + esc(F.sections_limit) + '</p>';
      if (!t.main.length) { h += '<div class="empty">No lead of a kind that was clearly better than guessing was proposed for this gene on this list.</div>'; }
      h += shownMain.map(function (x, i) { return leadCard(x, view, i + 1); }).join('');
      if (restMain.length) {
        h += '<details class="more"><summary>Show the other ' + n(restMain.length) + ' ' + plural(restMain.length, 'lead', 'leads') + ' of the main list</summary>' +
          restMain.map(function (x, i) { return leadCard(x, view, shownMain.length + i + 1); }).join('') + '</details>';
      }
      h += '</section>' + reportsHtml;
      var total = 0, shownExpl = 0;
      t.expl.forEach(function (e) { total += e[1].length + e[2]; shownExpl += e[1].length; });
      h += '<details class="sect expl" open><summary><h3>Exploratory leads (' + n(total) + ')</h3></summary>' +
        '<p class="small muted">These kinds of lead could not be shown to be better than guessing on the list the methods were built on, or had too few leads there, or belong to a method that cannot be tested. ' +
        'Each one carries the figure that says what its kind has done since. They are grouped by the method that proposed them.</p>';
      if (!t.expl.length) { h += '<div class="empty">Nothing exploratory was proposed for this gene on this list.</div>'; }
      t.expl.forEach(function (e) {
        var m = BY_METHOD[e[0]], count = e[1].length + e[2], place = 0;
        h += '<details class="method" open><summary>' + esc(m.t) + ' <span class="muted">(' + n(count) + ' ' + plural(count, 'lead', 'leads') + (e[2] ? ', ' + n(e[1].length) + ' shown here' : '') + ')</span></summary>' +
          e[1].map(function (x) { place += 1; return leadCard(x, view, place); }).join('') +
          (e[2] ? '<p class="small muted">' + n(e[2]) + ' further ' + plural(e[2], 'lead', 'leads') + ' of this method for ' + esc(state.gene) + ' ' + plural(e[2], 'is', 'are') + ' in the published table' +
            (t.file ? ' (<a href="tables/' + esc(t.file) + '" download>' + esc(t.file.replace(/\.csv$/, '').replace(/_/g, ' ')) + '</a>)' : '') + ', uncapped.</p>' : '') +
          '</details>';
      });
      h += '</details>';
    }

    if (g.avoid.length) {
      h += '<div class="card trust"><h3>Tried without benefit, harmful, or to be avoided for ' + esc(state.gene) + ' (' + g.avoid.length + ')</h3>' +
        '<p class="small muted">None of these is ever proposed for this gene. Not being on this list does not mean a thing is safe.</p>' +
        '<ul class="clean">' + g.avoid.map(function (a) {
          return '<li><b>' + esc(a.n) + '</b>: ' + esc(a.why) + (a.could ? ' <span class="tag tag-bad">a method here would otherwise have proposed it</span>' : '') + '</li>';
        }).join('') + '</ul></div>';
    }
    if (g.rm) {
      h += '<div class="card"><h3>Removed by a rule</h3><p>' + n(g.rm) + ' ' + plural(g.rm, 'candidate', 'candidates') + ' for this gene ' + plural(g.rm, 'was', 'were') +
        ' removed, each by a named rule. <a href="#/rules">See what the rules are and what each one took out</a>.</p></div>';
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
      if (state.only === 'drug' && !g.t.drug.n) { return false; }
      if (state.only === 'nutrient' && !g.t.nutrient.n) { return false; }
      if (state.only === 'main' && !(g.t.drug.nm + g.t.nutrient.nm)) { return false; }
      if (!q) { return true; }
      if (name.toLowerCase().indexOf(q) >= 0) { return true; }
      if ((g.d + ' ' + g.w + ' ' + g.p).toLowerCase().indexOf(q) >= 0) { return true; }
      return g.rec.some(function (r) { return r.n.toLowerCase().indexOf(q) >= 0; }) ||
        ['drug', 'nutrient'].some(function (tr) { return g.t[tr].main.some(function (x) { return x.n.toLowerCase().indexOf(q) >= 0; }); });
    });
  }

  function geneList() {
    var rows = matching(), ul = $('g-list');
    if (!ul) { return; }
    $('g-count').textContent = rows.length + ' of ' + NAMES.length + ' genes';
    if (!rows.length) {
      ul.innerHTML = '<li class="empty">No gene matches that.</li>';
      $('g-main').innerHTML = '<div class="empty">Clear the search, or widen the filter, to open a gene.</div>';
      shownGene = '';
      return;
    }
    if (rows.indexOf(state.gene) < 0) { state.gene = rows[0]; }
    ul.innerHTML = rows.map(function (name) {
      var g = GENES[name], leads = g.t.drug.n + g.t.nutrient.n;
      var badge = g.pub ? '<span class="count ev">' + g.pub + ' published</span>' : (leads ? '<span class="count">' + n(leads) + ' leads</span>' : '<span class="count dim">nothing</span>');
      return '<li><a href="#/gene/' + encodeURIComponent(name) + '"' + (name === state.gene ? ' aria-current="true"' : '') + '>' +
        '<span><span class="sym">' + esc(name) + '</span><span class="sub">' + esc(g.d || g.w || '') + '</span></span>' + badge + '</a></li>';
    }).join('');
    if (shownGene !== state.gene) { geneDetail(); }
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
      '<option value="main"' + (state.only === 'main' ? ' selected' : '') + '>Has a lead on the main list</option>' +
      '<option value="drug"' + (state.only === 'drug' ? ' selected' : '') + '>Has a medicine lead</option>' +
      '<option value="nutrient"' + (state.only === 'nutrient' ? ' selected' : '') + '>Has a nutrient lead</option>' +
      '</select>' +
      '<p class="small muted" id="g-count"></p>' +
      '<ul class="list" id="g-list"></ul></div>' +
      '<div class="main" id="g-main"></div></div>';
    shownGene = '';
    $('g-q').addEventListener('input', function (e) { state.q = e.target.value; geneList(); });
    $('g-only').addEventListener('change', function (e) { state.only = e.target.value; geneList(); });
    geneList();
  }

  /* ---------- the other sections ---------- */
  function overviewPage() {
    var examples = DATA.examples.filter(function (name) { return GENES[name]; }).map(function (name) {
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
      '<li><b>What is already published comes first.</b> A row marked as already published is something somebody saw and wrote down, with the paper or the trial beside it. It includes therapies and diets that no list of medicines or nutrients holds.</li>' +
      '<li><b>Then the main list.</b> The kinds of lead that were clearly better than guessing on the list the methods were built on, in an order that was fixed before any other list was opened. The first ' + n(F.leads.most_in_the_main_list) + ' are open and the rest are one click away.</li>' +
      '<li><b>Then reports of symptom relief,</b> kept apart.</li>' +
      '<li><b>Then the exploratory leads,</b> open by default and grouped by method. They are kinds of lead that could not be shown to be better than guessing, and each one says what its kind has done since.</li>' +
      '<li><b>Beside every lead</b> is how often leads of its kind were a known treatment on other genetic diseases, what picking at random would have found, and which list that was counted on: only a list built after the methods were frozen is blind. ' +
      'A lead marked possible overlap comes from a method that reads a source its list of answers also draws on, so part of the figure may be what it was given.</li>' +
      '<li><b>Last, what to avoid.</b> Anything recorded as tried without benefit, harmful or to be avoided is listed and is never proposed.</li>' +
      '</ul></div></div>' +
      '<div class="kpis sixfold">' +
      kpi(n(F.genes.with_anything) + ' of ' + n(F.genes.all), 'genes have a published record or at least one lead', F.coverage_limit) +
      kpi(n(F.records.published), 'published records, and ' + n(F.records.symptom_reports) + ' reports of symptom relief', F.published_limit) +
      kpi(n(F.records.published_outside_the_lists + F.records.symptom_reports_outside_the_lists), 'of those are no item of either list, such as a gene therapy or a diet, and are shown all the same', 'They cannot be compared with a lead, because nothing in the lists of answers speaks for them.') +
      kpi(n(F.leads.all), 'leads in all, of which ' + n(F.leads.main_list) + ' are on the main list and ' + n(F.leads.exploratory) + ' are exploratory', F.sections_limit) +
      kpi(n(F.leads.removed_by_a_rule), 'candidates a rule removed before anybody saw them', F.rules_limit) +
      kpi(n(F.guards.pairs) + ' pairs', 'are recorded as tried without benefit, harmful or to be avoided, and are never proposed', F.guards.limit) +
      '</div>' +
      '<div class="card trust"><h2>What this cannot tell you</h2><ul class="clean">' +
      F.limits.map(function (l) { return '<li>' + esc(l) + '</li>'; }).join('') +
      '<li>Nothing here was tested at a bench by this project, and no clinical specialist and no glycosylation biochemist has read these lists.</li>' +
      '</ul><p style="margin-top:12px"><a class="btn primary" href="benchmark.html">See how every method did, in counts</a></p></div>';
    var box = $('o-q'), msg = $('o-msg');
    function open() {
      var typed = (box.value || '').trim();
      if (!typed) { return; }
      var g = UPPER[typed.toUpperCase()];
      if (!g) { msg.textContent = 'No gene of that name is in these lists.'; return; }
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
      '<p>Every pair here is withheld from everything the methods propose. Of these, ' + n(F.guards.a_method_could_have_proposed) +
      ' are things a method here could otherwise have proposed, and none of those is ever shown.</p>' +
      '<p class="small muted">' + esc(F.guards.limit) + '</p>' +
      '<div style="max-width:430px;margin-top:12px"><label class="sr-only" for="a-q">Filter this list</label>' +
      '<input id="a-q" type="search" placeholder="Filter by gene, thing or reason" value="' + esc(state.avoidQ) + '"></div></div>' +
      '<div class="card"><p class="small muted" id="a-count">' + rows.length + ' of ' + all.length + ' pairs</p>' +
      '<div class="tablewrap"><table class="t wide stack"><thead><tr><th>Gene</th><th>What</th><th>Why it is not proposed</th><th>Could a method have proposed it</th></tr></thead>' +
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
    return '<tr><td><a href="#/gene/' + encodeURIComponent(r.g) + '">' + esc(r.g) + '</a></td><td data-label="What">' + esc(r.n) + '</td><td data-label="Why it is not proposed">' + esc(r.why) + '</td>' +
      '<td data-label="Could a method have proposed it">' + (r.could ? '<span class="tag tag-bad">yes, and it is blocked</span>' : '<span class="tag">no</span>') + '</td></tr>';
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
      var removing = group[0] === 'removes';
      html += '<div class="card"><h3>' + esc(group[1]) + ' (' + mine.length + ')</h3><p class="small muted">' + esc(group[2]) + '</p>' +
        '<div class="tablewrap"><table class="t wide stack"><thead><tr><th>The rule</th><th>Why</th><th>Which list</th>' + (removing ? '<th class="num">Candidates it took out</th>' : '') + '</tr></thead><tbody>' +
        mine.map(function (r) {
          return '<tr><td><b>' + esc(r.n) + '</b>' + (r.after ? ' <span class="tag tag-caution">written after seeing a known answer</span>' : '') + '</td>' +
            '<td>' + esc(r.why) + '</td><td data-label="Which list">' + esc(r.track) + '</td>' + (removing ? '<td class="num" data-label="Candidates it took out">' + n(r.took || 0) + '</td>' : '') + '</tr>';
        }).join('') + '</tbody></table></div></div>';
    });
    $('view').innerHTML = html;
  }

  function methodCard(m) {
    var tr = state.track, head = m.head[tr];
    var kinds = m.kinds.map(function (name) { return [name, K[tr][name]]; });
    var html = '<div class="card"><h3>' + esc(m.t) + '</h3>' +
      '<p class="perf">This method\'s performance on ' + esc(DATA.tracks[tr]) + ': ' + (m.test ? '<span class="tag ' + esc(head.tag[0]) + '">' + esc(head.tag[1]) + '</span>' : '<span class="tag tag-soft">cannot be tested</span>') + '</p>' +
      '<p>' + esc(m.w) + '</p>' +
      '<p class="muted">It made leads for <b>' + n(m.g) + '</b> of the ' + n(m.of) + ' genes behind these disorders.' +
      (m.test ? ' On ' + esc(DATA.tracks[tr]) + ', ' + esc(head.line) + (head.from ? ', counted on ' + esc(head.from) + (head.blind ? ' (blind)' : ' (not blind)') : '') + '.' : '') + '</p>' +
      (m.why_not ? '<p class="small muted">' + esc(m.why_not) + '</p>' : '') +
      '<p class="small"><b>Learned on:</b> ' + esc(m.learned) + '</p>' +
      (m.cannot ? '<p class="small"><b>What it cannot do:</b> ' + esc(m.cannot) + '</p>' : '') +
      '<p class="small"><b>What it reads:</b> ' + esc(m.inputs.join(', ')) + '.</p>' +
      (m.leak[tr].length ? '<ul class="cavlist">' + m.leak[tr].map(function (l) { return '<li><b>Possible overlap on ' + esc(l[0]) + '.</b> ' + esc(l[1]) + '</li>'; }).join('') + '</ul>' : '') +
      (m.key === 'phenotype' ? '<p class="small"><b>Acknowledgement.</b> ' + esc(DATA.hpo.statement) + '<br>' + esc(DATA.hpo.citation) + '</p>' : '') +
      '<div class="tablewrap"><table class="t kinds stack"><thead><tr><th>What the lead says</th><th>Where it sits</th><th>What it has done</th><th>Counted on</th></tr></thead><tbody>' +
      kinds.map(function (k) {
        return '<tr><td>' + esc(k[1].says) + '</td><td data-label="Where it sits">' + esc(k[1].sec) + '</td><td data-label="What it has done">' + esc(k[1].line) + ' <span class="tag ' + esc(k[1].tag[0]) + '">' + esc(k[1].tag[1]) + '</span></td>' +
          '<td data-label="Counted on">' + esc(k[1].from) + (k[1].blind ? ' (blind)' : '') + '</td></tr>';
      }).join('') + '</tbody></table></div></div>';
    return html;
  }

  function methodsPage() {
    var html = '<div class="card"><h2>The ' + DATA.methods.length + ' methods</h2>' +
      '<p>Each proposes candidates on its own, grades its own leads, and leaves every removal to the rules. A lead carries the name of the method that proposed it.</p>' +
      '<p class="small muted">' + esc(F.track_limit) + '</p>' +
      '<div class="seg" role="group" aria-label="Which list to show" style="margin-top:12px">' +
      ['drug', 'nutrient'].map(function (tr) { return '<button type="button" data-tr="' + tr + '" aria-pressed="' + (state.track === tr) + '">' + esc(DATA.tracks[tr].replace(/^./, function (c) { return c.toUpperCase(); })) + '</button>'; }).join('') + '</div>' +
      '<p style="margin-top:12px"><a class="btn primary" href="benchmark.html">See every method in counts, on all three families of lists</a></p></div>';
    DATA.methods.forEach(function (m) { html += methodCard(m); });
    html += '<div class="card"><h3>What it means for one gene to stand in for another</h3>' +
      '<p>Some methods lean on this, for instance by raising a gene that could cover for the broken one or by borrowing a treatment from a gene close by. ' +
      'A gene is a backup for another when two ways of running the same reaction differ by exactly that one gene, when the two carry the same enzyme activities, ' +
      'or when they are two names for one protein. Nothing is deleted for being a weak backup; it is shown as a weak one.</p>' +
      '<ul class="clean">' + DATA.standing_in.map(function (s) { return '<li>' + esc(s.says.charAt(0).toUpperCase() + s.says.slice(1)) + '.</li>'; }).join('') + '</ul></div>';
    html += '<div class="card" id="credits"><h3>What this builds on</h3><p class="small muted">The licence of each source asks for what is printed here.</p>' + DATA.credits + '</div>';
    html += '<div class="card"><h3>The tables behind every page</h3><p>Everything shown here is in these files, uncapped.</p><ul class="dl-list">' +
      DATA.tables.map(function (t) {
        return '<li>' + esc(t.says) + ': ' + t.files.map(function (f) { return '<a href="tables/' + esc(f) + '" download>' + esc(f.replace(/\.csv$/, '').replace(/_/g, ' ')) + '</a>'; }).join(', ') + ' (' + n(t.rows) + ' rows)</li>';
      }).join('') + '</ul></div>';
    $('view').innerHTML = html;
    Array.prototype.forEach.call($('view').querySelectorAll('button[data-tr]'), function (b) {
      b.addEventListener('click', function () { state.track = b.getAttribute('data-tr'); methodsPage(); });
    });
  }

  /* ---------- moving between sections ---------- */
  var VIEWS = { overview: overviewPage, genes: genesPage, avoid: avoidPage, rules: rulesPage, methods: methodsPage };
  var DOWNLOAD = { genes: ['approved_drug_leads', 'the medicines table'], avoid: ['tried_or_avoid', 'the avoid table'],
                   rules: ['rule_register', 'the rule table'], methods: ['method_report_card', 'the report card'], overview: ['gene_summary', 'the gene summary'] };

  function show(which) {
    state.tab = VIEWS[which] ? which : 'overview';
    Array.prototype.forEach.call(document.querySelectorAll('nav.tabs a[data-tab]'), function (a) {
      if (a.getAttribute('data-tab') === state.tab) { a.setAttribute('aria-current', 'page'); } else { a.removeAttribute('aria-current'); }
    });
    var get = $('btn-csv');
    if (get) {
      var pick = DOWNLOAD[state.tab], name = pick[0];
      if (state.tab === 'genes' && state.track === 'nutrient') { name = 'nutrient_leads'; pick = [name, 'the nutrients table']; }
      var t = DATA.tables.filter(function (x) { return x.name === name; })[0];
      get.setAttribute('href', 'tables/' + t.files[0]);
      get.textContent = 'Download ' + pick[1] + (t.files.length > 1 ? ' (part 1 of ' + t.files.length + ')' : '');
    }
    VIEWS[state.tab]();
  }

  function fromHash() {
    var h = (location.hash || '').replace(/^#\/?/, '');
    var gene = h.match(/^(?:gene|nutrient|drug)\/(.+)$/);
    if (gene) {
      var asked;
      try { asked = decodeURIComponent(gene[1]); } catch (err) { asked = gene[1]; }      // an address that is badly escaped is still an address that names no gene
      var name = UPPER[asked.toUpperCase()];
      if (name) {
        state.gene = name;
        if (matching().indexOf(name) < 0) { state.q = ''; state.only = ''; }          // what was typed or chosen before must not hide the gene that was asked for
      } else {
        state.q = asked; state.only = '';                                              // the search shows what was asked for, and the list says that nothing matches it
      }
      if (gene[0].indexOf('nutrient/') === 0) { state.track = 'nutrient'; }
      if (gene[0].indexOf('drug/') === 0) { state.track = 'drug'; }
      return 'genes';
    }
    return VIEWS[h] ? h : (h === 'start' || h === '' ? 'overview' : 'overview');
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
