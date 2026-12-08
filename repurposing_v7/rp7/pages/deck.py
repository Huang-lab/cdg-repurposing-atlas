#!/usr/bin/env python3
"""The slides: the whole thing in order, for reading through rather than looking up.

A slide is a fixed canvas of 1920 by 1080 scaled to whatever screen it is opened on, which is why this page does not use the shell the reading pages use:
a slide does not reflow, it scales. Arrows or the space bar move through it, `g` opens the overview grid, `f` fills the screen, and printing gives a PDF
with one slide to a page.

Every figure comes from the facts file, so a slide cannot drift from the tables, and there is no slide about earlier releases: this release describes itself.
"""
from __future__ import annotations

import csv
import json

from .. import paths, relations
from . import parts
from .shell import esc, fonts, number

CANVAS_CSS = """
section { font-family: 'Public Sans', Arial, sans-serif; color: #14232F; }
h1, h2 { font-family: 'EB Garamond', Georgia, serif; margin: 0; }
h2 { font-size: 54px; font-weight: 600; line-height: 1.08; color: #14232F; }
h3 { font-family: 'Public Sans', Arial, sans-serif; font-size: 27px; font-weight: 700; line-height: 1.22; margin: 0; color: #14232F; }
p { margin: 0; }

.light { background: #F5F3EC; padding: 78px 112px 118px; display: flex; flex-direction: column; gap: 24px; }
.fill { flex: 1; display: flex; flex-direction: column; justify-content: center; gap: 22px; min-height: 0; }
.dark { background: #14232F; color: #F5F3EC; padding: 92px 112px 84px; display: flex; flex-direction: column; justify-content: space-between; gap: 28px; }
.dark h1 { font-size: 92px; font-weight: 600; line-height: 1.02; color: #F5F3EC; letter-spacing: -1px; }
.dark h2 { font-size: 62px; color: #F5F3EC; }
.dark .pg { color: #B9C7D1; }

.head { display: flex; flex-direction: column; gap: 10px; }
.eyebrow { font-size: 21px; font-weight: 700; letter-spacing: 2.5px; text-transform: uppercase; color: #1F6C8C; }
.eyebrow.neg { color: #A24B0B; }
.eyebrow.lt { color: #7CC4E0; }

.lead { font-size: 28px; line-height: 1.32; }
.body { font-size: 24px; line-height: 1.38; }
.sm { font-size: 21.5px; line-height: 1.38; color: #14232F; }
.strong { font-size: 25px; font-weight: 700; line-height: 1.25; }
.muted { color: #4A5865; }
.cnt { font-family: 'EB Garamond', Georgia, serif; font-size: 62px; font-weight: 700; line-height: 1; color: #1F6C8C; }

.row { display: flex; gap: 26px; }
.col { display: flex; flex-direction: column; gap: 16px; }
.f1 { flex: 1; min-width: 0; }
.grid2 { display: grid; grid-template-columns: 1fr 1fr; gap: 24px; }
.grid4 { display: grid; grid-template-columns: repeat(4, 1fr); gap: 22px; }

.card { background: #FBFAF6; border: 1.5px solid #D8D3C4; border-radius: 16px; padding: 24px 28px; display: flex; flex-direction: column; gap: 12px; }
.panel { background: #ECE8DC; border: 1px solid #D8D3C4; border-radius: 14px; padding: 20px 26px; }
.card.warn-left { border-left: 7px solid #A24B0B; }
.card.ok-left { border-left: 7px solid #125645; }

.chip { align-self: flex-start; font-size: 19px; font-weight: 700; line-height: 1.2; padding: 6px 16px; border-radius: 999px; }
.chip.good { background: #125645; color: #F5F3EC; }
.chip.fair { background: #D6E6EE; color: #14232F; }
.chip.thin { background: #E8E3D4; color: #14232F; }
.chip.stop { background: #A24B0B; color: #F5F3EC; }

.blist { margin: 0; padding-left: 26px; display: flex; flex-direction: column; gap: 11px; font-size: 22px; line-height: 1.36; color: #14232F; }
.blist.sm-list { font-size: 20.5px; gap: 9px; line-height: 1.35; }

.step { display: flex; gap: 20px; align-items: center; background: #FBFAF6; border: 1.5px solid #D8D3C4; border-radius: 14px; padding: 18px 24px;
        font-size: 22px; line-height: 1.35; }
.step .num { flex: none; width: 46px; height: 46px; border-radius: 50%; background: #1F6C8C; color: #F5F3EC; display: flex; align-items: center;
             justify-content: center; font-weight: 700; font-size: 22px; }
.lim-row { display: flex; gap: 20px; align-items: center; background: #FBFAF6; border: 1.5px solid #D8D3C4; border-left: 7px solid #A24B0B;
           border-radius: 14px; padding: 18px 26px; font-size: 22px; line-height: 1.35; }
.lim-row .num { flex: none; width: 46px; height: 46px; border-radius: 50%; background: #A24B0B; color: #F5F3EC; display: flex; align-items: center;
                justify-content: center; font-weight: 700; font-size: 22px; }

.tbl { width: 100%; border-collapse: separate; border-spacing: 0; border: 1.5px solid #D8D3C4; border-radius: 12px; overflow: hidden;
       background: #FBFAF6; font-size: 20px; line-height: 1.3; }
.tbl th { background: #ECE8DC; color: #14232F; font-weight: 700; padding: 12px 16px; border-bottom: 2px solid #D8D3C4; text-align: left; }
.tbl td { padding: 11px 16px; border-bottom: 1px solid #D8D3C4; vertical-align: top; }
.tbl tr:last-child td { border-bottom: 0; }
.tbl .num { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }

.bars { display: flex; flex-direction: column; gap: 14px; }
.bar-row { display: grid; grid-template-columns: 520px 1fr 230px; gap: 20px; align-items: center; font-size: 21px; }
.bar-track { background: #ECE8DC; border-radius: 7px; height: 26px; overflow: hidden; }
.bar-fill { display: block; height: 100%; border-radius: 7px; background: #1F6C8C; }
.bar-fill.alt { background: #A24B0B; }
.bar-val { font-variant-numeric: tabular-nums; font-weight: 700; }

.dcard { background: #1E3342; border: 1.5px solid #35505F; border-radius: 16px; padding: 24px 28px; display: flex; flex-direction: column; gap: 12px; }
.dcnt { font-family: 'EB Garamond', Georgia, serif; font-size: 54px; font-weight: 700; line-height: 1; color: #7CC4E0; }
.dtxt { font-size: 24px; line-height: 1.3; color: #F5F3EC; }
.dcap { font-size: 20.5px; line-height: 1.35; color: #DCEAF0; }
.cover-foot { border-top: 1px solid #35505F; padding-top: 18px; font-size: 20px; color: #DCEAF0; }
.cta { display: inline-block; padding: 16px 28px; border-radius: 999px; background: #7CC4E0; color: #101C25; font-size: 22px; font-weight: 700; text-decoration: none; }
.cta.sec { background: #1E3342; color: #F5F3EC; border: 1.5px solid #7CC4E0; }

.src { position: absolute; left: 112px; bottom: 42px; width: 1520px; font-size: 19.5px; line-height: 1.25; color: #4A5865; }
.pg { position: absolute; right: 112px; bottom: 42px; width: 120px; font-size: 21px; font-weight: 600; line-height: 1.25; text-align: right; color: #4A5865; }
.pg::after { content: attr(data-n); }
"""

VIEWER_CSS = """
* { box-sizing: border-box; }
html, body { margin: 0; height: 100%; background: #0C1820; overflow: hidden; font-family: 'Public Sans', system-ui, sans-serif; }
:root { --s: 1; --bar: 48px; }
#stage { position: fixed; left: 0; top: 0; right: 0; bottom: var(--bar); display: grid; place-items: center; }
.frame { display: none; position: relative; width: calc(1920px * var(--s)); height: calc(1080px * var(--s)); flex: none; }
.frame.on { display: block; }
.frame > section { position: absolute; left: 0; top: 0; width: 1920px !important; height: 1080px !important; transform: scale(var(--s));
                   transform-origin: 0 0; overflow: hidden !important; isolation: isolate; }
#bar { position: fixed; left: 0; right: 0; bottom: 0; min-height: var(--bar); background: #14232F; color: #EDEAE0; display: flex; align-items: center;
       flex-wrap: wrap; gap: 8px; padding: 4px 12px; font-size: 14px; }
#bar button, #bar select, #bar a.navlink { font: inherit; color: #EDEAE0; background: #1D303C; border: 1px solid #35505F; border-radius: 8px;
       padding: 5px 12px; min-height: 36px; min-width: 44px; display: inline-flex; align-items: center; justify-content: center; cursor: pointer;
       text-decoration: none; white-space: nowrap; }
#bar button:hover, #bar select:hover, #bar a.navlink:hover { background: #26404F; }
#bar button:focus-visible, #bar select:focus-visible, #bar a.navlink:focus-visible { outline: 2px solid #7CC4E0; outline-offset: 2px; }
#bar .sp { flex: 1; }
#bar .hint { color: #B9C7D1; font-size: 12.5px; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
#count { font-variant-numeric: tabular-nums; min-width: 68px; text-align: center; }
#progress { position: fixed; left: 0; bottom: var(--bar); height: 3px; background: #7CC4E0; width: 0; }
body.grid { overflow: auto; }
body.grid #stage { position: static; display: grid; grid-template-columns: repeat(auto-fill, calc(1920px * 0.17)); gap: 18px; padding: 18px 18px 80px;
                   justify-content: center; place-items: start; }
body.grid .frame { display: block; --s: 0.17; cursor: pointer; outline: 3px solid transparent; border-radius: 4px; }
body.grid .frame.on { outline-color: #7CC4E0; }
body.grid .frame::after { content: attr(data-n); position: absolute; left: 6px; top: 4px; background: #14232F; color: #EDEAE0; font-size: 12px;
                          padding: 1px 7px; border-radius: 999px; }
body.qa #bar, body.qa #progress { display: none; }
body.qa #stage { bottom: 0; }
.sr-only { position: absolute; width: 1px; height: 1px; margin: -1px; padding: 0; overflow: hidden; clip: rect(0 0 0 0); white-space: nowrap; border: 0; }
@media (max-width: 700px) {
  :root { --bar: 112px; }
  #bar { padding: 8px 10px; }
  #bar button, #bar select, #bar a.navlink { min-height: 44px; min-width: 44px; padding: 6px 14px; }
  #bar .hint { flex-basis: 100%; white-space: normal; }
}
@media print {
  @page { size: 1920px 1080px; margin: 0; }
  html, body { height: auto; overflow: visible; background: #fff; }
  #bar, #progress, #live { display: none !important; }
  #stage { position: static; display: block; }
  .frame, body.grid .frame { display: block !important; --s: 1 !important; width: 1920px; height: 1080px; break-after: page; page-break-after: always; outline: 0; }
  body.grid .frame::after { display: none; }
  .frame:last-child, body.grid .frame:last-child { break-after: auto; page-break-after: auto; }
}
"""

VIEWER_JS = """
(function () {
  var frames = Array.prototype.slice.call(document.querySelectorAll('.frame'));
  var N = frames.length, cur = 0, MENU = __MENU__;
  var qa = /[?&]qa/.test(location.search);
  if (qa) { document.body.classList.add('qa'); }
  var bar = document.getElementById('bar'), count = document.getElementById('count'),
      prog = document.getElementById('progress'), live = document.getElementById('live');
  function fit() {
    var bh = qa ? 0 : bar.offsetHeight;
    var s = qa ? 1 : Math.min(window.innerWidth / 1920, (window.innerHeight - bh) / 1080);
    document.documentElement.style.setProperty('--s', Math.max(0.05, s));
    document.documentElement.style.setProperty('--bar', bh + 'px');
  }
  function sectionOf(i) { var k = 0; MENU.forEach(function (m, j) { if (m[0] <= i) { k = j; } }); return k; }
  function show(i, push) {
    cur = Math.max(0, Math.min(N - 1, i));
    frames.forEach(function (f, k) { f.classList.toggle('on', k === cur); });
    count.textContent = (cur + 1) + ' / ' + N;
    prog.style.width = (100 * (cur + 1) / N) + '%';
    live.textContent = frames[cur].getAttribute('aria-label');
    document.getElementById('sections').value = String(sectionOf(cur));
    if (push !== false) { try { history.replaceState(null, '', '#' + (cur + 1)); } catch (e) { } }
    if (document.body.classList.contains('grid')) { frames[cur].scrollIntoView({ block: 'nearest' }); }
  }
  function go(d) { show(cur + d); }
  function grid(on) {
    document.body.classList.toggle('grid', on);
    if (!on) { fit(); } else { frames[cur].scrollIntoView({ block: 'center' }); }
  }
  document.addEventListener('keydown', function (e) {
    if (e.metaKey || e.ctrlKey || e.altKey) { return; }
    if (e.target && (e.target.tagName === 'SELECT' || e.target.tagName === 'INPUT')) { return; }
    var k = e.key;
    if (k === 'ArrowRight' || k === 'PageDown' || k === ' ') { e.preventDefault(); go(1); }
    else if (k === 'ArrowLeft' || k === 'PageUp' || k === 'Backspace') { e.preventDefault(); go(-1); }
    else if (k === 'Home') { show(0); }
    else if (k === 'End') { show(N - 1); }
    else if (k === 'g' || k === 'G') { grid(!document.body.classList.contains('grid')); }
    else if (k === 'Escape') { grid(false); }
    else if (k === 'f' || k === 'F') {
      if (document.fullscreenElement) { document.exitFullscreen(); }
      else if (document.documentElement.requestFullscreen) { document.documentElement.requestFullscreen(); }
    }
  });
  document.getElementById('stage').addEventListener('click', function (e) {
    var f = e.target.closest('.frame');
    if (document.body.classList.contains('grid')) { if (f) { show(frames.indexOf(f)); grid(false); } return; }
    if (e.target.closest('a, button')) { return; }
    var r = this.getBoundingClientRect();
    if (e.clientX < r.left + r.width * 0.3) { go(-1); } else { go(1); }
  });
  var tx = null;
  document.addEventListener('touchstart', function (e) { tx = e.touches[0].clientX; }, { passive: true });
  document.addEventListener('touchend', function (e) {
    if (tx == null) { return; }
    var dx = e.changedTouches[0].clientX - tx;
    if (Math.abs(dx) > 60) { go(dx < 0 ? 1 : -1); }
    tx = null;
  }, { passive: true });
  document.getElementById('prev').addEventListener('click', function () { go(-1); });
  document.getElementById('next').addEventListener('click', function () { go(1); });
  document.getElementById('gridbtn').addEventListener('click', function () { grid(!document.body.classList.contains('grid')); });
  document.getElementById('fs').addEventListener('click', function () {
    if (document.fullscreenElement) { document.exitFullscreen(); }
    else if (document.documentElement.requestFullscreen) { document.documentElement.requestFullscreen(); }
  });
  var sel = document.getElementById('sections');
  MENU.forEach(function (m, j) { var o = document.createElement('option'); o.value = String(j); o.textContent = m[1]; sel.appendChild(o); });
  sel.addEventListener('change', function () { show(MENU[+sel.value][0]); sel.blur(); });
  window.addEventListener('resize', fit);
  window.addEventListener('hashchange', function () {
    var h = location.hash.slice(1);
    var i = /^\\d+$/.test(h) ? +h - 1 : frames.map(function (f) { return f.getAttribute('data-id'); }).indexOf(h);
    if (i >= 0) { show(i, false); }
  });
  var h0 = location.hash.slice(1);
  var start = /^\\d+$/.test(h0) ? +h0 - 1 : Math.max(0, frames.map(function (f) { return f.getAttribute('data-id'); }).indexOf(h0));
  fit();
  show(start, false);
  if (qa) { window.__show = show; window.__n = N; }
})();
"""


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


def _counter(value: str, says: str) -> str:
    return f'<div class="card"><p class="cnt">{esc(value)}</p><p class="body">{esc(says)}</p></div>'


def _bars(rows: list[tuple[str, float, str, bool]]) -> str:
    widest = max([value for _, value, _, _ in rows] or [1.0]) or 1.0
    return '<div class="bars">' + "".join(
        f'<div class="bar-row"><span>{esc(name)}</span><span class="bar-track">'
        f'<span class="bar-fill{" alt" if alt else ""}" style="width:{100.0 * value / widest:.1f}%"></span></span>'
        f'<span class="bar-val">{esc(says)}</span></div>'
        for name, value, says, alt in rows
    ) + "</div>"


def build_slides(facts: dict) -> Slides:
    genes, leads, methods = facts["genes"], facts["leads"], facts["methods"]
    bench, rules, guards = facts["benchmark"], facts["rules"], facts["safeguards"]
    key = bench["answer_key"]
    judged = [(card, kind) for card in methods["cards"] for kind in card["kinds_of_lead"] if kind["enough_to_tell"]]
    best_card, best = min(judged, key=lambda pair: parts.kind_order(pair[1]))
    worst_card, worst = max(judged, key=lambda pair: parts.kind_order(pair[1]))
    by_name = {card["method"]: card for card in methods["cards"]}
    passed = [track for track, yes in bench["passed"].items() if yes]
    verdict = ("On neither track was there a clear difference."
               if not passed else "The methods beat that list on the " + " and ".join(passed) + " track.")

    deck = Slides()

    # ------------------------------------------------------------------ what this is
    deck.section("What this is")
    deck.add("cover", "Treatment hypotheses for the genes behind CDG", "dark", "", f"""
      <div class="col" style="gap:22px">
        <div class="eyebrow lt">Congenital disorders of glycosylation</div>
        <h1>Treatment hypotheses for the {number(genes['all'])} genes behind CDG</h1>
        <p class="lead" style="color:#DCEAF0;max-width:1480px">For every one of those genes, things that might be worth trying at a laboratory bench, each with
        the reason it was proposed and a measure of how often that kind of reasoning has turned out right on other genetic diseases.</p>
      </div>
      <div class="row" style="gap:22px">
        <div class="dcard f1"><div class="dcnt">{number(genes['with_anything'])}</div><div class="dtxt">of {number(genes['all'])} genes have a published record or a lead</div></div>
        <div class="dcard f1"><div class="dcnt">{number(genes['with_a_published_record'])}</div><div class="dtxt">genes have something already published for them</div></div>
        <div class="dcard f1"><div class="dcnt">{number(leads['shown_first'])}</div><div class="dtxt">leads are shown first, of {number(leads['all'])} in all</div></div>
        <div class="dcard f1"><div class="dcnt">{number(methods['all'])}</div><div class="dtxt">methods propose them, three with a measured track record</div></div>
      </div>
      <div class="cover-foot"><b>For non-commercial research use only.</b> Every lead is a hypothesis for laboratory evaluation and never a clinical
      recommendation, a dose or a schedule. Nothing here was tested at a bench by this project.</div>
    """)

    deck.add("what-a-lead-is", "What a lead is, and what it is not", "light",
             _eyebrow("What this is", "A lead is a thing to try at a bench, with a reason attached"), """
      <div class="grid2">
        <div class="card ok-left"><h3>What it is</h3><ul class="blist">
          <li>A thing somebody could try in patient cells or in a model, named precisely.</li>
          <li>A reason, in one sentence, for why that thing and that gene.</li>
          <li>A figure saying how often that kind of reasoning matched a known treatment on other genetic diseases.</li>
          <li>Every caution that applies to it, printed beside it rather than used to delete it.</li>
        </ul></div>
        <div class="card warn-left"><h3>What it is not</h3><ul class="blist">
          <li>Not a treatment, not a dose, not a schedule, not advice.</li>
          <li>Not a probability that this particular thing works.</li>
          <li>Not a measurement made on these disorders: every figure comes from other diseases.</li>
          <li>Not a judgement by a clinician or a biochemist, because none has read these lists.</li>
        </ul></div>
      </div>
      <p class="sm muted">Some rows are not leads at all but records: something already published for that gene. Those are marked and come first.</p>
    """)

    deck.add("covered", "What is covered", "light",
             _eyebrow("What this is", "What is here, with what limits each figure"), f"""
      <div class="grid4">
        {_counter(number(genes['with_anything']) + ' of ' + number(genes['all']), 'genes have a published record or at least one lead')}
        {_counter(number(genes['with_a_published_record']), 'genes have something already published for them')}
        {_counter(number(leads['shown_first']), 'leads are shown first, of ' + number(leads['all']) + ' in all')}
        {_counter(number(genes['with_nothing']), 'genes have nothing at all, not even one lead')}
      </div>
      <div class="panel"><p class="body"><b>What limits these figures.</b> {esc(genes['limit'])}
      A cap governs what is seen first and never what exists: every candidate that survived the rules is in the published tables, uncapped.</p></div>
    """, source="Counted from the published tables, not typed by hand.")

    # ------------------------------------------------------------------ reading a gene page
    deck.section("Reading a gene page")
    deck.add("order", "The order on a gene page", "light",
             _eyebrow("Reading a gene page", "Four things, in the order they deserve attention"), """
      <div class="col" style="gap:14px">
        <div class="step"><span class="num">1</span><div><b>What is already published for this gene.</b> A record of something somebody saw and wrote down,
        with the paper or the trial beside it. It is not a prediction of this package.</div></div>
        <div class="step"><span class="num">2</span><div><b>What is proposed.</b> Each lead carries the method that proposed it, the reason in a sentence,
        and how often that kind of lead has turned out to be a known treatment.</div></div>
        <div class="step"><span class="num">3</span><div><b>What was tried without benefit, is harmful, or is to be avoided.</b> Listed in full, and never
        proposed for that gene by anything here.</div></div>
        <div class="step"><span class="num">4</span><div><b>How much a rule removed.</b> A list with silent holes in it cannot be checked by anybody, so the
        count is shown and every rule is published.</div></div>
      </div>
    """)

    deck.add("the-figure", "What the figure beside a lead means", "light",
             _eyebrow("Reading a gene page", "About 1 in N, and what that N is and is not"), f"""
      <div class="row" style="gap:26px">
        <div class="card f1"><h3>What it is</h3><p class="body">Of the leads of that same kind judged on <b>other</b> genetic diseases, that share turned out
        to be a treatment somebody had already written down.</p>
        <p class="sm muted">It is stated as "at least", because an answer key lists only what somebody wrote down: a lead that is not in it is not known to be wrong.</p></div>
        <div class="card f1 warn-left"><h3>What it is not</h3><p class="body">It is <b>not</b> the chance that this lead works in this disorder.
        No figure here can say that, because no list of answers used here contains one of these genes.</p>
        <p class="sm muted">Two figures from two different methods are counted the same way, so they can be read side by side.</p></div>
      </div>
      <div class="panel"><p class="body">The best kind of lead here is right <b>{esc(parts.kind_rate(best))}</b>
      ({esc(parts.method_title(best_card['method']).lower())}: {esc(best['means'])}), and the weakest that can be judged at all
      <b>{esc(parts.kind_rate(worst))}</b> ({esc(worst['means'])}).</p></div>
    """, source=bench["rate_correction"]["now_counts_every_lead"])

    # ------------------------------------------------------------------ the methods
    deck.section("The methods")
    rows = "".join(
        f"<tr><td><b>{esc(parts.method_title(card['method']))}</b></td><td>{esc(card['what_it_does'])}</td>"
        f"<td class=\"num\">{number(card['speaks_for_cdg_genes'])}</td><td>{esc(card['label_says'])}</td></tr>"
        for card in methods["cards"]
    )
    deck.add("methods", "The five methods", "light",
             _eyebrow("The methods", "Five ways of proposing something, each graded on its own"), f"""
      <table class="tbl"><thead><tr><th>Method</th><th>What it says</th><th class="num">Genes it speaks for</th><th>Track record</th></tr></thead>
      <tbody>{rows}</tbody></table>
      <p class="sm muted">No method decides who is eligible. Every removal is done by one register of {esc(rules['all'])} published rules, so that what is
      measured is the same list that is shown.</p>
    """)

    supply, bypass = by_name["supply"], by_name["bypass"]
    deck.add("supply-bypass", "Give back what the step made, or feed a route around it", "light",
             _eyebrow("The methods", "The two that work from the chemistry of the broken step"), f"""
      <div class="grid2">
        <div class="card"><span class="chip fair">{esc(supply['label_says'])}</span><h3>{esc(parts.method_title('supply'))}</h3>
          <p class="body">{esc(supply['what_it_does'])}</p>
          <p class="sm">Speaks for <b>{number(supply['speaks_for_cdg_genes'])}</b> genes. Its strongest kind of lead, what the gene's own reaction makes,
          is right <b>{esc(parts.kind_rate(supply['kinds_of_lead'][0]))}</b>.</p></div>
        <div class="card"><span class="chip fair">{esc(bypass['label_says'])}</span><h3>{esc(parts.method_title('bypass'))}</h3>
          <p class="body">{esc(bypass['what_it_does'])}</p>
          <p class="sm">Speaks for <b>{number(bypass['speaks_for_cdg_genes'])}</b> genes, which is few, because a route around a blocked step exists only
          where the chemistry provides one.</p></div>
      </div>
      <p class="sm muted">Both read the same map of the cell's chemistry, and both can be wrong in the same way: a route that exists on a map need not carry
      enough traffic in a patient.</p>
    """)

    borrowed, donor = by_name["borrowed"], by_name["donor"]
    borrowed_best = min((kind for kind in borrowed["kinds_of_lead"] if kind["enough_to_tell"]), key=parts.kind_order)
    deck.add("borrowed-donor", "Borrow from a gene next door, or raise the sugar donor", "light",
             _eyebrow("The methods", "The one with the best record, and the one that cannot be tested"), f"""
      <div class="grid2">
        <div class="card ok-left"><span class="chip good">{esc(borrowed['label_says'])}</span><h3>{esc(parts.method_title('borrowed'))}</h3>
          <p class="body">{esc(borrowed['what_it_does'])}</p>
          <p class="sm">Speaks for <b>{number(borrowed['speaks_for_cdg_genes'])}</b> genes. Its best kind of lead, {esc(borrowed_best['means'])},
          is right <b>{esc(parts.kind_rate(borrowed_best))}</b>{", the best record of any kind here" if borrowed_best is best else ""}.</p></div>
        <div class="card warn-left"><span class="chip thin">{esc(donor['label_says'])}</span><h3>{esc(parts.method_title('donor'))}</h3>
          <p class="body">{esc(donor['what_it_does'])}</p>
          <p class="sm">Speaks for <b>{number(donor['speaks_for_cdg_genes'])}</b> genes. {esc(donor['why_not'])}</p></div>
      </div>
      <p class="sm muted">Borrowing inherits the donor gene's cautions: every rule is applied again to the borrowed pair on the gene receiving it.</p>
    """)

    deck.add("standing-in", "What it means for one gene to stand in for another", "light",
             _eyebrow("The methods", "Two methods lean on it, so it is graded and never guessed"), f"""
      <p class="lead">A gene is a backup for a broken one when two ways of running the same reaction differ by exactly that one gene, when the two carry the
      same enzyme activities, or when they are two names for one protein.</p>
      <div class="col" style="gap:13px">
        {''.join(f'<div class="step"><span class="num">{position}</span><div>{esc(says[0].upper() + says[1:])}.</div></div>'
                 for position, says in enumerate(relations.MEANING.values(), 1))}
      </div>
      <div class="panel"><p class="body">Two genes that sit side by side in one machine and cannot run it alone are not backups for each other, whatever their
      family says, and raising one of them cannot cover for the other. Nothing is deleted here for being a weak backup: it is shown as a weak one, with the grade
      beside it, which is the same rule the whole release follows.</p></div>
    """)

    tx = by_name["transcription"]
    tx_kinds = "".join(
        f"<tr><td>{esc(kind['means'])}</td><td class=\"num\">{number(kind['every_lead']['leads'])}</td>"
        f"<td class=\"num\">{number(kind['every_lead']['known_treatments'])}</td>"
        f"<td class=\"num\">{esc(parts.kind_rate(kind))}</td><td class=\"num\">{esc(parts.kind_rate_by_chance(kind))}</td></tr>"
        for kind in tx["kinds_of_lead"]
    )
    deck.add("transcription", "The weakest method, and why it is still shown", "light",
             _eyebrow("The methods", "Most of what is proposed comes from the weakest method", "neg"), f"""
      <div class="row" style="gap:26px">
        <div class="col f1" style="gap:16px;flex:1.9 1 0">
          <table class="tbl"><thead><tr><th>What the lead says</th><th class="num">Judged</th><th class="num">Were known</th><th class="num">So about</th><th class="num">At random</th></tr></thead>
          <tbody>{tx_kinds}</tbody></table>
        </div>
        <div class="card f1 warn-left"><h3>Why it is kept, with the figure beside it</h3>
          <p class="sm">A change in messenger RNA in a cancer cell line is several steps from more working protein in a patient: more message is not always
          more protein, protein made is not always folded, and folded protein is not always where it is needed.</p>
          <p class="sm">That sentence is printed on every one of these leads, and no more than three of them may take a place on the first page of any gene.</p>
          <p class="sm"><b>They are shown because deleting a whole method is how defensible leads were lost before</b>, and because the figure beside each one
          says exactly what it is worth.</p></div>
      </div>
    """, source=f"It proposed {number(facts['shown_first_by_method'].get('transcription', 0))} of the {number(leads['shown_first'])} leads shown first.")

    # ------------------------------------------------------------------ how well it works
    deck.section("How well it works")
    deck.add("how-tested", "How it was tested", "light",
             _eyebrow("How well it works", "The code that builds a gene page is the code that was scored"), """
      <div class="col" style="gap:14px">
        <div class="step"><span class="num">1</span><div><b>One path, not two.</b> The same function that fills a gene page produced every list that was
        scored, so what is measured is what is shown.</div></div>
        <div class="step"><span class="num">2</span><div><b>The published records were switched off.</b> Otherwise a method would be credited for an answer
        that was simply read off a paper.</div></div>
        <div class="step"><span class="num">3</span><div><b>The disease being asked about was held out.</b> No figure for a gene is allowed to come from a
        gene in the same disease group.</div></div>
        <div class="step"><span class="num">4</span><div><b>The test was written down first, and scored once.</b> A score that can be run again until it
        looks good measures the person running it.</div></div>
      </div>
    """)

    block_rows = "".join(
        f"<tr><td>{esc(how[0].upper() + how[1:])}</td><td class=\"num\">{number(key['by_block'][name])}</td></tr>"
        for name, how in sorted(bench["blocks"].items(), key=lambda pair: -key["by_block"][pair[0]])
    )
    deck.add("measured-against", "What it was measured against", "light",
             _eyebrow("How well it works", f"{number(key['answers'])} recorded answers, all of them for other diseases"), f"""
      <div class="row" style="gap:26px">
        <div class="col f1" style="gap:16px">
          <table class="tbl"><thead><tr><th>How that list of answers was used</th><th class="num">Answers</th></tr></thead>
          <tbody>{block_rows}</tbody></table>
        </div>
        <div class="col f1" style="gap:16px">
          <div class="card"><h3>On the medicines list</h3><p class="body">{number(key['known_treatments']['drug'])} known treatments over
          {number(key['genes']['drug'])} genes, of which {number(key['particular_to_their_disease']['drug'])} are used by no other disease.</p></div>
          <div class="card"><h3>On the nutrients list</h3><p class="body">{number(key['known_treatments']['nutrient'])} known treatments over
          {number(key['genes']['nutrient'])} genes, of which {number(key['particular_to_their_disease']['nutrient'])} are used by no other disease.</p></div>
        </div>
      </div>
      <div class="panel"><p class="body"><b>None of it is blind.</b> {esc(bench['limit'])}</p></div>
    """)

    test_rows = "".join(
        f"<tr><td>{esc('Approved medicines' if track == 'drug' else 'Nutrients and supplements')}</td>"
        f"<td class=\"num\">{found['difference'] * 100:+.1f} in every 100 genes</td>"
        f"<td class=\"num\">{found['p']:.2f}</td>"
        f"<td>{esc('no clear difference' if found['p'] >= 0.025 else ('the methods are ahead' if found['difference'] > 0 else 'the methods are behind'))}</td></tr>"
        for track, found in bench["registered_test"].items()
    )
    deck.add("registered-test", "The test that was registered in advance, and what came out", "light",
             _eyebrow("How well it works", "Written down before anything was run, scored once, published as it came", "neg"), f"""
      <p class="lead">Do the methods together put a known treatment in the first ten leads for more genes than a plain list of the treatments that other
      diseases use?</p>
      <table class="tbl"><thead><tr><th>Track</th><th class="num">How much better the methods were</th><th class="num">How often chance alone would do this</th><th>Outcome</th></tr></thead>
      <tbody>{test_rows}</tbody></table>
      <div class="card warn-left"><h3>{esc(verdict)}</h3>
      <p class="sm">Three outcomes were named in advance and all three would have been published exactly as they came. What this says is that on these lists,
      knowing which treatments are commonly used is about as good as everything the methods do between them. What it does not say is that the individual
      methods are worthless: three of the five have a measured track record, and the next slide gives them.</p></div>
    """)

    kinds_rows = "".join(
        f"<tr><td>{esc(kind['means'])}</td><td>{esc(parts.method_title(card['method']))}</td>"
        f"<td class=\"num\">{number(kind['every_lead']['leads'])}</td><td class=\"num\">{number(kind['every_lead']['known_treatments'])}</td>"
        f"<td class=\"num\"><b>{esc(parts.kind_rate(kind))}</b></td><td class=\"num\">{esc(parts.kind_rate_by_chance(kind))}</td></tr>"
        for card, kind in sorted(judged, key=lambda pair: parts.kind_order(pair[1]))
    )
    deck.add("what-a-kind-is-worth", "What each kind of lead is worth", "light",
             _eyebrow("How well it works", "Every kind that can be judged at all, best first"), f"""
      <table class="tbl"><thead><tr><th>What the lead says</th><th>Method</th><th class="num">Judged</th><th class="num">Were known treatments</th><th class="num">So about</th><th class="num">A random pick</th></tr></thead>
      <tbody>{kinds_rows}</tbody></table>
      <p class="sm muted">{esc(methods['limit'])}</p>
    """, source=bench["rate_correction"]["now_counts_every_lead"])

    spread = facts["shown_first_by_method"]
    deck.add("where-leads-come-from", "Where the leads a reader sees come from", "light",
             _eyebrow("How well it works", "Most of what is shown comes from the method with the weakest record", "neg"), f"""
      {_bars([(parts.method_title(method), count, f"{number(count)} leads", method == "transcription")
              for method, count in sorted(spread.items(), key=lambda pair: -pair[1])])}
      <div class="panel"><p class="body">This concentration is a true statement about these disorders and not a choice: for most of these genes there is no
      chemistry to supply, no route around, and no neighbour with an established treatment. The answer is to print the figure beside every row, and to cap how
      many of the weakest kind may take a place on the first page of a gene.</p></div>
    """)

    # ------------------------------------------------------------------ safeguards
    deck.section("Safeguards")
    deck.add("never-proposed", "What is never proposed", "light",
             _eyebrow("Safeguards", "Recorded as tried without benefit, harmful, or to be avoided"), f"""
      <div class="row" style="gap:26px">
        <div class="col f1" style="gap:18px">
          {_counter(number(guards['pairs']) + ' pairs', 'of a gene and an intervention are on that list, across ' + number(guards['genes']) + ' genes')}
          {_counter(number(guards['a_method_could_have_proposed']), 'of them are things a method here could otherwise have proposed, and none is ever shown')}
        </div>
        <div class="card f1 warn-left"><h3>What the list does not say</h3>
          <p class="body">{esc(guards['limit'])}</p>
          <p class="sm">It is shown in full on every gene page it touches, with the reason for each entry, because a reader planning an experiment needs to
          know what has already been tried as much as what has not.</p></div>
      </div>
    """)

    removals = sorted(rules["removals_by_rule"].items(), key=lambda pair: -pair[1])[:6]
    register = {row["rule"]: row for row in _register()}
    deck.add("graded-not-deleted", "Graded, not deleted", "light",
             _eyebrow("Safeguards", f"{number(rules['all'])} rules decide what becomes of a candidate, and nothing else does"), f"""
      <div class="row" style="gap:26px">
        <div class="col f1" style="gap:14px">
          <div class="step"><span class="num">{esc(rules['that_remove'])}</span><div><b>remove the candidate.</b> Only for harm, for a known artefact of the
          reasoning, or because nobody can obtain the thing.</div></div>
          <div class="step"><span class="num">{esc(rules['that_lower'])}</span><div><b>lower it</b>, and it stays visible one grade down with the reason beside it.</div></div>
          <div class="step"><span class="num">{esc(rules['that_mark'])}</span><div><b>mark it</b> with a caution that is then printed on every lead they touch.</div></div>
        </div>
        <div class="col f1" style="gap:12px">
          <h3>What the removals actually took out</h3>
          <table class="tbl"><thead><tr><th>The rule</th><th class="num">Candidates</th></tr></thead><tbody>
          {''.join(f'<tr><td>{esc(register.get(name, {}).get("name", name))}</td><td class="num">{number(count)}</td></tr>' for name, count in removals)}
          </tbody></table>
        </div>
      </div>
      <p class="sm muted">{esc(rules['limit'])} Every removal is written to a published table with the rule that made it, so a list with holes in it can still be checked.</p>
    """, source=f"{number(leads['removed_by_a_rule'])} candidates were removed in all.")

    deck.add("rules-after", "Rules written after seeing a known answer", "light",
             _eyebrow("Safeguards", "A rule that was written knowing the answer cannot also be evidence", "neg"), f"""
      <div class="row" style="gap:26px">
        <div class="col f1" style="gap:18px">
          {_counter(f"{number(rules['written_after_seeing_a_known_answer'])} of {number(rules['all'])}", 'rules were written after somebody had seen a treatment that is already known')}
          <div class="card"><p class="body">Each of those rules says so in the published register, and the methods are not credited for what they produce.</p></div>
        </div>
        <div class="card f1"><h3>Why this is written down at all</h3>
          <p class="body">A rule written after seeing an answer will make the list look better on exactly the cases that produced it. Recording which rules
          those are is the only way a reader can discount them.</p>
          <p class="sm muted">The same reasoning is why the benchmark is scored once, and why the protocol that defines it was committed before any score was taken.</p></div>
      </div>
    """)

    # ------------------------------------------------------------------ limits and the bench
    deck.section("Limits and the bench")
    limits = list(bench["limits"]) + [
        "Nothing here was tested at a bench by this project, and no clinical specialist and no glycosylation biochemist has read these lists.",
    ]
    deck.add("limits", "What this cannot tell you", "light",
             _eyebrow("Limits and the bench", "Five limits that no number here gets around", "neg"), f"""
      <div class="col" style="gap:13px">
        {''.join(f'<div class="lim-row"><span class="num">{index}</span><div>{esc(line)}</div></div>' for index, line in enumerate(limits, 1))}
      </div>
    """)

    deck.add("at-the-bench", "Using it at a bench", "dark", "", """
      <div class="col" style="gap:18px">
        <div class="eyebrow lt">Limits and the bench</div>
        <h2>From a list on a screen to an experiment worth running</h2>
        <p class="lead" style="color:#DCEAF0;max-width:1440px">Four steps, in order, for somebody holding a gene and deciding what to test first.</p>
      </div>
      <div class="row" style="gap:20px">
        <div class="dcard f1"><div class="dcnt">01</div><div class="dtxt"><b>Read what is published first</b></div>
          <div class="dcap">Open the gene page and read the records before anything that is proposed. Then read the tried-or-avoid list for that gene,
          which is what nobody should repeat.</div></div>
        <div class="dcard f1"><div class="dcnt">02</div><div class="dtxt"><b>Match the lead to the allele</b></div>
          <div class="dcap">Supplying a donor or raising a gene needs some enzyme left to work with. A route around the block, or a product given back,
          can also apply where nothing is left.</div></div>
        <div class="dcard f1"><div class="dcnt">03</div><div class="dtxt"><b>Take the figure for what it is</b></div>
          <div class="dcap">About 1 in N is how often that kind of reasoning matched a known treatment on other diseases. It is not the chance this one
          works, and the row below may have the better record. The page on how well this works has the lower figure that counts every lead.</div></div>
        <div class="dcard f1"><div class="dcnt">04</div><div class="dtxt"><b>Check the cautions on the row</b></div>
          <div class="dcap">A lowered lead says why it was lowered, and a marked one carries its caution. Both are printed on the row rather than used
          to delete it.</div></div>
      </div>
      <div class="row" style="gap:18px;align-items:center">
        <a class="cta" href="explorer.html">Open the genes</a>
        <a class="cta sec" href="benchmark.html">See how well it works, in counts</a>
        <a class="cta sec" href="index.html">Start page and gene finder</a>
      </div>
      <div class="cover-foot"><b>For non-commercial research use only.</b> Every lead is a hypothesis for laboratory evaluation and never a clinical
      recommendation. No dose, route or schedule is given or implied anywhere.</div>
    """)
    return deck


def _register() -> list[dict]:
    with open(paths.PUBLIC / "tables" / "rule_register.csv", newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def build(facts: dict) -> str:
    deck = build_slides(facts)
    frames = []
    for position, (slide_id, title, html) in enumerate(deck.slides, 1):
        numbered = html.replace('<p class="pg"></p>', f'<p class="pg" data-n="{position}"></p>')
        frames.append(
            f'<div class="frame" data-id="{esc(slide_id)}" data-n="{position}" role="group" '
            f'aria-label="Slide {position}: {esc(title)}">{numbered}</div>'
        )
    menu = [[index, name] for index, name in deck.sections]
    script = VIEWER_JS.replace("__MENU__", json.dumps(menu, separators=(",", ":")))
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="robots" content="noindex, nofollow">
<meta name="referrer" content="no-referrer">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; font-src data:; img-src data:; base-uri 'none'; form-action 'none'">
<meta name="description" content="Slides explaining the treatment hypotheses published for every gene behind a congenital disorder of glycosylation, from what a lead is to how well each method works. For non-commercial research use only.">
<title>Treatment hypotheses for the CDG genes: the slides</title>
<style>{fonts()}</style>
<style>{CANVAS_CSS}</style>
<style>{VIEWER_CSS}</style>
</head>
<body>
<div id="stage" role="main" aria-label="Slides">
{chr(10).join(frames)}
</div>
<div id="progress"></div>
<nav aria-label="Slide controls"><div id="bar" role="toolbar" aria-label="Slide controls">
  <a class="navlink" href="index.html">Start</a>
  <a class="navlink" href="explorer.html">The genes</a>
  <button id="prev" type="button" aria-label="Previous slide">&larr;</button>
  <span id="count">1 / {len(deck.slides)}</span>
  <button id="next" type="button" aria-label="Next slide">&rarr;</button>
  <label class="sr-only" for="sections">Jump to a section</label>
  <select id="sections"></select>
  <button id="gridbtn" type="button" title="Overview grid (g)">Overview</button>
  <button id="fs" type="button" title="Full screen (f)">Full screen</button>
  <span class="sp"></span>
  <span class="hint">Arrows or space to move, g for the overview, f for full screen, print for a PDF</span>
</div></nav>
<div id="live" class="sr-only" aria-live="polite"></div>
<script>{script}</script>
</body>
</html>
"""
