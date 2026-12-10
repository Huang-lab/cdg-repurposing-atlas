#!/usr/bin/env python3
"""The shared shell every reading page is built in: one set of styles, one header, one footer, one way of writing a number.

Each page is a single file that needs nothing from outside: the two fonts are embedded and the data is in the page.
That is what lets somebody open a gene page on a laptop with no connection, and it is why no page here loads a script, a stylesheet or an image from anywhere.

The styles are written once because the layout is checked in a browser for contrast, for tap targets and for text that runs off the side, and four pages with four
stylesheets would be four sets of those faults.
Colours are given for a light and a dark screen, a reader can force either one, and every pairing was chosen to clear the usual contrast bar.

The slides are the one page that does not use this shell: a slide is a fixed canvas scaled to the screen, which is a different thing from a page that reflows.
The look is the one the earlier portal had: a warm-paper page with a strip above it, a banner, a sticky bar of sections, cards and counters, and a gene browser with a light and a dark theme.
"""
from __future__ import annotations

import html
import json

from .. import paths

TERMS = "For non-commercial research use only. Every lead here is a hypothesis for laboratory evaluation and never a clinical recommendation."
SHORT_TERMS = "For non-commercial research use only. Every row is a hypothesis for a laboratory bench, never medical advice."

# Who made the portal, printed at the bottom of every reading page and on the covers of the slides.
# The address is the one the author gave: its secure form does not answer, so it is written as given.
CREDIT_NAME = "Kuan-lin Huang"
CREDIT_ADDRESS = "http://precisionomics.org/"


def credit() -> str:
    """The line that says who developed the portal, with the address as a link that opens in a new tab and hands nothing on."""
    return (f'Developed by {esc(CREDIT_NAME)} at '
            f'<a href="{esc(CREDIT_ADDRESS)}" target="_blank" rel="noopener noreferrer">{esc(CREDIT_ADDRESS)}</a>')


# The four pages a reader moves between, in the order they are meant to be read.
SITE_LINKS = (
    ("index.html", "Start"),
    ("explorer.html", "The genes"),
    ("benchmark.html", "How well it works"),
    ("deck.html", "Slides"),
)


def fonts() -> str:
    return (paths.ASSETS / "fonts_embed.css").read_text(encoding="utf-8")


STYLE = """
:root {
  --bg: #F5F3EC; --panel: #FBFAF6; --panel-2: #ECE8DC; --ink: #14232F; --muted: #4A5865; --line: #D8D3C4;
  --accent: #1F6C8C; --accent-ink: #F5F3EC; --warn: #A24B0B; --soft: #D6E6EE; --weak: #E8E3D4;
  --ok-bg: #DCEEE8; --ok-fg: #125645; --bad-bg: #F6E2DA; --bad-fg: #9B2C16; --caution-bg: #F6E8C4; --caution-fg: #5E4200;
  --known-bg: #125645; --known-fg: #F5F3EC;
  --strong-bg: #1F6C8C; --strong-fg: #F5F3EC;
  --fair-bg: #D6E6EE; --fair-fg: #14232F;
  --thin-bg: #E8E3D4; --thin-fg: #14232F;
  --font-display: 'EB Garamond', Georgia, 'Times New Roman', serif;
  --font-body: 'Public Sans', system-ui, -apple-system, 'Segoe UI', Helvetica, Arial, sans-serif;
  --font-mono: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  color-scheme: light;
}
@media (prefers-color-scheme: dark) {
  :root:not([data-theme="light"]) {
    --bg: #101C25; --panel: #162630; --panel-2: #1D303C; --ink: #EDEAE0; --muted: #A9B7C2; --line: #2E4452;
    --accent: #6DB6D4; --accent-ink: #101C25; --warn: #E8A15B; --soft: #24475A; --weak: #26394A;
    --ok-bg: #193B34; --ok-fg: #7DD3BC; --bad-bg: #44231D; --bad-fg: #F4A592; --caution-bg: #4A3A12; --caution-fg: #F2D58A;
    --known-bg: #7DD3BC; --known-fg: #101C25;
    --strong-bg: #6DB6D4; --strong-fg: #101C25;
    --fair-bg: #24475A; --fair-fg: #EDEAE0;
    --thin-bg: #26394A; --thin-fg: #EDEAE0;
    color-scheme: dark;
  }
}
:root[data-theme="dark"] {
  --bg: #101C25; --panel: #162630; --panel-2: #1D303C; --ink: #EDEAE0; --muted: #A9B7C2; --line: #2E4452;
  --accent: #6DB6D4; --accent-ink: #101C25; --warn: #E8A15B; --soft: #24475A; --weak: #26394A;
  --ok-bg: #193B34; --ok-fg: #7DD3BC; --bad-bg: #44231D; --bad-fg: #F4A592; --caution-bg: #4A3A12; --caution-fg: #F2D58A;
  --known-bg: #7DD3BC; --known-fg: #101C25;
  --strong-bg: #6DB6D4; --strong-fg: #101C25;
  --fair-bg: #24475A; --fair-fg: #EDEAE0;
  --thin-bg: #26394A; --thin-fg: #EDEAE0;
  color-scheme: dark;
}
* { box-sizing: border-box; }
[hidden] { display: none !important; }
html { scroll-padding-top: 76px; -webkit-text-size-adjust: 100%; }
body { margin: 0; background: var(--bg); color: var(--ink); font-family: var(--font-body); font-size: 15px; line-height: 1.55; }
a { color: var(--accent); text-underline-offset: 2px; }
h1, h2, h3, h4 { margin: 0; font-weight: 600; text-wrap: balance; }
h1, h2, h3 { font-family: var(--font-display); }
h1 { font-size: clamp(28px, 4.4vw, 42px); line-height: 1.08; }
h2 { font-size: clamp(22px, 3vw, 29px); line-height: 1.14; }
h3 { font-size: 20px; line-height: 1.2; }
h4 { font-size: 16px; line-height: 1.3; }
p { margin: 0; }
.muted { color: var(--muted); }
.small { font-size: 13px; }
.sr-only { position: absolute; width: 1px; height: 1px; margin: -1px; padding: 0; overflow: hidden; clip: rect(0 0 0 0); white-space: nowrap; border: 0; }
.skip { position: absolute; left: 8px; top: -70px; z-index: 50; background: var(--accent); color: var(--accent-ink); padding: 10px 14px;
        border-radius: 8px; font-weight: 600; min-height: 44px; display: inline-flex; align-items: center; }
.skip:focus { top: 8px; }
.wrap { max-width: 1220px; margin: 0 auto; padding: 0 max(16px, env(safe-area-inset-left, 0px)); }
:focus-visible { outline: 2px solid var(--accent); outline-offset: 2px; }
#view:focus { outline: none; }

/* top strip and header */
.strip { border-bottom: 1px solid var(--line); background: var(--panel-2); font-size: 13px; }
.strip .wrap { display: flex; flex-wrap: wrap; gap: 4px 20px; align-items: center; justify-content: space-between; padding-top: 7px; padding-bottom: 7px; }
.strip .terms { font-weight: 600; }
.site-links { display: flex; flex-wrap: wrap; gap: 4px 18px; align-items: center; }
.site-links a { font-weight: 600; text-decoration: none; display: inline-flex; align-items: center; min-height: 44px; min-width: 44px; padding: 0 4px; }
.site-links a:hover { text-decoration: underline; }
.site-links a[aria-current="page"] { text-decoration: underline; text-decoration-thickness: 2px; }
header.top { padding: 18px 0 12px; }
.lede { max-width: 78ch; color: var(--muted); margin-top: 6px; font-size: 15.5px; }
.banner { background: var(--panel-2); border: 1px solid var(--line); border-left: 6px solid var(--warn); border-radius: 10px; padding: 11px 15px;
          font-size: 13.5px; margin-top: 12px; overflow-wrap: anywhere; }
.banner b { color: var(--warn); }

/* sticky section bar */
nav.tabs { position: sticky; top: 0; z-index: 30; background: var(--bg); border-bottom: 1px solid var(--line); }
nav.tabs .wrap { display: flex; gap: 6px; flex-wrap: wrap; align-items: center; padding-top: 8px; padding-bottom: 8px; }
nav.tabs a { display: inline-flex; align-items: center; min-height: 44px; min-width: 44px; padding: 0 13px; border-radius: 999px; text-decoration: none;
             color: var(--ink); font-weight: 600; font-size: 14px; border: 1px solid transparent; }
nav.tabs a:hover { background: var(--panel-2); }
nav.tabs a[aria-current="page"] { background: var(--accent); color: var(--accent-ink); }
nav.tabs .sp { flex: 1; }

/* controls */
button, .btn { font: inherit; font-size: 13.5px; color: var(--ink); background: var(--panel); border: 1px solid var(--line); border-radius: 999px;
               padding: 0 15px; min-height: 44px; min-width: 44px; display: inline-flex; align-items: center; justify-content: center; gap: 6px;
               cursor: pointer; text-decoration: none; font-weight: 600; }
button:hover, .btn:hover { background: var(--panel-2); }
button:disabled { background: var(--weak); color: var(--muted); border-style: dashed; cursor: not-allowed; }
button:disabled:hover { background: var(--weak); }
button.primary, .btn.primary, a.go { display: inline-flex; align-items: center; justify-content: center; min-height: 44px; min-width: 44px; padding: 0 18px;
                                     border-radius: 999px; background: var(--accent); color: var(--accent-ink); border: 1px solid var(--accent);
                                     font-weight: 600; font-size: 14px; text-decoration: none; cursor: pointer; }
button.primary:hover, .btn.primary:hover, a.go:hover { filter: brightness(1.08); }
button[aria-pressed="true"] { background: var(--accent); color: var(--accent-ink); border-color: var(--accent); }
input[type="search"], input[type="text"], select { font: inherit; font-size: 15px; color: var(--ink); background: var(--bg); border: 1px solid var(--line);
                                                   border-radius: 10px; padding: 0 12px; min-height: 44px; width: 100%; min-width: 0; }
input::placeholder { color: var(--muted); opacity: 1; }
a.chip, button.chip { display: inline-flex; align-items: center; justify-content: center; min-height: 44px; min-width: 44px; padding: 2px 13px; border-radius: 999px;
                      border: 1px solid var(--line); background: var(--bg); color: var(--ink); text-decoration: none; font-size: 13.5px; font-weight: 600; cursor: pointer; }
a.chip:hover, button.chip:hover { background: var(--panel-2); }
.chips { display: flex; flex-wrap: wrap; gap: 8px; align-items: center; }
.seg { display: flex; flex-wrap: wrap; gap: 8px; align-items: center; }

/* main view and cards */
main#view { padding-top: 22px; padding-bottom: 12px; display: flex; flex-direction: column; gap: 20px; min-width: 0; }
.card { background: var(--panel); border: 1px solid var(--line); border-radius: 12px; padding: 18px 20px; min-width: 0; overflow-wrap: anywhere; }
.card > h2 + *, .card > h3 + * { margin-top: 8px; }
.card.trust { border-left: 6px solid var(--warn); }
.card.accent-left { border-left: 6px solid var(--accent); }
.card.ok-left { border-left: 6px solid var(--ok-fg); }
/* Cards stacked inside one section, such as one for each method, keep the same distance from each other as the cards of the page do. */
section > .card + .card { margin-top: 20px; }
.starttop { display: grid; grid-template-columns: minmax(0, 1.15fr) minmax(0, 1fr); gap: 16px; align-items: start; }
.cols2 { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 340px), 1fr)); gap: 16px; }
/* A row of cards is whole, or it is one card across the whole width: three to a row and then one under them, and never one card left beside empty space. */
.cols3 { display: grid; grid-template-columns: repeat(3, minmax(0, 1fr)); gap: 16px; }
.cols3 > .wide { grid-column: 1 / -1; }
/* In a card the whole width wide the files run down two columns, each with its name on the left and its number of rows on the right, so that a name that wraps does not push its count under it. */
.wide .dl-list { display: block; column-count: 2; column-gap: 40px; }
.wide .dl-list li { display: flex; align-items: center; justify-content: space-between; gap: 16px; break-inside: avoid; border-bottom: 1px solid var(--line); }
.wide .dl-list li > :first-child { flex: 1 1 auto; min-width: 0; }
.wide .dl-list li > .muted { flex: none; white-space: nowrap; }
.dl-list .parts { white-space: nowrap; }
.kpis { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 250px), 1fr)); gap: 12px; }
/* Six numbers fall in three rows of two, two rows of three or one column, and never in a row of four and a row of two. */
.kpis.sixfold { grid-template-columns: repeat(3, minmax(0, 1fr)); margin-top: 14px; }
.kpi { background: var(--panel); border: 1px solid var(--line); border-radius: 12px; padding: 15px 17px; display: flex; flex-direction: column; gap: 5px;
       min-width: 0; overflow-wrap: anywhere; }
.kpi .val { font-family: var(--font-display); font-size: 32px; font-weight: 700; line-height: 1.05; color: var(--accent); font-variant-numeric: tabular-nums; }
.kpi .lbl { font-size: 13.5px; font-weight: 650; color: var(--ink); }
.kpi .sub { font-size: 12.5px; color: var(--muted); border-top: 1px solid var(--line); padding-top: 6px; margin-top: 2px; }
.kpi .sub b { color: var(--ink); }
ul.clean, ol.clean { margin: 8px 0 0; padding-left: 20px; display: grid; gap: 7px; font-size: 14px; }
ul.clean b, ol.clean b { color: var(--ink); }
.findgene .row { display: flex; gap: 8px; flex-wrap: wrap; margin-top: 6px; }
.findgene input { flex: 1 1 210px; }
.findgene .msg { margin-top: 6px; min-height: 1.3em; }

/* badges */
.tag { display: inline-flex; align-items: center; font-size: 12px; font-weight: 650; line-height: 1.25; padding: 3px 9px; border-radius: 999px;
       background: var(--weak); color: var(--muted); white-space: normal; overflow-wrap: break-word; }
.tag-ok { background: var(--ok-bg); color: var(--ok-fg); }
.tag-soft { background: var(--soft); color: var(--ink); }
h2 .tag, h3 .tag, h4 .tag { font-family: var(--font-body); }
.tag-bad { background: var(--bad-bg); color: var(--bad-fg); }
.tag-caution { background: var(--caution-bg); color: var(--caution-fg); }
/* A flag on how to read a figure is an outline, so that it is not mistaken for what the figure says, which is a filled tag. */
.tag-flag { background: transparent; color: var(--caution-fg); box-shadow: inset 0 0 0 1.5px var(--caution-fg); }
.rank { display: inline-flex; align-items: center; justify-content: center; min-width: 30px; min-height: 24px; padding: 1px 8px; border-radius: 6px;
        font-weight: 750; font-size: 12px; flex-shrink: 0; }
.r-known { background: var(--known-bg); color: var(--known-fg); }
.r-strong { background: var(--strong-bg); color: var(--strong-fg); }
.r-fair { background: var(--fair-bg); color: var(--fair-fg); }
.r-thin { background: var(--thin-bg); color: var(--thin-fg); }

/* proportion bars */
.funnel { display: grid; gap: 8px; margin-top: 10px; }
.funnel .row { display: grid; grid-template-columns: minmax(150px, 290px) 1fr 74px; gap: 10px; align-items: center; font-size: 13.5px; }
.funnel .track { background: var(--panel-2); border-radius: 5px; height: 16px; overflow: hidden; }
.funnel .bar { display: block; height: 100%; border-radius: 5px; background: var(--accent); min-width: 3px; }
.funnel .bar.ok { background: var(--ok-fg); }
.funnel .bar.alt { background: var(--muted); }
.funnel .bar.neg { background: var(--warn); }
.funnel .val { font-variant-numeric: tabular-nums; font-weight: 650; text-align: right; }

/* gene split browser */
.split { display: grid; grid-template-columns: 320px minmax(0, 1fr); gap: 20px; align-items: start; }
.side { background: var(--panel); border: 1px solid var(--line); border-radius: 12px; padding: 12px; display: flex; flex-direction: column; gap: 8px;
        position: sticky; top: 68px; min-width: 0; }
.list { list-style: none; margin: 0; padding: 0; max-height: 62vh; overflow-y: auto; display: flex; flex-direction: column; gap: 3px; }
.list a { display: grid; grid-template-columns: minmax(0, 1fr) auto; gap: 8px; align-items: center; text-decoration: none; color: var(--ink);
          border-radius: 8px; padding: 8px 10px; min-height: 44px; overflow-wrap: anywhere; }
.list a:hover { background: var(--panel-2); }
.list a[aria-current="true"] { background: var(--accent); color: var(--accent-ink); }
.list .sym { font-weight: 650; font-size: 14.5px; display: block; }
.list .sub { font-size: 12px; color: var(--muted); display: block; overflow-wrap: anywhere; }
.list a[aria-current="true"] .sub { color: var(--accent-ink); }
.count { font-variant-numeric: tabular-nums; font-size: 11.5px; font-weight: 650; padding: 2px 8px; border-radius: 999px; background: var(--soft);
         color: var(--ink); white-space: nowrap; }
.count.ev { background: var(--ok-bg); color: var(--ok-fg); }
.count.dim { background: var(--weak); color: var(--muted); }
.list a[aria-current="true"] .count { background: var(--accent-ink); color: var(--accent); }
.main { display: flex; flex-direction: column; gap: 14px; min-width: 0; }
.facts { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 175px), 1fr)); gap: 10px 18px; font-size: 13.5px; margin: 12px 0 0; }
.facts dt { font-weight: 700; color: var(--muted); font-size: 11.5px; text-transform: uppercase; letter-spacing: .04em; }
.facts dd { margin: 2px 0 0; overflow-wrap: anywhere; }
.assay { margin-top: 12px; padding: 10px 13px; background: var(--bg); border: 1px solid var(--line); border-radius: 8px; font-size: 13.5px;
         color: var(--muted); overflow-wrap: anywhere; }
.assay b { color: var(--ink); }

/* one lead */
details.lead { border: 1px solid var(--line); border-radius: 10px; background: var(--panel); min-width: 0; }
details.lead > summary { list-style: none; cursor: pointer; padding: 11px 14px; min-height: 44px; display: grid; grid-template-columns: auto minmax(0, 1fr) auto;
                         gap: 6px 12px; align-items: center; }
details.lead > summary::-webkit-details-marker { display: none; }
details.lead > summary:hover { background: var(--panel-2); border-radius: 10px; }
details.lead[open] > summary:hover { border-radius: 10px 10px 0 0; }
details.lead .head-row { display: flex; flex-wrap: wrap; gap: 5px 7px; align-items: center; min-width: 0; }
details.lead .nm { font-weight: 650; font-size: 15.5px; overflow-wrap: anywhere; }
details.lead .rk { font-size: 12.5px; color: var(--muted); font-variant-numeric: tabular-nums; max-width: 12em; text-align: right; overflow-wrap: anywhere; text-wrap: balance; }
details.lead .why { grid-column: 2 / -1; color: var(--muted); font-size: 13px; overflow-wrap: anywhere; }
.perf { display: flex; flex-wrap: wrap; gap: 4px 8px; align-items: center; color: var(--muted); font-size: 13px; }
details.lead .perf { grid-column: 2 / -1; }
p.perf { margin: 4px 0 8px; }
.lbody { padding: 12px 14px 14px; display: flex; flex-direction: column; gap: 10px; border-top: 1px solid var(--line); min-width: 0; }
.kv { display: grid; grid-template-columns: repeat(auto-fit, minmax(min(100%, 185px), 1fr)); gap: 8px 16px; font-size: 13px; }
.kv b { display: block; color: var(--muted); font-size: 11px; text-transform: uppercase; letter-spacing: .04em; margin-bottom: 2px; }
blockquote.quote { margin: 0; padding: 8px 12px; border-left: 3px solid var(--accent); background: var(--panel-2); border-radius: 0 8px 8px 0;
                   font-size: 13.5px; overflow-wrap: anywhere; }
.cavlist { margin: 0; padding-left: 18px; font-size: 13px; color: var(--warn); display: grid; gap: 4px; overflow-wrap: anywhere; }
.srcs { display: flex; flex-wrap: wrap; gap: 6px 12px; align-items: center; }
.srcs a { display: inline-flex; align-items: center; min-height: 44px; font-weight: 600; font-size: 13px; font-family: var(--font-mono); }
.empty { color: var(--muted); padding: 16px; border: 1px dashed var(--line); border-radius: 10px; font-size: 14px; }

/* where a lead comes from: the steps of its reason, each with the source that recorded it */
.trail { display: grid; gap: 8px; min-width: 0; padding-top: 4px; }
.trail h4 { margin: 0; font-size: 14px; }
.trail p { margin: 0; }
.treason { display: grid; gap: 6px; min-width: 0; }
.treason-head { font-weight: 650; font-size: 13px; }
.tsteps, .tlinks { margin: 0; padding: 0; list-style: none; display: grid; gap: 6px; min-width: 0; }
.tlinks > li { padding-left: 10px; border-left: 2px solid var(--line); }
.tstep { display: flex; flex-wrap: wrap; align-items: center; gap: 0 10px; padding: 6px 10px; border-left: 3px solid var(--accent); background: var(--panel-2); border-radius: 0 8px 8px 0;
         font-size: 13px; overflow-wrap: anywhere; min-width: 0; }
.tstep.own { border-left-style: dashed; border-left-color: var(--muted); }
.tstep .tx { flex: 1 1 220px; min-width: 0; }
.tstep .tx b { font-weight: 650; }
.tsrc { display: inline-flex; align-items: center; flex-wrap: wrap; gap: 0 8px; min-width: 44px; min-height: 44px; font-weight: 600; font-size: 13px; }
.trec { font-family: var(--font-mono); font-weight: 400; font-size: 12px; color: var(--muted); }
.town { color: var(--muted); font-size: 12px; font-style: italic; }
.tnote { flex: 1 1 100%; color: var(--muted); font-size: 12px; padding-bottom: 2px; }

/* the possible links of the graph, drawn: one tall box for the drug, a box for what it is linked to, a box for the gene or the disease, and an arrow with a word on it between them */
.gpic { overflow-x: auto; min-width: 0; padding: 2px 0 6px; }
.graph { font-size: 13px; display: grid; grid-template-columns: minmax(calc(var(--gd, 8) * 0.78em + 26px), 1fr) 112px minmax(0, 1.2fr) 112px minmax(0, 1fr); grid-template-rows: auto; grid-auto-rows: minmax(56px, auto); gap: 8px 0; min-width: 560px; }
.graph .ghead { grid-row: 1; font-size: 11px; font-weight: 650; letter-spacing: .03em; text-transform: uppercase; color: var(--muted); padding: 0 2px 2px; align-self: end; }
.gnode { display: flex; align-items: center; min-width: 0; padding: 7px 10px; border: 1px solid var(--line); border-radius: 8px; background: var(--panel-2); color: var(--ink); font-size: 1em; line-height: 1.3; overflow-wrap: anywhere; }
.gnode.gdrug { border: 2px solid var(--accent); background: var(--soft); font-weight: 650; }
.gnode.gend { border: 2px solid var(--ink); }
.gedge { display: grid; grid-template-rows: minmax(0, 1fr) auto minmax(0, 1fr); min-width: 0; padding: 0 1px; }
.gedge .glab { align-self: end; text-align: center; font-size: 11.5px; line-height: 1.2; color: var(--muted); padding: 0 4px 3px; overflow-wrap: anywhere; }
.gedge .gline { position: relative; height: 2px; background: var(--muted); }
.gedge.fwd .gline::after, .gedge.rev .gline::before { content: ""; position: absolute; top: -4px; border-top: 5px solid transparent; border-bottom: 5px solid transparent; }
.gedge.fwd .gline::after { right: -1px; border-left: 8px solid var(--muted); }
.gedge.rev .gline::before { left: -1px; border-right: 8px solid var(--muted); }
.gedge.warn .glab { color: var(--warn); font-weight: 650; }
.gedge.warn .gline { background: var(--warn); }
.gedge.warn.fwd .gline::after { border-left-color: var(--warn); }
.gedge.warn.rev .gline::before { border-right-color: var(--warn); }
/* the chemistry behind a lead, drawn: one lane of boxes and arrows. The protein of this gene is orange, a drug blocks with a bar, a link no reaction records is dashed, a reaction the model cannot run without the gene is crossed */
.graph.chem { grid-template-columns: var(--cols); grid-template-rows: auto 34px minmax(64px, auto); grid-auto-rows: auto; gap: 0; min-width: 0; }
.graph.chem > * { grid-column: var(--c); grid-row: var(--r); }
.gvert { position: relative; min-width: 0; }
.gvert .gvline { position: absolute; left: 50%; top: 0; bottom: 0; width: 2px; margin-left: -1px; background: var(--muted); }
.gvert .gvline::after { content: ""; position: absolute; left: -4px; bottom: -1px; border-left: 5px solid transparent; border-right: 5px solid transparent; border-top: 8px solid var(--muted); }
.gvert .glab { position: absolute; left: calc(50% + 10px); top: 50%; transform: translateY(-50%); font-size: 11.5px; line-height: 1.2; color: var(--muted); white-space: nowrap; }
.gvert.end .glab { left: auto; right: calc(50% + 10px); }
.gvert.dash .gvline { background: repeating-linear-gradient(180deg, var(--muted) 0 6px, transparent 6px 10px); }
.gvert.tee .gvline::after { left: -6px; bottom: -1px; width: 14px; height: 3px; border: 0; background: var(--muted); }
.gnode.gx { flex-direction: column; justify-content: center; text-align: center; gap: 2px; }
.gx .gname { font-weight: 600; }
.gx .gnote { font-size: 11.5px; line-height: 1.25; color: var(--muted); font-weight: 400; }
.gnode.gx.gdrug .gname { font-weight: 650; }
.gnode.genz { border: 2px solid var(--ink); }
.gnode.gbrk { border: 2px solid var(--warn); }
.gnode.grxn { border: 1px dashed var(--muted); }
.gedge.dash .gline { background: repeating-linear-gradient(90deg, var(--muted) 0 6px, transparent 6px 10px); }
.gedge.tee .gline::after { content: ""; position: absolute; right: -1px; top: -6px; width: 3px; height: 14px; border: 0; background: var(--muted); }
.gedge.stop .gline { background: repeating-linear-gradient(90deg, var(--warn) 0 6px, transparent 6px 10px); }
.gedge.stop .gline::before { content: "\\2715"; position: absolute; left: 50%; top: 50%; transform: translate(-50%, -50%); padding: 0 4px; background: var(--panel); color: var(--warn); font-size: 14px; font-weight: 700; line-height: 1; }
.gedge.stop.fwd .gline::after { border-left-color: var(--warn); }
.swipe { display: none; }
.look { display: flex; flex-wrap: wrap; align-items: center; gap: 2px 14px; min-width: 0; }
.look .looks { display: flex; flex-wrap: wrap; gap: 0 14px; }
.look a { display: inline-flex; align-items: center; min-height: 44px; font-weight: 600; font-size: 13px; }
.look .small { flex: 1 1 100%; }

/* the sections of a gene page */
.sect { min-width: 0; }
.sect > * + * { margin-top: 10px; }
details.sect > summary { cursor: pointer; list-style: none; min-height: 44px; display: flex; align-items: center; }
details.sect > summary::-webkit-details-marker { display: none; }
details.sect > summary h3 { margin: 0; }
details.sect > summary h3::before { content: "\\25B8\\00a0"; color: var(--muted); }
details.sect[open] > summary h3::before { content: "\\25BE\\00a0"; }
details.plain > summary { cursor: pointer; font-weight: 650; min-height: 44px; display: flex; align-items: center; }
details.plain > summary::before, details.more > summary::before, details.method > summary::before { content: "\\25B8"; color: var(--muted); margin-right: 8px; }
details.plain[open] > summary::before, details.more[open] > summary::before, details.method[open] > summary::before { content: "\\25BE"; }
details.method, details.more { min-width: 0; }
details.method { border-left: 3px solid var(--line); padding-left: 12px; margin-top: 12px; }
details.method > * + *, details.more > * + * { margin-top: 8px; }
details.method > summary, details.more > summary { cursor: pointer; font-weight: 650; min-height: 44px; display: flex; align-items: center; flex-wrap: wrap; gap: 4px 8px; }
.lbody > p { overflow-wrap: anywhere; }

/* how often a kind of lead is right: a dot with the range around it */
.plot-head, .plot-row { display: grid; grid-template-columns: minmax(170px, 290px) minmax(0, 1fr) minmax(130px, 200px); gap: 4px 14px; align-items: center; font-size: 13px; }
.plot-rows { display: grid; gap: 9px; margin-top: 8px; }
.plot-row .nm { display: flex; flex-wrap: wrap; gap: 4px 7px; align-items: center; }
.plot-row .nm .sub { flex-basis: 100%; font-size: 12px; color: var(--muted); }
.plot-track { position: relative; height: 28px; background-image: linear-gradient(to right, var(--line) 1px, transparent 1px);
              background-size: 20% 100%; border-left: 1px solid var(--line); border-right: 1px solid var(--line); border-bottom: 1px solid var(--line); }
.plot-whisk { position: absolute; top: 13px; height: 2px; background: var(--ink); opacity: .5; }
.plot-dot { position: absolute; top: 6px; width: 15px; height: 15px; margin-left: -7.5px; border-radius: 50%; border: 2px solid var(--panel);
            box-shadow: 0 0 0 1px var(--ink); background: var(--accent); }
.plot-mark { position: absolute; top: 9px; width: 10px; height: 10px; margin-left: -5px; transform: rotate(45deg); border: 2px solid var(--muted); background: var(--panel); }
.plot-axis { display: grid; grid-template-columns: minmax(170px, 290px) minmax(0, 1fr) minmax(130px, 200px); gap: 4px 14px; font-size: 11.5px;
             color: var(--muted); margin-top: 4px; }
.plot-axis .ticks { position: relative; height: 18px; }
.plot-axis .ticks span { position: absolute; top: 0; transform: translateX(-50%); white-space: nowrap; }
.plot-axis .ticks span:first-child { transform: none; }
.plot-axis .ticks span:last-child { transform: translateX(-100%); }
.legend { display: flex; flex-wrap: wrap; gap: 6px 18px; font-size: 12.5px; color: var(--muted); margin-top: 10px; align-items: center; }
.legend i { display: inline-block; width: 12px; height: 12px; border-radius: 50%; background: var(--accent); margin-right: 5px; vertical-align: -1px; }
.legend i.mark { border-radius: 0; transform: rotate(45deg); border: 2px solid var(--muted); background: var(--panel); width: 9px; height: 9px; }
.legend i.line { border-radius: 0; width: 0; height: 14px; background: none; border-left: 2px dashed var(--muted); margin-right: 8px; vertical-align: -3px; }
.plot-chance { position: absolute; top: 0; bottom: 0; width: 0; border-left: 2px dashed var(--muted); }

/* tables and downloads */
table.t { width: 100%; border-collapse: collapse; font-size: 13px; margin-top: 8px; }
table.t th, table.t td { text-align: left; padding: 8px 9px; border-bottom: 1px solid var(--line); vertical-align: top; overflow-wrap: break-word; }
table.t th { font-weight: 650; color: var(--muted); font-size: 12px; }
.meth p.small { margin-top: 7px; }
table.t caption { text-align: left; color: var(--muted); font-size: 12.5px; padding: 0 9px 6px; caption-side: top; }
table.t td.num, table.t th.num { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }
table.t th.num { white-space: normal; }
/* The first column of a table of kinds of lead is a sentence. On a narrow screen it keeps a width it can be read at, and the table scrolls instead of breaking it word by word. */
table.t.kinds th:first-child, table.t.kinds td:first-child { min-width: 14em; }
/* A table reads at a width. On a narrow screen the card scrolls it sideways, and the text columns keep room to be read, instead of being squeezed into a word to a line. */
table.t { min-width: 22em; }
table.t td:first-child, table.t th:first-child { min-width: 7em; }
table.t.wide, table.t.kinds { min-width: 44em; }
table.t.lists td:nth-child(2) { min-width: 17em; }
.tablewrap { overflow-x: auto; min-width: 0; }
.dl-list { list-style: none; margin: 10px 0 0; padding: 0; display: grid; gap: 8px; }
.dl-list a { display: inline-flex; align-items: center; min-height: 44px; font-weight: 600; font-size: 13.5px; overflow-wrap: anywhere; }
footer.foot { color: var(--muted); font-size: 13px; margin-top: 28px; padding: 18px 0 34px; border-top: 1px solid var(--line); display: grid; gap: 4px; }
footer.foot a { display: inline-flex; align-items: center; min-height: 44px; font-weight: 600; overflow-wrap: anywhere; }
footer.foot .credit { margin-top: -12px; }

@media (max-width: 1000px) {
  .kpis.sixfold { grid-template-columns: repeat(2, minmax(0, 1fr)); }
}
@media (max-width: 900px) {
  .cols3 { grid-template-columns: minmax(0, 1fr); }
  .wide .dl-list { column-count: 1; }
  .starttop, .split { grid-template-columns: minmax(0, 1fr); }
  .side { position: static; }
  .list { max-height: 240px; }
  .plot-row, .plot-axis, .plot-head { grid-template-columns: minmax(0, 1fr); }
  .plot-row, .plot-axis { padding: 0 9px; }
  .plot-axis > :first-child, .plot-axis > :last-child, .plot-head > :first-child, .plot-head > :last-child { display: none; }
  .funnel .row { grid-template-columns: minmax(0, 1fr) 74px; }
  .funnel .track { grid-column: 1 / -1; order: 3; }
}
@media (max-width: 640px) {
  .kpis.sixfold { grid-template-columns: minmax(0, 1fr); }
}
@media (max-width: 600px) {
  .swipe { display: inline; }
  /* the chemistry is a lane that does not fit across a phone, so it is read from the top down: the boxes in one column, every arrow upright with its words beside it, and an item that joins the last box under it with its arrow going up */
  .graph.chem { grid-template-columns: minmax(0, 1fr); grid-template-rows: none; max-width: 340px; margin: 0 auto; }
  .graph.chem > * { grid-column: 1; grid-row: auto; }
  .chem .gedge, .chem .gvert { display: block; position: relative; min-height: 46px; padding: 0; }
  .chem .gedge .gline { position: absolute; left: 50%; top: 0; bottom: 0; width: 2px; height: auto; margin-left: -1px; }
  .chem .gedge .glab, .chem .gvert .glab { position: absolute; left: calc(50% + 10px); right: auto; top: 50%; transform: translateY(-50%); max-width: calc(50% - 12px); padding: 0; text-align: left; white-space: normal; font-size: 11.5px; }
  .chem .gedge.fwd .gline::after { left: -4px; right: auto; top: auto; bottom: -1px; border-left: 5px solid transparent; border-right: 5px solid transparent; border-top: 8px solid var(--muted); border-bottom: 0; }
  .chem .gedge.rev .gline::before { left: -4px; right: auto; top: -1px; border-left: 5px solid transparent; border-right: 5px solid transparent; border-bottom: 8px solid var(--muted); border-top: 0; }
  .chem .gedge.dash .gline { background: repeating-linear-gradient(180deg, var(--muted) 0 6px, transparent 6px 10px); }
  .chem .gedge.stop .gline { background: repeating-linear-gradient(180deg, var(--warn) 0 6px, transparent 6px 10px); }
  .chem .gedge.stop.fwd .gline::after { border-top-color: var(--warn); }
  .chem .gedge.tee .gline::after { left: -6px; bottom: -1px; top: auto; width: 14px; height: 3px; border: 0; background: var(--muted); }
  .chem .gvert.up .gvline::after { bottom: auto; top: -1px; border-top: 0; border-bottom: 8px solid var(--muted); }
  .chem .gvert.end .glab { left: calc(50% + 10px); right: auto; }
  /* a table of sentences with a few figures at the end becomes one block for each row, each figure with its name in front of it */
  table.t.stack, table.t.stack tbody, table.t.stack tr, table.t.stack td { display: block; }
  table.t.stack { min-width: 0; }
  table.t.stack thead { display: none; }
  table.t.stack tr { padding: 8px 0; border-bottom: 1px solid var(--line); }
  table.t.stack td { min-width: 0 !important; border: 0; padding: 3px 9px; text-align: left; white-space: normal; }
  table.t.stack td[data-label]::before { content: attr(data-label) ": "; font-weight: 650; color: var(--muted); }
  details.lead > summary { grid-template-columns: auto minmax(0, 1fr); }
  details.lead .rk { grid-column: 2 / -1; max-width: none; text-align: left; }
  html { scroll-padding-top: 16px; }
  nav.tabs { position: static; }
  nav.tabs .sp { display: none; }
}
@media print { nav.tabs, .side, button { display: none !important; } }
"""

# Applied before anything is painted, so a reader who chose a theme does not see the other one first.
THEME_SCRIPT = """
try { var t = localStorage.getItem('cdg-theme'); if (t) { document.documentElement.setAttribute('data-theme', t); } } catch (e) { }
"""

THEME_TOGGLE = """
(function () {
  var b = document.getElementById('btn-theme');
  if (!b) return;
  b.addEventListener('click', function () {
    var now = document.documentElement.getAttribute('data-theme');
    var dark = now ? now === 'dark' : window.matchMedia('(prefers-color-scheme: dark)').matches;
    var next = dark ? 'light' : 'dark';
    document.documentElement.setAttribute('data-theme', next);
    try { localStorage.setItem('cdg-theme', next); } catch (e) { }
  });
})();
"""


def safe_json(data) -> str:
    """Data for a script block, written so that nothing inside it can end the block or open a comment, whatever a record, a quotation or a licence says.

    The three marks that an html parser reads are written as escapes, which a JSON parser and a script both read back as the same characters.
    Every other character beyond plain text is already an escape, because `json.dumps` writes them so.
    """
    return json.dumps(data, separators=(",", ":")).replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")


def esc(text) -> str:
    return html.escape(str(text if text is not None else ""), quote=True)


def number(value) -> str:
    return f"{int(value):,}"


def share(value: float) -> str:
    """A share of something, as a percentage a reader can picture, never as a decimal."""
    if value <= 0:
        return "0%"
    if value >= 0.1:
        return f"{100 * value:.0f}%"
    if value >= 0.01:
        return f"{100 * value:.1f}%"
    return f"{100 * value:.2f}%"


def page(
    *,
    title: str,
    description: str,
    heading: str,
    lede: str,
    banner: str,
    body: str,
    here: str,
    tabs: tuple = (),
    controls: str = "",
    data: dict | None = None,
    script: str = "",
) -> str:
    """One finished page: the shell, the body, and the data the page needs, all in one file.

    `tabs` are the sections of this page, each an address inside it; `here` is the file this page is, which marks its own entry in the strip above.
    A licence's acknowledgement is not in the footer of every page: it is printed where the work it covers is described, and the sources and licences of a page are a section of that page.
    """
    links = "".join(
        f'<a href="{esc(target)}"{" aria-current=\"page\"" if target == here else ""}>{esc(label)}</a>'
        for target, label in SITE_LINKS
    )
    bar = ""
    if tabs:
        entries = "".join(f'<a href="{esc(target)}" data-tab="{esc(name)}">{esc(label)}</a>' for name, target, label in tabs)
        bar = f'<nav class="tabs" aria-label="Sections of this page"><div class="wrap">{entries}<span class="sp"></span>{controls}</div></nav>'
    # The data goes in before the page script runs, not after it: a script that looks for an element further down the page finds nothing.
    embedded = f'<script id="data" type="application/json">{safe_json(data)}</script>' if data else ""
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="robots" content="noindex, nofollow">
<meta name="referrer" content="no-referrer">
<meta name="color-scheme" content="light dark">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; font-src data:; img-src data:; base-uri 'none'; form-action 'none'">
<meta name="description" content="{esc(description)}">
<title>{esc(title)}</title>
<style>{fonts()}{STYLE}</style>
<script>{THEME_SCRIPT}</script>
</head>
<body>
<a class="skip" href="#view">Skip to the main content</a>
<div class="strip">
  <div class="wrap">
    <span class="terms">{esc(SHORT_TERMS)}</span>
    <div class="site-links">{links}<button type="button" id="btn-theme" aria-label="Switch between the dark and the light theme">Dark / light</button></div>
  </div>
</div>
<div class="wrap">
  <header class="top">
    <h1>{esc(heading)}</h1>
    <p class="lede">{esc(lede)}</p>
    <div class="banner" role="note"><b>For non-commercial research use only.</b> {esc(banner)}</div>
  </header>
</div>
{bar}
<main class="wrap" id="view" tabindex="-1">
{body}
</main>
<div class="wrap">
  <footer class="foot">
    <span><b>{esc(TERMS)}</b></span>
    <span>Every figure on this page is counted from the tables published beside it, and none is typed by hand.</span>
    <span class="credit">{credit()}</span>
  </footer>
</div>
{embedded}
<script>{THEME_TOGGLE}{script}</script>
</body>
</html>
"""
