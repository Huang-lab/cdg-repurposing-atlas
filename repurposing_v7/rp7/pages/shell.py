#!/usr/bin/env python3
"""The shared shell every page is built in: one set of styles, one way of writing a number, one footer.

Each page is a single file that needs nothing from outside: the fonts are embedded and the data is in the page.
That is what lets somebody open a gene page on a laptop with no connection, and it is why no page here loads a script or a stylesheet from anywhere.

The styles are written once because the layout is checked in a browser for contrast, for tap targets and for text that runs off the side, and four pages with four stylesheets
would be four sets of those faults. Colours are given for a light and a dark screen, and every pairing was chosen to clear the usual contrast bar.
"""
from __future__ import annotations

import html
import json

from .. import paths

TERMS = "For non-commercial research use only. Every lead here is a hypothesis for laboratory evaluation and never a clinical recommendation."


def fonts() -> str:
    return (paths.ASSETS / "fonts_embed.css").read_text(encoding="utf-8")


STYLE = """
:root{
  --paper:#fbfaf8; --ink:#16171a; --quiet:#53565c; --line:#d9d6d0; --card:#ffffff;
  --accent:#1c4f8b; --accent-ink:#ffffff; --good:#1d6b4a; --warn:#8a4b12; --stop:#8c2a2a;
  --shelf:#f1efea;
}
@media (prefers-color-scheme: dark){
  :root{ --paper:#14151a; --ink:#f0eeea; --quiet:#b3b6bd; --line:#363941; --card:#1c1e25;
         --accent:#8fc0f5; --accent-ink:#10131a; --good:#7fd4a8; --warn:#f0b878; --stop:#f29a9a; --shelf:#22252d; }
}
*{box-sizing:border-box}
html,body{margin:0;padding:0;max-width:100%;overflow-x:hidden}
body{background:var(--paper);color:var(--ink);font-family:'Source Sans 3','Source Sans Pro',system-ui,-apple-system,'Segoe UI',sans-serif;
     font-size:17px;line-height:1.55;-webkit-text-size-adjust:100%}
.wrap{max-width:60rem;margin:0 auto;padding:1.25rem}
h1{font-size:1.9rem;line-height:1.2;margin:.2rem 0 .6rem}
h2{font-size:1.35rem;line-height:1.25;margin:2rem 0 .5rem;border-top:1px solid var(--line);padding-top:1.1rem}
h3{font-size:1.1rem;margin:1.2rem 0 .3rem}
p,li{max-width:46rem}
a{color:var(--accent)}
a:focus-visible,button:focus-visible,select:focus-visible{outline:3px solid var(--accent);outline-offset:2px}
.lede{font-size:1.1rem;color:var(--ink)}
.quiet{color:var(--quiet)}
.limit{color:var(--quiet);font-size:.95rem;margin:.15rem 0 0}
.strip{display:flex;flex-wrap:wrap;gap:.5rem;margin:.75rem 0 1.25rem}
.strip a{display:inline-flex;align-items:center;min-height:44px;padding:.35rem .85rem;border:1px solid var(--line);
         border-radius:999px;background:var(--card);text-decoration:none;color:var(--ink)}
.strip a.here{background:var(--accent);color:var(--accent-ink);border-color:var(--accent)}
.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(15rem,1fr));gap:.9rem;margin:1rem 0}
.card{background:var(--card);border:1px solid var(--line);border-radius:.6rem;padding:.9rem 1rem}
.figure{font-size:2rem;font-weight:600;line-height:1.1;display:block}
.chips{display:flex;flex-wrap:wrap;gap:.35rem;margin:.3rem 0}
.chip{display:inline-block;padding:.12rem .5rem;border-radius:999px;border:1px solid var(--line);background:var(--shelf);font-size:.86rem}
a.chip{display:inline-flex;align-items:center;min-height:44px;padding:.35rem .85rem;text-decoration:none;color:var(--ink);background:var(--card)}
.links{list-style:none;padding:0;margin:.5rem 0}
.links li{margin:.25rem 0}
.links a{display:inline-flex;align-items:center;min-height:44px;padding:.35rem .85rem;border:1px solid var(--line);border-radius:.4rem;background:var(--card);text-decoration:none;color:var(--ink)}
.cards h3 a{display:inline-flex;align-items:center;min-height:44px}
p.go a{display:inline-flex;align-items:center;min-height:44px}
.chip.good{color:var(--good);border-color:var(--good)}
.chip.warn{color:var(--warn);border-color:var(--warn)}
.chip.stop{color:var(--stop);border-color:var(--stop)}
table{border-collapse:collapse;width:100%;margin:.6rem 0;font-size:.95rem}
.scroll{overflow-x:auto;-webkit-overflow-scrolling:touch}
th,td{text-align:left;padding:.45rem .6rem;border-bottom:1px solid var(--line);vertical-align:top}
th{font-weight:600;color:var(--quiet);font-size:.88rem}
.lead{border:1px solid var(--line);border-radius:.6rem;background:var(--card);padding:.75rem .9rem;margin:.5rem 0}
.lead .name{font-weight:600}
.lead .why{color:var(--ink);margin:.3rem 0 0}
.shelf{background:var(--shelf);border-radius:.6rem;padding:.75rem .9rem;margin:1rem 0}
select,input{font:inherit;min-height:44px;padding:.3rem .5rem;border:1px solid var(--line);border-radius:.4rem;background:var(--card);color:var(--ink);max-width:100%}
footer{border-top:1px solid var(--line);margin-top:2.5rem;padding:1rem 0 2rem;color:var(--quiet);font-size:.95rem}
.sr{position:absolute;width:1px;height:1px;overflow:hidden;clip:rect(0 0 0 0)}
"""


def esc(text) -> str:
    return html.escape(str(text), quote=True)


def number(value) -> str:
    return f"{int(value):,}"


def page(title: str, body: str, here: str, data: dict | None = None) -> str:
    """One finished page: the shell, the body, and the data it needs, all in one file."""
    links = [("index.html", "Start"), ("explorer.html", "Genes"), ("benchmark.html", "How well it works"), ("deck.html", "Slides")]
    strip = "".join(
        f'<a href="{esc(target)}"{" class=\"here\"" if target == here else ""}>{esc(label)}</a>'
        for target, label in links
    )
    # The data goes in before the page's own script runs, not after it: a script that looks for an element further down the page finds nothing.
    embedded = f'<script id="data" type="application/json">{json.dumps(data, separators=(",", ":"))}</script>' if data else ""
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="robots" content="noindex, nofollow">
<title>{esc(title)}</title>
<style>{fonts()}{STYLE}</style>
</head>
<body>
{embedded}
<div class="wrap">
<nav class="strip" aria-label="Pages">{strip}</nav>
{body}
<footer>
<p>{esc(TERMS)}</p>
<p class="quiet">Built from the tables published beside this page. Every figure here is counted from them, and none is typed by hand.</p>
</footer>
</div>
</body>
</html>
"""
