#!/usr/bin/env python3
"""Build the two public pages that belong to no single version: the landing page and the progression page.

Each version package writes one small facts file (`repurposing_v4/atlas_v4/site_facts_v4.json`, `repurposing_v5/atlas_v5/site_facts_v5.json`, `repurposing_v6/atlas_v6/site_facts_v6.json`).
This builder merges the facts files with the templates in `site_v6/templates/` and writes the two pages into `site_v6/served/`.
A new version therefore never edits an older package: it adds its facts file here.

This folder is the site of version 6, kept whole and no longer served.
`site_v6/served/` holds the pages and tables exactly as they were served, and `site/publish.py` is what copies a folder of pages into `standalone_reports/`.

The landing page shows the latest version only (version 6), and every figure of it is a placeholder `{{path.to.value|format}}` that this builder fills from the facts file of that version;
the progression page keeps the full version history (versions 3, 4, 5 and 6) and fills every placeholder from the facts files of versions 5 and 6.
A placeholder that the facts cannot fill stops the build, so no figure of a page is typed by hand.

Usage, from the repository root:
    python -I site_v6/build_site.py            write site_v6/served/index.html and site_v6/served/CDG_progression.html
    python -I site_v6/build_site.py --check    write nothing; exit 1 when a page differs from what the templates and facts give

The builder needs only the standard library.
Every page is one offline file: the fonts and the data are embedded, and nothing is loaded from outside.
"""
from __future__ import annotations

import argparse
import html
import json
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TEMPLATES = Path(__file__).resolve().parent / "templates"
OUT = Path(__file__).resolve().parent / "served"
FONTS = REPO / "repurposing_v3" / "atlas" / "assets" / "fonts_embed.css"
ATLAS_JSON = REPO / "repurposing_v3" / "atlas" / "data" / "atlas.json"
FACTS_V4 = REPO / "repurposing_v4" / "atlas_v4" / "site_facts_v4.json"
FACTS_V5 = REPO / "repurposing_v5" / "atlas_v5" / "site_facts_v5.json"
FACTS_V6 = REPO / "repurposing_v6" / "atlas_v6" / "site_facts_v6.json"
EM_DASH = chr(0x2014)

PLACEHOLDER = re.compile(r"\{\{\s*([A-Za-z0-9_.]+)(?:\s*\|\s*([a-z0-9_]+))?\s*\}\}")
ORDINALS = {1: "first", 2: "second", 3: "third", 4: "fourth", 5: "fifth", 6: "sixth", 7: "seventh", 8: "eighth", 9: "ninth", 10: "tenth"}
NUMBER_WORDS = {0: "zero", 1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine", 10: "ten", 11: "eleven", 12: "twelve"}


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def p_value(x: float) -> str:
    """A p value as a reader says it: below 0.0001, four decimals under 0.01, three above."""
    if x < 0.0001:
        return "p below 0.0001"
    return f"p = {x:.4f}" if x < 0.01 else f"p = {x:.3f}"


# The formats of a placeholder. A figure with a fraction needs a format of its own, so that no unformatted float reaches a page.
FORMATS = {
    "n": lambda v: f"{int(v):,}",
    "word": lambda v: NUMBER_WORDS.get(int(v), f"{int(v):,}"),
    "capword": lambda v: NUMBER_WORDS.get(int(v), f"{int(v):,}").capitalize(),
    "ordinal": lambda v: ORDINALS.get(int(v), f"{int(v)}th"),
    "f1": lambda v: f"{float(v):.1f}",
    "f2": lambda v: f"{float(v):.2f}",
    "f3": lambda v: f"{float(v):.3f}",
    "f4": lambda v: f"{float(v):.4f}",
    "sgn3": lambda v: f"{float(v):+.3f}",
    "sgn4": lambda v: f"{float(v):+.4f}",
    "pct1": lambda v: f"{100 * float(v):.1f}",
    "pct": lambda v: f"{100 * float(v):.0f}",
    "one_in": lambda v: f"{round(1 / float(v))}",
    "p": lambda v: p_value(float(v)),
    "text": lambda v: html.escape(str(v), quote=False),
}


def gene_options(facts_latest: dict) -> str:
    """The options of the gene finder of the landing page: one per CDG gene of the latest version, sorted by symbol, named by the disorder of the catalog and its disease forms."""
    names = {g["g"]: g["defect"] for g in json.loads(read(ATLAS_JSON))["genes"]}
    finder = sorted(facts_latest["gene_finder"], key=lambda g: g["gene"])
    if sorted(names) != [g["gene"] for g in finder]:
        raise SystemExit("the genes of the finder (facts of the latest version) and the genes of the catalog (atlas.json of version 3) are not the same set")
    return "".join(
        f'<option value="{html.escape(g["gene"], quote=True)}">{html.escape(names[g["gene"]] + " (" + ", ".join(g["forms"]) + ")", quote=True)}</option>'
        for g in finder
    )


def embed_json(payload: dict) -> str:
    """The data block of a page: compact JSON in which a closing tag cannot end the script early."""
    return json.dumps(payload, separators=(",", ":")).replace("</", "<\\/")


def lookup(facts: dict, path: str):
    node = facts
    for part in path.split("."):
        if not isinstance(node, dict) or part not in node:
            raise SystemExit(f"the facts hold no value for the placeholder {{{{{path}}}}}")
        node = node[part]
    return node


def render(template: str, facts: dict) -> str:
    """Fill every `{{path|format}}` of a template from the facts; a path that the facts do not hold, a number with no format and an unknown format stop the build."""
    def one(match: re.Match) -> str:
        path, fmt = match.group(1), match.group(2)
        value = lookup(facts, path)
        if fmt is None:
            fmt = "n" if isinstance(value, int) and not isinstance(value, bool) else "text" if isinstance(value, str) else None
        if fmt is None or fmt not in FORMATS:
            raise SystemExit(f"the placeholder {{{{{path}}}}} needs one of the formats {', '.join(sorted(FORMATS))}")
        return FORMATS[fmt](value)
    page = PLACEHOLDER.sub(one, template)
    if "{{" in page:
        raise SystemExit("an opening double brace is left in a page after the placeholders were filled (a placeholder with a path or a format that the builder does not read)")
    return page


def fill(template: str, **parts: str) -> str:
    """Replace each placeholder of the template once, in the order given; a placeholder that is missing is a mistake."""
    marks = {"fonts": "/*FONTS*/", "data": "__DATA__", "gene_options": "__GENE_OPTIONS__"}
    page = template
    for key, value in parts.items():
        mark = marks[key]
        if template.count(mark) != 1:
            raise SystemExit(f"the template must hold {mark} exactly once (it holds {template.count(mark)})")
        page = page.replace(mark, value, 1)
    return page


def build_pages() -> dict[str, str]:
    """The pages of the site folder that this builder owns: file name -> text."""
    fonts = read(FONTS)
    facts_v4 = json.loads(read(FACTS_V4))
    facts_v5 = json.loads(read(FACTS_V5))
    facts_v6 = json.loads(read(FACTS_V6))
    payload = dict(facts_v4["progression_payload"])
    payload["v5"] = {key: value for key, value in facts_v5.items() if key != "gene_finder"}
    payload["v6"] = {key: value for key, value in facts_v6.items() if key != "gene_finder"}
    prog_facts = dict(facts_v5)
    prog_facts["v6"] = facts_v6
    pages = {
        "index.html": fill(render(read(TEMPLATES / "index_template.html"), facts_v6), fonts=fonts, gene_options=gene_options(facts_v6)),
        "CDG_progression.html": fill(render(read(TEMPLATES / "progression_template.html"), prog_facts), fonts=fonts, data=embed_json(payload)),
    }
    for name, page in pages.items():
        if EM_DASH in page:
            raise SystemExit(f"an em dash leaked into {name}")
    return pages


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--check", action="store_true", help="write nothing; exit 1 when a page differs")
    args = ap.parse_args(argv)
    pages = build_pages()
    different = []
    for name, text in pages.items():
        data = text.encode("utf-8")
        path = OUT / name
        if args.check:
            if not path.exists() or path.read_bytes() != data:
                different.append(name)
        else:
            path.write_bytes(data)
            print(f"wrote {path.relative_to(REPO)} ({len(data):,} bytes)")
    if args.check:
        for name in different:
            print(f"differs from the templates and facts: {(OUT / name).relative_to(REPO)}")
        print("site pages are up to date" if not different else "run: python -I site_v6/build_site.py")
    return 1 if different else 0


if __name__ == "__main__":
    sys.exit(main())
