#!/usr/bin/env python3
"""Build the two public pages that belong to no single version: the landing page and the progression page.

Each version package writes one small facts file (for example `repurposing_v4/atlas_v4/site_facts_v4.json`).
This builder merges the facts files with the templates in `site/templates/` and writes the two pages into `standalone_reports/`.
A new version therefore never edits an older package: it adds its facts file here.

Usage, from the repository root:
    python -I site/build_site.py            write standalone_reports/index.html and standalone_reports/CDG_progression.html
    python -I site/build_site.py --check    write nothing; exit 1 when a page differs from what the templates and facts give

The builder needs only the standard library.
Every page is one offline file: the fonts and the data are embedded, and nothing is loaded from outside.
"""
from __future__ import annotations

import argparse
import html
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
TEMPLATES = Path(__file__).resolve().parent / "templates"
OUT = REPO / "standalone_reports"
FONTS = REPO / "repurposing_v3" / "atlas" / "assets" / "fonts_embed.css"
ATLAS_JSON = REPO / "repurposing_v3" / "atlas" / "data" / "atlas.json"
FACTS_V4 = REPO / "repurposing_v4" / "atlas_v4" / "site_facts_v4.json"
EM_DASH = "—"


def read(path: Path) -> str:
    return path.read_text(encoding="utf-8")


def gene_options() -> str:
    """The options of the gene finder of the landing page: one per CDG gene of the atlas, sorted by symbol."""
    genes = json.loads(read(ATLAS_JSON))["genes"]
    return "".join(
        f'<option value="{html.escape(g["g"], quote=True)}">{html.escape(g["defect"], quote=True)}</option>'
        for g in sorted(genes, key=lambda g: g["g"])
    )


def embed_json(payload: dict) -> str:
    """The data block of a page: compact JSON in which a closing tag cannot end the script early."""
    return json.dumps(payload, separators=(",", ":")).replace("</", "<\\/")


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
    pages = {
        "index.html": fill(read(TEMPLATES / "index_template.html"), fonts=fonts, gene_options=gene_options()),
        "CDG_progression.html": fill(read(TEMPLATES / "progression_template.html"), fonts=fonts, data=embed_json(facts_v4["progression_payload"])),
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
            print(f"differs from the templates and facts: standalone_reports/{name}")
        print("site pages are up to date" if not different else "run: python -I site/build_site.py")
    return 1 if different else 0


if __name__ == "__main__":
    sys.exit(main())
