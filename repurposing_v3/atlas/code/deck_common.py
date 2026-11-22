"""Names and helpers shared by the scripts that write the results deck (atlas tool)."""
from __future__ import annotations

import html

SECTION_NAMES = {"overview": "Overview", "evidence": "Evidence", "slc35a2": "SLC35A2 review", "compute": "Computation and TxGNN", "alternatives": "Alternative methods", "method": "How it works",
                 "validation": "Sealed validation", "other": "Other methods", "confidence": "Confidence in hits", "triage": "Keep, discard, fix", "build": "Build next", "appendix": "Appendix", "sources": "Sources"}


def e(x) -> str:
    return html.escape(str(x), quote=False)


def ea(x) -> str:
    return html.escape(str(x), quote=True)


def ext_link(url: str, text: str) -> str:
    """An outbound link of a slide: it opens in a new tab and carries no referrer or opener."""
    return f'<a href="{ea(url)}" target="_blank" rel="noopener noreferrer">{e(text)}</a>'


def section(sid: str, body: str, src: str, gap: int | None = None) -> str:
    """One light slide with the footer line of the other generated slides."""
    style = f' style="gap:{gap}px"' if gap else ""
    return f'<section id="{sid}" class="light"{style} data-transition="fade">\n{body}\n<p class="src">{e(src)}</p>\n<p class="pg"></p>\n</section>\n'


def head(eyebrow: str, title: str) -> str:
    return f'<div class="head"><p class="eyebrow">{e(eyebrow)}</p><h2>{e(title)}</h2></div>'
