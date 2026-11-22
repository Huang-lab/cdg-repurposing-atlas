"""Pathway map renderer (atlas tool): turns a map spec into a self-contained SVG string.

Spec (dict)
  pathway : list of nodes on the main lane, left to right.  Node = {label, type, sub?, note?}
            type: met | target | gene | cof | out | supp
  edges   : optional list of labels for the main lane, edges[i] labels the arrow pathway[i] -> pathway[i+1]; entries are {label, style}
  feeders : list of supply chains.  Feeder = {side: below|above, attach: index into pathway, chain: [node...], edge_labels: [str...], final_label: str}
            The last chain node sits directly under (or over) the attach node; earlier chain nodes extend to the left.
  caption : optional one-line text under the map

The SVG carries CSS classes only (mp-*), so the page or slide that embeds it supplies the colours; MAP_CSS holds a default stylesheet.
Text width is estimated from a per-character width table (Arial metrics, scaled for Public Sans) and the boxes are sized from it.
"""
from __future__ import annotations

import html
import re

# Arial advance widths per 1000 units of em for the characters used in names (lower case, upper case, digits, punctuation)
_W = {c: 556 for c in "0123456789abdeghnopqu"}
_W.update({c: 500 for c in "cksvxyz"})
_W.update({c: 222 for c in "ijl"})
_W.update({"f": 278, "t": 278, "r": 333, "m": 833, "w": 722, "I": 278, "J": 500, " ": 278, "-": 333, "(": 333, ")": 333, "[": 278, "]": 278, "/": 278, ",": 278, ".": 278,
           "'": 191, "+": 584, ":": 278, ";": 278, "_": 556, "’": 222, "α": 600, "β": 600, "→": 1000, "✕": 700, "·": 278, "…": 1000, "%": 889, "&": 667, "=": 584, "#": 556})
_W.update({c: 667 for c in "ABEKPSVXY"})
_W.update({c: 722 for c in "CDHNRUw"})
_W.update({c: 778 for c in "GOQ"})
_W.update({c: 611 for c in "FTZL"})
_W.update({"M": 833, "W": 944})
SCALE = 1.06     # Public Sans is a little wider than Arial


def text_w(s: str, size: float) -> float:
    return sum(_W.get(ch, 560) for ch in s) * size / 1000.0 * SCALE


def wrap(label: str, width_px: float, size: float, max_lines: int = 3) -> list[str]:
    """Wrap a name at spaces, hyphens and slashes so every line fits width_px; truncate with an ellipsis after max_lines."""
    label = re.sub(r"\s+", " ", label).strip()
    tokens = re.findall(r"[^ \-/]+[\-/]?|[ ]", label)
    lines, cur = [], ""
    for t in tokens:
        if t == " ":
            if cur and not cur.endswith(" "):
                cur += " "
            continue
        if text_w((cur + t).rstrip(), size) <= width_px or not cur:
            cur += t
        else:
            lines.append(cur.rstrip())
            cur = t
    if cur:
        lines.append(cur.rstrip())
    # a single token longer than the box: hard split
    out = []
    for ln in lines:
        while text_w(ln, size) > width_px and len(ln) > 4:
            k = len(ln)
            while k > 3 and text_w(ln[:k], size) > width_px:
                k -= 1
            out.append(ln[:k])
            ln = ln[k:]
        out.append(ln)
    if len(out) > max_lines:
        out = out[:max_lines]
        out[-1] = out[-1][:-1].rstrip() + "…" if not out[-1].endswith("…") else out[-1]
    return out


BOX_W, BOX_H, GENE_H = 132, 46, 58
PITCH_X, ROW_GAP = 206, 112
FONT, FONT_SUB, FONT_EDGE = 13.0, 10.5, 10.5
MARGIN_X, MARGIN_Y = 18, 30


def _esc(s) -> str:
    return html.escape(str(s), quote=True)


def _node_svg(n: dict, cx: float, cy: float) -> tuple[str, float, float]:
    t = n.get("type", "met")
    w = n.get("w", BOX_W)
    lines = wrap(n["label"], w - 14, FONT, 3 if t != "gene" else 2)
    sub = wrap(n["sub"], w - 14, FONT_SUB, 2) if n.get("sub") else []
    h = max(BOX_H, 14 + FONT * 1.2 * len(lines) + (FONT_SUB * 1.2 * len(sub) if sub else 0))
    if t == "gene":
        h = max(GENE_H, h)
    x, y = cx - w / 2, cy - h / 2
    cls = f"mp-node mp-{t}"
    tip = _esc(n.get("tip", n["label"]))
    out = [f'<g class="{cls}"><title>{tip}</title>']
    out.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w}" height="{h:.1f}" rx="9" ry="9"/>')
    total = FONT * 1.2 * len(lines) + (FONT_SUB * 1.25 * len(sub) if sub else 0)
    ty = cy - total / 2 + FONT * 0.95
    for ln in lines:
        out.append(f'<text class="mp-label" x="{cx:.1f}" y="{ty:.1f}" text-anchor="middle">{_esc(ln)}</text>')
        ty += FONT * 1.2
    for ln in sub:
        out.append(f'<text class="mp-sub" x="{cx:.1f}" y="{ty + 1:.1f}" text-anchor="middle">{_esc(ln)}</text>')
        ty += FONT_SUB * 1.25
    if t == "gene":
        out.append(f'<text class="mp-x" x="{x + w - 9:.1f}" y="{y + 15:.1f}" text-anchor="end">✕</text>')
    out.append("</g>")
    return "".join(out), w, h


def _edge_lines(label: str, gene_max: int = 2) -> list[str]:
    """Edge labels are gene symbols, one per line; at most `gene_max` of them and a +n counter."""
    if not label:
        return []
    parts = [p for p in re.split(r"[/,;]", label) if p]
    if all(re.match(r"^[A-Za-z0-9\-]+$", p) for p in parts):
        if len(parts) > gene_max:
            return parts[:gene_max] + [f"+{len(parts) - gene_max}"]
        return parts
    return wrap(label, PITCH_X - BOX_W - 8, FONT_EDGE, 2)


def _arrow(x1, y1, x2, y2, style="solid", label="", label_pos="above", marker="mp-arrow", uid=0) -> str:
    cls = f"mp-edge mp-{style}"
    out = [f'<line class="{cls}" x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" marker-end="url(#{marker}-{uid})"/>']
    lines = _edge_lines(label)
    if lines:
        mx, my = (x1 + x2) / 2, (y1 + y2) / 2
        if label_pos == "above":
            ty = my - 6 - FONT_EDGE * 1.15 * (len(lines) - 1)
            for ln in lines:
                out.append(f'<text class="mp-elabel" x="{mx:.1f}" y="{ty:.1f}" text-anchor="middle">{_esc(ln)}</text>')
                ty += FONT_EDGE * 1.15
        else:   # beside a vertical arrow
            ty = my + 3 - FONT_EDGE * 0.6 * (len(lines) - 1)
            for ln in lines:
                out.append(f'<text class="mp-elabel" x="{mx + 8:.1f}" y="{ty:.1f}" text-anchor="start">{_esc(ln)}</text>')
                ty += FONT_EDGE * 1.15
    if style == "blocked":
        mx, my = (x1 + x2) / 2, (y1 + y2) / 2
        out.append(f'<text class="mp-x" x="{mx:.1f}" y="{my + 5:.1f}" text-anchor="middle">✕</text>')
    return "".join(out)


def render(spec: dict, title: str = "") -> str:
    global BOX_W, PITCH_X
    # marker ids must be unique on a page that shows many maps (a marker defined inside a hidden map does not draw); a content hash is stable across runs
    import json as _json
    import zlib as _zlib
    uid = format(_zlib.crc32((_json.dumps(spec, sort_keys=True, default=str) + "|" + title).encode("utf-8")), "08x")
    path = spec["pathway"]
    feeders = spec.get("feeders", [])
    # columns
    offset = 0
    for f in feeders:
        offset = max(offset, len(f["chain"]) - 1 - f["attach"])
    ncols = max(len(path) + offset, max([f["attach"] + offset + 1 for f in feeders] or [0]))
    BOX_W, PITCH_X = (132, 206) if ncols <= 4 else (122, 176)
    below = [f for f in feeders if f.get("side", "below") == "below"]
    above = [f for f in feeders if f.get("side") == "above"]
    rows_above, rows_below = len(above), len(below)
    width = MARGIN_X * 2 + PITCH_X * (ncols - 1) + BOX_W
    main_y = MARGIN_Y + rows_above * ROW_GAP + GENE_H / 2
    height = main_y + rows_below * ROW_GAP + GENE_H / 2 + MARGIN_Y + (16 if spec.get("caption") else 0)
    cx = lambda col: MARGIN_X + BOX_W / 2 + PITCH_X * col  # noqa: E731
    parts = [f'<svg class="mp-svg" xmlns="http://www.w3.org/2000/svg" width="{width * 0.9:.0f}" viewBox="0 0 {width:.0f} {height:.0f}" role="img" aria-label="{_esc(title or spec.get("title", "Pathway map"))}" preserveAspectRatio="xMidYMid meet">',
             f'<defs><marker id="mp-arrow-{uid}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="mp-head"/></marker>'
             f'<marker id="mp-arrow-weak-{uid}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" class="mp-head-weak"/></marker></defs>']
    sizes = {}
    # main lane
    nodes_svg = []
    for i, n in enumerate(path):
        svg, w, h = _node_svg(n, cx(i + offset), main_y)
        nodes_svg.append(svg)
        sizes[("m", i)] = (cx(i + offset), main_y, w, h)
    edges = spec.get("edges") or []
    for i in range(len(path) - 1):
        e = edges[i] if i < len(edges) and edges[i] else {}
        x1 = sizes[("m", i)][0] + sizes[("m", i)][2] / 2 + 2
        x2 = sizes[("m", i + 1)][0] - sizes[("m", i + 1)][2] / 2 - 2
        style = e.get("style", "solid")
        parts.append(_arrow(x1, main_y, x2, main_y, style, e.get("label", ""), marker="mp-arrow-weak" if style == "dash" else "mp-arrow", uid=uid))
    # feeders
    def lane_y(side, k):
        return main_y - (k + 1) * ROW_GAP if side == "above" else main_y + (k + 1) * ROW_GAP
    for side, group in (("below", below), ("above", above)):
        for k, f in enumerate(group):
            y = lane_y(side, k)
            chain = f["chain"]
            j = len(chain) - 1
            for i, n in enumerate(chain):
                col = f["attach"] + offset - (j - i)
                svg, w, h = _node_svg(n, cx(col), y)
                nodes_svg.append(svg)
                sizes[(side, k, i)] = (cx(col), y, w, h)
            labels = f.get("edge_labels", [])
            for i in range(j):
                a, b = sizes[(side, k, i)], sizes[(side, k, i + 1)]
                style = (f.get("edge_styles") or [])[i] if f.get("edge_styles") and i < len(f["edge_styles"]) else "solid"
                parts.append(_arrow(a[0] + a[2] / 2 + 2, y, b[0] - b[2] / 2 - 2, y, style, labels[i] if i < len(labels) else "", marker="mp-arrow-weak" if style == "dash" else "mp-arrow", uid=uid))
            last = sizes[(side, k, j)]
            tgt = sizes[("m", f["attach"])]
            y1 = last[1] + (-last[3] / 2 - 2 if side == "above" else last[3] / 2 + 2)
            y2 = tgt[1] + (tgt[3] / 2 + 2 if side == "above" else -tgt[3] / 2 - 2)
            # arrow runs from the chain end toward the attach node
            if side == "below":
                y1, y2 = last[1] - last[3] / 2 - 2, tgt[1] + tgt[3] / 2 + 2
            else:
                y1, y2 = last[1] + last[3] / 2 + 2, tgt[1] - tgt[3] / 2 - 2
            style = f.get("final_style", "solid")
            parts.append(_arrow(last[0], y1, tgt[0], y2, style, f.get("final_label", ""), label_pos="beside", marker="mp-arrow-weak" if style == "dash" else "mp-arrow", uid=uid))
    parts.extend(nodes_svg)
    if spec.get("caption"):
        parts.append(f'<text class="mp-caption" x="{MARGIN_X}" y="{height - 6:.0f}">{_esc(spec["caption"])}</text>')
    parts.append("</svg>")
    return "".join(parts)


MAP_CSS = """
.mp-svg { max-width: 100%; height: auto; display: block; font-family: 'Public Sans', system-ui, -apple-system, 'Segoe UI', Arial, sans-serif; }
.mp-node rect { stroke-width: 1.4; }
.mp-label { font-size: 13px; font-weight: 600; fill: var(--mp-ink, #14232F); }
.mp-sub { font-size: 10.5px; fill: var(--mp-muted, #4A5865); }
.mp-elabel { font-size: 10.5px; font-weight: 600; fill: var(--mp-muted, #4A5865); }
.mp-caption { font-size: 11px; fill: var(--mp-muted, #4A5865); }
.mp-x { font-size: 15px; font-weight: 700; fill: var(--mp-warn, #A9500C); }
.mp-supp rect { fill: var(--mp-supp-bg, #1F6C8C); stroke: var(--mp-supp-bg, #1F6C8C); }
.mp-supp .mp-label { fill: var(--mp-supp-fg, #F5F3EC); }
.mp-supp .mp-sub { fill: var(--mp-supp-fg, #F5F3EC); opacity: .85; }
.mp-met rect { fill: var(--mp-met-bg, #FBFAF6); stroke: var(--mp-line, #8A94A0); }
.mp-target rect { fill: var(--mp-target-bg, #D6E6EE); stroke: var(--mp-supp-bg, #1F6C8C); stroke-width: 2; }
.mp-gene rect { fill: var(--mp-gene-bg, #FBEFE2); stroke: var(--mp-warn, #A9500C); stroke-width: 2; }
.mp-cof rect { fill: var(--mp-met-bg, #FBFAF6); stroke: var(--mp-supp-bg, #1F6C8C); stroke-dasharray: 5 3; stroke-width: 1.8; }
.mp-out rect { fill: var(--mp-out-bg, #ECE8DC); stroke: var(--mp-line, #8A94A0); stroke-dasharray: 2 3; }
.mp-edge { stroke: var(--mp-ink, #14232F); stroke-width: 1.6; fill: none; }
.mp-edge.mp-dash { stroke: var(--mp-line, #8A94A0); stroke-dasharray: 5 4; }
.mp-edge.mp-blocked { stroke: var(--mp-warn, #A9500C); stroke-dasharray: 6 4; }
.mp-head { fill: var(--mp-ink, #14232F); }
.mp-head-weak { fill: var(--mp-line, #8A94A0); }
"""

DARK_CSS = """
:root[data-theme="dark"] { --mp-ink:#EDEAE0; --mp-muted:#A9B7C2; --mp-line:#6F8493; --mp-warn:#E8A15B; --mp-supp-bg:#6DB6D4; --mp-supp-fg:#101C25; --mp-met-bg:#162630; --mp-target-bg:#24475A; --mp-gene-bg:#3A2A1C; --mp-out-bg:#1D303C; }
"""
