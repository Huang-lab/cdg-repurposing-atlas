"""Write the standalone atlas page (atlas tool).

Usage: python -I make_atlas_html.py <atlas.json> <template.html> <fonts_embed.css> <out.html> [other_methods.json [references.json [confidence.json]]]
With the fifth argument the page gets the Other methods tab (top results of the target matcher, MATRIX, the drug stacks and the other methods).
With the sixth argument it gets the Sources tab and the links to methods, databases, papers and trials (references.json of build_references.py).
With the seventh argument it gets the Confidence tab and the weighing card of the gene pages (confidence.json of build_confidence.py).
The page has no external dependency: data, styles, fonts and script are inline, so it opens from disk and offline.
"""
import json
import sys
from pathlib import Path

atlas, template, fonts, out = (Path(a) for a in sys.argv[1:5])
d = json.loads(atlas.read_text(encoding="utf-8"))
if len(sys.argv) > 5:
    d["methods"] = json.loads(Path(sys.argv[5]).read_text(encoding="utf-8"))
if len(sys.argv) > 6:
    d["refs"] = json.loads(Path(sys.argv[6]).read_text(encoding="utf-8"))
if len(sys.argv) > 7:
    d["conf"] = json.loads(Path(sys.argv[7]).read_text(encoding="utf-8"))
map_css = d.pop("map_css")
etext: list[str] = []                         # the distinct explanation and caveat texts of the generic list (24 of them), kept once for the csv table
for l in d["leads"]:
    if l["tier"] == "E":                      # the generic list needs no explanation text on the page; the page writes one line itself
        for key, joined in (("ex", " ".join(l.get("explain") or [])), ("cv", " | ".join(l.get("caveats") or []))):
            if joined not in etext:
                etext.append(joined)
            l[key] = etext.index(joined)
        for k in ("explain", "caveats", "atoms", "syn", "alts", "route_genes", "roles", "species", "listed_by"):
            l.pop(k, None)
        l["explain"] = []
    else:
        l.pop("listed_by", None)
        l.pop("roles", None)
d["etext"] = etext
data = json.dumps(d, separators=(",", ":"), ensure_ascii=False).replace("</", "<\\/").replace("<!--", "<\\!--")
html = template.read_text(encoding="utf-8")
html = html.replace("/*FONTS*/", fonts.read_text(encoding="utf-8")).replace("/*MAPCSS*/", map_css).replace("__DATA__", data)
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(html, encoding="utf-8")
print(f"{out} {out.stat().st_size / 1e6:.2f} MB")
