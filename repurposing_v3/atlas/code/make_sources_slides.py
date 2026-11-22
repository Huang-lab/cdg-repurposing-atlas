"""Write the "Sources" slides of the results deck (atlas tool).

usage: python -I make_sources_slides.py <references.json> <deck dir>
One table row per curated source (method, database, dataset, gene-list source): the linked citation, the version that the programme used and where it was used.
The papers behind the leads are too many for slides; the last slide says where they are (atlas tab Sources, cdg_sources.csv, REFERENCES.md).
The script writes deck/slides/src-1.html and so on and puts them, as the section "sources", at the end of deck.json; run twice it gives the same files.
"""
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from deck_common import e, ext_link, head, section  # noqa: E402

refs_p, deck_dir = Path(sys.argv[1]), Path(sys.argv[2])
D = json.loads(refs_p.read_text(encoding="utf-8"))
tags, groups = D["meta"]["tags"], D["meta"]["groups"]
ROWS_PER_SLIDE = 11


def used_in(r: dict) -> str:
    """The places of use as short text of at most about 44 characters."""
    labs = [tags.get(t, t) for t in r["in"]]
    out = ""
    for k, lab in enumerate(labs):
        nxt = lab if not out else out + ", " + lab
        if len(nxt) > 44 and out:
            return f"{out} +{len(labs) - k}"
        out = nxt
    return out


# phrases after which the version text goes on with detail that a slide table does not need (the atlas and REFERENCES.md keep the full text)
CUT_AT = (" for the ", " (pinned", " (as reported", " (documentation", " (S3 object", " (UniProtKB REST", " (rhea-reactions", "; REST API", ", files dated", " of the latest release")


def version(r: dict) -> str:
    """The version of a source for a table cell: a commit as its first 12 characters, detail after a known phrase cut off, at most about 70 characters."""
    v = re.sub(r"\b([0-9a-f]{12})[0-9a-f]{28}\b", r"\1", r["ver"])
    for sep in CUT_AT:
        v = v.split(sep)[0]
    return v if len(v) <= 70 else v[:67].rsplit(" ", 1)[0] + "..."


# rows of the tables: a group heading is a row too, and a heading is never the last row of a slide
items: list = []
for g, name in groups:
    rs = [r for r in D["refs"] if r["g"] == g]
    if rs:
        items.append(("head", name))
        items += [("ref", r) for r in rs]
def paginate(n_slides: int) -> list[list]:
    """Fill n_slides tables evenly (no table with more than ROWS_PER_SLIDE rows, a heading never last); the caps differ by at most one row."""
    base, extra = divmod(len(items), n_slides)
    chunks: list[list] = [[]]
    for it in items:
        cap = min(ROWS_PER_SLIDE, base + (1 if len(chunks) <= extra else 0))
        if len(chunks[-1]) >= cap or (it[0] == "head" and len(chunks[-1]) >= cap - 1 and len(chunks[-1]) > 0):
            chunks.append([])
        chunks[-1].append(it)
    return chunks


n = -(-len(items) // ROWS_PER_SLIDE)
chunks = paginate(n)
while len(chunks) > n or any(len(c) > ROWS_PER_SLIDE for c in chunks):
    n += 1
    chunks = paginate(n)
n = len(chunks)
slides = {}
for k, chunk in enumerate(chunks, 1):
    rows = []
    for kind, v in chunk:
        if kind == "head":
            rows.append(f'<tr><td colspan="3" style="background:#DCEAF0; font-weight:600">{e(v)}</td></tr>')
        else:
            rows.append(f'<tr><td>{ext_link(v["url"], v["s"])}</td><td>{e(version(v))}</td><td>{e(used_in(v))}</td></tr>')
    tbl = ('<table class="tbl" style="font-size:21px"><tr style="background:#14232F"><th style="width:38%; color:#F5F3EC">Source (a link)</th><th style="width:27%; color:#F5F3EC">Version used</th><th style="width:35%; color:#F5F3EC">Used in</th></tr>'
           + "".join(rows) + "</table>")
    slides[f"src-{k}"] = section(f"src-{k}", head(f"Sources · {k} of {n + 1}", "Methods, databases and datasets behind the results") + tbl, f"Links checked {D['meta']['checked']}; every entry with its use is in atlas tab Sources and in REFERENCES.md", gap=24)
slides["src-more"] = section("src-more", head(f"Sources · {n + 1} of {n + 1}", "Where the rest of the sources are") +
    '<div class="row" style="align-items:stretch; gap:40px"><div class="card f1" style="gap:14px"><p class="chip keep">What is listed</p>'
    f'<p class="sm"><b>{D["meta"]["n_refs"]}</b> methods, databases, datasets and gene-list sources, each with the version used, what it was used for and the check of its link.</p>'
    f'<p class="sm"><b>{D["meta"]["n_lit"]}</b> papers and trials behind the leads: the prior art of the shortlist pairs, the sources of the bench validation plan and of the 33-row truth set, the SLC35A2 review and the rows of the flux model that cite papers.</p></div>'
    '<div class="card f1" style="gap:14px"><p class="chip arch">Where to find them</p>'
    '<p class="sm">Atlas, tab <b>Sources</b>: searchable, with the papers grouped by shortlist pair and a link from each pair to its gene page.</p>'
    '<p class="sm"><b>cdg_sources.csv</b> next to the atlas: the same table as a file.</p>'
    '<p class="sm"><b>REFERENCES.md</b> in the package: the same list as text.</p>'
    '<p class="sm">Files of the package (code, frozen protocols, results) are named by their path on the slides, not linked.</p></div></div>'
    f'<p class="small">Links were checked on {e(D["meta"]["checked"])} by an identifier lookup (Crossref, PubMed, Europe PMC, ClinicalTrials.gov) and by a request to each page; a few sites refuse scripted checks and open in a browser.</p>',
    "Sources: atlas/inputs/sources (references.csv, literature.csv, checks.csv)", gap=28)

for old in sorted((deck_dir / "slides").glob("src-*.html")):
    old.unlink()
for sid, body in slides.items():
    (deck_dir / "slides" / f"{sid}.html").write_text(body, encoding="utf-8")

dj_path = deck_dir / "deck.json"
dj = json.loads(dj_path.read_text(encoding="utf-8"))
order = [s for s in dj["order"] if not re.fullmatch(r"src-(\d+|more)", s)] + list(slides)
dj["order"] = order
dj["sections"]["sources"] = {"description": "The methods, databases and datasets behind the results, with versions and links.", "start": "src-1"}
dj_path.write_text(json.dumps(dj, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
print(json.dumps({"slides": len(slides), "rows": sum(1 for it in items if it[0] == "ref")}))
