"""Build the reference data of the atlas, the deck and the package from the checked tables (atlas tool).

usage: python -I build_references.py <sources dir> <shortlist.csv> <out references.json> <out sources.csv> <out REFERENCES.md>
Reads references.csv, literature.csv, checks.csv, literature_ids.csv (which column of the shortlist names a paper), literature_cautions.csv (hand-written notes on single papers) and pair_notes.csv (hand-written notes on a shortlist pair) of the sources directory and stops with an error list when they are inconsistent (sources_lib.validate).
Writes
  references.json  the compact data that the atlas page and the deck read (sources, papers, shortlist pairs, check date)
  sources.csv      one flat table of every source and paper with its link status (the file cdg_sources.csv of standalone_reports)
  REFERENCES.md    the same content as Markdown, one sentence per line
There is no network access and no clock: the dates are the check dates written by the verifiers, so the output is the same on every run.
"""
from __future__ import annotations

import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sources_lib as S  # noqa: E402

src_dir, shortlist, out_json, out_csv, out_md = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4]), Path(sys.argv[5])
refs = S.read_csv(src_dir / "references.csv")
lit = S.read_csv(src_dir / "literature.csv")
checks = S.read_csv(src_dir / "checks.csv")
cautions = S.read_csv(src_dir / "literature_cautions.csv")
pair_notes = S.read_csv(src_dir / "pair_notes.csv")
problems = S.validate(refs, lit, checks, cautions)
if problems:
    raise SystemExit("the reference tables are inconsistent:\n  " + "\n  ".join(problems[:40]) + (f"\n  ... and {len(problems) - 40} more" if len(problems) > 40 else ""))
pairs = {r["pair_id"]: r for r in S.read_csv(shortlist)}
notes_of: dict[str, list[str]] = defaultdict(list)
for n in pair_notes:
    if n["pair"] not in pairs or not n["note"].strip() or S.EM_DASH in n["note"]:
        raise SystemExit(f"pair_notes.csv: a note for {n['pair']!r} is empty, has an em dash, or names a pair that is not a row of the shortlist")
    notes_of[n["pair"]].append(n["note"].strip())
roles = S.pair_roles(lit, S.read_csv(src_dir / "literature_ids.csv"))
caution_of = {c["key"]: c["caution"] for c in cautions}
for k, d in roles.items():
    for pair in d:
        if pair not in pairs:
            raise SystemExit(f"paper {k} is tied to {pair}, which is not a row of the shortlist")
dates = sorted({c["checked_utc"][:10] for c in checks if c["checked_utc"]} | {x["checked_utc"][:10] for x in lit if x["checked_utc"]})
checked = dates[-1] if dates else ""
glabel, llabel = dict(S.GROUPS), dict(S.LIT_GROUPS)


def cite_line(r: dict) -> str:
    """Authors, title, venue and year of a source as one string."""
    where = r["venue"].rstrip(".") if r["venue"] else ""
    if r["year"]:
        where = f"{where} ({r['year']})" if where else f"({r['year']})"
    bits = [b for b in ((r["authors"].rstrip("."), r["title"].rstrip("."), where)) if b]
    return ". ".join(bits) + "."


ABBREVIATIONS = {"al", "e.g", "i.e", "vs", "approx", "no", "fig", "dr", "st"}


def sentences(text: str) -> list[str]:
    """Split a text into sentences (a full stop, then white space, then a capital letter, digit, quote or bracket; the usual abbreviations do not end a sentence)."""
    text = re.sub(r"\s+", " ", text).strip()
    out, start = [], 0
    for m in re.finditer(r"""[.!?](?=\s+[A-Z0-9"'(\[])""", text):
        word = re.search(r"([A-Za-z.]+)$", text[:m.end() - 1])
        if word and word.group(1).lower().rstrip(".") in ABBREVIATIONS:
            continue
        out.append(text[start:m.end()].strip())
        start = m.end()
    out.append(text[start:].strip())
    return [x for x in out if x]


def put(prefix: str, text: str, indent: str = "  ") -> list[str]:
    """The lines of a labelled statement: the label and the first sentence on one line, every further sentence on its own line (Markdown joins them into one paragraph)."""
    ss = sentences(text)
    return [f"{indent}{prefix}{ss[0]}"] + [f"{indent}{x}" for x in ss[1:]]


# ------------------------------------------------------------------------------------------------------------------------------------------
# json for the atlas page and the deck
# ------------------------------------------------------------------------------------------------------------------------------------------
jrefs = []
for r in refs:
    jrefs.append({"id": r["ref_id"], "g": r["group"], "k": r["kind"], "s": r["short"], "a": r["authors"], "y": r["year"], "t": r["title"], "v": r["venue"], "doi": r["doi"], "pmid": r["pmid"], "url": r["url"],
                  "ver": r["version"], "lic": r["license"], "use": r["used_for"], "in": S.split_tags(r["used_in"]), "note": r["note"], "st": S.link_status(r["ref_id"], checks)})
jlit = []
for x in lit:
    jlit.append({"key": x["key"], "pmid": x["pmid"], "pmcid": x["pmcid"], "doi": x["doi"], "t": x["title"], "a": x["authors"], "y": x["year"], "j": x["journal"], "k": x["kind"], "gr": S.split_tags(x["groups"]),
                 "ln": S.split_tags(x["linked_to"]), "url": x["url"], "rl": roles.get(x["key"], {}), "cn": caution_of.get(x["key"], "")})
used_pairs = sorted({p for x in lit for p in S.split_tags(x["linked_to"]) if p in pairs}, key=lambda p: int(p[1:]))
jpairs = [{"id": p, "gene": pairs[p]["gene"], "item": pairs[p]["intervention"], "tier": pairs[p]["tier"], "novelty": pairs[p]["novelty_verdict"], "level": pairs[p]["evidence_level"], "line": pairs[p]["one_line_summary"],
           "contra": pairs[p]["contra_evidence"], "notes": notes_of.get(p, [])} for p in used_pairs]
for p in notes_of:
    if p not in used_pairs:
        raise SystemExit(f"pair_notes.csv names {p}, which has no paper in literature.csv")
meta = {"checked": checked, "n_refs": len(jrefs), "n_lit": len(jlit), "groups": [[g, n] for g, n in S.GROUPS], "lit_groups": [[g, n] for g, n in S.LIT_GROUPS], "role_label": S.ROLE_LABEL,
        "tags": S.USED_IN, "method_keys": list(S.METHOD_KEYS), "blocked": sum(1 for r in jrefs if r["st"] == "blocked")}
out_json.parent.mkdir(parents=True, exist_ok=True)
out_json.write_text(json.dumps({"meta": meta, "refs": jrefs, "lit": jlit, "pairs": jpairs}, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")

# ------------------------------------------------------------------------------------------------------------------------------------------
# one flat table
# ------------------------------------------------------------------------------------------------------------------------------------------
COLS = ["section", "id", "kind", "citation", "title", "authors", "year", "venue", "doi", "pmid", "url", "version", "license", "used_for", "used_in", "linked_to", "link_check"]
rows = []
for r in refs:
    rows.append([glabel[r["group"]], r["ref_id"], r["kind"], r["short"], r["title"], r["authors"], r["year"], r["venue"], r["doi"], r["pmid"], r["url"], r["version"], r["license"], r["used_for"],
                 "; ".join(S.USED_IN[t] for t in S.split_tags(r["used_in"])), "", S.link_status(r["ref_id"], checks)])
for x in lit:
    first = next((g for g, _ in S.LIT_GROUPS if g in S.split_tags(x["groups"])), "deck")
    ident = f"PMID {x['pmid']}" if x["pmid"] else (f"doi:{x['doi']}" if x["doi"] else x["key"])
    rows.append([f"Literature: {llabel[first]}", x["key"], x["kind"], ident, x["title"], x["authors"], x["year"], x["journal"], x["doi"], x["pmid"],
                 x["url"], "", "", "", "", "; ".join(S.split_tags(x["linked_to"])), x["status"]])
out_csv.parent.mkdir(parents=True, exist_ok=True)
with open(out_csv, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(COLS)
    w.writerows(rows)

# ------------------------------------------------------------------------------------------------------------------------------------------
# Markdown, one sentence per line
# ------------------------------------------------------------------------------------------------------------------------------------------
md = ["# References and sources", "",
      "This file lists the papers, repositories, databases and datasets behind the CDG atlas, the results deck and the package, with the version that the programme used and what it was used for.",
      "It is written by `atlas/code/build_references.py` from the tables in `atlas/inputs/sources/`; do not edit it by hand.",
      f"Every link was checked on {checked} (`atlas/inputs/sources/README.md` says how).",
      "A source marked \"blocked\" is a site that refuses scripted access; its title was checked through Crossref or PubMed and the link works in a browser.",
      "The same content is in the atlas (tab Sources), in the deck (section Sources) and in `standalone_reports/cdg_sources.csv`.", ""]
for g, name in S.GROUPS:
    items = [r for r in refs if r["group"] == g]
    if not items:
        continue
    md += [f"## {name}", ""]
    for r in items:
        st = S.link_status(r["ref_id"], checks)
        links = [f"[link]({r['url']})"]
        if r["doi"] and r["url"] != f"https://doi.org/{r['doi']}":
            links.append(f"[doi:{r['doi']}](https://doi.org/{r['doi']})")
        if r["pmid"]:
            links.append(f"[PubMed {r['pmid']}](https://pubmed.ncbi.nlm.nih.gov/{r['pmid']}/)")
        md.append(f"- **{r['short']}** ({', '.join(links)})")
        md.append(f"  {cite_line(r)}")
        if r["version"]:
            md += put("Version used: ", r["version"].rstrip(".") + ".")
        if r["license"]:
            md += put("License or terms: ", r["license"].rstrip(".") + ".")
        md += put("Used for: ", r["used_for"].rstrip(".") + ".")
        md.append(f"  Used in: {', '.join(S.USED_IN[t] for t in S.split_tags(r['used_in']))}.")
        if r["note"]:
            md += put("Note: ", r["note"].rstrip(".") + ".")
        if st == "blocked":
            md.append("  Link check: the site refuses scripted access (blocked); see the note above.")
    md.append("")
md += ["## Literature behind the leads", "",
       "The papers below were found through PubMed, Crossref, Europe PMC and ClinicalTrials.gov by identifier; each title is the one that the service returned.",
       "A pair id (P01 to P45) is a row of the earlier shortlist (`validation_package/inputs/shortlist.csv`).",
       "Under a pair, the tag after a paper says how the shortlist names it: \"cited in the summary\" (the one-line summary quotes it, sometimes as class-level precedent or as an analogy, which the summary says), \"contrary evidence\", \"listed, not cited in the summary\" (the pair's list of papers has it) and \"named in the notes only\" (context; not support for the pair).", ""]
byg = defaultdict(list)
for x in lit:
    for g in S.split_tags(x["groups"]) or ["deck"]:
        byg[g].append(x)


def lit_line(x: dict, pair: str | None = None) -> str:
    ident = f"PMID {x['pmid']}" if x["pmid"] else (f"doi:{x['doi']}" if x["doi"] else x["key"])
    who = (x["authors"] + " ") if x["authors"] else ""
    s = f"[{ident}]({x['url']}) {who}({x['year']}). {x['title'].rstrip('.')}. {x['journal']}." if x["year"] else f"[{ident}]({x['url']}) {x['title']}"
    if pair and roles.get(x["key"], {}).get(pair):
        s += f" [{S.ROLE_LABEL[roles[x['key']][pair]]}]"
    return s


def nice_link(tok: str) -> str:
    """A linked_to token of literature.csv in words (the table keeps the raw token)."""
    m = re.fullmatch(r"(lit|atlas):([^|]+)\|(.+)", tok)
    if m:
        return f"{'blinded literature check' if m.group(1) == 'lit' else 'atlas lead'}: {m.group(2)} with {m.group(3)}"
    m = re.fullmatch(r"caution:(.+)", tok)
    if m:
        return f"note on the paper {m.group(1)}"
    m = re.fullmatch(r"bench:(.+)", tok)
    if m:
        return f"published benchmark {m.group(1)} of the Confidence tab"
    m = re.fullmatch(r"patch:(.+)", tok)
    if m:
        return f"flux model row {m.group(1)}"
    m = re.fullmatch(r"om:targets(?:\|(.+))?", tok)
    if m:
        return f"target matcher row of {m.group(1)}" if m.group(1) else "text of the target matcher page"
    if re.fullmatch(r"P\d\d", tok):
        return f"shortlist pair {tok}"
    if re.fullmatch(r"[BC]\d\d", tok):
        return f"truth set entry {tok}"
    if re.fullmatch(r"S\d+", tok):
        return f"validation plan source {tok}"
    return f"slide {tok}" if re.fullmatch(r"[a-z][a-z0-9-]+", tok) else tok


def caution_line(x: dict) -> list[str]:
    return put("Note on this paper: ", caution_of[x["key"]].rstrip(".") + ".", "") if x["key"] in caution_of else []


for g, name in S.LIT_GROUPS:
    items = byg.get(g, [])
    if not items:
        continue
    md += [f"### {name}", ""]
    if g == "shortlist":
        for p in used_pairs:
            pp = pairs[p]
            sub = [x for x in items if p in S.split_tags(x["linked_to"])]
            if not sub:
                continue
            md.append(f"- **{p}: {pp['gene']} with {pp['intervention']}** ({pp['novelty_verdict'].replace('_', ' ')}, evidence {pp['evidence_level']})")
            md += put("Summary of the earlier prior-art check: ", pp["one_line_summary"])
            if pp["contra_evidence"] and not pp["contra_evidence"].startswith("none"):
                md += put("Contrary evidence: ", pp["contra_evidence"])
            for n in notes_of.get(p, []):
                md += put("Note on this pair: ", n)
            for x in sub:
                md.append(f"  - {lit_line(x, p)}")
                md += ["    " + c for c in caution_line(x)]
    else:
        for x in items:
            md.append(f"- {lit_line(x)}")
            if x["linked_to"]:
                md += put("Cited for: ", "; ".join(nice_link(k) for k in S.split_tags(x["linked_to"])) + ".")
            md += ["  " + c for c in caution_line(x)]
    md.append("")
out_md.parent.mkdir(parents=True, exist_ok=True)
out_md.write_text("\n".join(md) + "\n", encoding="utf-8")
print(json.dumps({"refs": len(refs), "papers": len(lit), "pairs": len(jpairs), "checked": checked, "blocked": meta["blocked"]}))
