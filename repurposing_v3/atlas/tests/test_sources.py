"""Tests of the source tables and of the links in the atlas, the deck and the package (atlas tool).

Run from the atlas folder: python -I -m pytest -q tests/
The tests that need a built file are skipped when it has not been built.
"""
import csv
import json
import re
import sys
from pathlib import Path
from urllib.parse import urlparse

import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT / "code"))
import sources_lib as S  # noqa: E402

SRC = ROOT / "inputs" / "sources"
ATLAS = ROOT / "data" / "atlas.json"
OMJ = ROOT / "data" / "other_methods.json"
REFJ = ROOT / "data" / "references.json"
DIST = ROOT / "dist"
DECK = ROOT / "deck"
# the hosts that the page builds links to from identifiers (a PMID, a trial id, an HGNC id and so on)
LINK_HOSTS = {"doi.org", "pubmed.ncbi.nlm.nih.gov", "pmc.ncbi.nlm.nih.gov", "clinicaltrials.gov", "europepmc.org", "www.genenames.org", "www.ncbi.nlm.nih.gov", "www.ensembl.org", "www.uniprot.org",
              "ctdbase.org", "omim.org", "monarchinitiative.org", "www.ebi.ac.uk", "pubchem.ncbi.nlm.nih.gov"}

tables = pytest.mark.skipif(not (SRC / "references.csv").exists(), reason="source tables not present")
built_refs = pytest.mark.skipif(not REFJ.exists(), reason="references.json not built")
built_all = pytest.mark.skipif(not (REFJ.exists() and ATLAS.exists() and OMJ.exists()), reason="data not built")


@pytest.fixture(scope="module")
def tabs():
    return S.read_csv(SRC / "references.csv"), S.read_csv(SRC / "literature.csv"), S.read_csv(SRC / "checks.csv")


@pytest.fixture(scope="module")
def REF():
    return json.loads(REFJ.read_text(encoding="utf-8"))


def ids_used_by_the_code(REF):
    """Every source id that the builders, the page template and the deck name."""
    used = set()
    om = json.loads(OMJ.read_text(encoding="utf-8"))
    for m in om["methods"]:
        for k in ("origin", "data", "context"):
            used.update(m["sources"][k])
    tpl = (ROOT / "assets" / "atlas_template.html").read_text(encoding="utf-8")
    used.update(re.findall(r"cite\('([a-z0-9_]+)'\)", tpl))
    for lst in re.findall(r"cites\(\[([^\]]*)\]\)", tpl):
        used.update(re.findall(r"'([a-z0-9_]+)'", lst))
    catref = re.search(r"CATREF = (\{[^}]*\})", tpl)
    used.update(re.findall(r": '([a-z0-9_]+)'", catref.group(1)))
    themes = re.search(r"THEME_SRC = (\[\[.*?\]\]);", tpl)
    used.update(re.findall(r"'([a-z0-9_]+)'", themes.group(1)))
    slide_sources = json.loads((DECK / "slide_sources.json").read_text(encoding="utf-8"))
    for toks in slide_sources.values():
        used.update(t for t in toks if not t.startswith(("pmid:", "nct:", "doi:")))
    return used


@tables
def test_source_tables_are_consistent(tabs):
    refs, lit, checks = tabs
    assert S.validate(refs, lit, checks) == []


@tables
def test_a_blocked_link_has_a_note_that_says_why(tabs):
    refs, _, checks = tabs
    for r in refs:
        if S.link_status(r["ref_id"], checks) == "blocked":
            assert r["note"].strip(), r["ref_id"]


@tables
def test_every_paper_has_an_identifier_and_a_checked_title(tabs):
    _, lit, _ = tabs
    assert len(lit) > 100
    for x in lit:
        assert x["status"] == "ok" and x["title"] and (x["pmid"] or x["doi"] or x["key"].startswith(("PPR", "NCT"))), x["key"]
        assert not x["pmid"] or re.fullmatch(r"\d{1,9}", x["pmid"]), x["key"]


@tables
def test_a_pmid_named_in_a_note_is_a_checked_paper(tabs):
    """The hand-written notes (on a paper and on a pair) may name only papers of the checked literature table, so that every PMID in a note is a verified link."""
    _, lit, _ = tabs
    have = {x["pmid"] for x in lit if x["pmid"]}
    for name, col in (("literature_cautions.csv", "caution"), ("pair_notes.csv", "note")):
        rows = S.read_csv(SRC / name)
        assert rows, name
        for r in rows:
            assert S.EM_DASH not in r[col] and r[col].strip(), (name, r)
            for p in re.findall(r"\b\d{7,9}\b", r[col]):
                assert p in have, (name, p)


@tables
def test_every_pair_note_names_a_pair_of_the_shortlist_and_a_paper_of_that_pair(tabs):
    _, lit, _ = tabs
    pairs = {x["pair_id"]: x for x in S.read_csv(ROOT.parent / "validation_package" / "inputs" / "shortlist.csv")} if (ROOT.parent / "validation_package").exists() else None
    for n in S.read_csv(SRC / "pair_notes.csv"):
        assert re.fullmatch(r"P\d\d", n["pair"]), n
        if pairs is not None:
            assert n["pair"] in pairs, n
        named = re.findall(r"\b\d{7,9}\b", n["note"])
        assert named, n
        tied = {x["pmid"] for x in lit if n["pair"] in S.split_tags(x["linked_to"])}
        for p in named:
            assert p in tied, (n["pair"], p)


@built_all
@pytest.mark.skipif(not (DIST / "REFERENCES.md").exists(), reason="markdown not built")
def test_pair_notes_reach_the_lead_cards_the_sources_tab_and_the_markdown(REF):
    notes: dict[str, list[str]] = {}
    for n in S.read_csv(SRC / "pair_notes.csv"):
        notes.setdefault(n["pair"], []).append(n["note"].strip())
    atlas = json.loads(ATLAS.read_text(encoding="utf-8"))
    md = (DIST / "REFERENCES.md").read_text(encoding="utf-8")
    jp = {p["id"]: p for p in REF["pairs"]}
    for pair, ns in notes.items():
        assert jp[pair]["notes"] == ns, pair
        leads = [l for l in atlas["leads"] if l["short"] and l["short"]["pair"] == pair]
        assert leads, pair
        assert all(l["short"]["pnotes"] == ns for l in leads), pair
        for note in ns:
            assert f"  Note on this pair: {note.split('. ')[0]}" in md or note.split(". ")[0] in md, pair
    assert all(not l["short"]["pnotes"] for l in atlas["leads"] if l["short"] and l["short"]["pair"] not in notes)


@tables
@built_all
def test_every_source_id_that_the_code_names_exists(tabs, REF):
    have = {r["ref_id"] for r in tabs[0]}
    missing = ids_used_by_the_code(REF) - have
    assert not missing, sorted(missing)


@built_all
def test_every_method_names_where_it_comes_from_and_what_it_reads():
    om = json.loads(OMJ.read_text(encoding="utf-8"))
    for m in om["methods"]:
        s = m["sources"]
        assert set(s) == {"own", "origin", "data", "context"}, m["key"]
        assert s["origin"] or s["own"], m["key"]
        assert s["data"] or s["origin"], m["key"]


@built_all
def test_pmids_of_the_atlas_are_clean_and_have_a_checked_title(REF):
    a = json.loads(ATLAS.read_text(encoding="utf-8"))
    have = {x["pmid"] for x in REF["lit"] if x["pmid"]}
    haveppr = {x["key"] for x in REF["lit"]}
    nl = 0
    for l in a["leads"]:
        if l["lit"]:
            p = l["lit"]["pmid"]
            assert p is None or re.fullmatch(r"\d{5,9}", p), (l["g"], l["item"], p)
            if p:
                nl += 1
                assert p in have, (l["g"], l["item"], p)
        s = l["short"]
        if s:
            for p in s["pmids"]:
                assert p in have, (l["g"], l["item"], p)
            for p in s["pprs"]:
                assert p in haveppr, (l["g"], l["item"], p)
            for n in s["ncts"]:
                assert n in haveppr, (l["g"], l["item"], n)
    assert nl >= 10


@built_all
def test_every_shortlist_row_of_a_lead_is_the_row_of_its_gene():
    from layout import Layout
    a = json.loads(ATLAS.read_text(encoding="utf-8"))
    with open(Layout(ROOT.parent).shortlist, encoding="utf-8", newline="") as fh:
        rows = {r["pair_id"]: r for r in csv.DictReader(fh)}
    n = 0
    for l in a["leads"]:
        s = l["short"]
        if not s:
            continue
        n += 1
        r = rows[s["pair"]]
        assert r["gene"] == l["g"], (l["g"], s["pair"])
        assert s["pmids"] + s["pprs"] == [t for t in r["pmids"].split(";") if t], s["pair"]
        assert s["ncts"] == [t for t in r["nct_ids"].split(";") if t], s["pair"]
        assert s["line"] == r["one_line_summary"]
    assert n == 23


@built_all
def test_every_gene_has_its_identifiers_and_the_lists_that_name_it():
    a = json.loads(ATLAS.read_text(encoding="utf-8"))
    assert len(a["genes"]) == 198
    for g in a["genes"]:
        i = g["ids"]
        assert re.fullmatch(r"HGNC:\d+", i["hgnc"]) and re.fullmatch(r"\d+", i["entrez"]) and re.fullmatch(r"ENSG\d{11}", i["ensembl"]), g["g"]
        assert re.fullmatch(r"[OPQ]\d[A-Z0-9]{3}\d|[A-NR-Z]\d([A-Z][A-Z0-9]{2}\d){1,2}", i["uniprot"]), (g["g"], i["uniprot"])
        assert all(re.fullmatch(r"[1-9]\d{5}", o) for o in g["omim"]) and all(re.fullmatch(r"MONDO:\d{7}", m) for m in g["mondo"]), g["g"]
        assert g["catalogs"], g["g"]
    assert sum(1 for g in a["genes"] if g["omim"]) >= 30


@built_all
def test_no_dirty_missing_value_in_a_lead_literature_record():
    a = json.loads(ATLAS.read_text(encoding="utf-8"))
    for l in a["leads"]:
        if l["lit"]:
            assert set(l["lit"]) == {"grade", "note", "pmid", "pmcid"}
            for v in l["lit"].values():
                assert v is None or str(v).strip().lower() not in ("nan", "none", ""), (l["g"], l["item"])
            assert l["lit"]["pmid"] is None or "." not in l["lit"]["pmid"]


PAGES = ["CDG_treatment_hypothesis_atlas.html", "CDG_results_review.html"]


@pytest.mark.skipif(not all((DIST / n).exists() for n in PAGES), reason="pages not built")
def test_links_of_the_pages_go_only_to_known_hosts_and_open_safely():
    """Outbound links are the sources: they open in a new tab without an opener, and the hosts they can reach are a short fixed list (the deck's links come from the source table)."""
    refs = json.loads(REFJ.read_text(encoding="utf-8"))
    reg_hosts = {urlparse(r["url"]).hostname for r in refs["refs"]} | {urlparse(x["url"]).hostname for x in refs["lit"]} | LINK_HOSTS
    atlas = (DIST / PAGES[0]).read_text(encoding="utf-8")
    code = atlas.split('<script id="data" type="application/json">')[0] + atlas.split("</script>", 1)[1]            # the page without its data
    hosts_in_code = {m.group(1) for m in re.finditer(r"https://([A-Za-z0-9.-]+)/", code)}
    assert hosts_in_code <= LINK_HOSTS, sorted(hosts_in_code - LINK_HOSTS)
    assert "target=\"_blank\" rel=\"noopener noreferrer\"" in code
    deck = (DIST / PAGES[1]).read_text(encoding="utf-8")
    body = re.sub(r"<script>.*?</script>", "", deck, flags=re.S)
    anchors = re.findall(r"<a [^>]*href=\"https://[^>]*>", body)
    assert anchors
    for a in anchors:
        assert 'target="_blank"' in a and 'rel="noopener noreferrer"' in a, a
        assert urlparse(re.search(r'href="([^"]+)"', a).group(1)).hostname in reg_hosts, a


@built_refs
def test_deck_has_a_contents_slide_second_and_a_sources_section_last():
    d = json.loads((DECK / "deck.json").read_text(encoding="utf-8"))
    order = d["order"]
    assert order[1] == "contents" and len(set(order)) == len(order)
    assert all((DECK / "slides" / f"{s}.html").exists() for s in order)
    srcs = [s for s in order if s.startswith("src-")]
    assert srcs and order[-len(srcs):] == srcs and d["sections"]["sources"]["start"] == srcs[0] and srcs[-1] == "src-more"
    ss = json.loads((DECK / "slide_sources.json").read_text(encoding="utf-8"))
    assert set(ss) <= set(order)
    for sid, toks in ss.items():
        assert 1 <= len(toks) <= 5, sid


@pytest.mark.skipif(not (DIST / "CDG_results_review.html").exists(), reason="deck not built")
def test_every_mapped_slide_shows_its_papers_line():
    ss = json.loads((DECK / "slide_sources.json").read_text(encoding="utf-8"))
    deck = (DIST / "CDG_results_review.html").read_text(encoding="utf-8")
    assert deck.count('<p class="refs">Papers and data:') == len(ss)


@built_refs
@pytest.mark.skipif(not (DIST / "cdg_sources.csv").exists(), reason="sources csv not built")
def test_the_sources_file_and_the_markdown_hold_every_source_and_paper(REF):
    with open(DIST / "cdg_sources.csv", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == len(REF["refs"]) + len(REF["lit"])
    assert {r["id"] for r in rows} == {r["id"] for r in REF["refs"]} | {x["key"] for x in REF["lit"]}
    md = (DIST / "REFERENCES.md").read_text(encoding="utf-8")
    assert chr(0x2014) not in md and "nan" not in re.findall(r"\bnan\b", md) and all(r["s"] in md for r in REF["refs"])
    for line in md.splitlines():
        assert line == line.rstrip(), line


@built_refs
def test_links_were_checked_on_a_date_that_the_page_states(REF):
    assert re.fullmatch(r"20\d\d-\d\d-\d\d", REF["meta"]["checked"])
    assert REF["meta"]["n_refs"] == len(REF["refs"]) and REF["meta"]["n_lit"] == len(REF["lit"])
    for r in REF["refs"]:
        assert r["st"] in ("ok", "blocked"), r["id"]



@built_all
def test_every_nutrient_page_has_its_chebi_and_pubchem_records():
    a = json.loads(ATLAS.read_text(encoding="utf-8"))
    assert len(a["nutrients"]) == 99
    for n in a["nutrients"]:
        assert re.fullmatch(r"CHEBI:\d+", n["chebi"]) and re.fullmatch(r"\d+", n["pubchem"]), n["item"]


@built_all
def test_only_the_eight_known_treatments_carry_a_truth_row_with_its_benchmark_entry():
    a = json.loads(ATLAS.read_text(encoding="utf-8"))
    known = [l for l in a["leads"] if l["ec"].startswith("known in 33-row")]
    assert len(known) == 8 and all(l["truth"] and re.fullmatch(r"[BC]\d{2}", l["truth"]["bench"] or "") for l in known)
    assert all(l["truth"] is None for l in a["leads"] if not l["ec"].startswith("known in 33-row"))


@pytest.mark.skipif(not (SRC / "gene_id_check.csv").exists(), reason="gene identifier check not run")
def test_gene_identifiers_agree_with_hgnc_and_mondo():
    rows = S.read_csv(SRC / "gene_id_check.csv")
    assert len(rows) == 198
    for r in rows:
        assert r["status"] in ("ok", "alias", "previous"), r
        assert (r["entrez_ok"], r["ensembl_ok"], r["uniprot_ok"]) == ("yes", "yes", "yes"), r
        assert r["mondo_bad"] == "", r
