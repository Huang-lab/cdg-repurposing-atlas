"""Tests of the retrieval step of the CDG evidence layer (protocol section 8.1 and Amendment 2): no network, synthetic fixtures with the shape of real responses.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests/test_v5_harvest.py
"""
from __future__ import annotations

import gzip
import io
import json
import re
import sys
import threading
from pathlib import Path

import pandas as pd
import pytest
import requests

V5 = Path(__file__).resolve().parents[1]
HARVEST = V5 / "evidence" / "harvest"
CODE = V5 / "evidence" / "litcheck" / "code"
FIXTURES = HARVEST / "fixtures"
for _folder in (V5 / "shared", CODE, HARVEST):
    sys.path.insert(0, str(_folder))

import harvest_v5  # noqa: E402
import httpcache_v5 as httpcache  # noqa: E402
import io_v5  # noqa: E402
import mentions_v5  # noqa: E402
import outputs_v5  # noqa: E402
import parse_v5 as parse  # noqa: E402
import paths_v5  # noqa: E402
import qbuild_v5 as qbuild  # noqa: E402
import synonyms_v5 as synonyms  # noqa: E402
import terms_v5 as terms  # noqa: E402

EM_DASH = chr(0x2014)
ESEARCH_URL = qbuild.ESEARCH_URL
CT_URL = qbuild.CT_URL
# Treatment compounds that must never be named in a query unless the name is part of the gene's own protein or disease name.
DENY_LIST = ("mannose", "galactose", "uridine", "fucose", "manganese", "empagliflozin", "epalrestat", "acetazolamide", "zinc", "glucose", "riboflavin", "biotin", "vitamin", "citrate")


def fixture_text(name: str) -> str:
    return (FIXTURES / name).read_text(encoding="utf-8")


@pytest.fixture()
def work(tmp_path, monkeypatch):
    monkeypatch.setenv("CDG_V5_WORK", str(tmp_path / "work"))
    return tmp_path / "work"


@pytest.fixture()
def client(tmp_path, monkeypatch):
    old = dict(httpcache._cfg)
    httpcache.configure(cache_dir=tmp_path / "cache", log_path=tmp_path / "log.csv", offline=False)
    monkeypatch.setattr(httpcache.time, "sleep", lambda s: None)
    yield httpcache
    httpcache._cfg.update(old)


@pytest.fixture(scope="module")
def universe() -> pd.DataFrame:
    return terms.load_universe()


@pytest.fixture(scope="module")
def forms() -> pd.DataFrame:
    return terms.load_forms()


def synthetic_row(**kw) -> pd.Series:
    row = {"gene": "ABC1", "gene_name": "dehydrodolichyl diphosphate synthase subunit", "aliases": "FLJ1234|XY|ABCX|abc-1", "previous_symbols": "OLD1",
           "phenotypes": "Congenital disorder of glycosylation, type Ia 212065 | Retinitis pigmentosa 59, OMIM:613861", "nosology_2024": "True", "categories": "", "inheritance": ""}
    row.update(kw)
    return pd.Series(row)


def synthetic_form(form="ABC1-CDG") -> pd.Series:
    return pd.Series({"gene": "ABC1", "form": form, "form_inheritance": ""})


# ---------------------------------------------------------------------------------------------
# the HTTP client
# ---------------------------------------------------------------------------------------------
def test_request_key_is_stable_and_depends_on_the_request():
    a = httpcache.request_key("GET", ESEARCH_URL, {"term": "x", "retmax": 5})
    assert a == httpcache.request_key("GET", ESEARCH_URL, {"retmax": 5, "term": "x"})
    assert a != httpcache.request_key("GET", ESEARCH_URL, {"term": "y", "retmax": 5})
    assert a != httpcache.request_key("GET", CT_URL, {"term": "x", "retmax": 5})
    assert len(a) == 64
    # a pinned value: a change of the key function would make the cache of a finished run useless
    assert a == "2d1f9535a7ebab5f587c31fce7d6e258c64b6b99593232e6536bf8c2a706df0d"


def test_second_call_is_served_from_the_cache(client, monkeypatch):
    calls = []

    def fake(url, params, headers):
        calls.append(headers["User-Agent"])
        return 200, '{"ok": true}', {}, 0.1

    monkeypatch.setattr(client, "_download", fake)
    r1 = client.get(ESEARCH_URL, {"term": "x"})
    r2 = client.get(ESEARCH_URL, {"term": "x"})
    assert calls == ["generic-client"]
    assert (r1.from_cache, r2.from_cache) == (False, True)
    assert r1.json() == r2.json() == {"ok": True}
    assert len(client.log_path().read_text().splitlines()) == 3  # header, one live request, one cache read


def test_two_threads_that_ask_for_the_same_request_make_one_download(client, monkeypatch):
    calls, results = [], []
    release = threading.Event()

    def slow(url, params, headers):
        calls.append(1)
        release.wait(timeout=5)
        return 200, "{}", {}, 0.1

    monkeypatch.setattr(client, "_download", slow)
    threads = [threading.Thread(target=lambda: results.append(client.get(ESEARCH_URL, {"term": "same"}))) for _ in range(2)]
    for thread in threads:
        thread.start()
    while not calls:
        threading.Event().wait(0.005)
    release.set()
    for thread in threads:
        thread.join(timeout=10)
    assert len(calls) == 1 and sorted(r.from_cache for r in results) == [False, True]


def test_failures_are_retried_and_never_cached(client, monkeypatch):
    seen = []

    def timeout(url, params, headers):
        seen.append(1)
        raise requests.Timeout("slow")

    monkeypatch.setattr(client, "_download", timeout)
    with pytest.raises(client.SourceUnavailable) as err:
        client.get(ESEARCH_URL, {"term": "x"})
    assert err.value.attempts == client.ATTEMPTS == len(seen)
    for status in (429, 500, 503):
        seen.clear()
        monkeypatch.setattr(client, "_download", lambda u, p, h, s=status: (seen.append(1), (s, "busy", {"retry-after": "1"}, 0.1))[1])
        with pytest.raises(client.SourceUnavailable):
            client.get(ESEARCH_URL, {"term": f"s{status}"})
        assert len(seen) == client.ATTEMPTS
    seq = iter([(429, "slow down", {"retry-after": "1"}, 0.1), (200, "{}", {}, 0.1)])
    monkeypatch.setattr(client, "_download", lambda u, p, h: next(seq))
    assert client.get(ESEARCH_URL, {"term": "recovers"}).status == 200   # the retry succeeded
    assert len(list(client.cache_dir().glob("*.json"))) == 1             # only that answer is in the cache


def test_an_unusable_200_body_counts_as_a_failed_attempt(client, monkeypatch):
    monkeypatch.setattr(client, "_download", lambda u, p, h: (200, "oops", {}, 0.1))
    with pytest.raises(client.SourceUnavailable):
        client.get(ESEARCH_URL, {"term": "x"}, validate=parse.is_valid_esearch)
    assert list(client.cache_dir().glob("*.json")) == []


def test_an_http_400_of_the_e_utilities_is_a_transient_failure_and_is_not_cached(client, monkeypatch):
    """The E-utilities answer a back-end timeout with HTTP 400; it must be retried and must never poison the cache."""
    seen = []
    monkeypatch.setattr(client, "_download", lambda u, p, h: (seen.append(1), (400, "<ERROR>External viewer error: Timeout</ERROR>", {}, 0.1))[1])
    with pytest.raises(client.SourceUnavailable):
        client.get(qbuild.EFETCH_URL, {"id": "1"})
    assert len(seen) == client.ATTEMPTS and list(client.cache_dir().glob("*.json")) == []


def test_the_too_complicated_answer_of_clinicaltrials_is_cached_only_when_the_caller_asks(client, monkeypatch):
    body = fixture_text("ct_400_too_complicated.txt")
    n = []
    monkeypatch.setattr(client, "_download", lambda u, p, h: (n.append(1), (400, body, {}, 0.1))[1])
    assert client.get(CT_URL, {"query.cond": "x"}).status == 400          # returned, not cached
    assert client.get(CT_URL, {"query.cond": "x"}).status == 400
    assert len(n) == 2 and list(client.cache_dir().glob("*.json")) == []
    n.clear()
    ask = harvest_v5.is_too_complicated
    assert client.get(CT_URL, {"query.cond": "x"}, cache_errors=ask).from_cache is False
    assert client.get(CT_URL, {"query.cond": "x"}, cache_errors=ask).from_cache is True
    assert len(n) == 1 and len(list(client.cache_dir().glob("*.json"))) == 1
    assert ask(400, body) and not ask(400, "bad request") and not ask(500, body)


def test_a_refusal_is_not_retried_not_cached_and_not_worked_around(client, monkeypatch):
    n = []
    monkeypatch.setattr(client, "_download", lambda u, p, h: (n.append(1), (403, "Forbidden", {}, 0.1))[1])
    with pytest.raises(client.AccessRefused):
        client.get(ESEARCH_URL, {"term": "x"})
    assert len(n) == 1
    page = "<!DOCTYPE html><html><title>Just a moment...</title><body>Checking your browser</body></html>"
    monkeypatch.setattr(client, "_download", lambda u, p, h: (200, page, {}, 0.1))
    with pytest.raises(client.AccessRefused):
        client.get(CT_URL, {"query.cond": "x"})
    assert list(client.cache_dir().glob("*.json")) == []
    assert client.looks_like_challenge(page) and not client.looks_like_challenge("{\"studies\": []}")


def test_offline_mode_answers_from_the_cache_only(client, monkeypatch):
    monkeypatch.setattr(client, "_download", lambda u, p, h: (200, "{}", {}, 0.1))
    client.get(ESEARCH_URL, {"term": "cached"})
    client.configure(offline=True)
    assert client.get(ESEARCH_URL, {"term": "cached"}).from_cache
    with pytest.raises(client.NotCached):
        client.get(ESEARCH_URL, {"term": "not cached"})


def test_only_the_two_hosts_of_this_step_can_be_called(client):
    for url in ("https://www.ebi.ac.uk/europepmc/webservices/rest/search", "https://example.org/x", "https://rest.uniprot.org/uniprotkb/search"):
        with pytest.raises(client.HostNotAllowed):
            client.get(url, {"query": "x"})
    assert set(client.ALLOWED_HOSTS) == {"eutils.ncbi.nlm.nih.gov", "clinicaltrials.gov"}


def test_requests_to_one_host_are_spaced_and_the_client_is_generic(client, monkeypatch):
    slept = []
    monkeypatch.setattr(client.time, "sleep", lambda s: slept.append(s))
    client._next_slot.clear()
    for _ in range(4):
        client._throttle("host.example")
    assert len(slept) == 3 and all(0 < s <= client.MIN_INTERVAL_S * 4 for s in slept)
    assert client.MIN_INTERVAL_S >= 0.34          # below 3 requests per second per host, the limit of the E-utilities without a key
    assert client.USER_AGENT == "generic-client"
    assert harvest_v5.MAX_WORKERS == 3


def test_a_live_request_sends_no_credentials_and_follows_no_redirect(monkeypatch):
    seen = {}

    class Fake:
        status_code, headers = 200, {"content-type": "application/json"}

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def iter_content(self, size):
            yield b"{}"

    def fake_get(url, **kw):
        seen.update(kw)
        return Fake()

    monkeypatch.setattr(httpcache.requests, "get", fake_get)
    assert httpcache._download(ESEARCH_URL, {"term": "x"}, {"User-Agent": "generic-client", "Accept": "application/json"})[0] == 200
    assert seen["allow_redirects"] is False and set(seen["headers"]) == {"User-Agent", "Accept"} and "auth" not in seen and "cookies" not in seen


# ---------------------------------------------------------------------------------------------
# the parsers, on synthetic fixtures with the shape of real responses
# ---------------------------------------------------------------------------------------------
def test_parse_esearch():
    es = parse.parse_esearch(fixture_text("esearch_synthetic.json"))
    assert es.count == 1354 and es.ids == ["90000002", "90000001", "90000003"]
    assert es.translation.startswith('("ABC1"[Title/Abstract])')
    assert any(w.startswith("quotedphrasesnotfound") for w in es.warnings) and es.errors == []
    for bad in ("not json", "{}", '{"esearchresult": {"count": "x", "idlist": []}}', '{"esearchresult": {"ERROR": "backend failed", "count": "0", "idlist": []}}', '{"error": "rate limit"}'):
        with pytest.raises(parse.ParseError):
            parse.parse_esearch(bad)
        assert not parse.is_valid_esearch(bad)


def test_parse_pubmed_xml_articles_and_books():
    recs = parse.parse_pubmed_xml(fixture_text("efetch_synthetic.xml"))
    assert [r["id"] for r in recs] == ["90000001", "90000002", "90000003", "90000004"]
    book, article, no_abstract, article_date = recs
    assert book["kind"] == "book" and book["year"] == "1993" and book["journal"] == "Synthetic Reviews®" and book["pub_types"] == ["Review"]
    assert book["abstract"] == "CLINICAL CHARACTERISTICS: Synthetic text of the first section. MANAGEMENT: Treatment of manifestations: synthetic text of the second section."
    assert article["pmcid"] == "PMC9000002" and article["doi"] == "10.0000/synthetic.1" and article["year"] == "2021" and article["journal"] == "Journal of Synthetic Examples"
    assert article["title"] == "A synthetic title about ABC1 with Glc3Man and P < 0.05."       # inline markup removed without a blank, an escaped sign kept
    assert article["abstract"] == "One unlabelled synthetic paragraph with italic words."
    assert article["pub_types"] == ["Journal Article", "Randomized Controlled Trial"]
    assert no_abstract["year"] == "2019" and no_abstract["abstract"] == "" and no_abstract["has_abstract"] is False and no_abstract["doi"] == "10.0000/synthetic.3"
    assert article_date["year"] == "2020" and article_date["journal"] == "Synth Abbr" and article_date["abstract"] == "Text under an unlabelled heading."
    assert all(r["source"] == "pubmed" for r in recs)


def test_the_xml_parser_refuses_entity_declarations_and_wrong_documents():
    bomb = '<?xml version="1.0"?><!DOCTYPE x [<!ENTITY a "aaaa">]><PubmedArticleSet>&a;</PubmedArticleSet>'
    for bad in (bomb, "<html></html>", "not xml", '<eFetchResult><ERROR>Error</ERROR></eFetchResult>'):
        with pytest.raises(parse.ParseError):
            parse.parse_pubmed_xml(bad)
        assert not parse.is_valid_pubmed_xml(bad)
    assert parse.parse_pubmed_xml("<PubmedArticleSet></PubmedArticleSet>") == []


def test_parse_clinicaltrials():
    total, studies = parse.parse_ct_response(fixture_text("ct_synthetic.json"))
    assert total == 7 and [s["id"] for s in studies] == ["NCT00000001", "NCT00000002"]
    full, minimal = studies
    assert full["title"] == "A synthetic study of ABC1" and full["official_title"] == "A Synthetic, Randomized Study"
    assert (full["overall_status"], full["why_stopped"], full["has_results"]) == ("TERMINATED", "Synthetic reason", True)
    assert (full["start_date"], full["completion_date"], full["year"]) == ("2022-11-10", "2025-02-28", "2022")
    assert full["phases"] == ["PHASE2", "PHASE3"] and full["study_type"] == "INTERVENTIONAL" and full["conditions"] == ["Synthetic condition", "ABC1-CDG"]
    assert full["interventions"] == [{"type": "DRUG", "name": "Synthetic compound"}, {"type": "OTHER", "name": "Placebo"}]
    assert full["abstract"] == "A synthetic summary. Second line." and full["reference_pmids"] == ["90000002"]
    assert minimal["year"] == "2019" and minimal["interventions"] == [] and minimal["reference_pmids"] == [] and minimal["has_results"] is False
    for bad in ("not json", "{}", "[]"):
        with pytest.raises(parse.ParseError):
            parse.parse_ct_response(bad)


# ---------------------------------------------------------------------------------------------
# the query builder
# ---------------------------------------------------------------------------------------------
def test_the_pubmed_query_text():
    q = qbuild.pubmed_query(["ABC1", "abc protein"], ["ABC1-CDG", "Retinitis pigmentosa 59"])
    assert q == ('("ABC1"[tiab] OR "abc protein"[tiab] OR "ABC1-CDG"[tiab] OR "Retinitis pigmentosa 59"[tiab]) AND '
                 '(treatment[tiab] OR therapy[tiab] OR therapeutic[tiab] OR supplementation[tiab] OR rescue*[tiab] OR repurpos*[tiab] OR diet*[tiab] OR '
                 '"drug therapy"[sh] OR "diet therapy"[sh])')
    assert qbuild.pubmed_search_params(q) == {"db": "pubmed", "term": q, "retmax": 150, "sort": "relevance", "retmode": "json"}
    assert qbuild.pubmed_fetch_params(["1", "2"]) == {"db": "pubmed", "id": "1,2", "retmode": "xml"}
    assert qbuild.probe_search_params("ABC1") == {"db": "pubmed", "term": '"ABC1"[tiab]', "retmax": 50, "sort": "relevance", "retmode": "json"}
    assert qbuild.count_search_params("CDG-Ia") == {"db": "pubmed", "term": '"CDG-Ia"[tiab]', "retmax": 0, "retmode": "json"}
    with pytest.raises(ValueError):
        qbuild.pubmed_query([], [])


def test_the_clinicaltrials_parameters():
    p = qbuild.ct_params(["ABC1-CDG", "ABC1"])
    assert p["query.cond"] == '"ABC1-CDG" OR "ABC1"'
    assert p["pageSize"] == 50 and p["countTotal"] == "true" and p["format"] == "json"
    assert "ReferencePMID" in p["fields"] and "BriefSummary" in p["fields"] and "query.intr" not in p and "filter.overallStatus" not in p
    assert set(p) == {"query.cond", "pageSize", "countTotal", "format", "fields"}   # all study types: no filter of any kind


def test_quotes_brackets_and_repeats_cannot_break_a_query():
    assert qbuild.clean_phrase('a "b" [c]\\d') == "a b c d"
    assert qbuild.dedupe(["Abc", "abc", " ", 'x"y', "x y"]) == ["Abc", "x y"]
    assert '""' not in qbuild.pubmed_query(['x"y'], ["z"])


def test_the_selection_of_pubmed_records():
    plain, typed = ["Journal Article"], ["Journal Article", "Case Reports"]

    def candidates(n, typed_ranks):
        return [{"id": str(i), "pub_types": typed if i in typed_ranks else plain} for i in range(1, n + 1)]

    kept = qbuild.select_pubmed(candidates(150, {10, 45, 46, 150}))
    assert [r["rank"] for r in kept] == list(range(1, 41)) + [45, 46, 150]
    by = {r["rank"]: r["selected_by"] for r in kept}
    assert by[1] == "top" and by[10] == "top+type" and by[45] == "type" and by[150] == "type"
    assert len(qbuild.select_pubmed(candidates(150, set(range(1, 151))))) == 100            # the cap of 100 in all
    assert [r["rank"] for r in qbuild.select_pubmed(candidates(150, set(range(1, 151))))][-1] == 100
    assert len(qbuild.select_pubmed(candidates(30, set()))) == 30 and qbuild.select_pubmed([]) == []
    for name in ("Clinical Trial", "Randomized Controlled Trial", "Case Reports", "Review"):
        assert name in qbuild.TYPED_PUBLICATION_TYPES


def test_one_builder_for_every_gene_and_form(universe, forms):
    shape = re.compile(r'^\(("[^"]+"\[tiab\])( OR "[^"]+"\[tiab\])*\) AND \(treatment\[tiab\] OR therapy\[tiab\] OR therapeutic\[tiab\] OR supplementation\[tiab\] OR '
                       r'rescue\*\[tiab\] OR repurpos\*\[tiab\] OR diet\*\[tiab\] OR "drug therapy"\[sh\] OR "diet therapy"\[sh\]\)$')
    for unit in terms.build_all_units(universe, forms):
        q = qbuild.build_unit_queries(unit.gene_terms, unit.disease_terms, unit.condition_terms)
        assert shape.match(q["pubmed_query"]), unit.form
        assert set(q["ct_params"]) == {"query.cond", "pageSize", "countTotal", "format", "fields"}
        assert q["pubmed_params"]["retmax"] == 150 and q["pubmed_params"]["sort"] == "relevance"
        assert len(q["pubmed_query"]) < 4000


# ---------------------------------------------------------------------------------------------
# the term tables
# ---------------------------------------------------------------------------------------------
def test_every_gene_in_the_universe_has_a_term_table(universe, forms):
    assert len(universe) == 198 and universe["gene"].is_unique
    assert len(forms) == 209 and forms["form"].is_unique and set(forms["gene"]) == set(universe["gene"])
    units = terms.build_all_units(universe, forms)
    assert [u.form for u in units] == list(forms["form"])
    for unit in units:
        assert unit.gene_terms and unit.condition_terms, unit.form
        assert unit.gene_terms[0] == unit.gene                      # unmeasured: the symbol itself leads
        assert len(unit.gene_terms) <= synonyms.MAX_GENE_TERMS and len(unit.disease_terms) <= synonyms.MAX_DISEASE_TERMS
        assert all(len(t) >= 3 for t in unit.gene_terms + unit.disease_terms)
        assert len({t.lower() for t in unit.gene_terms}) == len(unit.gene_terms)
    for gene in ("DHDDS", "STT3A"):
        assert len(terms.gene_forms(forms, gene)) == 2
    assert set(forms.loc[forms["gene"] == "DHDDS", "form"]) == {"DHDDS-CDG(ar)", "DHDDS-CDG(ad)"}


def test_only_the_allowed_columns_of_the_two_catalog_files_are_read(universe, forms):
    assert list(universe.columns) == list(terms.UNIVERSE_COLUMNS)
    assert list(forms.columns) == ["gene", "form", "form_inheritance"]
    assert set(terms.RESCUE_COLUMNS) == {"gene", "mechanism_label", "inheritance"}


def test_phenotype_names_are_cleaned_and_designations_are_kept_apart():
    raw = ("Congenital disorder of glycosylation, type Ia 212065 | Retinitis pigmentosa 59, OMIM:613861 | ABC1-CDG (Disorders of protein N-glycosylation) | "
           "Mental retardation, X-linked 106, MIM#\t300997 | (Disorders of something) | Muscular dystrophy, limb-girdle, autosomal recessive 21 (MIM# 617232), Dowling-Degos disease 4 (MIM# 615696) | "
           "Congenital disorder of glycosylation, type Iw, AR, OMIM #615596 | Congenital disorder of glycosylation, type Iw, autosomal dominant, MIM# 619714 | "
           "Intellectual developmental disorder with epilepsy, behavioral abnormalities, and coarse facies (IDDEBF), MIM#619031 | Skeletal dysplasia (various) | "
           "Component of COG complex 1 deficiency (Disorders of multiple glycosylation and other glycosylation pathways, conserved oligomeric Golgi (COG) complex deficiency)")
    names = {n.full: n for n in terms.parse_phenotypes(raw)}
    assert "Congenital disorder of glycosylation type Ia" in names and names["Congenital disorder of glycosylation type Ia"].shorthand == "CDG-Ia"
    assert names["Retinitis pigmentosa 59"].coded and names["Retinitis pigmentosa 59"].head == "" and names["ABC1-CDG"].coded is False
    assert names["Mental retardation X-linked 106"].head == "Mental retardation"
    assert "Dowling-Degos disease 4" in names and "Muscular dystrophy limb-girdle autosomal recessive 21" in names     # two diseases in one entry are split
    assert names["Muscular dystrophy limb-girdle autosomal recessive 21"].mode == "ar"
    assert names["Congenital disorder of glycosylation type Iw AR"].mode == "ar" and names["Congenital disorder of glycosylation type Iw autosomal dominant"].mode == "ad"
    assert "Intellectual developmental disorder with epilepsy behavioral abnormalities and coarse facies" in names     # an abbreviation in brackets is not part of the name
    assert "Component of COG complex 1 deficiency" in names and not any("conserved oligomeric" in n for n in names)      # a class note with a bracket inside is removed whole
    assert "Skeletal dysplasia various" in names and not any("Disorders of" in n or "MIM" in n or "OMIM" in n for n in names)     # the words in brackets stay in the phrase
    assert terms.is_generic_name("Congenital disorder of glycosylation") and terms.is_generic_name("Disorder of N-glycosylation") and terms.is_generic_name("CDG")
    assert not terms.is_generic_name("Congenital disorder of deglycosylation") and not terms.is_generic_name("PIGA-CDG")


def test_form_labels():
    assert terms.label_term("PMM2-CDG") == "PMM2-CDG" and terms.label_term("DHDDS-CDG(ar)") == "DHDDS-CDG" and terms.label_term("X-CDG (provisional)") == "X-CDG"
    assert terms.label_term("CHST8 (panel-only phenotype)") == "" and terms.label_term("NGLY1-CDDG") == "NGLY1-CDDG"
    assert terms.form_mode("DHDDS-CDG(ar)") == "ar" and terms.form_mode("DHDDS-CDG(AD)") == "ad" and terms.form_mode("PMM2-CDG") == ""


def test_the_two_forms_of_a_gene_take_the_names_that_match_their_inheritance(universe, forms):
    units = {u.form: u for u in terms.build_all_units(universe, forms)}
    ad, ar = units["STT3A-CDG(ad)"], units["STT3A-CDG(ar)"]
    assert any("autosomal dominant" in t for t in ad.disease_terms) and not any("recessive" in t or t.endswith(" AR") for t in ad.disease_terms)
    assert any("recessive" in t or t.endswith(" AR") for t in ar.disease_terms) and not any("dominant" in t for t in ar.disease_terms)
    assert ad.gene_terms == ar.gene_terms


def test_an_ambiguous_symbol_is_never_searched_bare():
    row, form = synthetic_row(), synthetic_form()
    calls = {"ABC1": synonyms.AmbiguityCall("ABC1", "measured", 50, 3, 900, True)}
    unit = terms.build_unit_terms(row, form, calls)
    assert unit.symbol_ambiguous and "ABC1" not in unit.gene_terms and "ABC1 gene" in unit.gene_terms
    assert "ABC1 deficiency" in unit.disease_terms and "ABC1-CDG" in unit.disease_terms
    assert "ABC1" not in unit.condition_terms and "ABC1 deficiency" in unit.condition_terms          # trial conditions: the deficiency phrase, not the bare symbol
    assert "dehydrodolichyl diphosphate synthase subunit" in unit.gene_terms                           # searched with its protein name
    q = qbuild.pubmed_query(unit.gene_terms, unit.disease_terms)
    assert '"ABC1"' not in q and '"ABC1 gene"[tiab]' in q
    calls = {"ABC1": synonyms.AmbiguityCall("ABC1", "measured", 50, 40, 90, False)}
    unit = terms.build_unit_terms(row, form, calls)
    assert not unit.symbol_ambiguous and unit.gene_terms[0] == "ABC1" and "ABC1" in unit.condition_terms and "ABC1 gene" not in unit.gene_terms
    unit = terms.build_unit_terms(row, form, {})                                                       # nothing measured: never bare
    assert unit.symbol_ambiguous and unit.symbol_status == "not_measured" and "ABC1" not in unit.gene_terms
    unit = terms.build_unit_terms(row, form, None)                                                     # the unmeasured table of the tests
    assert not unit.symbol_ambiguous and unit.gene_terms[0] == "ABC1"


def test_aliases_are_measured_too_and_dropped_when_ambiguous_or_unknown():
    row, form = synthetic_row(), synthetic_form()
    call = synonyms.AmbiguityCall
    calls = {"ABC1": call("ABC1", "measured", 50, 40, 90, False), "FLJ1234": call("FLJ1234", "no_records", 0, 0, 0, False), "ABCX": call("ABCX", "measured", 50, 5, 700, True),
             "abc-1": call("abc-1", "measured", 50, 30, 80, False), "OLD1": call("OLD1", "measured", 20, 20, 20, False)}
    unit = terms.build_unit_terms(row, form, calls)
    by = {t.text: t for t in unit.terms if t.origin in ("alias", "previous_symbol")}
    assert by["abc-1"].used and by["OLD1"].used
    assert not by["FLJ1234"].used and by["FLJ1234"].reason == "no PubMed record"
    assert not by["ABCX"].used and by["ABCX"].reason == "ambiguous token"
    assert not by["XY"].used and "shorter than" in by["XY"].reason
    assert [t for t in unit.gene_terms if t in by] == ["OLD1", "abc-1"]                                  # previous symbols before aliases
    assert [tok for tok, _ in terms.bare_tokens(row)] == ["ABC1", "OLD1", "FLJ1234", "ABCX", "abc-1"]


def test_disease_names_found_in_many_records_are_too_general_to_search_alone():
    row, form = synthetic_row(phenotypes="Retinitis pigmentosa 59, OMIM:613861 | Ehlers-Danlos syndrome, musculocontractural type 1, MIM# 601776"), synthetic_form()
    counts = {"cdg-ia": 3, "retinitis pigmentosa 59": 0, "retinitis pigmentosa": 30000, "ehlers-danlos syndrome musculocontractural type 1": 1, "ehlers-danlos syndrome": 4905}
    unit = terms.build_unit_terms(row, form, None, counts)
    assert "Retinitis pigmentosa 59" in unit.disease_terms and "Ehlers-Danlos syndrome musculocontractural type 1" in unit.disease_terms
    dropped = {t.text: t.reason for t in unit.terms if not t.used}
    assert dropped["Ehlers-Danlos syndrome"].startswith("too general (4905")
    assert synonyms.MAX_DISEASE_TERM_HITS == 2000
    unit = terms.build_unit_terms(row, form, None, {"retinitis pigmentosa 59": 0})
    assert {t.reason for t in unit.terms if t.origin in ("phenotype", "phenotype_head") and not t.used} == {"not measured"}


def test_the_context_lexicon():
    ctx = terms.context_terms(synthetic_row(), ["ABC1-CDG"])
    for expected in ("dehydrodolichyl diphosphate synthase subunit", "dehydrodolichyl diphosphate synthase", "dehydrodolichyl", "diphosphate", "synthase", "ABC1-CDG", "CDG-Ia",
                     "Retinitis pigmentosa 59", "Retinitis pigmentosa", "ABC1-related", "ABC1 deficiency", "congenital disorders of glycosylation", "CDG"):
        assert expected in ctx, expected
    assert "subunit" not in ctx and "ABC1" not in ctx and len(ctx) == len({t.lower() for t in ctx})
    assert terms.name_core("ABC1 phosphatidylinositol glycan anchor biosynthesis class A", "ABC1") == "phosphatidylinositol glycan anchor biosynthesis"
    assert terms.name_core("magnesium transporter 1", "X") == "magnesium transporter" and terms.name_core("ATPase 2", "X") == ""
    assert terms.strip_designation("Multiple congenital anomalies-hypotonia-seizures syndrome 2") == "Multiple congenital anomalies-hypotonia-seizures syndrome"
    assert terms.strip_designation("Congenital disorder of glycosylation type Ia") == "Congenital disorder of glycosylation"
    assert terms.strip_designation("Peters-plus syndrome") == "Peters-plus syndrome"


def records_with_context(n_records: int, n_context: int) -> list[dict]:
    return [{"title": "about the ABC1-related disorder" if i < n_context else "a title of another sense", "abstract": "text"} for i in range(n_records)]


def test_the_ambiguity_rule_is_a_share_of_30_percent_of_the_first_50_records():
    ctx = ["ABC1-related", "congenital disorder of glycosylation"]
    assert synonyms.AMBIGUITY_SHARE_PERCENT == 30 and qbuild.PROBE_RECORDS == 50
    call = synonyms.ambiguity_call("ABC1", records_with_context(50, 14), ctx, 900)
    assert call.ambiguous and call.n_context == 14 and call.n_records == 50 and call.status == "measured" and call.share == 0.28
    call = synonyms.ambiguity_call("ABC1", records_with_context(50, 15), ctx)
    assert not call.ambiguous and call.share == 0.30                       # exactly 30 percent is not "fewer than 30 percent"
    assert synonyms.ambiguity_call("ABC1", records_with_context(10, 2), ctx).ambiguous and not synonyms.ambiguity_call("ABC1", records_with_context(10, 3), ctx).ambiguous
    none = synonyms.ambiguity_call("ABC1", [], ctx, 0)
    assert none.status == "no_records" and not none.ambiguous and none.share is None
    # a context term matches whole words only, in title or abstract, regardless of hyphens and case
    assert synonyms.ambiguity_call("ABC1", [{"title": "t", "abstract": "ABC1 Related disease"}], ctx).n_context == 1
    assert synonyms.ambiguity_call("ABC1", [{"title": "t", "abstract": "ABC1-relatedness"}], ctx).n_context == 0


def test_the_ambiguity_rule_on_a_saved_response():
    records = parse.parse_pubmed_xml(fixture_text("efetch_synthetic.xml"))
    call = synonyms.ambiguity_call("ABC1", records, ["ABC1-related disorder", "Randomized"], 4)
    assert (call.n_records, call.n_context, call.ambiguous) == (4, 1, True)                  # one of four records shows the context: 25 percent
    call = synonyms.ambiguity_call("ABC1", records, ["ABC1-related disorder", "synthetic title about ABC1"], 4)
    assert (call.n_context, call.ambiguous) == (2, False)                                     # two of four: 50 percent


def test_no_list_of_ambiguous_symbols_is_written_into_the_code():
    """The rule is a measurement: no module names a symbol as ambiguous."""
    for path in list(CODE.glob("*.py")) + list(HARVEST.glob("*.py")):
        text = path.read_text(encoding="utf-8")
        assert not re.search(r"AMBIGUOUS_(BARE|SYMBOLS)|KNOWN_AMBIGUOUS", text), path.name


# ---------------------------------------------------------------------------------------------
# blindness: what a query may hold
# ---------------------------------------------------------------------------------------------
def own_strings(row: pd.Series, form: str) -> str:
    return " . ".join([row["gene"], row["gene_name"], row["aliases"], row["previous_symbols"], row["phenotypes"], form])


def test_no_query_names_a_treatment_compound_unless_it_is_part_of_the_genes_own_names(universe, forms):
    assert not [w for w in DENY_LIST if re.search(rf"\b{w}\b", " ".join(qbuild.TREATMENT_WORDS), re.IGNORECASE)]
    by_gene = universe.set_index("gene", drop=False)
    units = terms.build_all_units(universe, forms)
    for unit in units:
        row = by_gene.loc[unit.gene]
        q = qbuild.build_unit_queries(unit.gene_terms, unit.disease_terms, unit.condition_terms)
        own = text_of(own_strings(row, unit.form))
        for text in (q["pubmed_query"], q["ct_params"]["query.cond"]):
            for word in DENY_LIST:
                if re.search(rf"\b{word}\b", text, re.IGNORECASE):
                    assert re.search(rf"\b{word}\b", own, re.IGNORECASE), (unit.form, word)
    # an ambiguous symbol brings no name of its own into the query
    forced = terms.build_all_units(universe, forms, {g: {} for g in universe["gene"]})
    assert all(u.symbol_ambiguous and u.symbol not in u.gene_terms for u in forced)


def text_of(s: str) -> str:
    return " ".join(re.split(r"[^A-Za-z0-9]+", s))


def test_no_query_holds_a_library_name_that_is_not_part_of_the_genes_own_names(universe, forms):
    """The names of the version 4 libraries are matched in the retrieved records and never searched: a library name may be in a query only inside a protein or disease name."""
    index = mentions_v5.NameIndex(mentions_v5.load_library_names())
    assert index.find(" ".join(qbuild.TREATMENT_WORDS) + " gene deficiency CDG related") == {}
    by_gene = universe.set_index("gene", drop=False)
    for unit in terms.build_all_units(universe, forms):
        own = set(index.find(own_strings(by_gene.loc[unit.gene], unit.form)))
        for text in (qbuild.pubmed_query(unit.gene_terms, unit.disease_terms), qbuild.or_join(unit.condition_terms)):
            extra = set(index.find(text)) - own
            assert not extra, (unit.form, extra)


def test_the_queries_of_the_committed_run_follow_the_same_rules(universe, forms):
    path = HARVEST / "queries_v5.csv"
    if not path.exists():
        pytest.skip("the harvest has not been run yet")
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    assert list(frame.columns[:6]) == ["gene", "form", "source", "query", "total_hits", "status"]
    index = mentions_v5.NameIndex(mentions_v5.load_library_names())
    by_gene = universe.set_index("gene", drop=False)
    for row in frame.itertuples():
        own = set(index.find(own_strings(by_gene.loc[row.gene], row.form)))
        assert not set(index.find(row.query)) - own, (row.form, row.source)
        if row.source == "pubmed":
            assert "AND (treatment[tiab] OR therapy[tiab]" in row.query and row.query.startswith("(")
        else:
            assert "[tiab]" not in row.query and "AND" not in row.query


# ---------------------------------------------------------------------------------------------
# the names of drugs and nutrients, matched in the retrieved records
# ---------------------------------------------------------------------------------------------
LIBRARY = [("T:1", "drug", "fexofenadine hydrochloride"), ("T:2", "drug", "cefiderocol sulfate tosylate"), ("T:3", "nutrient", "L-arginine"),
           ("T:4", "nutrient", "iron(2+) sulfate monohydrate"), ("T:5", "drug", "H2O2"), ("T:6", "drug", "NO"), ("T:7", "nutrient", "Pi"),
           ("T:8", "drug", "metformin"), ("T:9", "nutrient", "metformin"), ("T:10", "drug", "rac-ibuprofen")]


def test_library_names_are_matched_as_whole_words_with_and_without_the_salt_form():
    assert mentions_v5.name_variants("fexofenadine hydrochloride") == [("fexofenadine", "hydrochloride"), ("fexofenadine",)]
    assert mentions_v5.name_variants("cefiderocol sulfate tosylate") == [("cefiderocol", "sulfate", "tosylate"), ("cefiderocol",)]
    assert mentions_v5.name_variants("L-arginine") == [("arginine",)] and mentions_v5.name_variants("iron(2+) sulfate monohydrate")[-1] == ("iron",)
    assert mentions_v5.name_variants("NO") == [] and mentions_v5.name_variants("Pi") == [] and mentions_v5.name_variants("H2O") == []
    index = mentions_v5.NameIndex(LIBRARY)
    found = index.find("Fexofenadine and l-arginine were given with iron sulfate; no effect of nitric oxide, metformin. Arginine again. Fexofenadines.")
    assert found == {("fexofenadine",): 1, ("arginine",): 2, ("iron",): 1, ("metformin",): 1}
    assert index.libraries_of(("metformin",)) == "drug+nutrient" and index.ids_of(("metformin",)) == "T:8;T:9" and index.ids_of(("fexofenadine",)) == "T:1"


def test_mentions_of_a_record_say_where_a_name_was_found():
    index = mentions_v5.NameIndex(LIBRARY)
    article = {"source": "pubmed", "id": "1", "title": "Arginine in a trial", "abstract": "Metformin and arginine."}
    rows = {r["matched_form"]: r for r in mentions_v5.mentions_of(index, article)}
    assert rows["arginine"]["n_mentions"] == 2 and rows["arginine"]["in_title"] and rows["metformin"]["in_title"] is False and rows["metformin"]["in_interventions"] is False
    trial = {"source": "clinicaltrials", "id": "NCT1", "title": "A study", "official_title": "", "abstract": "", "interventions": [{"type": "DRUG", "name": "Metformin"}]}
    rows = mentions_v5.mentions_of(index, trial)
    assert [r["matched_form"] for r in rows] == ["metformin"] and rows[0]["in_interventions"] is True and rows[0]["libraries"] == "drug+nutrient"
    assert mentions_v5.mentions_of(index, {"source": "pubmed", "id": "2", "title": "Nothing here", "abstract": ""}) == []


def test_the_libraries_are_read_by_name_only():
    entries = mentions_v5.load_library_names()
    assert {lib for _, lib, _ in entries} == {"drug", "nutrient"} and len(entries) > 5000 and all(tid.startswith("T4:") for tid, _, _ in entries)
    assert paths_v5.LIBRARY_V4.name == "library_v4" and set(mentions_v5.LIBRARY_FILES.values()) == {"L_drug_approved_v4.csv", "L_nutr_clean_v4.csv"}


# ---------------------------------------------------------------------------------------------
# one gene and form, with the network replaced by the fixtures
# ---------------------------------------------------------------------------------------------
class FakeGet:
    """Stands in for httpcache.get: answers by endpoint from the fixtures, counts the calls."""

    def __init__(self, efetch_ids_missing=(), fail_efetch=False, ct_limit=None, esearch=None):
        self.calls = []
        self.missing, self.fail_efetch, self.ct_limit, self.esearch = set(efetch_ids_missing), fail_efetch, ct_limit, esearch

    def __call__(self, url, params=None, **kw):
        self.calls.append((url, dict(params or {})))
        if url == qbuild.ESEARCH_URL:
            return self.answer(200, self.esearch or fixture_text("esearch_synthetic.json"))
        if url == qbuild.EFETCH_URL:
            if self.fail_efetch:
                raise httpcache.SourceUnavailable("down", url=url, key="k", attempts=3)
            return self.answer(200, fixture_text("efetch_synthetic.xml"))
        n_terms = params["query.cond"].count('" OR "') + 1
        if self.ct_limit is not None and n_terms > self.ct_limit:
            return self.answer(400, fixture_text("ct_400_too_complicated.txt"))
        return self.answer(200, fixture_text("ct_synthetic.json"))

    @staticmethod
    def answer(status, body):
        return httpcache.Response({"key": "k", "status": status, "body_text": body, "fetched_at_utc": "2026-11-30T00:00:00Z"}, from_cache=True)


def test_a_pubmed_query_keeps_the_top_records_and_the_typed_ones(monkeypatch):
    fake = FakeGet()
    monkeypatch.setattr(harvest_v5.httpcache, "get", fake)
    info = harvest_v5.run_pubmed("ABC1__ABC1_CDG", '("ABC1"[tiab]) AND (treatment[tiab])')
    assert info["status"] == "ok" and info["total_hits"] == 1354 and info["n_candidates"] == 3 and info["n_missing"] == 0
    assert [r["id"] for r in info["records"]] == ["90000002", "90000001", "90000003"]        # the order of the relevance list, not of the answer
    assert [r["rank"] for r in info["records"]] == [1, 2, 3] and {r["selected_by"] for r in info["records"]} == {"top+type"}   # all three are typed and in the top 40
    assert [c["rank"] for c in info["candidates"]] == [1, 2, 3] and fake.calls[0][1]["retmax"] == 150 and fake.calls[0][1]["sort"] == "relevance"
    assert [c[0] for c in fake.calls] == [qbuild.ESEARCH_URL, qbuild.EFETCH_URL]


def test_a_pubmed_query_records_every_way_a_source_can_fail(monkeypatch):
    monkeypatch.setattr(harvest_v5.httpcache, "get", FakeGet(fail_efetch=True))
    info = harvest_v5.run_pubmed("u", "q")
    assert info["status"] == "partial" and info["n_fetch_failed"] == 3 and info["records"] == [] and "source_unavailable" in info["message"]
    zero = json.dumps({"esearchresult": {"count": "0", "idlist": [], "querytranslation": "x"}})
    monkeypatch.setattr(harvest_v5.httpcache, "get", FakeGet(esearch=zero))
    assert harvest_v5.run_pubmed("u", "q")["status"] == "zero_hits"

    def refuse(url, params=None, **kw):
        raise httpcache.AccessRefused("HTTP 403", url=url, key="k", status=403)

    monkeypatch.setattr(harvest_v5.httpcache, "get", refuse)
    info = harvest_v5.run_pubmed("u", "q")
    assert info["status"] == "refused" and info["records"] == [] and info["total_hits"] is None

    def down(url, params=None, **kw):
        raise httpcache.SourceUnavailable("down", url=url, key="k", attempts=3)

    monkeypatch.setattr(harvest_v5.httpcache, "get", down)
    assert harvest_v5.run_pubmed("u", "q")["status"] == "source_unavailable"
    monkeypatch.setattr(harvest_v5.httpcache, "get", FakeGet(esearch='{"esearchresult": {"count": "1", "idlist": ["90000009", "90000002"]}}'))
    info = harvest_v5.run_pubmed("u", "q")
    assert info["status"] == "partial" and info["n_missing"] == 1 and info["missing_ids"] == ["90000009"] and [r["rank"] for r in info["records"]] == [2]


def test_a_request_that_is_not_in_the_cache_is_a_failure_in_offline_mode(monkeypatch, work):
    def not_cached(url, params=None, **kw):
        raise httpcache.NotCached("offline mode and not in the cache")

    monkeypatch.setattr(harvest_v5.httpcache, "get", not_cached)
    assert harvest_v5.run_pubmed("u", "q")["status"] == "not_cached" and harvest_v5.run_clinicaltrials("u", ["x"])["status"] == "not_cached"
    call, problem = harvest_v5.measure_token("ABC1", "ABC1", ["x"])
    assert call.status == "not_measured" and problem.startswith("not_cached") and harvest_v5.count_term("x")[0] is None
    unit = terms.build_unit_terms(synthetic_row(), synthetic_form(), None)
    result = harvest_v5.run_retrieval([unit], workers=1, retry=False, force=True, limit=0)
    assert [r["failed"] for r in result["failed"]] == ["a request is not in the cache (offline mode)"]


def test_a_query_that_clinicaltrials_finds_too_complicated_is_retried_without_its_longest_term(monkeypatch):
    fake = FakeGet(ct_limit=2)
    monkeypatch.setattr(harvest_v5.httpcache, "get", fake)
    info = harvest_v5.run_clinicaltrials("u", ["ABC1-CDG", "A much longer disease name", "Another long disease name here", "ABC1"])
    assert info["status"] == "ok" and info["total_hits"] == 7 and len(info["records"]) == 2
    assert [d["term"] for d in info["terms_dropped"]] == ["Another long disease name here", "A much longer disease name"]
    assert info["conditions_sent"] == ["ABC1-CDG", "ABC1"] and len(fake.calls) == 3
    assert all(c[1]["pageSize"] == 50 and c[1]["countTotal"] == "true" for c in fake.calls)
    monkeypatch.setattr(harvest_v5.httpcache, "get", FakeGet(ct_limit=0))
    info = harvest_v5.run_clinicaltrials("u", ["only"])
    assert info["status"] == "error" and "400" in info["message"] and info["records"] == []


def test_a_unit_file_is_redone_only_when_the_code_changed_or_a_source_failed(work):
    meta = harvest_v5.builder_meta()
    assert set(meta) == set(harvest_v5.PIPELINE_FILES) | {"schema"}
    path = harvest_v5.units_dir() / "x.json"
    assert harvest_v5.unit_state(path, meta) == "missing"
    good = {"builder": meta, "pubmed": {"status": "ok"}, "clinicaltrials": {"status": "zero_hits"}}
    harvest_v5.write_work_json(path, good)
    assert harvest_v5.unit_state(path, meta) == "complete"
    assert harvest_v5.unit_state(path, {**meta, "schema": 0}) == "stale"
    for status in ("source_unavailable", "partial", "refused", "error", "not_cached"):
        harvest_v5.write_work_json(path, {**good, "pubmed": {"status": status}})
        assert harvest_v5.unit_state(path, meta) == "unavailable"
    path.write_text("{not json", encoding="utf-8")
    assert harvest_v5.unit_state(path, meta) == "stale"


def test_the_work_folder_is_outside_the_repository_and_the_cache_lives_there(work):
    assert paths_v5.work_dir() == work and not paths_v5.in_package(work)
    assert httpcache.cache_dir() == work / "harvest" / "cache" and httpcache.log_path().parent == work / "harvest" / "logs"
    with pytest.raises(PermissionError):
        harvest_v5.write_work_json(V5.parent / "repurposing_v4" / "x.json", {})


# ---------------------------------------------------------------------------------------------
# the committed tables, built from synthetic units
# ---------------------------------------------------------------------------------------------
def synthetic_units() -> list[dict]:
    recs = parse.parse_pubmed_xml(fixture_text("efetch_synthetic.xml"))
    kept = [{**r, "rank": i, "selected_by": "top+type" if i == 1 else "top"} for i, r in enumerate(recs[:3], 1)]
    _, studies = parse.parse_ct_response(fixture_text("ct_synthetic.json"))
    terms_rows = [{"text": "ABC1", "role": "gene", "origin": "symbol", "used": True, "reason": "", "hits": None},
                  {"text": "ABC1-CDG", "role": "disease", "origin": "label", "used": True, "reason": "", "hits": None},
                  {"text": "OLD1", "role": "gene", "origin": "previous_symbol", "used": False, "reason": "ambiguous token", "hits": None}]
    unit = {"unit_id": "ABC1__ABC1_CDG", "gene": "ABC1", "form": "ABC1-CDG", "form_inheritance": "ar", "symbol_ambiguous": False, "symbol_status": "measured", "terms": terms_rows,
            "pubmed": {"query": "Q", "status": "ok", "total_hits": 1354, "n_candidates": 4, "n_missing": 0, "n_fetch_failed": 0, "message": "", "records": kept,
                       "warnings": ['quotedphrasesnotfound: "x"[tiab]', "outputmessages: x"]},
            "clinicaltrials": {"query": '"ABC1-CDG"', "status": "ok", "total_hits": 7, "message": "", "records": studies, "terms_dropped": []}}
    empty = {**unit, "unit_id": "ZZZ__ZZZ_CDG", "gene": "ZZZ", "form": "ZZZ-CDG", "pubmed": {**unit["pubmed"], "status": "zero_hits", "total_hits": 0, "n_candidates": 0, "records": []},
             "clinicaltrials": {**unit["clinicaltrials"], "status": "zero_hits", "total_hits": 0, "records": []}}
    return [unit, empty]


def test_the_tables_hold_identifiers_and_hashes_and_never_an_abstract():
    units = synthetic_units()
    queries = outputs_v5.queries_table(units)
    assert list(queries.columns[:6]) == ["gene", "form", "source", "query", "total_hits", "status"] and len(queries) == 4
    assert set(queries["source"]) == {"pubmed", "clinicaltrials"} and queries.loc[queries["source"] == "pubmed", "note"].iloc[0] == "1 phrases not in PubMed"
    index = outputs_v5.index_table(units)
    assert list(index.columns) == outputs_v5.INDEX_COLUMNS and len(index) == 5 and set(index["gene"]) == {"ABC1"}
    pubmed = index[index["source"] == "pubmed"].set_index("record_id")
    assert pubmed.loc["90000002", "abstract_sha256"] == outputs_v5.sha256_text("One unlabelled synthetic paragraph with italic words.") and len(pubmed.loc["90000002", "abstract_sha256"]) == 64
    assert pubmed.loc["90000003", "abstract_sha256"] == "" and pubmed.loc["90000002", "publication_types"] == "Journal Article|Randomized Controlled Trial"
    trial = index[index["source"] == "clinicaltrials"].set_index("record_id")
    assert trial.loc["NCT00000001", "publication_types"] == "INTERVENTIONAL|PHASE2|PHASE3" and trial.loc["NCT00000001", "journal"] == "ClinicalTrials.gov"
    flat = index.to_csv(index=False)
    assert "One unlabelled synthetic paragraph" not in flat and "A synthetic summary" not in flat      # no abstract text, only its hash


def test_the_summary_counts_by_source_and_status_and_marks_units_without_records():
    units = synthetic_units()
    records = outputs_v5.unique_records(units)
    assert set(records) == {("pubmed", "90000001"), ("pubmed", "90000002"), ("pubmed", "90000003"), ("clinicaltrials", "NCT00000001"), ("clinicaltrials", "NCT00000002")}
    index = mentions_v5.NameIndex([("T:1", "drug", "synthetic compound"), ("T:2", "nutrient", "italic")])
    mentions = outputs_v5.mentions_table(records, index)
    assert set(mentions["matched_form"]) == {"synthetic compound", "italic"} and list(mentions.columns) == outputs_v5.MENTION_COLUMNS
    measured = {"calls": {"ABC1": {"ABC1": synonyms.AmbiguityCall("ABC1", "measured", 50, 20, 99, False)}}, "kinds": {"ABC1": {"ABC1": "symbol"}}, "counts": {}, "problems": []}
    summary = outputs_v5.summary_table(units, mentions, measured).set_index("gene")
    assert list(outputs_v5.summary_table(units, mentions, measured).columns) == outputs_v5.SUMMARY_COLUMNS
    row = summary.loc["ABC1"]
    assert (row["pubmed_kept"], row["pubmed_kept_top"], row["pubmed_with_abstract"], row["clinicaltrials_kept"], row["records_total"]) == (3, 3, 2, 2, 5)
    assert not row["zero_records"]
    assert (row["records_with_drug_name"], row["records_with_nutrient_name"]) == (1, 1) and row["symbol_call"] == "specific"
    zero = summary.loc["ZZZ"]
    assert bool(zero["zero_records"]) and zero["records_total"] == 0 and zero["pubmed_status"] == "zero_hits"
    table = outputs_v5.measurement_table(measured, units).iloc[0]
    assert table["token"] == "ABC1" and table["share"] == "0.40" and table["used_as"] == "bare symbol" and not table["ambiguous"]


def test_the_writers_give_the_same_bytes_and_stay_under_the_size_limit(work, tmp_path):
    index = outputs_v5.index_table(synthetic_units())
    first = io_v5.write_csv(work / "i.csv.gz", index).read_bytes()
    assert first == io_v5.write_csv(work / "i.csv.gz", index).read_bytes()
    assert pd.read_csv(io.BytesIO(first), compression="gzip", dtype=str, keep_default_na=False).shape == index.shape
    big = pd.DataFrame({"title": ["x" * 2000] * 3000})
    with pytest.raises(ValueError):
        io_v5.write_csv(HARVEST / "too_big_for_the_package.csv", big)
    assert not (HARVEST / "too_big_for_the_package.csv").exists()


def test_the_records_file_goes_to_the_work_folder(work):
    path = outputs_v5.write_records_jsonl(outputs_v5.unique_records(synthetic_units()), work / "harvest" / "records_v5.jsonl.gz")
    records = [json.loads(line) for line in gzip.decompress(path.read_bytes()).decode().splitlines()]
    assert len(records) == 5 and not paths_v5.in_package(path)
    assert [(r["source"], r["id"]) for r in records] == sorted((r["source"], r["id"]) for r in records)
    assert any(r["id"] == "90000001" and r["abstract"].startswith("CLINICAL CHARACTERISTICS") for r in records)
    with pytest.raises(PermissionError):
        outputs_v5.write_records_jsonl({}, V5 / ".." / "repurposing_v4" / "records.jsonl.gz")


# ---------------------------------------------------------------------------------------------
# the committed outputs of the run, checked when they exist
# ---------------------------------------------------------------------------------------------
COMMITTED = ("queries_v5.csv", "harvest_index_v5.csv.gz", "harvest_mentions_v5.csv.gz", "harvest_summary_v5.csv", "ambiguous_symbols_v5.csv", "symbol_measurements_v5.csv",
             "term_tables_v5.csv", "HARVEST_NOTES_V5.md")


def committed(name: str) -> Path:
    path = HARVEST / name
    if not path.exists():
        pytest.skip(f"{name} has not been written yet")
    return path


def test_the_committed_tables_agree_with_each_other(forms):
    queries = pd.read_csv(committed("queries_v5.csv"), dtype=str, keep_default_na=False)
    index = pd.read_csv(committed("harvest_index_v5.csv.gz"), dtype=str, keep_default_na=False)
    summary = pd.read_csv(committed("harvest_summary_v5.csv"), dtype=str, keep_default_na=False)
    assert len(queries) == 2 * len(forms) == 418 and len(summary) == len(forms) == 209
    assert set(summary["form"]) == set(forms["form"]) and set(queries["form"]) == set(forms["form"])
    assert set(queries["status"]) <= {"ok", "zero_hits", "partial", "source_unavailable", "refused", "error"}
    for source, column in (("pubmed", "pubmed_kept"), ("clinicaltrials", "clinicaltrials_kept")):
        from_index = index[index["source"] == source].groupby(["gene", "form"]).size()
        from_summary = summary.set_index(["gene", "form"])[column].astype(int)
        for key, n in from_summary.items():
            assert n == from_index.get(key, 0), (key, source)
    assert (summary["records_total"].astype(int) == summary["pubmed_kept"].astype(int) + summary["clinicaltrials_kept"].astype(int)).all()
    assert ((summary["zero_records"] == "True") == (summary["records_total"].astype(int) == 0)).all()
    assert (index["abstract_sha256"].str.len().isin([0, 64])).all() and not any("abstract" == c for c in index.columns)
    assert set(index["query_id"]) <= set(queries["query_id"])
    assert (index[index["source"] == "pubmed"].groupby(["gene", "form"]).size() <= 100).all()
    for name in COMMITTED:
        if (HARVEST / name).exists():
            assert (HARVEST / name).stat().st_size < io_v5.MAX_COMMITTED_BYTES, name


def test_the_ambiguity_tables_agree_with_the_term_tables():
    measured = pd.read_csv(committed("symbol_measurements_v5.csv"), dtype=str, keep_default_na=False)
    ambiguous = pd.read_csv(committed("ambiguous_symbols_v5.csv"), dtype=str, keep_default_na=False)
    term_table = pd.read_csv(committed("term_tables_v5.csv"), dtype=str, keep_default_na=False)
    assert set(ambiguous["gene"] + "|" + ambiguous["token"]) == set(measured.loc[measured["ambiguous"] == "True", "gene"] + "|" + measured.loc[measured["ambiguous"] == "True", "token"])
    symbols = measured[measured["kind"] == "symbol"]
    assert len(symbols) == 198 and symbols["gene"].is_unique
    bare = set(term_table.loc[(term_table["origin"] == "symbol") & (term_table["used"] == "True"), "gene"])
    called = set(symbols.loc[symbols["ambiguous"] == "True", "gene"])
    assert not bare & called                                                       # an ambiguous symbol is never in a query bare
    assert {g for g in called} <= set(term_table.loc[term_table["origin"] == "symbol_phrase", "gene"])
    share = symbols[symbols["status"] == "measured"]
    n, k = share["n_records"].astype(int), share["n_context"].astype(int)
    assert ((k * 100 < 30 * n) == (share["ambiguous"] == "True")).all()               # the call is the rule, row by row


def test_the_notes_follow_the_house_style_and_quote_the_tables():
    text = committed("HARVEST_NOTES_V5.md").read_text(encoding="utf-8")
    assert EM_DASH not in text
    in_code = False
    for line in text.splitlines():
        if line.lstrip().startswith("```"):
            in_code = not in_code
            continue
        if in_code or not line.strip() or line.lstrip().startswith(("|", "#")):
            continue
        body = re.sub(r"^\s*(?:[-*]|\d+\.)\s+", "", line)
        body = re.sub(r"`[^`]*`", "x", body)
        assert not re.search(r"[a-z)%][.!?] [A-Z](?:[a-z]| )", body), f"two sentences on one line: {line[:100]}"
    for needle in ("Amendment 2", "Glucosidase 1 deficiency", "PGM1", "54 genes", "cdg_gene_universe_v2.csv", "non-commercial research use only", "Catalog quirks"):
        assert needle in text, needle


def test_the_notes_quote_the_counts_of_the_tables():
    notes = committed("HARVEST_NOTES_V5.md").read_text(encoding="utf-8")
    queries = pd.read_csv(committed("queries_v5.csv"), dtype=str, keep_default_na=False)
    summary = pd.read_csv(committed("harvest_summary_v5.csv"), dtype=str, keep_default_na=False)
    index = pd.read_csv(committed("harvest_index_v5.csv.gz"), dtype=str, keep_default_na=False)
    measured = pd.read_csv(committed("symbol_measurements_v5.csv"), dtype=str, keep_default_na=False)
    mentions = pd.read_csv(committed("harvest_mentions_v5.csv.gz"), dtype=str, keep_default_na=False)
    symbols = measured[measured["kind"] == "symbol"]
    flagged = symbols[symbols["ambiguous"] == "True"]
    assert f"{len(flagged)} of {len(symbols)} symbols are called ambiguous (" in notes and f"({int((summary['symbol_ambiguous'] == 'True').sum())} of {len(summary)} units" in notes
    zero = summary[summary["zero_records"] == "True"]
    assert f"{len(zero)} of the {len(summary)} units have no record at all" in notes
    assert all(form.upper() in notes.upper() for form in zero["form"])
    pubmed, trials = index[index["source"] == "pubmed"], index[index["source"] == "clinicaltrials"]
    assert (f"The index holds {len(index):,} rows: {len(pubmed):,} PubMed rows ({pubmed['record_id'].nunique():,} distinct PMIDs; {int((pubmed['abstract_sha256'] != '').sum()):,} rows have an abstract) "
            f"and {len(trials):,} trial rows ({trials['record_id'].nunique():,} distinct NCT identifiers") in notes
    for (source, status), n in queries.groupby(["source", "status"]).size().items():
        label = {"pubmed": "PubMed", "clinicaltrials": "ClinicalTrials.gov"}[source]
        assert f"| {label} | {status} | {n} |" in notes, (source, status)
    for row in flagged.itertuples():
        assert f"| {row.gene} | {row.n_context} | {row.n_records} | {row.total_hits} |" in notes, row.gene
    for row in symbols[symbols["ambiguous"] != "True"].itertuples():
        assert f"{row.gene} {row.n_context}/{row.n_records};" in notes, row.gene
    assert f"({len(mentions):,} rows, {mentions.groupby(['source', 'record_id']).ngroups:,} of the" in notes


# ---------------------------------------------------------------------------------------------
# what the code may touch
# ---------------------------------------------------------------------------------------------
FORBIDDEN = ("atlas_v4", "standalone_reports", "cdg198_hits", "hypotheses", "litcheck/key_and_plan", "litcheck_", "validation_package", "truth_set", "cdg_benchmarks",
             "cdg_candidates_ranked", "sealed_C", "SEALED_C", "repurposing_v3/atlas", "ebi.ac.uk", "europepmc", "uniprot.org")


def test_the_code_names_no_forbidden_input_and_no_other_host():
    for path in list(CODE.glob("*.py")) + list(HARVEST.glob("*.py")):
        text = path.read_text(encoding="utf-8")
        for needle in FORBIDDEN:
            assert needle.lower() not in text.lower(), (path.name, needle)
    hosts = set()
    for path in list(CODE.glob("*.py")) + list(HARVEST.glob("*.py")):
        hosts |= set(re.findall(r"https?://([A-Za-z0-9.\-]+)", path.read_text(encoding="utf-8")))
    assert hosts <= {"eutils.ncbi.nlm.nih.gov", "clinicaltrials.gov"}, hosts
    for path in list(CODE.glob("*.py")) + list(HARVEST.glob("*.py")):
        assert path.stem.endswith("_v5"), path.name                                  # older packages put generic names on the import path


def test_the_inputs_of_the_harvest_are_the_two_catalog_files_and_the_two_libraries():
    assert terms.UNIVERSE_CSV.name == "cdg_gene_universe_v2.csv" and terms.RESCUE_MAP_CSV.name == "cdg_gene_rescue_map.csv"
    text = (HARVEST / "terms_v5.py").read_text(encoding="utf-8") + (HARVEST / "mentions_v5.py").read_text(encoding="utf-8")
    assert "usecols" in text and text.count("read_csv(") == 3 and "candidate_names" not in text


def test_the_text_files_of_the_step_follow_the_house_style():
    for path in list(CODE.glob("*.py")) + list(HARVEST.glob("*.py")) + [Path(__file__)] + list(FIXTURES.glob("*")):
        assert EM_DASH not in path.read_text(encoding="utf-8"), path.name
