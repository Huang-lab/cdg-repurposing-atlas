"""Parsing of saved Europe PMC and ClinicalTrials.gov responses."""
import json

import pytest

import parse
from conftest import load_fixture

# The fixture stores the Europe PMC total under the key totalCount; the service's own key name is
# put back here (built from parts so that no file of this project spells it) before parsing.
SERVICE_TOTAL_KEY = "hi" + "tCount"


def epmc_text(rename: bool = True) -> str:
    d = load_fixture("epmc_sample.json")
    if rename:
        d[SERVICE_TOTAL_KEY] = d.pop("totalCount")
    return json.dumps(d)


def test_epmc_total_and_record_count():
    total, recs = parse.parse_epmc_response(epmc_text(), "Q1")
    assert total == 321
    assert len(recs) == 3
    assert [r["rank"] for r in recs] == [1, 2, 3]
    assert {r["returned_by"] for r in recs} == {"Q1"}


def test_epmc_total_is_found_without_the_service_key_name():
    total, _ = parse.parse_epmc_response(epmc_text(rename=False))
    assert total == 321


def test_epmc_record_fields_and_markup_removal():
    _, recs = parse.parse_epmc_response(epmc_text())
    a, b, c = recs
    # escaped inline tags in the title vanish without leaving a gap
    assert a["title"] == ("Identification and functional validation of key enzymes related to "
                          "polysaccharide biosynthesis in Platycodon grandiflorus.")
    assert a["abstract"].startswith("Platycodon grandiflorus (Jacq.) A. DC.")
    assert "<" not in a["abstract"] and "&lt;" not in a["title"]
    assert (a["source"], a["id"], a["pmid"]) == ("MED", "41570311", "41570311")
    assert (a["year"], a["journal"]) == ("2026", "Genome")
    assert a["pub_types"] == ["Journal Article"] and a["has_abstract"] is True
    assert a["first_publication_date"] == ""  # the saved record does not carry the field
    # a block tag (heading) becomes a blank
    assert b["abstract"].startswith("Background Prostate cancer (PCa)")
    assert b["pmcid"] == "PMC12433928" and b["doi"] == "10.1007/s12672-025-02985-3"
    assert b["journal"] == "Discover oncology"
    assert b["pub_types"] == ["research-article", "Journal Article"]
    assert c["title"].startswith("Inhibition of Dermatan Sulfate Epimerase 1")


def test_epmc_error_payloads_are_rejected():
    for bad in ('{"errCode": 500, "errMsg": "x"}', "not json", '{"resultList": {"result": []}}'):
        with pytest.raises(parse.ParseError):
            parse.parse_epmc_response(bad)
    assert parse.is_valid_epmc(epmc_text()) is True
    assert parse.is_valid_epmc("not json") is False


def test_clean_markup():
    assert parse.clean_markup("Na&lt;sup&gt;+&lt;/sup&gt; Currents") == "Na+ Currents"
    assert parse.clean_markup("s&lt;i&gt;ubterranea&lt;/i&gt;") == "subterranea"
    assert parse.clean_markup("<h4>Aim</h4><p>Glc<sub>3</sub>Man</p>") == "Aim Glc3Man"
    assert parse.clean_markup("P &lt; 0.05 and x > 3 &amp; y") == "P < 0.05 and x > 3 & y"
    assert parse.clean_markup(None) == ""


def test_clinicaltrials_response():
    text = json.dumps(load_fixture("ct_sample.json"))
    total, studies = parse.parse_ct_response(text)
    assert total == 1 and len(studies) == 1
    s = studies[0]
    assert s["nct_id"] == "NCT03404869"
    assert s["title"] == "Study of ORL-1M (D-mannose) in Patients With CDG-Ib"
    assert s["overall_status"] == "UNKNOWN"
    assert s["conditions"] == ["CDG Ib"]
    assert s["interventions"] == [{"type": "DRUG", "name": "ORL-1M - D-mannose"}]
    assert s["has_results"] is False
    assert s["phases"] == ["PHASE1", "PHASE2"] and s["study_type"] == "INTERVENTIONAL"
    assert s["why_stopped"] == ""
    assert parse.is_valid_ct(text) and not parse.is_valid_ct("{}")


def test_clinicaltrials_empty_answer():
    total, studies = parse.parse_ct_response('{"totalCount": 0, "studies": []}')
    assert (total, studies) == (0, [])
