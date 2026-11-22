"""Query strings: the exact text of Q1, Q2 and T1, and one builder for every pair."""
import re

import qbuild
from common import load_pairs
from synonyms import load_gene_synonyms, load_intervention_synonyms

GENE_TERMS = ["G6PC3", "Glucose-6-phosphatase 3"]
IV_TERMS = ["glutamate", "glutamic acid"]


def test_q1_text():
    assert qbuild.epmc_q1(GENE_TERMS, IV_TERMS) == ('TITLE_ABS:("G6PC3" OR "Glucose-6-phosphatase 3") AND '
                                    'TITLE_ABS:("glutamate" OR "glutamic acid")')


def test_q2_text_is_the_same_terms_unfielded():
    assert qbuild.epmc_q2(GENE_TERMS, IV_TERMS) == (
        '("G6PC3" OR "Glucose-6-phosphatase 3") AND ("glutamate" OR "glutamic acid")')


def test_epmc_request_parameters():
    p = qbuild.epmc_params("x")
    assert p == {"query": "x", "format": "json", "pageSize": 15, "resultType": "core"}


def test_t1_parameters():
    p = qbuild.ct_t1_params(["G6PC3", "Dursun syndrome"], IV_TERMS)
    assert p["query.cond"] == '"G6PC3" OR "Dursun syndrome"'
    assert p["query.intr"] == '"glutamate" OR "glutamic acid"'
    assert p["pageSize"] == 20 and p["countTotal"] == "true" and p["format"] == "json"


def test_quotes_and_backslashes_cannot_break_a_phrase():
    assert qbuild.q('a "b" c\\d') == '"a b cd"'
    assert qbuild.or_join(['x"y', "z"]) == '"xy" OR "z"'


def test_one_builder_for_all_pairs():
    genes, ivs = load_gene_synonyms(), load_intervention_synonyms()
    q1_shape = re.compile(r'^TITLE_ABS:\(("[^"]+")( OR "[^"]+")*\) AND TITLE_ABS:\(("[^"]+")( OR "[^"]+")*\)$')
    q2_shape = re.compile(r'^\(("[^"]+")( OR "[^"]+")*\) AND \(("[^"]+")( OR "[^"]+")*\)$')
    seen = set()
    for p in load_pairs():
        qs = qbuild.build_pair_queries(p["gene"], p["intervention_id"], genes, ivs)
        assert q1_shape.match(qs["epmc_q1"]), p["pair_id"]
        assert q2_shape.match(qs["epmc_q2"]), p["pair_id"]
        assert qs["epmc_q1"] != qs["epmc_q2"]
        assert set(qs["ct_t1"]) == {"query.cond", "query.intr", "pageSize", "countTotal", "format", "fields"}
        seen.add(qs["epmc_q1"])
        # an ambiguous bare symbol never appears alone in a query
        for amb in ("MPI", "GALT", "DSE", "OGT"):
            assert f'"{amb}"' not in qs["epmc_q1"], (p["pair_id"], amb)
            assert f'"{amb}"' not in qs["ct_t1"]["query.cond"], (p["pair_id"], amb)
    assert len(seen) == len(load_pairs())  # no two pairs share a query


def test_pair_queries_use_the_gene_and_intervention_tables():
    genes, ivs = load_gene_synonyms(), load_intervention_synonyms()
    qs = qbuild.build_pair_queries("MPI", "N:1227", genes, ivs)
    assert qs["epmc_q1"].startswith('TITLE_ABS:("MPI gene" OR "MPI deficiency" OR "Mannose-6-phosphate isomerase"')
    assert '"mannose"' in qs["epmc_q1"]
    assert qs["condition_terms"][:2] == ["MPI gene", "MPI deficiency"]
