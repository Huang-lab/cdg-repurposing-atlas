"""The ranker of version 5: the rule table, the record of a rule, K1 and the popularity tie-break.

Run from the repository root: repurposing_v5/.venv/bin/python -I -m pytest -q repurposing_v5/tests
"""
from __future__ import annotations

import gzip
import math
import sys
from pathlib import Path

import pandas as pd
import pytest

V5 = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(V5 / "benchmark" / "stack_v5"))
sys.path.insert(0, str(V5 / "shared"))
import stack_v5 as S  # noqa: E402


@pytest.fixture(scope="module")
def table() -> S.RuleTable:
    return S.RuleTable()


def tiny_ranker(rows, labels, table) -> S.Ranker:
    """A ranker built from small tables: rows are (gene, parent, rule, score) and labels are (gene, parent, cluster, kind)."""
    ranker = S.Ranker.__new__(S.Ranker)
    ranker.track, ranker.table = "drug", table
    lab = S.TrainingLabels.__new__(S.TrainingLabels)
    lab.cluster_of = {g: c for g, _p, c, _k in labels}
    lab.genes = set(lab.cluster_of)
    lab.kind = {(g, p): k for g, p, _c, k in labels}
    positives: dict[str, set[str]] = {}
    for g, p, c, k in labels:
        if k == "positive":
            positives.setdefault(p, set()).add(c)
    lab.positive_clusters = positives
    ranker.labels = lab
    ranker.pairs = pd.DataFrame(rows, columns=["gene", "parent", "rule", "score"])
    ranker.counts = S.RuleCounts(ranker.pairs, lab)
    ranker._records = {}
    ranker._by_gene = {g: sub for g, sub in ranker.pairs.groupby("gene")}
    ranker.library = S.TrackLibrary.__new__(S.TrackLibrary)
    ranker.library.parent = {}
    ranker.library.forms = {}
    return ranker


def test_the_rule_table_is_well_formed_and_matches_every_layer_of_every_engine(table):
    rules = table.rules
    assert len(table.track_rules("drug")) == 17 and len(table.track_rules("nutrient")) == 36
    assert {r["family"] for r in rules.values()} <= {"supply", "reduce", "direct", "indirect", "negative"}
    assert all((r["family"] == "negative") == (r["sign"] < 0) for r in rules.values()), "the negative family and the negative sign go together"
    assert table.pseudo == 10 and table.min_pairs == 20 and table.min_clusters == 8 and table.order_weight == 1e-4
    for track in ("drug", "nutrient"):
        pairs = S.load_rule_pairs(track, table)       # raises when a layer of an engine matches no rule
        assert set(pairs["rule"]) <= set(rules) and pairs["score"].notna().all()
        if track == "drug":
            assert (pairs["score"] > 0).all(), "an engine rule fires only with a positive score or the strength of a negative one"
        assert {rules[r]["track"] for r in set(pairs["rule"])} == {track}
    for source in ("metabolic_drug_v5", "target_chaperone_v5", "suppressor_drug_v5"):
        with gzip.open(V5 / "methods" / source / "layer_scores_long.csv.gz", "rt") as handle:
            layers = {line.split(",")[2] for line in handle.read().splitlines()[1:]}
        owners = {layer: [r["id"] for r in table.track_rules("drug") if r["source"] == source and layer.startswith(r["match"]["layer_prefix"])] for layer in layers}
        assert all(len(v) == 1 for v in owners.values()), {k: v for k, v in owners.items() if len(v) != 1}


def test_the_record_of_a_rule_shrinks_to_its_family_and_an_untested_rule_takes_the_family_rate(table):
    # 24 pairs of one rule in 8 clusters with 6 hits: tested; a second rule of the same family has 3 pairs only
    rows, labels = [], []
    for i in range(24):
        gene, cluster = f"G{i}", f"C{i % 8}"
        rows.append((gene, f"P{i}", "M3_approved", 1.0))
        labels.append((gene, f"P{i}", cluster, "positive" if i < 6 else "no_benefit"))
    for i in range(3):
        rows.append((f"G{i}", f"Q{i}", "M3_reactome", 1.0))
    ranker = tiny_ranker(rows, labels, table)
    rec = S.records(ranker.counts, table, "drug")
    q = 6 / (24 + 3)                                  # the family rate pools both rules of the family: 6 hits in 27 pairs
    assert rec["M3_approved"]["tested"] and abs(rec["M3_approved"]["p"] - (6 + 10 * q) / (24 + 10)) < 1e-12
    assert not rec["M3_reactome"]["tested"] and abs(rec["M3_reactome"]["p"] - rec["M3_reactome"]["family_rate"]) < 1e-12
    # a rule with no pair and no family evidence has a record of zero, and is never above the bar
    assert rec["M1_humangem"]["p"] == 0.0 and not S.above_the_bar(rec["M1_humangem"])
    assert S.above_the_bar({"tested": True, "p": 0.05}) and not S.above_the_bar({"tested": False, "p": 0.9}) and not S.above_the_bar({"tested": True, "p": 0.0499})


def test_a_training_gene_is_scored_with_its_own_cluster_left_out(table):
    rows, labels = [], []
    for i in range(40):
        gene, cluster = f"G{i}", f"C{i % 10}"
        rows.append((gene, f"P{i}", "M3_approved", 1.0))
        labels.append((gene, f"P{i}", cluster, "positive" if cluster == "C0" else "no_benefit"))
    ranker = tiny_ranker(rows, labels, table)
    with_all = S.records(ranker.counts, table, "drug")["M3_approved"]
    own_cluster = ranker.records_for("G0")["M3_approved"]            # G0 is in C0, the only cluster with hits
    other_cluster = ranker.records_for("G1")["M3_approved"]
    assert with_all["h"] == 4 and own_cluster["h"] == 0 and own_cluster["n"] == 36 and other_cluster["h"] == 4 and other_cluster["n"] == 36
    assert own_cluster["p"] < with_all["p"] < other_cluster["p"] + 1e-12 or own_cluster["p"] < other_cluster["p"]
    assert ranker.records_for("UNSEEN")["M3_approved"]["n"] == 40, "a gene outside the training labels is scored with every cluster"


def training_block(rule: str, pairs: int, hits: int, clusters: int, prefix: str) -> tuple[list, list]:
    """Rows and labels of `pairs` pairs of a rule on training genes in `clusters` clusters, `hits` of them true treatments."""
    rows, labels = [], []
    for i in range(pairs):
        gene, parent, cluster = f"{prefix}G{i}", f"{prefix}P{i}", f"{prefix}C{i % clusters}"
        rows.append((gene, parent, rule, 1.0))
        labels.append((gene, parent, cluster, "positive" if i < hits else "no_benefit"))
    return rows, labels


def test_k1_takes_the_best_record_orders_inside_a_rule_and_puts_negative_items_below_unlisted(table):
    rows_a, labels_a = training_block("T1a", 40, 20, 10, "a")           # a strong, tested rule: record about 0.5
    rows_b, labels_b = training_block("M3_approved", 40, 4, 10, "b")    # a weaker, tested rule of another family: record about 0.1
    gene_rows = [("G", "A", "T1a", 4.0), ("G", "B", "T1a", 3.0), ("G", "C", "T1a", 2.0), ("G", "D", "T1a", 1.0),
                 ("G", "B", "M3_approved", 9.0), ("G", "E", "M3_approved", 2.0),
                 ("G", "D", "M3_contra", 2.5), ("H", "A", "T1a", 1.0)]
    ranker = tiny_ranker(rows_a + rows_b + gene_rows, labels_a + labels_b, table)
    rec = ranker.records_for("G")
    scores = ranker.rank_gene("G")
    w = table.order_weight
    pa, pb = rec["T1a"]["p"], rec["M3_approved"]["p"]
    assert pa > 0.4 > 0.05 > pb > 0 or pb > 0.05, (pa, pb)
    assert abs(scores["A"] - (pa + w * 1.0)) < 1e-12, "the strongest of a rule gets the full order term"
    assert abs(scores["C"] - (pa + w * (1 / 3))) < 1e-12 and abs(scores["B"] - (pa + w * (2 / 3))) < 1e-12, "the order falls evenly to zero for the weakest"
    assert scores["B"] > scores["C"], "B is best by the rule with the stronger record, not by its stronger engine score in the other rule"
    assert abs(scores["E"] - (pb + w * 0.0)) < 1e-12, "the weaker of the two parents of the second rule gets no order term"
    assert scores["D"] == -(1.0 + 2.5) and scores["D"] < 0, "a negative rule puts the item below every unlisted item, whatever else fires"
    assert abs(ranker.rank_gene("H")["A"] - (pa + w)) < 1e-12 and ranker.rank_gene("NOGENE") == {}
    assert scores["A"] > scores["E"], "a better record beats a better order inside a weaker rule"


def test_the_popularity_tie_break_is_tiny_leaves_out_the_own_cluster_and_never_lifts_a_listed_item(table):
    labels = [("L1", "X", "C1", "positive"), ("L2", "X", "C2", "positive"), ("L3", "Y", "C3", "positive"), ("L4", "Z", "C1", "no_benefit")]
    ranker = tiny_ranker([("G", "A", "T1a", 1.0)], labels, table)
    pop = ranker.popularity("G")
    assert set(pop) == {"X", "Y"} and abs(pop["X"] - 1e-9 * math.log1p(2)) < 1e-18 and abs(pop["Y"] - 1e-9 * math.log1p(1)) < 1e-18
    assert max(pop.values()) < table.order_weight, "popularity never reaches the size of the order term"
    own = ranker.popularity("L1")                     # L1 sits in C1, so its own cluster is left out of the count for X
    assert abs(own["X"] - 1e-9 * math.log1p(1)) < 1e-18


def test_the_real_ranker_runs_on_both_tracks_and_the_bar_keeps_what_the_plan_expected():
    for track, expected_above, expected_below in (
        ("drug", {"T1a", "M3_approved", "M3_reactome", "T1c"}, {"M1_humangem", "M1_reactome", "M2_humangem", "S0", "S1", "T2", "T3"}),
        ("nutrient", {"CFC_pathway_product_organic", "CFC_pathway_organic", "FB_full", "CFK_cofactor_comment_organic"}, {"FB_partial", "CFC_km_metal", "CFK_cofactor_comment_metal", "CFC_keyword_metal"}),
    ):
        ranker = S.Ranker(track)
        rec = S.records(ranker.counts, ranker.table, track)
        above = {r for r, v in rec.items() if S.above_the_bar(v)}
        assert expected_above <= above, expected_above - above
        assert not (expected_below & above), expected_below & above
        genes = sorted(ranker.labels.genes)[:30]
        scores = ranker.scores_for(genes, popularity=False)
        assert scores["score"].notna().all() and (scores["score"] != 0).all()
        assert scores.duplicated(["gene", "intervention_id"]).sum() == 0
        with_pop = ranker.scores_for(genes, popularity=True)
        listed = scores.set_index(["gene", "intervention_id"])["score"]
        joined = with_pop.set_index(["gene", "intervention_id"])["score"]
        assert (joined.loc[listed.index] == listed).all(), "popularity changes no listed item"
        assert (joined.drop(listed.index) < ranker.table.order_weight).all() and (joined.drop(listed.index) > 0).all()
    record = S.Ranker("drug").track_record()
    assert list(record.columns) == ["rule", "family", "pairs", "true_treatments", "clusters", "hit_rate", "interval_low", "interval_high", "tested", "record"]


def test_the_training_labels_never_name_a_sealed_block():
    for path in S.TRAINING_TRUTH:
        assert "sealed" not in str(path).lower() and path.exists()
    with pytest.raises(AssertionError):
        S.TrainingLabels("drug", paths=(V5.parent / "repurposing_v4" / "benchmark" / "truth_v4" / "sealed_C" / "truth_v4_sealed_C.csv",))
    assert S.wilson(0, 0) == (0.0, 1.0) and S.wilson(5, 10)[0] < 0.5 < S.wilson(5, 10)[1]


def test_by_products_and_the_supply_leads_of_degradative_genes_are_excluded_in_both_tracks(table):
    sys.path.insert(0, str(V5 / "methods" / "curation_v5"))
    import rules_v5
    for track in ("drug", "nutrient"):
        pairs = S.load_rule_pairs(track, table)
        library = pd.read_csv(S.LIBRARY[track], dtype=str).fillna("")
        by_product = {t for t, c in zip(library["therapeutic_id"], library["chebi_id"]) if rules_v5.is_by_product(c)}
        supply = pairs["rule"].map(lambda r: table.family(r) == "supply")
        assert not (supply & pairs["item"].isin(by_product)).any(), f"{track}: a by-product is a supply lead"
        assert not (supply & pairs["gene"].isin(rules_v5.DEGRADATIVE_GENES)).any(), f"{track}: a degradative gene has a supply lead"
    nutrient = S.load_rule_pairs("nutrient", table)
    nutrients = pd.read_csv(S.LIBRARY["nutrient"], dtype=str)
    acetate = set(nutrients.loc[nutrients["name"] == "acetate", "therapeutic_id"])
    assert acetate, "the library holds acetate"
    assert not (nutrient["item"].isin(acetate) & nutrient["rule"].map(lambda r: table.family(r) == "supply")).any(), "acetate is no supply lead"
    # the engines carry the same fix, so the exclusion removes nothing from the drug track
    frame = S._engine_rows(table, "drug")
    assert len(S.apply_exclusions(frame, "drug", table)) == len(frame)


def test_a_source_can_be_left_out_for_the_registered_leave_one_engine_out_models():
    full = S.Ranker("drug")
    sources = S.sources_of(full.table, "drug")
    assert sources == ["flux_v5/flux_accumulation", "metabolic_drug_v5", "suppressor_drug_v5", "target_chaperone_v5"]
    assert S.sources_of(full.table, "nutrient") == ["cofactors_v5", "flux_v5/flux_bypass"]
    without = S.Ranker("drug", exclude_sources=("suppressor_drug_v5",))
    assert not any(full.table.rules[r]["source"] == "suppressor_drug_v5" for r in set(without.pairs["rule"]))
    assert len(without.pairs) < len(full.pairs) and set(full.pairs["rule"]) - set(without.pairs["rule"]) == {"S0", "S1", "S3"}
    with pytest.raises(AssertionError):
        S.Ranker("drug", exclude_sources=("cofactors_v5",))


@pytest.mark.parametrize("track", ["drug", "nutrient"])
def test_the_records_of_a_training_gene_equal_an_independent_recount_without_its_cluster(track):
    """Brute force: recount every rule from the pairs and the labels with plain pandas, leaving out the cluster of a gene, and compare with `records_for`."""
    ranker = S.Ranker(track)
    table = ranker.table
    labels = ranker.labels
    pairs = ranker.pairs[ranker.pairs["gene"].isin(labels.genes)].copy()
    pairs["cluster"] = pairs["gene"].map(labels.cluster_of)
    pairs["hit"] = [labels.kind.get((g, p)) == "positive" for g, p in zip(pairs["gene"], pairs["parent"])]
    positive = set(table.positive_rules(track))
    genes = sorted(labels.genes)
    for gene in genes[:: max(1, len(genes) // 6)][:6]:
        own = labels.cluster_of[gene]
        kept = pairs[(pairs["cluster"] != own) & pairs["rule"].isin(positive)]
        rec = ranker.records_for(gene)
        by_family: dict[str, tuple[int, int]] = {}
        stats = {}
        for rule in positive:
            sub = kept[kept["rule"] == rule]
            n, h, k = len(sub), int(sub["hit"].sum()), sub["cluster"].nunique()
            stats[rule] = (n, h, k)
            fn, fh = by_family.get(table.family(rule), (0, 0))
            by_family[table.family(rule)] = (fn + n, fh + h)
        for rule in positive:
            n, h, k = stats[rule]
            fn, fh = by_family[table.family(rule)]
            q = fh / fn if fn else 0.0
            tested = n >= 20 and k >= 8
            expected = (h + 10 * q) / (n + 10) if tested else q
            assert abs(rec[rule]["p"] - expected) < 1e-12 and rec[rule]["tested"] == tested and rec[rule]["n"] == n and rec[rule]["h"] == h, (gene, rule)
        # and the score of an item of this gene is built only from these records
        scores = ranker.rank_gene(gene)
        for parent, value in list(scores.items())[:10]:
            if value > 0:
                fired = ranker._by_gene[gene]
                fired = fired[(fired["parent"] == parent) & fired["rule"].isin(positive)]
                assert value <= max(rec[r]["p"] for r in fired["rule"]) + table.order_weight + 1e-12
