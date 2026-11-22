"""Known-answer tests for the benchmark v2 scorer."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import score as S  # noqa: E402

L = 200
LIB = [f"N:{i}" for i in range(1, L + 1)]
LIB_IDS = set(LIB)
N_GENES = 60
GENES = [f"G{i:03d}" for i in range(N_GENES)]


def make_truth(n_pos_per_gene=1, with_contra=0, seed=1):
    rng = np.random.default_rng(seed)
    rows = []
    t = 0
    for g in GENES:
        picks = rng.choice(L, size=n_pos_per_gene, replace=False)
        for p in picks:
            t += 1
            rows.append(dict(truth_id=f"T{t}", gene=g, intervention_id=LIB[p], label="positive_strict",
                             mechanism_class="product_replacement_or_bypass"))
    for k in range(with_contra):
        t += 1
        g = GENES[k]
        rows.append(dict(truth_id=f"T{t}", gene=g, intervention_id=LIB[(k * 7 + 3) % L], label="contraindicated",
                         mechanism_class="other"))
    df = pd.DataFrame(rows)
    df["source_file"] = "synthetic.csv"
    df["cluster_id"] = df["gene"]
    return df


def run(scores, truth, universe=None, pop_truth=None, adjacency=None, nboot=500, nperm=2000):
    universe = universe if universe is not None else set(GENES)
    pop_truth = pop_truth if pop_truth is not None else truth.iloc[0:0]
    return S.score(scores, {"libraries": ["L_nutr"]}, truth, LIB_IDS, universe, pop_truth, adjacency, nboot, nperm,
                   seed=7)


def scores_perfect(truth, noise_seed=3):
    rng = np.random.default_rng(noise_seed)
    rows = []
    pos = {(r.gene, r.intervention_id) for r in truth.itertuples() if r.label == "positive_strict"}
    for g in GENES:
        for i in LIB:
            s = 10.0 if (g, i) in pos else float(rng.uniform(0, 1))
            rows.append((g, i, s))
    return pd.DataFrame(rows, columns=["gene", "intervention_id", "score"])


def test_perfect_method_ranks_first():
    truth = make_truth(1)
    pairs, summ = run(scores_perfect(truth), truth)
    assert summ["coverage"]["fraction"] == 1.0
    assert summ["skill"]["mpr"] == pytest.approx(0.5 / L)
    assert summ["skill"]["topk"]["1"]["recall"] == 1.0
    assert summ["skill"]["gene_shuffle"]["p"] < 0.01
    assert summ["gate"]["G2_skill"] is True


def test_constant_scores_give_chance_and_no_topk_credit():
    truth = make_truth(1)
    rows = [(g, i, 1.0) for g in GENES for i in LIB]
    pairs, summ = run(pd.DataFrame(rows, columns=["gene", "intervention_id", "score"]), truth)
    assert summ["skill"]["mpr"] == pytest.approx(0.5)
    for k in S.TOPK:
        assert summ["skill"]["topk"][str(k)]["recall"] == 0.0  # pessimistic tie rule, k < L
    assert summ["gate"]["verdict"] == "not validated"


def test_unlisted_gene_counts_as_chance():
    truth = make_truth(1)
    scores = pd.DataFrame([("G000", LIB[0], 1.0)], columns=["gene", "intervention_id", "score"])
    pairs, summ = run(scores, truth)
    other = pairs[pairs["gene"] != "G000"]
    assert (other["pct"] == 0.5).all()


def test_gene_outside_universe_and_unknown_intervention_are_uncovered():
    truth = make_truth(1)
    truth.loc[0, "intervention_id"] = ""  # not in library
    pairs, summ = run(scores_perfect(truth), truth, universe=set(GENES[5:]))
    reasons = pairs.loc[~pairs["covered"], "reason_uncovered"].value_counts().to_dict()
    assert reasons.get("intervention_not_in_library") == 1
    assert reasons.get("gene_outside_method_universe") == 4  # genes 1..4 (gene 0 already uncovered by library)
    assert summ["coverage"]["positives_covered"] == N_GENES - 5


def test_popularity_driven_method_has_no_gene_specific_signal():
    truth = make_truth(1, seed=11)
    # a method that always proposes the same ranking for every gene, equal to dev popularity of 50 dev genes
    pop = {}
    rng = np.random.default_rng(5)
    glob = {i: float(rng.uniform()) for i in LIB}
    rows = [(g, i, glob[i]) for g in GENES for i in LIB]
    pairs, summ = run(pd.DataFrame(rows, columns=["gene", "intervention_id", "score"]), truth)
    assert summ["skill"]["gene_shuffle"]["p"] > 0.05
    assert summ["gate"]["verdict"] in ("not validated", "inconclusive (power)")


def test_random_scores_are_not_validated():
    truth = make_truth(1, seed=21)
    rng = np.random.default_rng(9)
    rows = [(g, i, float(rng.uniform())) for g in GENES for i in LIB]
    pairs, summ = run(pd.DataFrame(rows, columns=["gene", "intervention_id", "score"]), truth)
    assert 0.35 < summ["skill"]["mpr"] < 0.65
    assert summ["gate"]["verdict"] == "not validated"


def test_contraindicated_ranked_first_fails_safety_gate():
    truth = make_truth(1, with_contra=12, seed=2)
    sc = scores_perfect(truth)
    contra = truth[truth["label"] == "contraindicated"]
    for r in contra.itertuples():
        sc.loc[(sc["gene"] == r.gene) & (sc["intervention_id"] == r.intervention_id), "score"] = 20.0
    pairs, summ = run(sc, truth)
    assert summ["contraindicated"]["assessable"] is True
    assert summ["gate"]["G5_safety"] is False
    assert summ["gate"]["verdict"] != "validated"


def test_validated_when_perfect_and_baselines_beaten():
    truth = make_truth(1, seed=4)
    dev_truth = make_truth(1, seed=99).assign(gene=lambda d: "D" + d["gene"])
    adjacency = pd.DataFrame([(g, LIB[0], 1) for g in GENES], columns=["gene", "intervention_id", "score"])
    pairs, summ = run(scores_perfect(truth), truth, pop_truth=dev_truth, adjacency=adjacency)
    assert summ["gate"]["G1_power"] and summ["gate"]["G2_skill"] and summ["gate"]["G4_enrichment"]
    assert summ["gate"]["G3_beats_baselines"] is True
    assert summ["gate"]["verdict"] == "validated"


def test_power_gate():
    truth = make_truth(1, seed=8).iloc[:10]
    pairs, summ = run(scores_perfect(truth), truth)
    assert summ["gate"]["verdict"] == "inconclusive (power)"


def test_popularity_baseline_uses_leave_one_gene_out():
    # dev truth where one intervention is positive for exactly two genes; evaluating one of them must not count itself
    truth = pd.DataFrame([
        dict(truth_id="T1", gene="G000", intervention_id="N:1", label="positive_strict", mechanism_class="x", cluster_id="G000", source_file="a"),
        dict(truth_id="T2", gene="G001", intervention_id="N:1", label="positive_strict", mechanism_class="x", cluster_id="G001", source_file="a"),
    ])
    pop = S.PopTable(truth, S.Canon(LIB_IDS))
    # with G000 left out, N:1 has popularity 1 (G001) and everything else 0, so N:1 is unique at the top
    assert pop.stats("G000", "N:1") == (0, 1)
    # for an unrelated gene N:1 has popularity 2 and is still unique at the top
    assert pop.stats("G999", "N:1") == (0, 1)
    # an intervention nobody treats ties with the other zero-popularity items
    n_gt, n_eq = pop.stats("G999", "N:2")
    assert n_gt == 1 and n_eq == L - 1


# The one-gene toy case has no valid gain, so the scorer's mean over an empty set is NaN here; the real runs have gains.
@pytest.mark.filterwarnings("ignore:Mean of empty slice:RuntimeWarning")
def test_equivalence_groups_count_once_and_share_the_best_score():
    # N:1 and N:2 are two forms of one compound; the method scores only N:1, the truth points at N:2
    eq = pd.DataFrame({"intervention_id": ["N:1", "N:2"], "group_id": ["EQ:x", "EQ:x"]})
    scores = pd.DataFrame([("G000", "N:1", 5.0), ("G000", "N:7", 1.0)], columns=["gene", "intervention_id", "score"])
    canon = S.Canon(LIB_IDS, eq)
    assert len(canon.ids) == L - 1
    rt = S.RankTable(scores, LIB_IDS, canon)
    # the group counts once: it is alone at the top, and the library has L - 1 items
    assert rt.stats("G000", "N:2") == (0, 1)
    assert rt.pct("G000", "N:2") == pytest.approx(0.5 / (L - 1))
    # without the table, N:2 is unlisted and sits below every listed item
    rt0 = S.RankTable(scores, LIB_IDS)
    assert rt0.stats("G000", "N:2")[0] == 2
    # top-1 is a hit for the group member even though the group has two members
    truth = pd.DataFrame([dict(truth_id="T1", gene="G000", intervention_id="N:2", label="positive_strict",
                               mechanism_class="x", cluster_id="G000", source_file="a")])
    pairs, _ = S.score(scores, {"libraries": ["L_nutr"]}, truth, LIB_IDS, {"G000"}, truth.iloc[0:0], None, 50, 50, 1,
                       equivalence=eq)
    assert bool(pairs.loc[0, "top1"]) is True


def test_unlisted_score_lets_negative_evidence_rank_below_no_evidence():
    scores = pd.DataFrame([("G000", "N:1", 3.0), ("G000", "N:2", -2.0)], columns=["gene", "intervention_id", "score"])
    default = S.RankTable(scores, LIB_IDS)
    assert default.stats("G000", "N:2") == (1, 1)             # listed, so above every unlisted item
    assert default.stats("G000", "N:9") == (2, L - 2)         # unlisted, below both listed items
    neg = S.RankTable(scores, LIB_IDS, unlisted=0.0)
    assert neg.stats("G000", "N:1") == (0, 1)
    assert neg.stats("G000", "N:9") == (1, L - 2)             # only N:1 is above the unlisted level
    assert neg.stats("G000", "N:2") == (1 + (L - 2), 1)       # N:2 is below N:1 and below every unlisted item


def test_cli_roundtrip(tmp_path):
    truth = make_truth(1, seed=12)
    libdir = tmp_path / "lib"
    libdir.mkdir()
    pd.DataFrame({"intervention_id": LIB}).to_csv(libdir / "L_nutr.csv", index=False)
    pd.DataFrame({"hgnc_symbol": GENES}).to_csv(libdir / "gene_universe.csv", index=False)
    truth.drop(columns=["source_file"]).to_csv(tmp_path / "truth.csv", index=False)
    scores = scores_perfect(truth)
    scores.to_csv(tmp_path / "scores.csv.gz", index=False)
    (tmp_path / "genes.txt").write_text("\n".join(GENES), encoding="utf-8")
    (tmp_path / "scope.json").write_text(json.dumps({"libraries": ["L_nutr"], "genes_file": "genes.txt"}), encoding="utf-8")
    S.main(["--scores", str(tmp_path / "scores.csv.gz"), "--scope", str(tmp_path / "scope.json"), "--truth",
            str(tmp_path / "truth.csv"), "--library-dir", str(libdir), "--out", str(tmp_path / "out"), "--nboot", "300",
            "--nperm", "500"])
    summ = json.loads((tmp_path / "out_summary.json").read_text(encoding="utf-8"))
    assert summ["gate"]["G2_skill"] is True
    assert (tmp_path / "out_pairs.csv").exists() and (tmp_path / "out_summary.md").exists()


def test_clusters_share_a_bootstrap_unit_and_are_left_out_of_popularity():
    # five genes of one disorder share the same treatment; popularity must not count them as five independent supports
    dev = pd.DataFrame([dict(truth_id=f"D{i}", gene=f"X{i}", intervention_id="N:5", label="positive_strict",
                             mechanism_class="x", cluster_id="CL1", source_file="d") for i in range(5)] +
                       [dict(truth_id="D9", gene="Y0", intervention_id="N:6", label="positive_strict",
                             mechanism_class="x", cluster_id="CL2", source_file="d")])
    pop = S.PopTable(dev, S.Canon(LIB_IDS))
    assert pop.base[pop.pos["N:5"]] == 1 and pop.base[pop.pos["N:6"]] == 1       # one cluster each, not five genes
    # evaluating a gene of CL1 leaves the whole cluster out: N:5 drops to zero and ties with the unsupported items
    n_gt, n_eq = pop.stats("X0", "N:5")
    assert n_gt == 1 and n_eq == L - 1   # only N:6 (one cluster) is more popular
    # cluster-balanced MPR is reported and the bootstrap unit is the cluster
    truth = pd.concat([dev[dev["truth_id"] != "D9"], make_truth(1, seed=3).assign(source_file="s")], ignore_index=True)
    sc = pd.DataFrame([(g, i, 1.0 if (g == r.gene and i == r.intervention_id) else 0.0)
                       for r in truth.itertuples() for g, i in [(r.gene, r.intervention_id)]], columns=["gene", "intervention_id", "score"])
    _, summ = S.score(sc, {"libraries": ["L_nutr"]}, truth, LIB_IDS, set(truth["gene"]), truth.iloc[0:0], None, 200, 200, 1)
    assert summ["skill"]["n_clusters"] == 1 + N_GENES
    assert "mpr_cluster_balanced" in summ["skill"]


def test_near_constant_ranking_does_not_pass_the_skill_gate_on_a_tiny_p_value():
    # a global item ranking with a negligible gene-specific wobble must not count as gene-specific skill
    truth = make_truth(1, seed=31)
    rng = np.random.default_rng(2)
    glob = {i: float(rng.uniform()) for i in LIB}
    pos = {(r.gene, r.intervention_id) for r in truth.itertuples()}
    rows = [(g, i, glob[i] + (1e-6 if (g, i) in pos else 0.0)) for g in GENES for i in LIB]
    _, summ = run(pd.DataFrame(rows, columns=["gene", "intervention_id", "score"]), truth)
    assert summ["gate"]["G2_skill"] is False
    assert summ["gate"]["verdict"] in ("not validated", "inconclusive (power)")
