"""Known-answer tests of the metric code (pre-registered definitions, PROTOCOL.md section 7)."""
import numpy as np
import pytest

import metrics as M


def make_groups(active_scores, decoy_sampler, n_decoys=50, seed=0):
    rng = np.random.default_rng(seed)
    groups = []
    for a in active_scores:
        dec = decoy_sampler(rng, n_decoys)
        groups.append(M.group_zscores(np.concatenate([[a], dec])))
    return groups


def test_auroc_perfect_and_worst():
    assert M.auroc_pooled([5, 6], [0, 1, 2]) == 1.0
    assert M.auroc_pooled([-5, -6], [0, 1, 2]) == 0.0


def test_auroc_ties_count_half():
    assert M.auroc_pooled([1.0], [1.0, 1.0, 1.0, 1.0]) == 0.5
    # one decoy below, one tied, two above: (1 + 0.5) / 4
    assert M.auroc_pooled([1.0], [0.0, 1.0, 2.0, 3.0]) == pytest.approx(1.5 / 4)


def test_ef_perfect_enrichment_at_five_percent():
    act = np.array([10.0] * 4)
    dec = np.zeros(196)  # N = 200, top 5% = 10 ranks, all 4 actives inside
    assert M.ef_pooled(act, dec, 0.05) == pytest.approx((4 / 4) / (10 / 200))


def test_ef_all_tied_is_one_in_expectation():
    act = np.zeros(5)
    dec = np.zeros(95)
    assert M.ef_pooled(act, dec, 0.05) == pytest.approx(1.0)


def test_ef_partial_inside_top():
    act = np.array([3.0, -1.0])
    dec = np.array([0.0] * 98)
    # N = 100, k = 5 at 5%; first active is rank 1 (inside), second is rank 100 (outside): EF = (1/2) / 0.05 = 10
    assert M.ef_pooled(act, dec, 0.05) == pytest.approx(10.0)


def test_group_zscores_invariant_to_affine_transform_and_handles_constant_groups():
    s = np.array([5.0, 1.0, 2.0, 3.0, 4.0])
    z1 = M.group_zscores(s)
    z2 = M.group_zscores(3 * s + 7)
    assert np.allclose(z1, z2)
    assert np.all(M.group_zscores(np.ones(6)) == 0)


def test_random_scores_give_auroc_near_half():
    groups = make_groups(np.random.default_rng(1).normal(size=200), lambda rng, n: rng.normal(size=n), seed=2)
    met = M.metrics_from_groups(groups)
    assert abs(met["auroc"] - 0.5) < 0.05
    assert abs(met["within_group_auc"] - 0.5) < 0.05


def test_signal_is_detected_and_interval_excludes_half():
    groups = make_groups(np.full(30, 2.0), lambda rng, n: rng.normal(size=n), seed=3)
    met = M.metrics_from_groups(groups)
    bs = M.bootstrap(groups, None, n_boot=500, seed=5)
    assert met["auroc"] > 0.9
    assert bs["auroc"][0] > 0.5


def test_bootstrap_is_reproducible_and_cluster_bootstrap_is_wider_with_few_clusters():
    groups = make_groups(np.concatenate([np.full(7, 2.0), [-2.0]]), lambda rng, n: rng.normal(size=n), seed=4)
    clusters = ["a"] * 7 + ["b"]
    b1 = M.bootstrap(groups, None, n_boot=300, seed=11)
    b2 = M.bootstrap(groups, None, n_boot=300, seed=11)
    assert b1 == b2
    bc = M.bootstrap(groups, clusters, n_boot=300, seed=11)
    # resampling two clusters can draw the weak cluster twice, so the lower bound drops
    assert bc["auroc"][0] < b1["auroc"][0] + 1e-9


def test_usr_formula_matches_rdkit():
    from rdkit.Chem import rdMolDescriptors as D

    import run_ligand_strategies as L

    rng = np.random.default_rng(0)
    for _ in range(5):
        a = rng.random(60) * 5
        b = rng.random(60) * 5
        assert L.usr_similarity(a[None, :], b[None, :]) == pytest.approx(D.GetUSRScore(list(a), list(b)))
