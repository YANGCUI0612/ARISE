"""Percentile product and permutation false discovery rate (stage 5)."""

import numpy as np
import pandas as pd
import pytest

from arise import integrate


def test_percentile_is_rank_minus_half_over_n():
    values = np.array([10.0, 30.0, 20.0, 40.0])
    np.testing.assert_allclose(integrate.percentile(values), [0.125, 0.625, 0.375, 0.875])


def test_percentile_ties_share_their_mean_rank():
    values = np.array([1.0, 2.0, 2.0, 3.0])
    np.testing.assert_allclose(integrate.percentile(values), [0.125, 0.5, 0.5, 0.875])


def test_percentile_depends_on_order_only():
    values = np.random.default_rng(0).normal(size=200)
    np.testing.assert_array_equal(integrate.percentile(values), integrate.percentile(np.exp(values)))


def test_percentile_product_multiplies_the_three_layers():
    reach = np.array([0.1, 0.9, 0.5, 0.7])
    response = np.array([4.0, 3.0, 2.0, 1.0])
    relevance = np.array([-1.0, 5.0, 0.0, 2.0])
    percentiles, score = integrate.percentile_product(reach, response, relevance)
    assert percentiles.shape == (4, 3)
    np.testing.assert_allclose(percentiles[:, 0], [0.125, 0.875, 0.375, 0.625])
    np.testing.assert_allclose(percentiles[:, 1], [0.875, 0.625, 0.375, 0.125])
    np.testing.assert_allclose(percentiles[:, 2], [0.125, 0.875, 0.375, 0.625])
    np.testing.assert_allclose(score, percentiles[:, 0] * percentiles[:, 1] * percentiles[:, 2])
    assert score.argmax() == 1  # the gene that is high in all three layers


def test_expression_strata_are_equal_sized_and_ordered():
    mean_expr = np.random.default_rng(0).gamma(3.0, 1.0, 1000)
    strata = integrate.expression_strata(mean_expr, 10)
    assert [len(stratum) for stratum in strata] == [100] * 10
    assert sorted(np.concatenate(strata)) == list(range(1000))
    assert all(mean_expr[low].max() <= mean_expr[high].min() for low, high in zip(strata, strata[1:]))


def test_permutation_null_shuffles_within_strata():
    rng = np.random.default_rng(0)
    percentiles = np.column_stack([integrate.percentile(rng.normal(size=60)) for _ in range(3)])
    strata = integrate.expression_strata(rng.normal(size=60), 3)
    null = integrate.permutation_null(percentiles, strata, n_permutations=50, seed=0)
    assert null.shape == (50 * 60,)
    assert np.all(np.diff(null) >= 0)
    assert null.min() > 0 and null.max() < 1
    np.testing.assert_array_equal(null, integrate.permutation_null(percentiles, strata, 50, seed=0))
    assert not np.array_equal(null, integrate.permutation_null(percentiles, strata, 50, seed=1))


def test_permutation_null_with_one_gene_per_stratum_returns_the_observed_scores():
    rng = np.random.default_rng(0)
    percentiles = np.column_stack([integrate.percentile(rng.normal(size=8)) for _ in range(3)])
    strata = [np.array([i]) for i in range(8)]
    null = integrate.permutation_null(percentiles, strata, n_permutations=4, seed=0)
    np.testing.assert_allclose(null, np.sort(np.tile(percentiles.prod(1), 4)))


def test_permutation_fdr_matches_a_hand_computed_example():
    score = np.array([0.9, 0.5, 0.7, 0.1])
    # two permutations of four genes; null scores at or above 0.9: 0, 0.7: 1, 0.5: 4, 0.1: 7
    null = np.sort(np.array([0.05, 0.2, 0.55, 0.6, 0.3, 0.4, 0.65, 0.8]))
    fdr = integrate.permutation_fdr(score, null, n_permutations=2)
    # expected per permutation / observed: 0/1, (1/2)/2, (4/2)/3, (7/2)/4 -> 0, 0.25, 0.667, 0.875
    np.testing.assert_allclose(fdr, [0.0, 2 / 3, 0.25, 0.875])


def test_permutation_fdr_never_decreases_down_the_ranking():
    rng = np.random.default_rng(3)
    score = rng.random(300) ** 3
    null = np.sort(rng.random(300 * 20) ** 3)
    fdr = integrate.permutation_fdr(score, null, n_permutations=20)
    assert fdr.min() >= 0 and fdr.max() <= 1
    assert np.all(np.diff(fdr[np.argsort(-score)]) >= 0)


def test_permutation_fdr_takes_the_smallest_value_further_down():
    score = np.array([0.9, 0.8, 0.7, 0.6])
    # one permutation; null scores at or above 0.9: 1, 0.8: 1, 0.7: 1, 0.6: 1 -> raw FDR 1, 1/2, 1/3, 1/4
    null = np.array([0.1, 0.2, 0.3, 0.95])
    np.testing.assert_allclose(integrate.permutation_fdr(score, null, n_permutations=1), [0.25, 0.25, 0.25, 0.25])


def planted_layers(n_genes=2000, n_targets=40, seed=0):
    """Three independent layers in which the first ``n_targets`` genes are high."""
    rng = np.random.default_rng(seed)
    layers = rng.normal(size=(n_genes, 3))
    layers[:n_targets] += 4.0
    return layers, rng.gamma(3.0, 1.0, n_genes)


def test_rank_genes_selects_genes_that_are_high_in_all_layers():
    layers, mean_expr = planted_layers()
    ranking = integrate.rank_genes(layers[:, 0], layers[:, 1], layers[:, 2], mean_expr, n_permutations=200)
    assert list(ranking.columns) == ["pct_reach", "pct_response", "pct_relevance", "score", "FDR", "rank"]
    assert sorted(ranking["rank"]) == list(range(1, 2001))
    selected = np.where(ranking["FDR"] < 0.05)[0]
    assert len(selected) >= 30
    assert np.mean(selected < 40) > 0.9


def test_rank_genes_selects_almost_nothing_without_signal():
    rng = np.random.default_rng(5)
    layers = rng.normal(size=(2000, 3))
    ranking = integrate.rank_genes(
        layers[:, 0], layers[:, 1], layers[:, 2], rng.gamma(3.0, 1.0, 2000), n_permutations=200
    )
    assert (ranking["FDR"] < 0.05).sum() <= 3


def test_rank_genes_is_reproducible_and_seeded():
    layers, mean_expr = planted_layers(n_genes=500, n_targets=10)
    first = integrate.rank_genes(layers[:, 0], layers[:, 1], layers[:, 2], mean_expr, n_permutations=100, seed=0)
    again = integrate.rank_genes(layers[:, 0], layers[:, 1], layers[:, 2], mean_expr, n_permutations=100, seed=0)
    pd.testing.assert_frame_equal(first, again)


def test_equal_scores_are_ranked_in_input_order():
    values = np.array([1.0, 2.0, 2.0, 3.0, 0.5, 0.2, 0.1, 0.0, -1.0, -2.0])
    ranking = integrate.rank_genes(values, values, values, np.arange(10.0), n_strata=2, n_permutations=10)
    assert ranking["rank"].tolist()[:4] == [4, 2, 3, 1]


@pytest.mark.parametrize("n_strata", [1, 5, 10])
def test_strata_cover_every_gene_once(n_strata):
    strata = integrate.expression_strata(np.random.default_rng(1).normal(size=103), n_strata)
    assert len(strata) == n_strata
    assert sorted(np.concatenate(strata)) == list(range(103))
