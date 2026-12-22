"""Chromosome folds and draws of training genes."""

import numpy as np
import pytest

from arise import bagging


def test_genes_of_one_chromosome_share_a_fold(gene_table):
    fold = bagging.chromosome_folds(list(gene_table["chr"]), np.random.default_rng(0), n_folds=5)
    assert set(fold) == {0, 1, 2, 3, 4}
    assert gene_table.assign(fold=fold).groupby("chr")["fold"].nunique().eq(1).all()


def test_chromosomes_are_dealt_to_the_folds_in_turn():
    chromosomes = [f"chr{i}" for i in range(1, 24)]
    fold = bagging.chromosome_folds(chromosomes, np.random.default_rng(0), n_folds=5)
    assert sorted(np.bincount(fold)) == [4, 4, 5, 5, 5]


def test_folds_depend_on_the_seed_only(gene_table):
    chromosomes = list(gene_table["chr"])
    first = bagging.chromosome_folds(chromosomes, np.random.default_rng(3), 5)
    np.testing.assert_array_equal(first, bagging.chromosome_folds(chromosomes, np.random.default_rng(3), 5))
    assert any(
        not np.array_equal(first, bagging.chromosome_folds(chromosomes, np.random.default_rng(seed), 5))
        for seed in range(4, 8)
    )


def test_fewer_chromosomes_than_folds_is_an_error():
    with pytest.raises(ValueError, match="chromosome"):
        bagging.chromosome_folds(["chr1", "chr1", "chr2"], np.random.default_rng(0), n_folds=5)


def test_training_genes_exclude_the_held_out_fold():
    fold = np.array([0, 0, 1, 1, 1, 2, 2, 2, 2, 2])
    positive = np.array([True, False, True, False, False, True, False, False, False, False])
    positives, unlabeled = bagging.training_genes(fold, positive, held_out=0, negative_ratio=2)
    assert positives.tolist() == [2, 5] and unlabeled.tolist() == [3, 4, 6, 7, 8, 9]


def test_training_genes_need_positives_and_enough_unlabeled_genes():
    fold = np.array([0, 0, 1, 1, 1, 1])
    with pytest.raises(ValueError, match="no positive gene"):
        bagging.training_genes(fold, np.array([True, False, False, False, False, False]), held_out=0, negative_ratio=1)
    with pytest.raises(ValueError, match="unlabeled genes per positive gene"):
        bagging.training_genes(fold, np.array([False, False, True, True, False, False]), held_out=0, negative_ratio=2)


def test_draw_contains_all_positives_and_ratio_times_as_many_unlabeled_genes():
    positives, unlabeled = np.array([3, 8]), np.arange(20, 60)
    genes, labels = bagging.draw_training_set(np.random.default_rng(0), positives, unlabeled, negative_ratio=10)
    assert genes[:2].tolist() == [3, 8] and labels.tolist() == [1.0, 1.0] + [0.0] * 20
    assert len(set(genes[2:])) == 20 and set(genes[2:]) <= set(unlabeled)
