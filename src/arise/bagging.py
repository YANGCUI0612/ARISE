"""Positive-unlabeled bagging with chromosome hold-out, the training scheme of both networks.

The positive gene set is small and the other genes are unlabeled. Every network is trained on the
positive genes of its training chromosomes and a random draw of unlabeled genes, which stand in as
negatives. Chromosomes are split into groups; the genes of one group are scored only by networks
trained on the other groups, so that no gene is scored by a network that has seen its chromosome.
Many networks, each with its own draw of unlabeled genes, are averaged.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np


def chromosome_folds(chromosomes: Sequence[str], rng: np.random.Generator, n_folds: int) -> np.ndarray:
    """Assign every gene to a fold through a random grouping of the chromosomes.

    The chromosomes are sorted by name, shuffled with ``rng`` and dealt to the folds in turn.

    Parameters
    ----------
    chromosomes
        Chromosome of every gene.
    rng
        Random generator of the current split seed.
    n_folds
        Number of chromosome groups.

    Returns
    -------
    Fold number (0 .. n_folds - 1) of every gene.
    """
    unique = np.array(sorted(set(chromosomes)))
    if len(unique) < n_folds:
        raise ValueError(f"The gene table has {len(unique)} chromosome(s); {n_folds} folds need at least {n_folds}.")
    fold_of = dict(zip(unique[rng.permutation(len(unique))], np.arange(len(unique)) % n_folds))
    return np.array([fold_of[chromosome] for chromosome in chromosomes])


def training_genes(
    fold: np.ndarray, positive: np.ndarray, held_out: int, negative_ratio: int
) -> tuple[np.ndarray, np.ndarray]:
    """Return the positive and the unlabeled genes outside the held-out fold (row numbers)."""
    train = fold != held_out
    positives = np.where(train & positive)[0]
    unlabeled = np.where(train & ~positive)[0]
    if len(positives) == 0:
        raise ValueError(f"Fold {held_out}: no positive gene on the training chromosomes.")
    if len(unlabeled) < len(positives) * negative_ratio:
        raise ValueError(
            f"Fold {held_out}: {len(positives)} positive and {len(unlabeled)} unlabeled genes on the training "
            f"chromosomes; a draw needs {negative_ratio} unlabeled genes per positive gene."
        )
    return positives, unlabeled


def draw_training_set(
    rng: np.random.Generator, positives: np.ndarray, unlabeled: np.ndarray, negative_ratio: int
) -> tuple[np.ndarray, np.ndarray]:
    """Draw the genes of one network: all positives and ``negative_ratio`` times as many unlabeled genes.

    Returns the row numbers of the genes (positives first) and their labels (1 positive, 0 unlabeled).
    """
    negatives = rng.choice(unlabeled, len(positives) * negative_ratio, replace=False)
    genes = np.r_[positives, negatives]
    labels = np.r_[np.ones(len(positives)), np.zeros(len(negatives))]
    return genes, labels
