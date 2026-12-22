"""Stage 3. Response: androgen response features and multilayer perceptron.

Features
    The input is a table of log2 fold changes (androgen versus no androgen), one column per
    comparison. The comparisons are grouped by cell line (LNCaP lineage and VCaP). Every gene gets,
    for each group, the median log2 fold change and the fraction of comparisons in which it goes up.

Network
    A multilayer perceptron with two hidden layers of eight units turns the features into the
    Response score. It is trained by positive-unlabeled bagging with chromosome hold-out
    (see :mod:`arise.bagging`).
"""

from __future__ import annotations

import logging
import warnings

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import roc_auc_score
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import StandardScaler

from arise import io
from arise.bagging import chromosome_folds, draw_training_set, training_genes
from arise.config import Config, ResponseParams

log = logging.getLogger(__name__)

CELL_LINE_SEPARATOR = "__"


# ------------------------------------------------------------------------------------------ features
def group_comparisons(columns: list[str], groups: dict[str, list[str]]) -> dict[str, list[str]]:
    """Assign the comparisons to the groups of cell lines.

    A comparison is named ``<study>__<cell line>``; it belongs to the group that lists its cell line.
    """
    assigned = {
        name: [c for c in columns if any(c.endswith(CELL_LINE_SEPARATOR + line) for line in lines)]
        for name, lines in groups.items()
    }
    empty = [name for name, members in assigned.items() if not members]
    if empty:
        raise ValueError(
            f"No comparison for group(s) {', '.join(empty)}. Comparison columns are named <study>__<cell line>; "
            f"columns found: {', '.join(columns[:6])}{' ...' if len(columns) > 6 else ''}"
        )
    return assigned


def response_features(contrasts: pd.DataFrame, genes: pd.Series, groups: dict[str, list[str]]) -> pd.DataFrame:
    """Compute the response features of every gene of the gene table.

    Parameters
    ----------
    contrasts
        log2 fold changes, genes in rows (index: gene symbol), comparisons in columns.
    genes
        Gene symbols of the gene table.
    groups
        Cell lines of each group of comparisons.

    Returns
    -------
    For each group ``g``: ``g_med``, the median log2 fold change over its comparisons, followed by,
    for each group, ``g_up``, the fraction of its comparisons with a log2 fold change above 0.
    Genes that are absent from the contrast table get 0 in every column.
    """
    table = contrasts.reindex(pd.Index(genes, name="gene"))
    members = group_comparisons(list(table.columns), groups)
    features = {f"{name}_med": table[columns].median(axis=1) for name, columns in members.items()}
    features.update({f"{name}_up": (table[columns] > 0).mean(axis=1) for name, columns in members.items()})
    return pd.DataFrame(features).fillna(0)


# ------------------------------------------------------------------------------------------- network
def held_out_scores(
    features: np.ndarray, positive: np.ndarray, chromosomes: list[str], seed: int, params: ResponseParams
) -> np.ndarray:
    """Score every gene with networks that did not see its chromosome, for one chromosome grouping.

    The chromosomes are split into ``n_folds`` groups with the generator of ``seed``. For each group,
    the features are standardized with the mean and standard deviation of the genes of the other
    groups, and ``models_per_fold`` networks are trained on all positive genes and their own draw of
    unlabeled genes. Each positive gene enters the training set ``negative_ratio`` times. The
    scores of the held-out genes are averaged over the networks. Network number ``model`` starts
    from the random state ``model``.
    """
    rng = np.random.default_rng(seed)
    fold = chromosome_folds(chromosomes, rng, params.n_folds)
    scores = np.zeros(len(positive))
    ratio = params.negative_ratio
    for held_out in range(params.n_folds):
        train, test = fold != held_out, fold == held_out
        positives, unlabeled = training_genes(fold, positive, held_out, ratio)
        scaler = StandardScaler().fit(features[train])
        x_test = scaler.transform(features[test])
        for model in range(params.models_per_fold):
            genes, labels = draw_training_set(rng, positives, unlabeled, ratio)
            x_train = scaler.transform(features[genes])
            network = MLPClassifier(
                hidden_layer_sizes=tuple(params.hidden_layers),
                alpha=params.alpha,
                max_iter=params.max_iter,
                random_state=model,
            )
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", ConvergenceWarning)
                network.fit(
                    np.r_[x_train, np.repeat(x_train[labels == 1], ratio - 1, axis=0)],
                    np.r_[labels, np.ones((ratio - 1) * int(labels.sum()))],
                )
            scores[test] += network.predict_proba(x_test)[:, 1] / params.models_per_fold
    return scores


def response_scores(
    features: np.ndarray, positive: np.ndarray, chromosomes: list[str], params: ResponseParams
) -> np.ndarray:
    """Return the held-out score of every gene for each split seed (genes x ``split_seeds``).

    The Response score is the mean over the split seeds.
    """
    per_seed = []
    for seed in range(params.split_seeds):
        per_seed.append(held_out_scores(features, positive, chromosomes, seed, params))
        log.info("split seed %d of %d done", seed + 1, params.split_seeds)
    return np.column_stack(per_seed)


# ----------------------------------------------------------------------------------------- the stage
def run(cfg: Config) -> None:
    """Run stage 3: write the response features and the Response score of every gene."""
    params = cfg.response
    genes = io.read_genes(cfg.input("genes"))
    positive = io.read_positives(cfg.input("positives"), genes["gene"])
    contrasts = pd.read_csv(cfg.input("contrasts"), sep="\t", index_col=0)
    if not contrasts.index.is_unique:
        raise ValueError("Contrast table: gene symbols in the first column must be unique.")

    features = response_features(contrasts, genes["gene"], params.groups)
    members = group_comparisons(list(contrasts.columns), params.groups)
    log.info(
        "comparisons: %s | genes absent from the contrast table %d",
        ", ".join(f"{name} {len(columns)}" for name, columns in members.items()),
        int((~pd.Index(genes["gene"]).isin(contrasts.index)).sum()),
    )
    cfg.output_dir.mkdir(parents=True, exist_ok=True)
    features.to_csv(cfg.response_features, sep="\t")

    # The network is trained on the feature table as stored on disk.
    features = io.read_scores(cfg.response_features, genes["gene"])
    log.info(
        "multilayer perceptron: %d positive genes | %d networks",
        int(positive.sum()),
        params.split_seeds * params.n_folds * params.models_per_fold,
    )
    per_seed = response_scores(features.values, positive, list(genes["chr"]), params)
    score = per_seed.mean(1)
    log.info("held-out AUROC of the positive genes %.3f", roc_auc_score(positive, score))
    pd.DataFrame({"p_response": score}, index=pd.Index(genes["gene"], name="gene")).to_csv(
        cfg.response_scores, sep="\t"
    )
    log.info("written %s", cfg.response_scores)
