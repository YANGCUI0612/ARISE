"""Stage 5. Integration: percentile product and permutation false discovery rate.

Each layer is converted to a percentile among all genes,

    percentile = (rank - 0.5) / number of genes,    rank 1 = lowest value of the layer,

and the ARISE score of a gene is the product of its three percentiles. A gene scores high only
when it is high in all three layers.

The cutoff comes from permutations. The genes are divided into groups of similar expression
level; within each group the percentiles of each layer are shuffled independently, and the
products of the shuffled percentiles form the null distribution of the score. The false
discovery rate (FDR) at a score is the number of null scores at or above it per permutation,
divided by the number of observed scores at or above it, made monotone along the ranking.
"""

from __future__ import annotations

import logging

import numpy as np
import pandas as pd

from arise import io
from arise.config import Config

log = logging.getLogger(__name__)


def percentile(values: np.ndarray) -> np.ndarray:
    """Percentile of every value among all values: (rank - 0.5) / n, ties sharing their mean rank."""
    return (pd.Series(values).rank(method="average").values - 0.5) / len(values)


def percentile_product(reach: np.ndarray, response: np.ndarray, relevance: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Convert the three layers to percentiles and multiply them.

    Returns the percentiles (genes x 3, columns Reach, Response, Relevance) and their product.
    """
    percentiles = np.column_stack([percentile(reach), percentile(response), percentile(relevance)])
    return percentiles, percentiles.prod(1)


def expression_strata(mean_expr: np.ndarray, n_strata: int) -> list[np.ndarray]:
    """Divide the genes into ``n_strata`` groups of equal size by expression level.

    Returns the row numbers of the genes of each group, from the lowest to the highest expression.
    """
    strata = pd.qcut(pd.Series(mean_expr).rank(method="first"), n_strata, labels=False).values
    return [np.where(strata == stratum)[0] for stratum in range(n_strata)]


def permutation_null(percentiles: np.ndarray, strata: list[np.ndarray], n_permutations: int, seed: int) -> np.ndarray:
    """Null distribution of the score: products of percentiles shuffled within expression strata.

    In every permutation, each layer is shuffled on its own within each stratum.
    Returns all null scores (``n_permutations`` x genes values), sorted.
    """
    rng = np.random.default_rng(seed)
    null = np.empty((n_permutations, len(percentiles)))
    for i in range(n_permutations):
        shuffled = percentiles.copy()
        for layer in range(percentiles.shape[1]):
            for stratum in strata:
                shuffled[stratum, layer] = shuffled[rng.permutation(stratum), layer]
        null[i] = shuffled.prod(1)
    return np.sort(null.ravel())


def permutation_fdr(score: np.ndarray, null: np.ndarray, n_permutations: int) -> np.ndarray:
    """False discovery rate of every gene from the sorted null scores.

    For a gene with score s: expected = number of null scores >= s per permutation, observed =
    number of genes with a score >= s, FDR = min(1, expected / observed). Each gene then takes the
    smallest value among itself and all genes ranked below it, so the FDR never decreases down
    the ranking.
    """
    scores = pd.Series(score)
    expected = (len(null) - np.searchsorted(null, score, side="left")) / n_permutations
    observed = scores.rank(ascending=False, method="max").values
    fdr = pd.Series(np.minimum(1, expected / observed))
    best_first = scores.sort_values(ascending=False).index
    return fdr.loc[best_first][::-1].cummin()[::-1].reindex(scores.index).values


def rank_genes(
    reach: np.ndarray,
    response: np.ndarray,
    relevance: np.ndarray,
    mean_expr: np.ndarray,
    n_strata: int = 10,
    n_permutations: int = 1000,
    seed: int = 0,
) -> pd.DataFrame:
    """Integrate the three layers.

    Returns one row per gene, in the order of the inputs: ``pct_reach``, ``pct_response``,
    ``pct_relevance``, ``score`` (their product), ``FDR`` and ``rank`` (1 = highest score; equal
    scores are ranked in input order).
    """
    percentiles, score = percentile_product(reach, response, relevance)
    null = permutation_null(percentiles, expression_strata(mean_expr, n_strata), n_permutations, seed)
    return pd.DataFrame(
        {
            "pct_reach": percentiles[:, 0],
            "pct_response": percentiles[:, 1],
            "pct_relevance": percentiles[:, 2],
            "score": score,
            "FDR": permutation_fdr(score, null, n_permutations),
            "rank": pd.Series(score).rank(ascending=False, method="first").astype(int).values,
        }
    )


def run(cfg: Config) -> None:
    """Run stage 5: write the ranked gene list."""
    params = cfg.integration
    genes = io.read_genes(cfg.input("genes"))
    positive = io.read_positives(cfg.input("positives"), genes["gene"])
    for path in (cfg.reach_scores, cfg.response_scores, cfg.relevance_table):
        if not path.exists():
            raise FileNotFoundError(f"{path} not found. Run the stage that writes it first.")
    reach = io.read_scores(cfg.reach_scores, genes["gene"])["p_reach"].values
    response = io.read_scores(cfg.response_scores, genes["gene"])["p_response"].values
    relevance = io.read_scores(cfg.relevance_table, genes["gene"])["relevance_t"].values
    for name, values in (("Reach", reach), ("Response", response), ("Relevance", relevance)):
        if np.isnan(values).any():
            raise ValueError(f"The {name} layer has missing values.")

    ranking = rank_genes(
        reach, response, relevance, genes["mean_expr"].values, params.n_strata, params.n_permutations, params.seed
    )
    ranking.index = pd.Index(genes["gene"], name="gene")
    ranking["p_reach"] = reach
    ranking["p_response"] = response
    ranking["relevance_t"] = relevance
    ranking["positive"] = positive
    ranking["selected"] = ranking["FDR"] < params.fdr_threshold
    ranking.sort_values("rank").to_csv(cfg.ranking, sep="\t", float_format="%.5g")
    log.info(
        "genes %d | selected at FDR < %g: %d (%d of the %d positive genes)",
        len(ranking),
        params.fdr_threshold,
        int(ranking["selected"].sum()),
        int((ranking["selected"] & ranking["positive"]).sum()),
        int(positive.sum()),
    )
    log.info("written %s", cfg.ranking)
