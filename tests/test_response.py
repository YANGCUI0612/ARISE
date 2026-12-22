"""Response features and multilayer perceptron (stage 3)."""

import numpy as np
import pandas as pd
import pytest

from arise import response
from arise.config import ResponseParams

GROUPS = {"lncap": ["LNCaP", "C4-2"], "vcap": ["VCaP"]}


def contrast_table() -> pd.DataFrame:
    return pd.DataFrame(
        {
            "S1__LNCaP": [1.0, -1.0, 0.0],
            "S2__LNCaP": [3.0, 0.5, 0.0],
            "S3__C4-2": [2.0, -2.0, 0.0],
            "S4__VCaP": [4.0, -0.5, 0.0],
            "S5__VCaP": [-1.0, 0.25, 0.0],
        },
        index=pd.Index(["A", "B", "C"], name="feature_id"),
    )


def test_comparisons_are_grouped_by_cell_line():
    members = response.group_comparisons(list(contrast_table().columns), GROUPS)
    assert members == {"lncap": ["S1__LNCaP", "S2__LNCaP", "S3__C4-2"], "vcap": ["S4__VCaP", "S5__VCaP"]}


def test_group_without_comparison_is_an_error():
    with pytest.raises(ValueError, match="No comparison for group"):
        response.group_comparisons(["S1__LNCaP"], GROUPS)


def test_features_are_median_and_fraction_up_per_group():
    features = response.response_features(contrast_table(), pd.Series(["B", "A", "C", "D"]), GROUPS)
    assert list(features.columns) == ["lncap_med", "vcap_med", "lncap_up", "vcap_up"]
    assert features.index.tolist() == ["B", "A", "C", "D"]
    np.testing.assert_allclose(features.loc["A"], [2.0, 1.5, 1.0, 0.5])
    np.testing.assert_allclose(features.loc["B"], [-1.0, -0.125, 1 / 3, 0.5])
    np.testing.assert_allclose(features.loc["C"], [0.0, 0.0, 0.0, 0.0])
    np.testing.assert_allclose(features.loc["D"], [0.0, 0.0, 0.0, 0.0])  # absent from the contrast table


def test_response_scores_separate_induced_genes(gene_table):
    rng = np.random.default_rng(0)
    positive = np.zeros(60, bool)
    positive[::10] = True
    induced = np.zeros(60, bool)
    induced[::5] = True  # the positives and six further genes
    features = rng.normal(0, 0.2, (60, 4))
    features[induced, :2] += 2.0
    features[:, 2:] = np.where(induced[:, None], 0.95, 0.5) + rng.normal(0, 0.03, (60, 2))
    params = ResponseParams(models_per_fold=3, split_seeds=2, negative_ratio=3, max_iter=200)
    per_seed = response.response_scores(features, positive, list(gene_table["chr"]), params)
    assert per_seed.shape == (60, 2)
    score = per_seed.mean(1)
    assert score.min() >= 0 and score.max() <= 1
    assert score[induced].min() > score[~induced].max()
    np.testing.assert_array_equal(
        per_seed, response.response_scores(features, positive, list(gene_table["chr"]), params)
    )
