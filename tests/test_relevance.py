"""Tumor selection and regression t statistic (stage 4)."""

import numpy as np
import pandas as pd

from arise import relevance
from arise.config import RelevanceParams


def test_t_statistic_equals_ordinary_least_squares():
    rng = np.random.default_rng(0)
    n = 80
    regulator = rng.normal(6, 1, n)
    site = rng.integers(0, 3, n)
    covariates = np.column_stack([(site == 1).astype(float), (site == 2).astype(float)])
    expression = np.vstack([2 + 0.5 * regulator + 0.8 * (site == 1) + rng.normal(0, 1, n), rng.normal(3, 1, n)])
    t = relevance.regulator_t_statistics(expression, regulator, covariates)

    design = np.column_stack([np.ones(n), regulator, covariates])
    for gene in range(2):
        beta, residual_ss, *_ = np.linalg.lstsq(design, expression[gene], rcond=None)
        variance = residual_ss[0] / (n - design.shape[1])
        standard_error = np.sqrt(variance * np.linalg.inv(design.T @ design)[1, 1])
        np.testing.assert_allclose(t[gene], beta[1] / standard_error, rtol=1e-8)
    assert t[0] > 3 and abs(t[1]) < 3


def test_site_indicators_have_one_column_per_level_and_a_reference():
    tissue = pd.Series(["Bone", "LN", "Lung", "Liver", "Prostate", "Other Soft tissue", "Bone"])
    indicators = relevance.site_indicators(tissue, ["Bone", "LN", "Liver", "Prostate"])
    np.testing.assert_array_equal(
        indicators,
        [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [0, 0, 0, 0], [1, 0, 0, 0]],
    )


def test_select_tumors_filters_and_keeps_one_sample_per_patient():
    samples = pd.DataFrame(
        {
            "SAMPLE_ID": ["S5", "S1", "S2", "S3", "S4", "S6", "S7"],
            "PATIENT_ID": ["P1", "P1", "P2", "P3", "P4", "P5", "P6"],
            "TISSUE_SITE": ["Bone", "LN", "LN", "Liver", "Bone", "Bone", "LN"],
            "PATHOLOGY_CLASSIFICATION": [
                "Adenocarcinoma",
                "Adenocarcinoma",
                "Small cell",
                "Adenocarcinoma",
                "Adenocarcinoma",
                "Adenocarcinoma",
                "Adenocarcinoma",
            ],
            "NEPC_POLYA_SCORE": [0.1, 0.2, 0.1, 0.5, np.nan, 0.39, 0.1],
        }
    ).set_index("SAMPLE_ID")
    tumors = relevance.select_tumors(samples, ["S1", "S2", "S3", "S4", "S5", "S6", "S9"], RelevanceParams())
    # S2 small cell, S3 neuroendocrine score 0.5, S7 without expression data; S1 sorts before S5 for patient P1
    assert tumors.index.tolist() == ["S1", "S4", "S6"]


def test_read_expression_returns_log2_fpkm_plus_one(tmp_path):
    path = tmp_path / "expression.txt"
    path.write_text(
        "Hugo_Symbol\tEntrez_Gene_Id\tS1\tS2\n" "A\t1\t3\t0\n" "B\t2\t-1\t7\n" "A\t3\t100\t100\n" "\t4\t5\t5\n"
    )
    expression = relevance.read_expression(path)
    assert expression.index.tolist() == ["A", "B"] and list(expression.columns) == ["S1", "S2"]
    np.testing.assert_allclose(expression.values, [[2.0, 0.0], [0.0, 3.0]])


def test_read_samples_skips_comment_lines(tmp_path):
    path = tmp_path / "samples.txt"
    path.write_text(
        "#Sample Identifier\tPatient Identifier\tTissue Site\tPathology Classification\tNEPC Score\n"
        "#STRING\tSTRING\tSTRING\tSTRING\tNUMBER\n"
        "SAMPLE_ID\tPATIENT_ID\tTISSUE_SITE\tPATHOLOGY_CLASSIFICATION\tNEPC_POLYA_SCORE\n"
        "S1\tP1\tBone\tAdenocarcinoma\t0.1\n"
    )
    samples = relevance.read_samples(path)
    assert samples.index.tolist() == ["S1"] and samples.loc["S1", "TISSUE_SITE"] == "Bone"
