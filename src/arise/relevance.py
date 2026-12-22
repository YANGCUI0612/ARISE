"""Stage 4. Relevance: association of every gene with AR mRNA in tumors.

For every gene, expression is regressed on AR mRNA with the biopsy site as covariate,

    log2(FPKM + 1) of the gene ~ intercept + log2(FPKM + 1) of AR + biopsy site,

and the t statistic of the AR coefficient is the Relevance value. This layer has no model and
does not use the positive gene set.

The inputs are the expression matrix and the clinical sample table of a cBioPortal study. The
tumors are adenocarcinomas with a neuroendocrine score below the limit, one sample per patient.
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pandas as pd

from arise import io
from arise.config import Config, RelevanceParams

log = logging.getLogger(__name__)


def read_expression(path: str | Path) -> pd.DataFrame:
    """Read a cBioPortal expression matrix and return log2(FPKM + 1), genes in rows, samples in columns.

    The first column is ``Hugo_Symbol``; an ``Entrez_Gene_Id`` column is dropped. Rows without a
    symbol are dropped and the first row of a repeated symbol is kept. Negative values are set to 0.
    """
    table = pd.read_csv(path, sep="\t")
    io.require_columns(table, ["Hugo_Symbol"], f"Expression matrix {Path(path).name}")
    table = table.dropna(subset=["Hugo_Symbol"]).drop_duplicates("Hugo_Symbol").set_index("Hugo_Symbol")
    table = table.drop(columns=[column for column in ["Entrez_Gene_Id"] if column in table.columns])
    return np.log2(table.apply(pd.to_numeric, errors="coerce").clip(lower=0) + 1)


def read_samples(path: str | Path) -> pd.DataFrame:
    """Read a cBioPortal clinical sample table (lines that start with ``#`` are comments), indexed by sample."""
    samples = pd.read_csv(path, sep="\t", comment="#")
    io.require_columns(samples, io.SAMPLE_COLUMNS, f"Sample table {Path(path).name}")
    return samples.set_index("SAMPLE_ID")


def select_tumors(samples: pd.DataFrame, with_expression: list[str], params: RelevanceParams) -> pd.DataFrame:
    """Select the tumors of the analysis.

    Kept are samples with expression data whose pathology equals ``params.pathology`` and whose
    neuroendocrine score is below ``params.max_nepc_score`` (a missing score counts as 0). For a
    patient with several samples, the sample whose identifier sorts first is kept.
    """
    tumors = samples.loc[[sample for sample in with_expression if sample in samples.index]].copy()
    nepc_score = pd.to_numeric(tumors["NEPC_POLYA_SCORE"], errors="coerce").fillna(0)
    tumors = tumors[(tumors["PATHOLOGY_CLASSIFICATION"] == params.pathology) & (nepc_score < params.max_nepc_score)]
    return tumors.sort_index().drop_duplicates("PATIENT_ID", keep="first")


def site_indicators(tissue_site: pd.Series, levels: list[str]) -> np.ndarray:
    """Indicator columns of the biopsy site, one per level; all other sites form the reference."""
    site = tissue_site.where(tissue_site.isin(levels), "Other").values
    return np.column_stack([(site == level).astype(float) for level in levels])


def regulator_t_statistics(expression: np.ndarray, regulator: np.ndarray, covariates: np.ndarray) -> np.ndarray:
    """t statistic of the regulator coefficient in the regression of every gene.

    Parameters
    ----------
    expression
        Expression of the genes, shape (genes, tumors).
    regulator
        Expression of the regulator in the same tumors.
    covariates
        Covariate columns, shape (tumors, covariates).

    Returns
    -------
    For each gene, coefficient of the regulator divided by its standard error in the ordinary
    least-squares fit of ``gene ~ intercept + regulator + covariates``.
    """
    design = np.column_stack([np.ones(len(regulator)), regulator, covariates])
    inverse = np.linalg.inv(design.T @ design)
    coefficients = expression @ design @ inverse
    degrees_of_freedom = len(regulator) - design.shape[1]
    residual_variance = ((expression - coefficients @ design.T) ** 2).sum(1) / degrees_of_freedom
    return coefficients[:, 1] / np.sqrt(residual_variance * inverse[1, 1] + 1e-12)


def run(cfg: Config) -> None:
    """Run stage 4: write the Relevance t statistic of every gene."""
    params = cfg.relevance
    genes = io.read_genes(cfg.input("genes"))
    if (genes["gene"] == params.regulator).any():
        raise ValueError(f"The gene table contains the regulator {params.regulator}; remove it from the table.")
    expression = read_expression(cfg.input("tumor_expression"))
    samples = read_samples(cfg.input("tumor_samples"))
    absent = [gene for gene in [params.regulator, *genes["gene"]] if gene not in expression.index]
    if absent:
        raise ValueError(
            f"{len(absent)} gene(s) are absent from the expression matrix, for example {', '.join(absent[:5])}."
        )

    tumors = select_tumors(samples, list(expression.columns), params)
    log.info("tumors %d | biopsy sites %s", len(tumors), tumors["TISSUE_SITE"].value_counts().to_dict())
    regulator = expression.loc[params.regulator, tumors.index].values
    values = expression.loc[list(genes["gene"]), tumors.index].values
    if np.isnan(values).any() or np.isnan(regulator).any():
        raise ValueError("The expression matrix has missing or non-numeric values for the selected tumors.")
    covariates = site_indicators(tumors["TISSUE_SITE"], params.site_levels)
    t = regulator_t_statistics(values, regulator, covariates)

    cfg.output_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"relevance_t": t}, index=pd.Index(genes["gene"], name="gene")).to_csv(cfg.relevance_table, sep="\t")
    log.info("written %s", cfg.relevance_table)
