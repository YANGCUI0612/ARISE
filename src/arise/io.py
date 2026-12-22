"""Readers and writers for the tables of ARISE, with validation of the input formats.

All tables are tab-separated text; files that end in ``.gz`` are gzip-compressed. The formats are
described in ``docs/inputs.md`` and ``docs/outputs.md``.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

GENE_COLUMNS = ("gene", "chr", "tss", "mean_expr")
ELEMENT_COLUMNS = ("chr", "s", "e", "mid", "atac", "k27ac", "ar")
PEAK_COLUMNS = ("chr", "s", "e")
SITE_COLUMNS = ("chr", "s", "e", "mid", "atac", "k27ac", "ar", "w")
CHUNK_COLUMNS = ("site", "gene_id", "gene_name", "gene_type", "lfc")
SAMPLE_COLUMNS = (
    "SAMPLE_ID",
    "PATIENT_ID",
    "TISSUE_SITE",
    "PATHOLOGY_CLASSIFICATION",
    "NEPC_POLYA_SCORE",
)


def require_columns(table: pd.DataFrame, columns: tuple[str, ...] | list[str], name: str) -> None:
    """Raise a ``ValueError`` that names the columns missing from a table."""
    missing = [column for column in columns if column not in table.columns]
    if missing:
        raise ValueError(
            f"{name}: missing column(s) {', '.join(missing)}. " f"Columns found: {', '.join(map(str, table.columns))}"
        )


def read_genes(path: str | Path) -> pd.DataFrame:
    """Read the gene table: one row per gene to be ranked.

    Columns: ``gene`` (symbol), ``chr``, ``tss`` (position of the transcription start site) and
    ``mean_expr`` (mean expression level, used to group genes for the permutations). Gene symbols
    are unique and no value is missing. The order of the rows is kept through the whole pipeline.
    """
    genes = pd.read_csv(path, sep="\t")
    require_columns(genes, GENE_COLUMNS, f"Gene table {Path(path).name}")
    missing = [column for column in GENE_COLUMNS if genes[column].isna().any()]
    if missing:
        raise ValueError(f"Gene table {Path(path).name}: missing values in column(s) {', '.join(missing)}.")
    duplicated = genes.loc[genes["gene"].duplicated(), "gene"]
    if len(duplicated):
        raise ValueError(
            f"Gene table {Path(path).name}: {len(duplicated)} duplicated gene symbol(s), "
            f"for example {', '.join(map(str, duplicated.head(5)))}."
        )
    if not pd.api.types.is_numeric_dtype(genes["tss"]) or not pd.api.types.is_numeric_dtype(genes["mean_expr"]):
        raise ValueError(f"Gene table {Path(path).name}: columns tss and mean_expr must be numeric.")
    return genes


def read_positives(path: str | Path, genes: pd.Series) -> np.ndarray:
    """Read the positive gene set and return, for every gene of the gene table, whether it belongs to it.

    The file lists one gene symbol per line; empty lines and lines that start with ``#`` are skipped.
    Symbols that are not in the gene table are left out.
    """
    with open(path) as handle:
        lines = [line.strip() for line in handle]
    listed = [line for line in lines if line and not line.startswith("#")]
    positive = pd.Index(genes).isin(listed)
    if not positive.any():
        raise ValueError(f"Positive gene set {Path(path).name}: none of its {len(listed)} genes is in the gene table.")
    return np.asarray(positive)


def read_elements(path: str | Path) -> pd.DataFrame:
    """Read the regulatory element table (columns ``chr``, ``s``, ``e``, ``mid``, ``atac``, ``k27ac``, ``ar``)."""
    header = pd.read_csv(path, sep="\t", nrows=0)
    require_columns(header, ELEMENT_COLUMNS, f"Element table {Path(path).name}")
    return pd.read_csv(path, sep="\t", usecols=list(ELEMENT_COLUMNS))[list(ELEMENT_COLUMNS)]


def read_peaks(path: str | Path) -> pd.DataFrame:
    """Read the AR consensus peaks (columns ``chr``, ``s``, ``e``)."""
    peaks = pd.read_csv(path, sep="\t")
    require_columns(peaks, PEAK_COLUMNS, f"Peak table {Path(path).name}")
    return peaks


def read_chrom_sizes(path: str | Path) -> dict[str, int]:
    """Read chromosome lengths from a two-column table without header (name, length).

    Sequences whose name contains an underscore (alternate, unplaced and unlocalized sequences)
    are left out.
    """
    table = pd.read_csv(path, sep="\t", header=None, names=["chr", "length"], usecols=[0, 1])
    if table["length"].isna().any() or not pd.api.types.is_numeric_dtype(table["length"]):
        raise ValueError(f"Chromosome sizes {Path(path).name}: expected two columns, name and length, without header.")
    return {name: int(length) for name, length in zip(table["chr"], table["length"]) if "_" not in name}


def read_sites(path: str | Path) -> pd.DataFrame:
    """Read the site table written by stage 1, indexed by site number."""
    sites = pd.read_csv(path, sep="\t", index_col=0)
    require_columns(sites, SITE_COLUMNS, f"Site table {Path(path).name}")
    return sites


def read_scores(path: str | Path, genes: pd.Series) -> pd.DataFrame:
    """Read a per-gene table written by a stage and put it in the order of the gene table."""
    table = pd.read_csv(path, sep="\t", index_col=0)
    absent = pd.Index(genes).difference(table.index)
    if len(absent):
        raise ValueError(
            f"{Path(path).name} lacks {len(absent)} gene(s) of the gene table, for example "
            f"{', '.join(map(str, absent[:5]))}. Run the stage again with the current gene table."
        )
    return table.reindex(pd.Index(genes))
