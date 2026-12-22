"""Shared fixtures."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="session")
def repo() -> Path:
    """Root of the repository."""
    return REPO


@pytest.fixture
def gene_table() -> pd.DataFrame:
    """Sixty genes on six chromosomes, ten per chromosome."""
    rng = np.random.default_rng(1)
    return pd.DataFrame(
        {
            "gene": [f"G{i:02d}" for i in range(60)],
            "chr": np.repeat([f"chr{i}" for i in range(1, 7)], 10),
            "tss": rng.integers(100_000, 2_000_000, 60),
            "mean_expr": rng.gamma(4.0, 1.0, 60),
        }
    )
