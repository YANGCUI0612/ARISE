"""Configuration of an ARISE run: input paths, output directory and the parameters of every stage.

A run is described by one YAML file. Relative paths in the file are resolved against the directory
that holds the file. Every parameter has a default, which is the value used for the screen of the
paper; the YAML file lists only the paths and the parameters that differ from the defaults.
"""

from __future__ import annotations

from dataclasses import dataclass, field, fields
from pathlib import Path
from typing import Any

import yaml

#: Input tables, by the name used under ``inputs:`` in the config file.
INPUT_KEYS = (
    "elements",
    "ar_peaks",
    "chrom_sizes",
    "genome",
    "genes",
    "positives",
    "contrasts",
    "tumor_expression",
    "tumor_samples",
)


@dataclass
class SitesParams:
    """Parameters of stage 1 (regulatory sites and AlphaGenome perturbation)."""

    atac_quantile: float = 0.75  # elements with ATAC signal above this quantile count as accessible
    ar_quantile: float = 0.90  # AR signal above this quantile counts as AR binding
    window: int = 1_048_576  # length of the sequence given to AlphaGenome (2**20 bp)
    condition: str = "EFO:0005726"  # AlphaGenome condition: LNCaP
    min_length: int = 20  # shortest site that is perturbed (bp)
    chunk_size: int = 500  # sites per output file
    workers: int = 4  # parallel requests to the AlphaGenome API
    timeout: float = 120.0  # seconds to wait for the connection to the API
    attempts: int = 6  # requests tried for one site before it is recorded as an error


@dataclass
class ReachParams:
    """Parameters of stage 2 (gene-site pairs and set network)."""

    max_distance: int = 1_000_000  # sites within this distance of the TSS belong to a gene (bp)
    distance_floor: int = 5_000  # distances below this value are set to it (bp)
    effect_clip: float = 3.0  # predicted log fold changes are clipped to +/- this value
    hidden_size: int = 8  # width of the hidden layer of the site encoder
    site_vector_size: int = 4  # length of the vector that describes one site
    epochs: int = 60  # full-batch training steps per network
    learning_rate: float = 0.01  # Adam learning rate
    weight_decay: float = 0.01  # Adam weight decay
    n_folds: int = 5  # chromosome groups; each is scored by networks trained on the others
    models_per_fold: int = 100  # networks averaged per chromosome group
    negative_ratio: int = 10  # unlabeled genes drawn per positive gene
    split_seeds: int = 5  # chromosome groupings averaged (seeds 0 .. split_seeds - 1)
    threads: int = 4  # CPU threads used by PyTorch


@dataclass
class ResponseParams:
    """Parameters of stage 3 (response features and multilayer perceptron)."""

    # Cell lines of each group of comparisons; a comparison belongs to the cell line after the last
    # double underscore of its column name.
    groups: dict[str, list[str]] = field(default_factory=lambda: {"lncap": ["LNCaP", "C4-2"], "vcap": ["VCaP"]})
    hidden_layers: list[int] = field(default_factory=lambda: [8, 8])  # units per hidden layer
    alpha: float = 0.01  # L2 penalty
    max_iter: int = 500  # training epochs at most
    n_folds: int = 5  # chromosome groups; each is scored by networks trained on the others
    models_per_fold: int = 20  # networks averaged per chromosome group
    negative_ratio: int = 10  # unlabeled genes drawn per positive gene
    split_seeds: int = 5  # chromosome groupings averaged (seeds 0 .. split_seeds - 1)


@dataclass
class RelevanceParams:
    """Parameters of stage 4 (association with the regulator in tumors)."""

    regulator: str = "AR"  # gene whose mRNA level is the predictor
    pathology: str = "Adenocarcinoma"  # tumors with this PATHOLOGY_CLASSIFICATION are kept
    max_nepc_score: float = 0.4  # tumors with NEPC_POLYA_SCORE below this value are kept
    site_levels: list[str] = field(  # biopsy sites with their own indicator; others are the reference
        default_factory=lambda: ["Bone", "LN", "Liver", "Prostate"]
    )


@dataclass
class IntegrationParams:
    """Parameters of stage 5 (percentile product and permutation FDR)."""

    n_strata: int = 10  # expression-level groups within which percentiles are permuted
    n_permutations: int = 1000  # permutations of the three layers
    seed: int = 0  # seed of the permutations
    fdr_threshold: float = 0.05  # genes with an FDR below this value are selected


_SECTIONS = {
    "sites": SitesParams,
    "reach": ReachParams,
    "response": ResponseParams,
    "relevance": RelevanceParams,
    "integration": IntegrationParams,
}


@dataclass
class Config:
    """Paths and parameters of one run."""

    inputs: dict[str, Path]
    output_dir: Path
    alphagenome_dir: Path
    sites: SitesParams = field(default_factory=SitesParams)
    reach: ReachParams = field(default_factory=ReachParams)
    response: ResponseParams = field(default_factory=ResponseParams)
    relevance: RelevanceParams = field(default_factory=RelevanceParams)
    integration: IntegrationParams = field(default_factory=IntegrationParams)

    def input(self, key: str) -> Path:
        """Return the path of an input table, checking that it is configured and exists."""
        if key not in self.inputs:
            raise KeyError(f"The config file has no entry 'inputs: {key}:', which this stage needs.")
        path = self.inputs[key]
        if not path.exists():
            raise FileNotFoundError(f"Input '{key}' not found: {path}")
        return path

    # Files written by the stages, all inside ``output_dir``.
    @property
    def sites_table(self) -> Path:
        return self.output_dir / "sites.tsv"

    @property
    def reach_pairs(self) -> Path:
        return self.output_dir / "reach_pairs.tsv.gz"

    @property
    def reach_scores(self) -> Path:
        return self.output_dir / "reach_scores.tsv"

    @property
    def response_features(self) -> Path:
        return self.output_dir / "response_features.tsv"

    @property
    def response_scores(self) -> Path:
        return self.output_dir / "response_scores.tsv"

    @property
    def relevance_table(self) -> Path:
        return self.output_dir / "relevance.tsv"

    @property
    def ranking(self) -> Path:
        return self.output_dir / "arise_ranking.tsv"


def _coerce(value: Any, default: Any, name: str) -> Any:
    """Convert a YAML value to the type of the default of its parameter."""
    try:
        if isinstance(default, bool):
            return bool(value)
        if isinstance(default, int):
            if float(value) != int(float(value)):
                raise ValueError
            return int(float(value))
        if isinstance(default, float):
            return float(value)
        if isinstance(default, str):
            return str(value)
        if isinstance(default, list):
            return [type(default[0])(item) for item in value]
        if isinstance(default, dict):
            return {str(group): [str(item) for item in items] for group, items in value.items()}
    except (TypeError, ValueError, AttributeError):
        pass
    else:
        return value
    raise ValueError(f"Parameter '{name}': cannot read the value {value!r}.")


def _build_section(cls: type, values: dict[str, Any] | None, section: str) -> Any:
    """Create a parameter set from the entries of one section of the config file."""
    params = cls()
    known = {f.name for f in fields(cls)}
    for name, value in (values or {}).items():
        if name not in known:
            raise ValueError(
                f"Unknown parameter '{section}: {name}'. Parameters of this section: " + ", ".join(sorted(known))
            )
        setattr(params, name, _coerce(value, getattr(params, name), f"{section}: {name}"))
    return params


def load_config(path: str | Path) -> Config:
    """Read a YAML config file.

    Relative paths are resolved against the directory of the config file. ``alphagenome_dir``
    defaults to ``<output_dir>/alphagenome``.
    """
    path = Path(path).resolve()
    with open(path) as handle:
        raw = yaml.safe_load(handle) or {}
    if not isinstance(raw, dict):
        raise ValueError(f"{path}: the config file must be a YAML mapping.")
    allowed = {"inputs", "output_dir", "alphagenome_dir", *_SECTIONS}
    unknown = set(raw) - allowed
    if unknown:
        raise ValueError(
            f"Unknown entries in {path.name}: {', '.join(sorted(unknown))}. " f"Entries: {', '.join(sorted(allowed))}"
        )
    if "output_dir" not in raw:
        raise ValueError(f"{path.name}: 'output_dir' is required.")

    def resolve(value: str) -> Path:
        candidate = Path(str(value)).expanduser()
        return candidate if candidate.is_absolute() else (path.parent / candidate).resolve()

    inputs = raw.get("inputs") or {}
    unknown_inputs = set(inputs) - set(INPUT_KEYS)
    if unknown_inputs:
        raise ValueError(
            f"Unknown entries under 'inputs': {', '.join(sorted(unknown_inputs))}. " f"Entries: {', '.join(INPUT_KEYS)}"
        )
    output_dir = resolve(raw["output_dir"])
    alphagenome_dir = resolve(raw["alphagenome_dir"]) if raw.get("alphagenome_dir") else output_dir / "alphagenome"
    sections = {name: _build_section(cls, raw.get(name), name) for name, cls in _SECTIONS.items()}
    return Config(
        inputs={key: resolve(value) for key, value in inputs.items() if value is not None},
        output_dir=output_dir,
        alphagenome_dir=alphagenome_dir,
        **sections,
    )
