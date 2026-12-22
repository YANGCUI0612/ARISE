"""Stage 2. Reach: gene-site pairs and set network.

Pairs
    Every gene is paired with every AR site within 1 Mb of its transcription start site (TSS).
    A pair carries the distance, the measured AR, ATAC and H3K27ac signal of the site and the
    AlphaGenome prediction of the change in expression of the gene when the site is scrambled.

Set network
    A network that reads the set of sites of a gene. A shared encoder turns the six inputs of
    each site into a short vector, each vector gets a positive weight, the weighted vectors of
    all sites of the gene are summed, and a small head turns log(1 + sum) into the Reach score.
    The network is trained by positive-unlabeled bagging with chromosome hold-out
    (see :mod:`arise.bagging`).
"""

from __future__ import annotations

import glob
import logging
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from sklearn.metrics import roc_auc_score
from torch import nn

from arise import io
from arise.bagging import chromosome_folds, draw_training_set, training_genes
from arise.config import Config, ReachParams

log = logging.getLogger(__name__)

N_SITE_INPUTS = 6


# --------------------------------------------------------------------------------------------- pairs
def read_site_effects(directory: Path, n_sites: int, genes: pd.Series) -> pd.DataFrame:
    """Read the AlphaGenome results and return one predicted log fold change per site and gene.

    Genes outside the gene table are dropped. A gene name that occurs under several gene
    identifiers in the window of a site gets the mean of their values.

    Returns a table with columns ``site``, ``gene``, ``lfc``.
    """
    files = sorted(glob.glob(str(directory / "chunk_*.tsv.gz")))
    if not files:
        raise FileNotFoundError(f"No AlphaGenome results (chunk_*.tsv.gz) in {directory}. Run stage 1 first.")
    effects = pd.concat([pd.read_csv(file, sep="\t", usecols=["site", "gene_name", "lfc"]) for file in files])
    failed = effects.loc[effects["lfc"].isna(), "site"].unique()
    if len(failed):
        raise ValueError(
            f"{len(failed)} site(s) have no AlphaGenome prediction (rows marked SKIP or ERROR), for example site "
            f"{', '.join(map(str, failed[:5]))}. Delete the chunk files with ERROR rows and run stage 1 again; "
            "remove elements marked SKIP from the element table."
        )
    if effects["site"].nunique() != n_sites or effects["site"].max() >= n_sites:
        raise ValueError(
            f"The AlphaGenome results in {directory} cover {effects['site'].nunique()} sites; "
            f"the site table has {n_sites}."
        )
    effects = effects[effects["gene_name"].isin(genes)].groupby(["site", "gene_name"], as_index=False)["lfc"].mean()
    return effects.rename(columns={"gene_name": "gene"})


def build_pairs(genes: pd.DataFrame, sites: pd.DataFrame, effects: pd.DataFrame, max_distance: int) -> pd.DataFrame:
    """Pair every gene with the sites around its TSS.

    Parameters
    ----------
    genes
        Gene table (columns ``gene``, ``chr``, ``tss``).
    sites
        Site table indexed by site number (columns ``chr``, ``mid``, ``atac``, ``k27ac``, ``ar``).
    effects
        AlphaGenome predictions (columns ``site``, ``gene``, ``lfc``).
    max_distance
        A site belongs to a gene when ``-max_distance <= site midpoint - TSS < max_distance``.

    Returns
    -------
    One row per pair, sorted by gene and distance: ``gene``, ``site``, ``offset`` (site midpoint
    minus TSS), ``atac``, ``k27ac``, ``ar``, ``lfc`` (empty when the gene lies outside the
    AlphaGenome window of the site) and ``dist`` (absolute offset).
    """
    gene_names, site_numbers, offsets = [], [], []
    for chrom, group in genes.groupby("chr"):
        on_chrom = sites[sites["chr"] == chrom]
        order = np.argsort(on_chrom["mid"].values)
        mid = on_chrom["mid"].values[order]
        number = on_chrom.index.values[order]
        for gene, tss in zip(group["gene"], group["tss"].values):
            first, last = np.searchsorted(mid, [tss - max_distance, tss + max_distance])
            gene_names.append(np.repeat(gene, last - first))
            site_numbers.append(number[first:last])
            offsets.append((mid[first:last] - tss).astype(int))
    pairs = pd.DataFrame(
        {"gene": np.concatenate(gene_names), "site": np.concatenate(site_numbers), "offset": np.concatenate(offsets)}
    )
    pairs = pairs.merge(sites[["atac", "k27ac", "ar"]], left_on="site", right_index=True)
    pairs = pairs.merge(effects, on=["gene", "site"], how="left")
    pairs["dist"] = pairs["offset"].abs()
    return pairs.sort_values(["gene", "dist"]).reset_index(drop=True)


# ------------------------------------------------------------------------------------- network inputs
def site_inputs(pairs: pd.DataFrame, distance_floor: int, effect_clip: float) -> np.ndarray:
    """Turn the pair table into the six inputs of the set network (one row per pair).

    1. log10 of the distance to the TSS in units of ``distance_floor`` (shorter distances count as the floor)
    2. log(1 + AR signal)
    3. log(1 + ATAC signal)
    4. log(1 + H3K27ac signal)
    5. predicted drop in expression: signed square root of minus the AlphaGenome log fold change,
       clipped to +/- ``effect_clip``; 0 without a prediction
    6. 1 when the pair has an AlphaGenome prediction, else 0

    Inputs 1 to 4 are standardized over all pairs; input 5 is divided by its standard deviation.
    """
    drop = -pairs["lfc"].fillna(0).clip(-effect_clip, effect_clip)
    inputs = np.column_stack(
        [
            np.log10(np.maximum(pairs["dist"], distance_floor) / distance_floor),
            np.log1p(pairs["ar"]),
            np.log1p(pairs["atac"]),
            np.log1p(pairs["k27ac"]),
            np.sign(drop) * np.sqrt(np.abs(drop)),
            pairs["lfc"].notna().astype(float),
        ]
    )
    inputs[:, :4] = (inputs[:, :4] - inputs[:, :4].mean(0)) / inputs[:, :4].std(0)
    inputs[:, 4] /= inputs[:, 4].std()
    return inputs


class GeneSites:
    """Site inputs of all genes, stored so that the rows of any list of genes can be gathered.

    Parameters
    ----------
    inputs
        Site inputs, one row per pair, sorted by gene number.
    gene_number
        Row number in the gene table of the gene of every pair.
    n_genes
        Number of genes in the gene table.
    """

    def __init__(self, inputs: np.ndarray, gene_number: np.ndarray, n_genes: int):
        self.inputs = torch.tensor(inputs, dtype=torch.float32)
        self.count = np.bincount(gene_number, minlength=n_genes)
        self.start = np.r_[0, np.cumsum(self.count)[:-1]]

    def gather(self, genes: np.ndarray) -> tuple[torch.Tensor, torch.Tensor]:
        """Return the site inputs of a list of genes and, for every site, the position of its gene in the list."""
        if len(genes):
            rows = np.concatenate([np.arange(self.start[g], self.start[g] + self.count[g]) for g in genes])
        else:
            rows = np.zeros(0, int)
        segment = np.repeat(np.arange(len(genes)), self.count[genes])
        return self.inputs[torch.tensor(rows, dtype=torch.long)], torch.tensor(segment, dtype=torch.long)


# ---------------------------------------------------------------------------------------- set network
class SetNetwork(nn.Module):
    """Network over the set of AR sites of a gene.

    ``encoder`` maps the inputs of one site to a vector of ``site_vector_size`` non-negative numbers.
    ``site_weight`` gives each site a positive weight (softplus). The weighted vectors of the sites of a
    gene are summed, and ``head`` maps log(1 + sum) to one logit per gene. A gene without sites
    has a sum of zero.
    """

    def __init__(self, n_inputs: int = N_SITE_INPUTS, hidden_size: int = 8, site_vector_size: int = 4):
        super().__init__()
        self.encoder = nn.Sequential(
            nn.Linear(n_inputs, hidden_size), nn.ReLU(), nn.Linear(hidden_size, site_vector_size), nn.ReLU()
        )
        self.site_weight = nn.Linear(site_vector_size, 1)
        self.head = nn.Sequential(
            nn.Linear(site_vector_size, site_vector_size), nn.ReLU(), nn.Linear(site_vector_size, 1)
        )

    def forward(self, inputs: torch.Tensor, segment: torch.Tensor, n_genes: int) -> torch.Tensor:
        """Return one logit per gene.

        Parameters
        ----------
        inputs
            Site inputs, shape (sites, n_inputs).
        segment
            Position (0 .. n_genes - 1) of the gene of every site.
        n_genes
            Number of genes in the batch.
        """
        vectors = self.encoder(inputs)
        weighted = nn.functional.softplus(self.site_weight(vectors)) * vectors
        pooled = torch.zeros(n_genes, vectors.shape[1]).index_add_(0, segment, weighted)
        return self.head(torch.log1p(pooled)).squeeze(1)


def fit_set_network(
    data: GeneSites, genes: np.ndarray, labels: np.ndarray, seed: int, params: ReachParams
) -> SetNetwork:
    """Train one set network on a list of genes with labels (1 positive, 0 unlabeled).

    Full-batch Adam on the binary cross-entropy; positives carry the weight ``negative_ratio``.
    ``seed`` sets the initial parameters.
    """
    torch.manual_seed(seed)
    network = SetNetwork(N_SITE_INPUTS, params.hidden_size, params.site_vector_size)
    optimizer = torch.optim.Adam(network.parameters(), lr=params.learning_rate, weight_decay=params.weight_decay)
    inputs, segment = data.gather(genes)
    target = torch.tensor(labels, dtype=torch.float32)
    loss_function = nn.BCEWithLogitsLoss(pos_weight=torch.tensor(float(params.negative_ratio)))
    for _ in range(params.epochs):
        optimizer.zero_grad()
        loss_function(network(inputs, segment, len(genes)), target).backward()
        optimizer.step()
    return network


def score_set_network(network: SetNetwork, data: GeneSites, genes: np.ndarray) -> np.ndarray:
    """Return the score (sigmoid of the logit) of a list of genes."""
    inputs, segment = data.gather(genes)
    with torch.no_grad():
        return torch.sigmoid(network(inputs, segment, len(genes))).numpy()


def held_out_scores(
    data: GeneSites, positive: np.ndarray, chromosomes: list[str], seed: int, params: ReachParams
) -> np.ndarray:
    """Score every gene with networks that did not see its chromosome, for one chromosome grouping.

    The chromosomes are split into ``n_folds`` groups with the generator of ``seed``. For each group,
    ``models_per_fold`` networks are trained on the other groups, each on all positive genes and its
    own draw of unlabeled genes, and their scores of the held-out genes are averaged.
    Network number ``model`` of group ``fold`` starts from the seed ``seed * 1000 + fold * 100 + model``.
    """
    rng = np.random.default_rng(seed)
    fold = chromosome_folds(chromosomes, rng, params.n_folds)
    scores = np.zeros(len(positive))
    for held_out in range(params.n_folds):
        test = np.where(fold == held_out)[0]
        positives, unlabeled = training_genes(fold, positive, held_out, params.negative_ratio)
        for model in range(params.models_per_fold):
            genes, labels = draw_training_set(rng, positives, unlabeled, params.negative_ratio)
            network = fit_set_network(data, genes, labels, seed * 1000 + held_out * 100 + model, params)
            scores[test] += score_set_network(network, data, test) / params.models_per_fold
    return scores


def reach_scores(pairs: pd.DataFrame, genes: pd.DataFrame, positive: np.ndarray, params: ReachParams) -> np.ndarray:
    """Compute the Reach score of every gene from the pair table.

    Returns the held-out score of every gene for each split seed (genes x ``split_seeds``); the Reach
    score is the mean over the split seeds.
    """
    torch.set_num_threads(params.threads)
    gene_index = pd.Index(genes["gene"])
    pairs = pairs.copy()
    pairs["gene_number"] = gene_index.get_indexer(pairs["gene"])
    if (pairs["gene_number"] < 0).any():
        raise ValueError("The pair table holds genes that are not in the gene table. Run the stage again.")
    pairs = pairs.sort_values(["gene_number", "dist"]).reset_index(drop=True)
    data = GeneSites(
        site_inputs(pairs, params.distance_floor, params.effect_clip), pairs["gene_number"].values, len(genes)
    )
    chromosomes = list(genes["chr"])
    per_seed = []
    for seed in range(params.split_seeds):
        per_seed.append(held_out_scores(data, positive, chromosomes, seed, params))
        log.info("split seed %d of %d done", seed + 1, params.split_seeds)
    return np.column_stack(per_seed)


# ----------------------------------------------------------------------------------------- the stage
def run(cfg: Config) -> None:
    """Run stage 2: write the pair table and the Reach score of every gene."""
    params = cfg.reach
    genes = io.read_genes(cfg.input("genes"))
    positive = io.read_positives(cfg.input("positives"), genes["gene"])
    if not cfg.sites_table.exists():
        raise FileNotFoundError(f"{cfg.sites_table} not found. Run stage 1 first.")
    sites = io.read_sites(cfg.sites_table)

    effects = read_site_effects(cfg.alphagenome_dir, len(sites), genes["gene"])
    pairs = build_pairs(genes, sites, effects, params.max_distance)
    log.info(
        "gene-site pairs %d | with an AlphaGenome prediction %d | genes with at least one site %d of %d",
        len(pairs),
        int(pairs["lfc"].notna().sum()),
        pairs["gene"].nunique(),
        len(genes),
    )
    cfg.output_dir.mkdir(parents=True, exist_ok=True)
    pairs.to_csv(
        cfg.reach_pairs, sep="\t", index=False, float_format="%.5g", compression={"method": "gzip", "mtime": 0}
    )

    # The network is trained on the pair table as stored on disk.
    pairs = pd.read_csv(cfg.reach_pairs, sep="\t")
    log.info(
        "set network: %d positive genes | %d networks",
        int(positive.sum()),
        params.split_seeds * params.n_folds * params.models_per_fold,
    )
    per_seed = reach_scores(pairs, genes, positive, params)
    score = per_seed.mean(1)
    aucs = [roc_auc_score(positive, per_seed[:, j]) for j in range(per_seed.shape[1])]
    log.info(
        "held-out AUROC of the positive genes %.3f (split seeds %.3f-%.3f)",
        roc_auc_score(positive, score),
        min(aucs),
        max(aucs),
    )
    pd.DataFrame({"p_reach": score}, index=pd.Index(genes["gene"], name="gene")).to_csv(
        cfg.reach_scores, sep="\t", float_format="%.5g"
    )
    log.info("written %s", cfg.reach_scores)
