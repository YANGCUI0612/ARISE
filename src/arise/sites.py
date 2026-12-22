"""Stage 1. Regulatory sites and AlphaGenome perturbation.

Sites
    A site is a regulatory element that is accessible and bound by AR in LNCaP cells and whose
    midpoint lies inside an AR consensus peak. Every element has the weight

        w = [ATAC > its 75th percentile] x H3K27ac x max(0, AR - its 90th percentile)

    and elements with w > 0 inside a consensus peak are the sites.

Perturbation
    For every site, the bases of the element are replaced by a shuffled copy of themselves and
    AlphaGenome predicts the change in expression of every gene in the 1 Mb window centered on
    the site (RNA-seq output for LNCaP, gene-level log fold change, mean over the tracks).
    The results are written in chunks of 500 sites; chunks that exist are not computed again.

The AlphaGenome API key is read from the environment variable ``ALPHAGENOME_API_KEY``.
"""

from __future__ import annotations

import logging
import os
import random
import time
from collections.abc import Mapping
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any, Protocol

import numpy as np
import pandas as pd

from arise import io
from arise.config import Config, SitesParams

log = logging.getLogger(__name__)

API_KEY_VARIABLE = "ALPHAGENOME_API_KEY"
INSTALL_HINT = (
    "The AlphaGenome perturbation needs the packages alphagenome and twobitreader. "
    "Install them from the repository root: pip install -e '.[alphagenome]'"
)


# --------------------------------------------------------------------------------------------- sites
def element_weights(elements: pd.DataFrame, atac_quantile: float, ar_quantile: float) -> np.ndarray:
    """Weight of every element: H3K27ac x AR signal above its quantile, zero outside accessible chromatin.

    The quantiles are taken over all elements of the table.
    """
    accessible = (elements["atac"] > elements["atac"].quantile(atac_quantile)).values
    ar_above = np.clip(elements["ar"] - elements["ar"].quantile(ar_quantile), 0, None).values
    return accessible * elements["k27ac"].values * ar_above


def select_sites(
    elements: pd.DataFrame,
    peaks: pd.DataFrame,
    chromosomes: Mapping[str, int] | list[str],
    atac_quantile: float = 0.75,
    ar_quantile: float = 0.90,
) -> pd.DataFrame:
    """Select the AR sites among the regulatory elements.

    Parameters
    ----------
    elements
        Element table with columns ``chr``, ``s``, ``e``, ``mid``, ``atac``, ``k27ac``, ``ar``.
    peaks
        AR consensus peaks with columns ``chr``, ``s``, ``e``; peaks do not overlap each other.
    chromosomes
        Chromosomes to keep.
    atac_quantile, ar_quantile
        Quantiles of the ATAC gate and of the AR threshold.

    Returns
    -------
    The elements with positive weight whose midpoint lies inside a consensus peak, sorted by
    chromosome and start, numbered from 0 (index ``site``), with the weight in column ``w``.
    """
    elements = elements.copy()
    elements["w"] = element_weights(elements, atac_quantile, ar_quantile)
    candidates = elements[elements["w"] > 0].copy()
    in_peak = np.zeros(len(candidates), bool)
    for chrom, group in candidates.groupby("chr"):
        on_chrom = peaks[peaks["chr"] == chrom].sort_values("s")
        start, end = on_chrom["s"].values, on_chrom["e"].values
        if len(start) == 0:
            continue
        mid = group["mid"].values
        # the peak that starts last at or before the midpoint
        peak = np.clip(np.searchsorted(start, mid, "right") - 1, 0, len(start) - 1)
        in_peak[candidates.index.get_indexer(group.index)] = (mid >= start[peak]) & (mid <= end[peak])
    sites = candidates[in_peak & candidates["chr"].isin(list(chromosomes))]
    sites = sites.sort_values(["chr", "s"]).reset_index(drop=True)
    sites.index.name = "site"
    return sites


# -------------------------------------------------------------------------------------- perturbation
def shuffled_copy(sequence: str, site: int) -> str:
    """Return the bases of a site in random order. The site number seeds the shuffle."""
    bases = list(sequence)
    random.Random(int(site)).shuffle(bases)
    return "".join(bases)


def window_start(mid: int, chrom_size: int, window: int) -> int:
    """Start of the sequence window centered on a site, shifted where needed to stay inside the chromosome."""
    return min(max(mid - window // 2, 0), chrom_size - window)


class GeneEffectScorer(Protocol):
    """Predicts the effect of a sequence replacement on the expression of the genes in a window."""

    def gene_effects(self, chrom: str, start: int, end: int, position: int, reference: str, alternate: str) -> Any:
        """Return an AnnData-like object: ``X`` (genes x tracks) and ``obs`` with gene_id, gene_name, gene_type."""


class AlphaGenomeScorer:
    """Gene-level log fold change in RNA-seq signal predicted by AlphaGenome for one condition."""

    def __init__(self, api_key: str, condition: str, timeout: float):
        try:
            from alphagenome.data import genome
            from alphagenome.models.v2 import dna_client, variant_scorers
        except ImportError as error:
            raise ImportError(INSTALL_HINT) from error
        self._genome = genome
        self._condition = condition
        self._model = dna_client.create(api_key, timeout=timeout)
        self._scorer = variant_scorers.GeneMaskLFCScorer(
            requested_output=dna_client.OutputType.RNA_SEQ,
            aggregation_type=variant_scorers.AggregationType.DIFF_MEAN,
        )

    def gene_effects(self, chrom: str, start: int, end: int, position: int, reference: str, alternate: str) -> Any:
        """Score the replacement of ``reference`` by ``alternate`` at ``position`` (1-based) within ``[start, end)``."""
        interval = self._genome.Interval(chrom, start, end)
        variant = self._genome.Variant(chrom, position, reference, alternate)
        return self._model.score_variant(interval, variant, condition=self._condition, variant_scorers=[self._scorer])[
            0
        ]


def site_sequence(genome: Mapping[str, Any], row: pd.Series) -> str:
    """Reference sequence of a site, ``genome[chr][s:e]``, in upper case."""
    return genome[row.chr][int(row.s) : int(row.e)].upper()


def perturb_site(
    site: int,
    row: pd.Series,
    reference: str,
    chrom_sizes: Mapping[str, int],
    scorer: GeneEffectScorer,
    params: SitesParams,
) -> list[tuple]:
    """Scramble one site and return the predicted effect on every gene of its window.

    ``reference`` is the sequence of the site. Returns rows ``(site, gene_id, gene_name, gene_type,
    lfc)``; ``lfc`` is the mean over the RNA-seq tracks of the predicted log fold change (scrambled
    versus reference sequence). A site whose sequence contains N or is shorter than
    ``params.min_length`` gives one row with gene_id ``SKIP``; a site whose request fails
    ``params.attempts`` times gives one row with gene_id ``ERROR``. Both carry an empty ``lfc``.
    """
    if "N" in reference or len(reference) < params.min_length:
        return [(site, "SKIP", "N in sequence or sequence too short", "", np.nan)]
    alternate = shuffled_copy(reference, site)
    start = window_start(int(row.mid), chrom_sizes[row.chr], params.window)
    for attempt in range(params.attempts):
        try:
            scores = scorer.gene_effects(row.chr, start, start + params.window, int(row.s) + 1, reference, alternate)
            break
        except Exception as error:  # the request is repeated after a pause
            if attempt == params.attempts - 1:
                return [(site, "ERROR", str(error)[:100], "", np.nan)]
            time.sleep(5 * (attempt + 1))
    effect = np.asarray(scores.X).mean(axis=1)
    return [
        (site, gene_id, gene_name, gene_type, float(value))
        for gene_id, gene_name, gene_type, value in zip(
            scores.obs["gene_id"].values, scores.obs["gene_name"].values, scores.obs["gene_type"].values, effect
        )
    ]


def open_genome(path: str | Path) -> Any:
    """Open a genome in 2bit format; bases are read as ``genome[chromosome][start:end]``."""
    try:
        import twobitreader
    except ImportError as error:
        raise ImportError(INSTALL_HINT) from error
    return twobitreader.TwoBitFile(str(path))


def chunk_path(directory: Path, first_site: int) -> Path:
    """File that holds the results of the chunk starting at ``first_site``."""
    return directory / f"chunk_{first_site:05d}.tsv.gz"


def missing_chunks(directory: Path, n_sites: int, chunk_size: int) -> list[int]:
    """First site of every chunk that has no output file yet."""
    return [first for first in range(0, n_sites, chunk_size) if not chunk_path(directory, first).exists()]


def run_perturbation(
    sites: pd.DataFrame,
    genome: Mapping[str, Any],
    chrom_sizes: Mapping[str, int],
    scorer: GeneEffectScorer,
    directory: Path,
    params: SitesParams,
) -> None:
    """Perturb every site of the chunks that have no output file and write one file per chunk."""
    directory.mkdir(parents=True, exist_ok=True)
    started = time.time()
    done = 0
    for first in missing_chunks(directory, len(sites), params.chunk_size):
        numbers = range(first, min(first + params.chunk_size, len(sites)))
        # The sequences are read here, one after the other: the genome file has a single read position.
        jobs = [(site, sites.loc[site], site_sequence(genome, sites.loc[site])) for site in numbers]
        with ThreadPoolExecutor(params.workers) as pool:
            results = pool.map(lambda job: perturb_site(*job, chrom_sizes, scorer, params), jobs)
            rows = [row for result in results for row in result]
        path = chunk_path(directory, first)
        temporary = Path(str(path) + ".tmp")
        pd.DataFrame(rows, columns=list(io.CHUNK_COLUMNS)).to_csv(temporary, sep="\t", index=False, compression="gzip")
        os.replace(temporary, path)
        done += len(numbers)
        errors = sum(1 for row in rows if row[1] == "ERROR")
        message = "chunk %d done | this run %d sites in %.0f min | errors in chunk %d" % (
            first,
            done,
            (time.time() - started) / 60,
            errors,
        )
        log.info(message)
        with open(directory / "progress.log", "a") as handle:
            handle.write(time.strftime("%H:%M ") + message + "\n")


# ----------------------------------------------------------------------------------------- the stage
def run(cfg: Config) -> None:
    """Run stage 1: write the site table and the AlphaGenome results of every site."""
    params = cfg.sites
    elements = io.read_elements(cfg.input("elements"))
    peaks = io.read_peaks(cfg.input("ar_peaks"))
    chrom_sizes = io.read_chrom_sizes(cfg.input("chrom_sizes"))
    sites = select_sites(elements, peaks, chrom_sizes, params.atac_quantile, params.ar_quantile)
    log.info("elements %d | sites %d", len(elements), len(sites))
    if len(sites) == 0:
        raise ValueError("No element passes the site criteria.")

    cfg.output_dir.mkdir(parents=True, exist_ok=True)
    if cfg.sites_table.exists():
        stored = io.read_sites(cfg.sites_table)
        same = all(stored[column].tolist() == sites[column].tolist() for column in ("chr", "s", "e"))
        if not same:
            raise ValueError(
                f"{cfg.sites_table} holds a different set of sites. Site numbers link the site table to the "
                "AlphaGenome results, so a new set of sites needs a new output directory."
            )
    sites.to_csv(cfg.sites_table, sep="\t")

    missing = missing_chunks(cfg.alphagenome_dir, len(sites), params.chunk_size)
    if not missing:
        log.info("AlphaGenome results present for all %d sites in %s", len(sites), cfg.alphagenome_dir)
        return
    api_key = os.environ.get(API_KEY_VARIABLE)
    if not api_key:
        raise RuntimeError(
            f"{len(missing)} chunk(s) of sites have no AlphaGenome results in {cfg.alphagenome_dir}. "
            f"Set the environment variable {API_KEY_VARIABLE} to your AlphaGenome API key to compute them."
        )
    genome = open_genome(cfg.input("genome"))
    for chrom in sites["chr"].unique():
        if len(genome[chrom]) != chrom_sizes[chrom]:
            raise ValueError(f"{chrom}: the length in the chromosome size table differs from the genome sequence.")
        if chrom_sizes[chrom] < params.window:
            raise ValueError(f"{chrom} is shorter than the sequence window of {params.window} bp.")
    scorer = AlphaGenomeScorer(api_key, params.condition, params.timeout)
    log.info("AlphaGenome perturbation of %d chunk(s) of up to %d sites", len(missing), params.chunk_size)
    run_perturbation(sites, genome, chrom_sizes, scorer, cfg.alphagenome_dir, params)
