"""Generate the toy dataset of the demo.

All values are simulated with a fixed seed. The tables have the formats of the real inputs
(docs/inputs.md): 600 genes on 12 chromosomes of about 5 Mb, 24,000 regulatory elements,
24 androgen comparisons and 130 tumor samples. Stage 1 normally obtains the effect of scrambling
each site from the AlphaGenome API; here these values are simulated as well and stored in the
format of the stage 1 output, so the demo runs without an API key.

Forty-five genes are planted as AR targets: they have strong AR sites near their TSS whose
scrambling lowers their expression, they go up with androgen, and they follow AR mRNA in the
tumors. Thirty of them form the positive gene set (data/positives.txt); the other fifteen are
listed in data/planted_targets.txt and are not used by the pipeline. Three further groups of
twenty genes carry the signal of one layer only.

Run from the repository root:

    python demo/make_toy_data.py            # writes demo/data/
    python demo/make_toy_data.py --out DIR  # writes DIR/
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from arise.config import SitesParams
from arise.sites import chunk_path, select_sites, window_start

SEED = 2026
N_CHROMOSOMES = 12
GENES_PER_CHROMOSOME = 50
ELEMENTS_PER_CHROMOSOME = 2000
N_EXTRA_GENES = 40  # genes outside the gene table, present in the other tables
N_TARGETS = 45
N_POSITIVES = 30
N_SINGLE_LAYER = 20  # genes with the signal of one layer only, per layer
N_SAMPLES = 130
COMPARISONS = (
    [f"TOY{i:02d}__LNCaP" for i in range(1, 17)] + ["TOY17__C4-2"] + [f"TOY{i:02d}__VCaP" for i in range(18, 25)]
)
GZIP = {"method": "gzip", "mtime": 0}  # fixed time stamp: the same bytes on every run


def simulate(out: Path) -> None:
    """Write all toy input tables to ``out``."""
    rng = np.random.default_rng(SEED)
    out.mkdir(parents=True, exist_ok=True)
    params = SitesParams()

    # ------------------------------------------------------------------ chromosomes and genes
    chromosomes = [f"chr{i}" for i in range(1, N_CHROMOSOMES + 1)]
    chrom_sizes = {chrom: int(rng.integers(4_600_000, 5_400_000)) for chrom in chromosomes}
    with open(out / "chrom_sizes.tsv", "w") as handle:
        for chrom, size in chrom_sizes.items():
            handle.write(f"{chrom}\t{size}\n")
        handle.write("chrUn_TOY000001v1\t41000\n")

    n_genes = N_CHROMOSOMES * GENES_PER_CHROMOSOME
    gene_chrom = rng.permutation(np.repeat(chromosomes, GENES_PER_CHROMOSOME))
    genes = pd.DataFrame({"gene": [f"GENE{i:03d}" for i in range(1, n_genes + 1)], "chr": gene_chrom})
    genes["tss"] = [int(rng.integers(200_000, chrom_sizes[chrom] - 200_000)) for chrom in genes["chr"]]
    extra = pd.DataFrame({"gene": [f"XGENE{i:02d}" for i in range(1, N_EXTRA_GENES + 1)]})
    extra["chr"] = rng.choice(chromosomes, N_EXTRA_GENES)
    extra["tss"] = [int(rng.integers(200_000, chrom_sizes[chrom] - 200_000)) for chrom in extra["chr"]]

    roles = rng.permutation(n_genes)
    targets = np.sort(roles[:N_TARGETS])
    positives = np.sort(rng.choice(targets, N_POSITIVES, replace=False))
    reach_only = roles[N_TARGETS : N_TARGETS + N_SINGLE_LAYER]
    response_only = roles[N_TARGETS + N_SINGLE_LAYER : N_TARGETS + 2 * N_SINGLE_LAYER]
    relevance_only = roles[N_TARGETS + 2 * N_SINGLE_LAYER : N_TARGETS + 3 * N_SINGLE_LAYER]

    # ------------------------------------------------------------------ regulatory elements
    parts = []
    for chrom in chromosomes:
        bins = np.sort(rng.choice(chrom_sizes[chrom] // 400 - 2, ELEMENTS_PER_CHROMOSOME, replace=False)) + 1
        start = bins * 400 + rng.integers(0, 40, ELEMENTS_PER_CHROMOSOME)
        parts.append(
            pd.DataFrame({"chr": chrom, "s": start, "e": start + rng.integers(150, 351, ELEMENTS_PER_CHROMOSOME)})
        )
    elements = pd.concat(parts, ignore_index=True)
    n_elements = len(elements)
    elements["id"] = [f"TOYE{i:07d}" for i in range(1, n_elements + 1)]
    elements["mid"] = (elements["s"] + elements["e"]) // 2
    atac = rng.lognormal(-1.0, 0.5, n_elements)
    k27ac = rng.lognormal(-0.7, 0.4, n_elements)
    ar = rng.lognormal(-0.35, 0.3, n_elements)
    accessible = rng.random(n_elements) < 0.15
    bound = rng.random(n_elements) < 0.04

    # Elements near the genes with a Reach signal are strong AR sites that control the gene.
    control = {}  # (element row, gene) -> log fold change of the gene when the element is scrambled
    for gene in np.r_[targets, reach_only]:
        near = np.where(
            (elements["chr"].values == genes["chr"][gene])
            & (np.abs(elements["mid"].values - genes["tss"][gene]) < 150_000)
        )[0]
        for element in rng.choice(near, int(rng.integers(2, 5)), replace=False):
            bound[element] = accessible[element] = True
            ar[element] *= rng.uniform(2.0, 4.0)
            control[(int(element), int(gene))] = -rng.uniform(0.08, 0.6)
    accessible |= bound & (rng.random(n_elements) < 0.8)
    atac[accessible] *= rng.uniform(3, 20, accessible.sum())
    k27ac[accessible] *= rng.uniform(1.5, 8, accessible.sum())
    ar[bound] *= rng.uniform(4, 30, bound.sum())
    elements["atac"], elements["k27ac"], elements["ar"] = atac / atac.mean(), k27ac / k27ac.mean(), ar / ar.mean()
    elements.to_csv(out / "elements.tsv.gz", sep="\t", index=False, compression=GZIP)

    # ------------------------------------------------------------------ AR consensus peaks
    with_peak = np.where(bound & (rng.random(n_elements) < 0.92))[0]
    peaks = pd.DataFrame(
        {
            "chr": elements["chr"].values[with_peak],
            "s": elements["mid"].values[with_peak] - rng.integers(80, 200, len(with_peak)),
            "e": elements["mid"].values[with_peak] + rng.integers(80, 200, len(with_peak)),
        }
    )
    elsewhere = pd.DataFrame({"chr": rng.choice(chromosomes, 300)})
    elsewhere["s"] = [int(rng.integers(10_000, chrom_sizes[chrom] - 10_000)) for chrom in elsewhere["chr"]]
    elsewhere["e"] = elsewhere["s"] + rng.integers(150, 500, len(elsewhere))
    peaks = pd.concat([peaks, elsewhere], ignore_index=True).sort_values(["chr", "s"]).reset_index(drop=True)
    new_peak = (peaks["chr"] != peaks["chr"].shift()) | (
        peaks["s"] > peaks.groupby("chr")["e"].cummax().shift().fillna(-1)
    )
    peaks = (
        peaks.groupby(new_peak.cumsum())
        .agg(chr=("chr", "first"), s=("s", "min"), e=("e", "max"))
        .reset_index(drop=True)
    )
    peaks["n"] = rng.integers(2, 11, len(peaks))  # experiments with the peak
    peaks.to_csv(out / "ar_peaks.tsv.gz", sep="\t", index=False, compression=GZIP)

    # ------------------------------------------------------------------ simulated AlphaGenome results
    sites = select_sites(
        elements[["chr", "s", "e", "mid", "atac", "k27ac", "ar"]],
        peaks,
        chrom_sizes,
        params.atac_quantile,
        params.ar_quantile,
    )
    element_of = dict(zip(zip(elements["chr"], elements["s"]), range(n_elements)))
    annotated = pd.concat(
        [genes.assign(gene_type="protein_coding"), extra.assign(gene_type="lncRNA")], ignore_index=True
    )
    annotated["gene_id"] = [f"TOYG{i:011d}.{rng.integers(1, 15)}" for i in range(1, len(annotated) + 1)]
    twice = annotated.iloc[rng.choice(n_genes, 5, replace=False)].copy()  # gene names with two identifiers
    twice["gene_id"] = [f"TOYG{i:011d}.1" for i in range(len(annotated) + 1, len(annotated) + 6)]
    annotated = pd.concat([annotated, twice], ignore_index=True)
    table_row = dict(zip(genes["gene"], range(n_genes)))
    rows = []
    for site, row in sites.iterrows():
        start = window_start(int(row["mid"]), chrom_sizes[row["chr"]], params.window)
        inside = annotated[
            (annotated["chr"] == row["chr"]) & (annotated["tss"] >= start) & (annotated["tss"] < start + params.window)
        ]
        element = element_of[(row["chr"], row["s"])]
        effect = rng.normal(0, 0.004, len(inside))
        nearest = np.abs(inside["tss"].values - row["mid"]).argmin() if len(inside) else None
        if nearest is not None and rng.random() < 0.15:
            effect[nearest] = -rng.uniform(0.02, 0.1)
        for position, gene in enumerate(inside["gene"]):
            if (element, table_row.get(gene, -1)) in control:
                effect[position] = control[(element, table_row[gene])] * rng.uniform(0.9, 1.1)
        rows.append(
            pd.DataFrame(
                {
                    "site": site,
                    "gene_id": inside["gene_id"].values,
                    "gene_name": inside["gene"].values,
                    "gene_type": inside["gene_type"].values,
                    "lfc": effect,
                }
            )
        )
    results = pd.concat(rows, ignore_index=True)
    (out / "alphagenome").mkdir(exist_ok=True)
    for first in range(0, len(sites), params.chunk_size):
        chunk = results[(results["site"] >= first) & (results["site"] < first + params.chunk_size)]
        chunk.to_csv(chunk_path(out / "alphagenome", first), sep="\t", index=False, compression=GZIP)

    # ------------------------------------------------------------------ androgen comparisons
    names = list(genes["gene"]) + list(extra["gene"])
    n_all = len(names)
    lfc = rng.normal(0, 1, (n_all, len(COMPARISONS))) * rng.uniform(0.15, 0.4, len(COMPARISONS))
    induced = np.r_[targets, response_only]
    lfc[induced] += rng.uniform(0.6, 2.5, (len(induced), 1)) * rng.uniform(0.5, 1.2, len(COMPARISONS))
    repressed = rng.choice(np.setdiff1d(np.arange(n_genes), induced), 25, replace=False)
    lfc[repressed] -= rng.uniform(0.5, 1.5, (len(repressed), 1)) * rng.uniform(0.5, 1.2, len(COMPARISONS))
    silent = rng.choice(np.setdiff1d(np.arange(n_all), np.r_[induced, repressed]), 20, replace=False)
    lfc[silent] = 0.0  # genes that are not expressed in the cell lines
    contrasts = pd.DataFrame(lfc, index=pd.Index(names, name="feature_id"), columns=COMPARISONS)
    contrasts.sample(frac=1, random_state=SEED).to_csv(out / "contrasts.tsv.gz", sep="\t", compression=GZIP)

    # ------------------------------------------------------------------ tumor cohort
    n_patients = N_SAMPLES - 10  # ten patients have two samples
    patient = np.r_[np.arange(n_patients), rng.choice(n_patients, 10, replace=False)]
    samples = pd.DataFrame(
        {
            "SAMPLE_ID": [f"TOY_{p + 1:04d}_T{'2' if i >= n_patients else ''}" for i, p in enumerate(patient)],
            "PATIENT_ID": [f"TOY_{p + 1:04d}" for p in patient],
            "TISSUE_SITE": rng.choice(
                ["Bone", "LN", "Liver", "Prostate", "Other Soft tissue", "Lung"],
                N_SAMPLES,
                p=[0.34, 0.36, 0.12, 0.05, 0.09, 0.04],
            ),
            "PATHOLOGY_CLASSIFICATION": rng.choice(
                ["Adenocarcinoma", "Small cell", "Adenocarcinoma with NE features"], N_SAMPLES, p=[0.9, 0.05, 0.05]
            ),
            "NEPC_POLYA_SCORE": np.round(rng.beta(1.2, 8, N_SAMPLES), 4),
        }
    )
    samples.loc[rng.choice(N_SAMPLES, 6, replace=False), "NEPC_POLYA_SCORE"] = np.nan
    samples = samples.sample(frac=1, random_state=SEED).reset_index(drop=True)
    with open(out / "tumor_samples.txt", "w") as handle:
        handle.write(
            "#Sample Identifier\tPatient Identifier\tTissue Site\tPathology Classification\tNEPC Score (PolyA)\n"
        )
        handle.write(
            "#A unique sample identifier.\tIdentifier to uniquely specify a patient.\tTissue Site\t"
            "Pathology Classification\tNEPC Score (PolyA)\n"
        )
        handle.write("#STRING\tSTRING\tSTRING\tSTRING\tNUMBER\n")
        handle.write("#1\t1\t1\t1\t1\n")
        samples.to_csv(handle, sep="\t", index=False)

    regulator = rng.normal(6.0, 1.2, N_SAMPLES)  # log2(FPKM + 1) of AR
    site_level = pd.Categorical(samples["TISSUE_SITE"]).codes
    base = rng.gamma(4.0, 1.0, n_all) + 0.6
    slope = rng.normal(0, 0.06, n_all)
    slope[np.r_[targets, relevance_only]] = rng.uniform(0.3, 0.8, N_TARGETS + N_SINGLE_LAYER)
    site_effect = rng.normal(0, 0.25, (n_all, site_level.max() + 1))
    log_expression = (
        base[:, None]
        + slope[:, None] * (regulator - regulator.mean())
        + site_effect[:, site_level]
        + rng.normal(0, 0.55, (n_all, N_SAMPLES))
    )
    fpkm = pd.DataFrame(np.clip(2**log_expression - 1, 0, None), index=names, columns=samples["SAMPLE_ID"])
    fpkm.loc["AR"] = 2**regulator - 1
    fpkm = fpkm.sample(frac=1, random_state=SEED).round(6)
    fpkm.index.name = "Hugo_Symbol"
    fpkm.to_csv(out / "tumor_expression_fpkm.txt", sep="\t")

    # ------------------------------------------------------------------ gene table and gene sets
    genes["mean_expr"] = np.log2(fpkm.loc[genes["gene"]].values + 1).mean(axis=1)
    genes.to_csv(out / "genes.tsv", sep="\t", index=False)
    with open(out / "positives.txt", "w") as handle:
        handle.write("# Positive gene set of the toy dataset (three of the genes are not in the gene table)\n")
        handle.write("\n".join(sorted([*genes["gene"].values[positives], "XGENE03", "XGENE17", "XGENE29"])) + "\n")
    with open(out / "planted_targets.txt", "w") as handle:
        handle.write("# Planted AR targets that are not in the positive gene set (not an input of the pipeline)\n")
        handle.write("\n".join(genes["gene"].values[np.setdiff1d(targets, positives)]) + "\n")

    print(
        f"genes {n_genes} | elements {n_elements} | sites {len(sites)} | AlphaGenome rows {len(results)} | "
        f"comparisons {len(COMPARISONS)} | tumor samples {N_SAMPLES} | written to {out}"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Generate the toy dataset of the ARISE demo.")
    parser.add_argument("--out", default=Path(__file__).resolve().parent / "data", type=Path, help="output directory")
    simulate(parser.parse_args().out)
