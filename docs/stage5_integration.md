# Stage 5. Integration: percentile product and permutation FDR

Command: `arise integrate --config CONFIG` · Module: `arise.integrate`

## What it does

**Percentiles.** Each layer is converted to a percentile among the `n` genes of the gene table:

```
percentile = (rank − 0.5) / n
```

`rank` is 1 for the lowest and `n` for the highest value of the layer; equal values share their
mean rank. A percentile close to 1 is the top of the layer.

**Score.** The ARISE score of a gene is the product of its three percentiles:

```
score = pct_reach × pct_response × pct_relevance
```

The three layers have equal weight, and a gene scores high only when it is high in all three.
Genes are ranked by decreasing score; genes with equal scores keep the order of the gene table.

**Permutation false discovery rate.**

1. The genes are divided into ten groups of equal size by `mean_expr` (expression strata).
2. In one permutation, the percentiles of each layer are shuffled within each stratum,
   independently for the three layers, and multiplied. This gives `n` null scores.
3. 1,000 permutations give the null distribution of the score.
4. For a gene with score `s`: `expected` is the number of null scores ≥ `s` divided by the
   number of permutations, `observed` is the number of genes with a score ≥ `s`, and
   `FDR = min(1, expected / observed)`.
5. The FDR is made monotone: each gene takes the smallest value among itself and all genes
   ranked below it.

Genes with an FDR below 0.05 are selected.

## Inputs

| Source | File | Used for |
|---|---|---|
| `inputs: genes` | Gene table | `gene`, `mean_expr` |
| `inputs: positives` | Positive gene set | Column `positive` of the output |
| Stage 2 | `<output_dir>/reach_scores.tsv` | `p_reach` |
| Stage 3 | `<output_dir>/response_scores.tsv` | `p_response` |
| Stage 4 | `<output_dir>/relevance.tsv` | `relevance_t` |

## Output

`<output_dir>/arise_ranking.tsv`: one row per gene, sorted by rank, written with five
significant digits.

| Column | Definition |
|---|---|
| `gene` | Gene symbol |
| `pct_reach` | Percentile of the Reach score |
| `pct_response` | Percentile of the Response score |
| `pct_relevance` | Percentile of the Relevance t statistic |
| `score` | Product of the three percentiles |
| `FDR` | Permutation false discovery rate |
| `rank` | Rank by score, 1 = highest |
| `p_reach` | Reach score (stage 2) |
| `p_response` | Response score (stage 3) |
| `relevance_t` | Relevance t statistic (stage 4) |
| `positive` | `True` for genes of the positive gene set |
| `selected` | `True` for genes with `FDR` below `fdr_threshold` |

## Parameters (`integration:` section)

| Parameter | Default | Meaning |
|---|---|---|
| `n_strata` | 10 | Expression strata within which percentiles are permuted |
| `n_permutations` | 1000 | Permutations |
| `seed` | 0 | Seed of the permutations (`numpy.random.default_rng`) |
| `fdr_threshold` | 0.05 | Genes with an FDR below this value are selected |

## Run time

About one second for 12,641 genes and 1,000 permutations.
