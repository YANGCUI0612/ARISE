# Outputs

Every stage writes tab-separated tables to `output_dir`. The result of the screen is
`arise_ranking.tsv`; the other files are the per-stage tables it is built from.

| File | Written by | Rows | Content |
|---|---|---|---|
| `arise_ranking.tsv` | stage 5 | genes, sorted by rank | Ranked gene list with percentiles, score and FDR |
| `sites.tsv` | stage 1 | sites | AR sites and their signals |
| `alphagenome/chunk_NNNNN.tsv.gz` | stage 1 | site × gene in the sequence window | AlphaGenome log fold changes, 500 sites per file |
| `alphagenome/progress.log` | stage 1 | finished chunks | Progress of the AlphaGenome requests |
| `reach_pairs.tsv.gz` | stage 2 | gene–site pairs | Sites within 1 Mb of each TSS with their inputs |
| `reach_scores.tsv` | stage 2 | genes, gene-table order | Reach score |
| `response_features.tsv` | stage 3 | genes, gene-table order | Response features |
| `response_scores.tsv` | stage 3 | genes, gene-table order | Response score |
| `relevance.tsv` | stage 4 | genes, gene-table order | Relevance t statistic |

The AlphaGenome files are written to `alphagenome_dir`, which defaults to
`<output_dir>/alphagenome`.

## Ranked gene list: `arise_ranking.tsv`

One row per gene of the gene table, best gene first.

| Column | Definition |
|---|---|
| `gene` | Gene symbol |
| `pct_reach` | Percentile of the gene in the Reach layer, (rank − 0.5) / number of genes; 1 = top |
| `pct_response` | Percentile in the Response layer |
| `pct_relevance` | Percentile in the Relevance layer |
| `score` | ARISE score: `pct_reach × pct_response × pct_relevance` |
| `FDR` | Permutation false discovery rate at the score of the gene |
| `rank` | Rank by score; 1 = highest score |
| `p_reach` | Reach score: output of the set network, between 0 and 1 |
| `p_response` | Response score: output of the multilayer perceptron, between 0 and 1 |
| `relevance_t` | t statistic of the AR coefficient in the tumor regression |
| `positive` | `True` for genes of the positive gene set |
| `selected` | `True` for genes with `FDR` below the threshold (0.05) |

The score orders the genes; the FDR column gives the cutoff. Numbers are written with five
significant digits.

## Per-stage tables

| File | Columns | Definitions |
|---|---|---|
| `sites.tsv` | `site`, `chr`, `s`, `e`, `mid`, `atac`, `k27ac`, `ar`, `w` | [stage1_sites.md](stage1_sites.md) |
| `alphagenome/chunk_NNNNN.tsv.gz` | `site`, `gene_id`, `gene_name`, `gene_type`, `lfc` | [stage1_sites.md](stage1_sites.md) |
| `reach_pairs.tsv.gz` | `gene`, `site`, `offset`, `atac`, `k27ac`, `ar`, `lfc`, `dist` | [stage2_reach.md](stage2_reach.md) |
| `reach_scores.tsv` | `gene`, `p_reach` | [stage2_reach.md](stage2_reach.md) |
| `response_features.tsv` | `gene`, `<group>_med` and `<group>_up` for every group | [stage3_response.md](stage3_response.md) |
| `response_scores.tsv` | `gene`, `p_response` | [stage3_response.md](stage3_response.md) |
| `relevance.tsv` | `gene`, `relevance_t` | [stage4_relevance.md](stage4_relevance.md) |

## Running stages separately

A stage reads the tables of the earlier stages from `output_dir`, so stages can be run one at a
time and repeated. Stages 2, 3 and 4 are independent of each other; stage 5 needs all three.

```bash
arise sites     --config CONFIG
arise reach     --config CONFIG
arise response  --config CONFIG
arise relevance --config CONFIG
arise integrate --config CONFIG
```

Two runs with the same inputs, parameters, package versions and machine write identical tables.
