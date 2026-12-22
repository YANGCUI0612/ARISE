# Stage 2. Reach: gene–site pairs and set network

Command: `arise reach --config CONFIG` · Module: `arise.reach`

## What it does

**Gene–site pairs.** Every gene of the gene table is paired with every site on its chromosome
whose midpoint lies within 1 Mb of the transcription start site (TSS):
`−1,000,000 ≤ mid − TSS < 1,000,000`. A pair carries the distance, the measured ATAC, H3K27ac
and AR signal of the site, and the AlphaGenome log fold change of this gene for this site.
The AlphaGenome value is empty when AlphaGenome returned no value for the gene at that site,
which is the case for genes outside the 1 Mb sequence window (about 500 kb to either side of
the site). Genes of the AlphaGenome results that are not in the gene table are dropped; a gene
symbol listed under several gene identifiers at one site gets the mean of their values.

**Site inputs.** Each pair is described by six numbers:

| # | Input | Definition |
|---|---|---|
| 1 | Distance | log10(max(distance, 5 kb) / 5 kb) |
| 2 | AR | log(1 + AR signal) |
| 3 | ATAC | log(1 + ATAC signal) |
| 4 | H3K27ac | log(1 + H3K27ac signal) |
| 5 | Predicted drop in expression | sign(d) × √\|d\| with d = −lfc clipped to ±3; 0 without a prediction |
| 6 | Prediction available | 1 when the pair has an AlphaGenome value, else 0 |

Inputs 1 to 4 are standardized (mean 0, standard deviation 1 over all pairs); input 5 is divided
by its standard deviation.

**Set network.** The network reads the set of sites of a gene and returns one score
(122 parameters with the default sizes):

| Part | Layers | Role |
|---|---|---|
| Site encoder | 6 → 8 → 4, ReLU after each layer | Turns the inputs of one site into a vector of four non-negative numbers; shared by all sites |
| Site weight | 4 → 1, softplus | Positive weight of the site |
| Pooling | sum over the sites of the gene, then log(1 + x) | Four numbers per gene; zero for a gene without sites |
| Gene head | 4 → 4 (ReLU) → 1, sigmoid | Reach score between 0 and 1 |

**Training.** Positive-unlabeled bagging with chromosome hold-out (`arise.bagging`):

1. The chromosomes are sorted by name, shuffled and dealt into five groups. The genes of one
   group are scored only by networks trained on the other four groups.
2. For each group, 100 networks are trained. Each network sees all positive genes of the
   training chromosomes and its own random draw of ten times as many unlabeled genes, labeled 0.
3. A network is trained on its genes as one batch for 60 steps of Adam (learning rate 0.01,
   weight decay 0.01) on the binary cross-entropy, with weight 10 on the positive genes.
4. The scores of the held-out genes are averaged over the 100 networks.
5. Steps 1 to 4 are repeated for five split seeds (0 to 4) and averaged: 2,500 networks in total.

Random numbers: the generator of split seed `s` (`numpy.random.default_rng(s)`) shuffles the
chromosomes and then draws the unlabeled genes, group by group and network by network. Network
`m` of group `k` starts from `torch.manual_seed(1000·s + 100·k + m)`.

## Inputs

| Source | File | Used for |
|---|---|---|
| `inputs: genes` | Gene table | `gene`, `chr`, `tss` |
| `inputs: positives` | Positive gene set | Labels of the training |
| Stage 1 | `<output_dir>/sites.tsv` | Sites and their signals |
| Stage 1 | `<alphagenome_dir>/chunk_*.tsv.gz` | AlphaGenome log fold changes |

Every site needs an AlphaGenome prediction; the stage stops with the numbers of the sites that
lack one.

## Outputs

`<output_dir>/reach_pairs.tsv.gz`: one row per gene–site pair, sorted by gene and distance.

| Column | Definition |
|---|---|
| `gene` | Gene symbol |
| `site` | Site number |
| `offset` | Site midpoint minus TSS (bp) |
| `atac`, `k27ac`, `ar` | Signals of the site |
| `lfc` | AlphaGenome log fold change of the gene when the site is scrambled; empty outside the sequence window |
| `dist` | Absolute offset (bp) |

`<output_dir>/reach_scores.tsv`: one row per gene, in gene-table order.

| Column | Definition |
|---|---|
| `gene` | Gene symbol |
| `p_reach` | Reach score: mean over the split seeds of the held-out network scores |

Both tables are written with five significant digits. The network is trained on the pair table
as stored on disk.

## Parameters (`reach:` section)

| Parameter | Default | Meaning |
|---|---|---|
| `max_distance` | 1000000 | Sites within this distance of the TSS belong to a gene (bp) |
| `distance_floor` | 5000 | Distances below this value are set to it (bp) |
| `effect_clip` | 3.0 | Log fold changes are clipped to ± this value |
| `hidden_size` | 8 | Width of the hidden layer of the site encoder |
| `site_vector_size` | 4 | Length of the vector that describes one site |
| `epochs` | 60 | Full-batch training steps per network |
| `learning_rate` | 0.01 | Adam learning rate |
| `weight_decay` | 0.01 | Adam weight decay |
| `n_folds` | 5 | Chromosome groups |
| `models_per_fold` | 100 | Networks averaged per chromosome group |
| `negative_ratio` | 10 | Unlabeled genes drawn per positive gene; also the weight of the positive genes in the loss |
| `split_seeds` | 5 | Chromosome groupings averaged (seeds 0 to `split_seeds` − 1) |
| `threads` | 4 | CPU threads used by PyTorch |

The gene table needs at least `n_folds` chromosomes, and the training chromosomes of every
group need at least `negative_ratio` unlabeled genes per positive gene.

## Run time

About 5 minutes for the screen of the paper (12,641 genes, 2,500 networks).
