# Stage 3. Response: androgen response features and multilayer perceptron

Command: `arise response --config CONFIG` · Module: `arise.response`

## What it does

**Features.** The input is a table of log2 fold changes, androgen-treated versus untreated
cells, with one column per comparison. The comparisons are divided into groups of cell lines;
the default groups are the LNCaP lineage (LNCaP and C4-2) and VCaP. Every gene gets two features
per group:

| Feature | Definition |
|---|---|
| `<group>_med` | Median log2 fold change over the comparisons of the group |
| `<group>_up` | Fraction of the comparisons of the group with a log2 fold change above 0 |

With the default groups the features are `lncap_med`, `vcap_med`, `lncap_up`, `vcap_up`.
A gene that is absent from the contrast table gets 0 for every feature.

**Network.** A multilayer perceptron (scikit-learn `MLPClassifier`) with two hidden layers of
eight units, ReLU activations and an L2 penalty of 0.01 turns the features into the Response
score (4 → 8 → 8 → 1, 121 parameters). It is trained with Adam for at most 500 epochs.

**Training.** Positive-unlabeled bagging with chromosome hold-out, as in stage 2:

1. The chromosomes are sorted by name, shuffled and dealt into five groups. The genes of one
   group are scored only by networks trained on the other four groups.
2. The features are standardized with the mean and standard deviation of all genes of the
   training chromosomes.
3. For each group, 20 networks are trained. Each network sees all positive genes of the
   training chromosomes, each entered ten times, and its own random draw of ten times as many
   unlabeled genes as there are positive genes, labeled 0.
4. The scores of the held-out genes are averaged over the 20 networks.
5. Steps 1 to 4 are repeated for five split seeds (0 to 4) and averaged: 500 networks in total.

Random numbers: the generator of split seed `s` (`numpy.random.default_rng(s)`) shuffles the
chromosomes and then draws the unlabeled genes, group by group and network by network. Network
`m` of every group uses `random_state=m`.

## Inputs

| Source | File | Used for |
|---|---|---|
| `inputs: genes` | Gene table | `gene`, `chr` |
| `inputs: positives` | Positive gene set | Labels of the training |
| `inputs: contrasts` | Contrast table | log2 fold changes |

The contrast table has gene symbols in its first column and one column per comparison, named
`<study>__<cell line>`. The text after the last double underscore assigns the comparison to a
group. Columns of cell lines that belong to no group are not used.

## Outputs

`<output_dir>/response_features.tsv`: one row per gene, in gene-table order: `gene` and the
feature columns defined above.

`<output_dir>/response_scores.tsv`: one row per gene, in gene-table order.

| Column | Definition |
|---|---|
| `gene` | Gene symbol |
| `p_response` | Response score: mean over the split seeds of the held-out network scores |

The network is trained on the feature table as stored on disk.

## Parameters (`response:` section)

| Parameter | Default | Meaning |
|---|---|---|
| `groups` | `lncap: [LNCaP, C4-2]`, `vcap: [VCaP]` | Cell lines of each group of comparisons |
| `hidden_layers` | [8, 8] | Units per hidden layer |
| `alpha` | 0.01 | L2 penalty |
| `max_iter` | 500 | Training epochs at most |
| `n_folds` | 5 | Chromosome groups |
| `models_per_fold` | 20 | Networks averaged per chromosome group |
| `negative_ratio` | 10 | Unlabeled genes drawn per positive gene; also the number of times each positive gene is entered |
| `split_seeds` | 5 | Chromosome groupings averaged (seeds 0 to `split_seeds` − 1) |

## Run time

About 4 minutes for the screen of the paper (12,641 genes, 23 comparisons, 500 networks).
