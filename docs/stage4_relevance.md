# Stage 4. Relevance: association with AR mRNA in tumors

Command: `arise relevance --config CONFIG` · Module: `arise.relevance`

## What it does

**Tumors.** The stage reads the expression matrix and the clinical sample table of a cBioPortal
study and keeps:

1. samples that have expression data,
2. with `PATHOLOGY_CLASSIFICATION` equal to `Adenocarcinoma`,
3. with `NEPC_POLYA_SCORE` below 0.4 (a missing score counts as 0),
4. one sample per patient: of several samples of a patient, the one whose `SAMPLE_ID` sorts first.

**Expression values.** FPKM values are transformed to log2(FPKM + 1); negative values are set
to 0 first. Rows without a gene symbol are dropped, and of rows with the same symbol the first
is kept.

**Regression.** For every gene of the gene table, an ordinary least-squares fit over the tumors:

```
expression(gene) = b0 + b1 × expression(AR) + Σ c_k × [biopsy site = k] + error
```

with one indicator for each of the biopsy sites Bone, LN, Liver and Prostate (`TISSUE_SITE`);
tumors from all other sites form the reference group. The Relevance value of the gene is the
t statistic of `b1`: the coefficient divided by its standard error.

This layer has no model and does not use the positive gene set. The regulator itself (AR) must
not be in the gene table.

## Inputs

| Source | File | Used for |
|---|---|---|
| `inputs: genes` | Gene table | `gene` |
| `inputs: tumor_expression` | Expression matrix (cBioPortal format, FPKM) | Expression of every gene and of AR |
| `inputs: tumor_samples` | Clinical sample table (cBioPortal format) | Tumor selection and biopsy site |

Every gene of the gene table and the regulator must be present in the expression matrix.
Column definitions: [inputs.md](inputs.md).

## Output

`<output_dir>/relevance.tsv`: one row per gene, in gene-table order.

| Column | Definition |
|---|---|
| `gene` | Gene symbol |
| `relevance_t` | t statistic of the AR coefficient |

## Parameters (`relevance:` section)

| Parameter | Default | Meaning |
|---|---|---|
| `regulator` | `AR` | Gene whose mRNA level is the predictor |
| `pathology` | `Adenocarcinoma` | Value of `PATHOLOGY_CLASSIFICATION` of the tumors kept |
| `max_nepc_score` | 0.4 | Tumors with `NEPC_POLYA_SCORE` below this value are kept |
| `site_levels` | [Bone, LN, Liver, Prostate] | Biopsy sites with their own indicator; all others form the reference group |

## Run time

Less than one second for the screen of the paper (12,641 genes, 203 tumors).
