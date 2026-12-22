# Inputs

All tables are tab-separated text; a file name ending in `.gz` is read as gzip. Each input is
named under `inputs:` in the config file ([config/example.yaml](../config/example.yaml)).
Relative paths are resolved against the directory of the config file. Columns that are not
listed here are ignored. Coordinates refer to one genome assembly throughout (hg38 in the
paper); `s` and `e` are the start and end of an interval as in BED files.

| Config entry | Content | Used by stage |
|---|---|---|
| `genes` | Gene table: the genes to rank | 2, 3, 4, 5 |
| `positives` | Positive gene set | 2, 3, 5 |
| `elements` | Regulatory elements with ATAC, H3K27ac and AR signal | 1 |
| `ar_peaks` | AR consensus peaks | 1 |
| `chrom_sizes` | Chromosome sizes | 1 |
| `genome` | Genome sequence, 2bit | 1 (AlphaGenome requests) |
| `contrasts` | log2 fold changes, androgen versus no androgen | 3 |
| `tumor_expression` | Tumor expression matrix | 4 |
| `tumor_samples` | Clinical sample table of the tumors | 4 |

Example files in exactly these formats: [demo/data](../demo/data).

## Gene table (`genes`)

One row per gene to be ranked. The rows define the gene universe of the screen: percentiles,
permutations and the training draws are taken over these genes.

| Column | Type | Definition |
|---|---|---|
| `gene` | text | Gene symbol; unique; the same symbols are used in all other tables |
| `chr` | text | Chromosome, named as in the element table (for example `chr7`) |
| `tss` | integer | Position of the transcription start site |
| `mean_expr` | number | Mean expression level of the gene, used to form the expression strata of the permutations; in the paper, the mean of log2(FPKM + 1) over the tumors |

No value may be missing. The regulator (AR) is not part of the table. The gene table needs at
least five chromosomes (`n_folds`).

The order of the rows is part of the input. The random draws of the networks and the
permutations refer to row numbers, so the same table in the same order gives the same result,
and all per-gene outputs except the final ranking follow this order.

## Positive gene set (`positives`)

Plain text, one gene symbol per line. Empty lines and lines starting with `#` are skipped.
Symbols that are not in the gene table are left out. The paper uses the MSigDB Hallmark androgen
response gene set. Both networks are trained on this set.

## Regulatory element table (`elements`)

One row per candidate regulatory element (in the paper: ENCODE candidate cis-regulatory
elements, 150 to 350 bp).

| Column | Type | Definition |
|---|---|---|
| `chr` | text | Chromosome |
| `s` | integer | Start of the element |
| `e` | integer | End of the element |
| `mid` | integer | Midpoint, `(s + e) // 2` |
| `atac` | number | ATAC-seq signal of the element in the cell line |
| `k27ac` | number | H3K27ac ChIP-seq signal |
| `ar` | number | AR ChIP-seq signal |

Signals are non-negative. In the paper each signal is the mean coverage of the element in one
experiment divided by the mean over all elements of that experiment, averaged over the
experiments of the assay, so that the mean over all elements is 1. The table contains all
elements, including those without signal: the thresholds of stage 1 are quantiles over the
whole table.

## AR consensus peaks (`ar_peaks`)

| Column | Type | Definition |
|---|---|---|
| `chr` | text | Chromosome |
| `s` | integer | Start of the peak |
| `e` | integer | End of the peak |

Peaks on one chromosome do not overlap each other. An element lies inside a peak when its
midpoint satisfies `s ≤ mid ≤ e`.

## Chromosome sizes (`chrom_sizes`)

Two columns without header: sequence name and length in bp, as in the UCSC `chrom.sizes` files.
Sequences whose name contains an underscore are left out.

## Genome sequence (`genome`)

Genome in UCSC 2bit format (for example `hg38.2bit`). It is opened only when stage 1 sends
requests to AlphaGenome; a run with stored AlphaGenome results does not need it.

## Contrast table (`contrasts`)

| Column | Type | Definition |
|---|---|---|
| first column | text | Gene symbol; unique; any header name |
| `<study>__<cell line>` | number | log2 fold change of the gene in one comparison: androgen-treated versus untreated samples of one study and cell line |

The text after the last double underscore is the cell line, which assigns the comparison to a
group (`response: groups` in the config). In the paper a comparison is the difference of the
mean log2(TPM + 1) of the treated samples and of the control samples. The table may contain
genes that are not in the gene table.

## Tumor expression matrix (`tumor_expression`)

cBioPortal expression file (for example `data_mrna_seq_fpkm_polya.txt`).

| Column | Type | Definition |
|---|---|---|
| `Hugo_Symbol` | text | Gene symbol |
| `Entrez_Gene_Id` | integer | Optional; ignored |
| one column per sample | number | Expression in FPKM; the column name is the sample identifier |

The matrix contains the regulator (AR) and every gene of the gene table.

## Clinical sample table (`tumor_samples`)

cBioPortal clinical sample file (`data_clinical_sample.txt`); lines starting with `#` are
comments.

| Column | Type | Definition |
|---|---|---|
| `SAMPLE_ID` | text | Sample identifier, as in the header of the expression matrix |
| `PATIENT_ID` | text | Patient identifier; one sample per patient is kept |
| `TISSUE_SITE` | text | Biopsy site; covariate of the regression |
| `PATHOLOGY_CLASSIFICATION` | text | Pathology; tumors with the value `Adenocarcinoma` are kept |
| `NEPC_POLYA_SCORE` | number | Neuroendocrine score; tumors below 0.4 are kept; empty counts as 0 |

## Stored AlphaGenome results (`alphagenome_dir`)

Optional top-level config entry (not under `inputs:`): the directory of the stage 1 result files
`chunk_NNNNN.tsv.gz` ([stage1_sites.md](stage1_sites.md)). It defaults to
`<output_dir>/alphagenome`. Point it to an existing directory to reuse the results of an earlier
run of the same sites.
