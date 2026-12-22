# Reproducing the screen of the paper

The screen of the paper ranks 12,641 genes with the default parameters of ARISE. This page
lists the public datasets behind each input, describes how the input tables are built from
them, and gives the command and the expected output.

## Public datasets

| Layer | Dataset | Source |
|---|---|---|
| Reach | Candidate cis-regulatory elements (cCREs), ENCODE registry V3, GRCh38 | `https://downloads.wenglab.org/V3/GRCh38-cCREs.bed` |
| Reach | 29 LNCaP experiments: 10 AR ChIP-seq, 10 H3K27ac ChIP-seq, 9 ATAC-seq (table below) | ChIP-Atlas, hg38: coverage `https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/<SRX>.bw`, peaks `https://chip-atlas.dbcls.jp/data/hg38/eachData/bed05/<SRX>.05.bed` |
| Reach | Human genome hg38: sequence and chromosome sizes | UCSC: `hg38.2bit`, `hg38.chrom.sizes` (`https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/`) |
| Reach | Sequence-to-function predictions | AlphaGenome 2 through the AlphaGenome API: Python client `alphagenome` 2.0.0, default model version (`ALL_FOLDS`), condition `EFO:0005726` (LNCaP) |
| Reach, Response | Positive gene set: Hallmark androgen response (101 genes, 95 in the gene table) | MSigDB, `HALLMARK_ANDROGEN_RESPONSE` |
| Response | RNA-seq of LNCaP, C4-2 and VCaP cells with and without androgen (R1881 or DHT): 23 comparisons, 156 samples (table below) | GEO; gene-level TPM from the CTPC collection of prostate cancer cell line transcriptomes |
| Relevance | SU2C/PCF metastatic castration-resistant prostate cancer, poly(A) RNA-seq | cBioPortal study `prad_su2c_2019`: `data_mrna_seq_fpkm_polya.txt`, `data_clinical_sample.txt` |
| All | Transcription start sites | UCSC hg38 `refGene` table |

### LNCaP experiments of the Reach layer

| Assay | GEO sample | SRA experiment |
|---|---|---|
| AR ChIP-seq | GSM4890931 | SRX9468654 |
| AR ChIP-seq | GSM4890929 | SRX9468652 |
| AR ChIP-seq | GSM699631 | SRX062358 |
| AR ChIP-seq | GSM1907200 | SRX1334492 |
| AR ChIP-seq | GSM353644 | SRX022570 |
| AR ChIP-seq | GSM2480803 | SRX2545040 |
| AR ChIP-seq | GSM3488491 | SRX5060888 |
| AR ChIP-seq | GSM3734767 | SRX5729948 |
| AR ChIP-seq | GSM1328169 | SRX471208 |
| AR ChIP-seq | GSM1586664 | SRX847034 |
| H3K27ac ChIP-seq | GSM1907213 | SRX1334505 |
| H3K27ac ChIP-seq | GSM1249448 | SRX367191 |
| H3K27ac ChIP-seq | GSM4486273 | SRX8142319 |
| H3K27ac ChIP-seq | GSM4486274 | SRX8142320 |
| H3K27ac ChIP-seq | GSM4890953 | SRX9468680 |
| H3K27ac ChIP-seq | GSM4890955 | SRX9468682 |
| H3K27ac ChIP-seq | GSM7029496 | SRX19295955 |
| H3K27ac ChIP-seq | GSM1902615 | SRX1308544 |
| H3K27ac ChIP-seq | GSM3323539 | SRX4518427 |
| H3K27ac ChIP-seq | GSM7767872 | SRX21691136 |
| ATAC-seq | GSM7893411 | SRX22512994 |
| ATAC-seq | GSM3763135 | SRX5824095 |
| ATAC-seq | GSM3763133 | SRX5824093 |
| ATAC-seq | GSM4486191 | SRX8147137 |
| ATAC-seq | GSM7300038 | SRX20232004 |
| ATAC-seq | GSM4983061 | SRX9711163 |
| ATAC-seq | GSM6632775 | SRX17866239 |
| ATAC-seq | GSM6632776 | SRX17866240 |
| ATAC-seq | GSM6234912 | SRX15676172 |

### Androgen comparisons of the Response layer

Each comparison contrasts androgen-treated (R1881 or DHT) with control samples of one study
and one cell line. The column name in the contrast table is `<GEO series>__<cell line>`.

| Comparison | GEO series | Cell line |
|---|---|---|
| `GSE116728__LNCaP` | GSE116728 | LNCaP |
| `GSE117180__LNCaP` | GSE117180 | LNCaP |
| `GSE117305GSE117306__LNCaP` | GSE117305, GSE117306 | LNCaP |
| `GSE117429GSE117431__LNCaP` | GSE117429, GSE117431 | LNCaP |
| `GSE119598__LNCaP` | GSE119598 | LNCaP |
| `GSE120660__LNCaP` | GSE120660 | LNCaP |
| `GSE120660__VCaP` | GSE120660 | VCaP |
| `GSE122572__VCaP` | GSE122572 | VCaP |
| `GSE123970__LNCaP` | GSE123970 | LNCaP |
| `GSE125245__LNCaP` | GSE125245 | LNCaP |
| `GSE135879__VCaP` | GSE135879 | VCaP |
| `GSE136272__LNCaP` | GSE136272 | LNCaP |
| `GSE136272__VCaP` | GSE136272 | VCaP |
| `GSE148397GSE148400__VCaP` | GSE148397, GSE148400 | VCaP |
| `GSE159606__LNCaP` | GSE159606 | LNCaP |
| `GSE172094__LNCaP` | GSE172094 | LNCaP |
| `GSE178820__C4-2` | GSE178820 | C4-2 |
| `GSE218556__LNCaP` | GSE218556 | LNCaP |
| `GSE43785GSE43791__LNCaP` | GSE43785, GSE43791 | LNCaP |
| `GSE64529GSE64530__LNCaP` | GSE64529, GSE64530 | LNCaP |
| `GSE83652GSE83653__VCaP` | GSE83652, GSE83653 | VCaP |
| `GSE89917GSE89939__LNCaP` | GSE89917, GSE89939 | LNCaP |
| `GSE89939GSE102183__LNCaP` | GSE89939, GSE102183 | LNCaP |

Seventeen comparisons belong to the LNCaP lineage (16 LNCaP, 1 C4-2) and six to VCaP.

## Input tables

The formats are described in [inputs.md](inputs.md).

| Input | Built from | Rule |
|---|---|---|
| `elements` | cCRE positions; ChIP-Atlas coverage files of the 29 experiments | Signal of an experiment at an element: mean coverage over the element, divided by the mean of that experiment over all elements. The experiments of an assay are averaged. All elements of the registry are kept. |
| `ar_peaks` | ChIP-Atlas peak calls (MACS2, q < 1e-5) of the ten AR experiments | Peaks on chromosomes 1 to 22 and X are pooled and overlapping peaks are merged; merged peaks found in at least two experiments are kept. |
| `chrom_sizes`, `genome` | UCSC hg38 | `hg38.chrom.sizes` and `hg38.2bit`, as downloaded. |
| `genes` | UCSC `refGene`; SU2C expression | The 12,641 genes of the ranking in Supplementary Table 2 of the paper. `tss`: RefSeq NM transcript with the longest genomic span; transcript start on the + strand, transcript end on the − strand. `mean_expr`: mean of log2(FPKM + 1) over the 203 tumors of stage 4. |
| `positives` | MSigDB | The genes of `HALLMARK_ANDROGEN_RESPONSE`, one per line. |
| `contrasts` | TPM values of the 156 samples | log2(TPM + 1); for each comparison, mean of the androgen-treated samples minus mean of the control samples. |
| `tumor_expression`, `tumor_samples` | cBioPortal `prad_su2c_2019` | `data_mrna_seq_fpkm_polya.txt` and `data_clinical_sample.txt`, as downloaded. |

The input tables of the paper are available from the authors on request.

## Run

[config/paper.yaml](../config/paper.yaml) is the config of the screen. It reads the input tables
from `data/` at the top of the repository and writes to `results/`.

```bash
pip install -e ".[alphagenome]"
export ALPHAGENOME_API_KEY=...      # your AlphaGenome API key
arise run --config config/paper.yaml
```

The AlphaGenome results of the paper were computed on 4 December 2026 with AlphaGenome 2: the
`alphagenome` client 2.0.0, module `alphagenome.models.v2`, and the default model version
(`ALL_FOLDS`, the model trained on all folds). To run stages 2 to 5 on stored AlphaGenome
results, set `alphagenome_dir` to the directory that holds the `chunk_*.tsv.gz` files; stage 1
then makes no request and needs neither the key nor the genome file.

## Expected output

| Quantity | Value |
|---|---|
| Sites (stage 1) | 36,931 |
| Positive genes in the gene table | 95 |
| Comparisons (stage 3) | 17 LNCaP lineage, 6 VCaP |
| Tumors (stage 4) | 203 |
| Genes selected at FDR < 0.05 (stage 5) | 50 |

The ranked gene list is Supplementary Table 2 of the paper. It was computed with the package
versions of `requirements-lock.txt`; with other versions of PyTorch the scores can differ in
the third decimal place.
