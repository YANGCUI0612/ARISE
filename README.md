<h1 align="center">
  <img src="assets/arise_icon.svg" height="72" align="absmiddle" alt=""> ARISE <img src="assets/blank.png" width="72" height="1" alt="">
</h1>

<p align="center">
  <b>Androgen Receptor Integrative Screening of Effectors</b><br>
  A three-layer screen that ranks human genes as targets of the androgen receptor (AR).
</p>

<p align="center">
  <img src="https://img.shields.io/badge/python-3.12%2B-3776AB?logo=python&logoColor=white" alt="Python 3.12+">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-green" alt="License: MIT"></a>
  <img src="https://img.shields.io/badge/version-1.0.0-informational" alt="Version 1.0.0">
</p>

<p align="center">
  <img src="assets/arise_workflow.png" width="860" alt="Workflow of ARISE: Reach, Response and Relevance layers, neural networks, rank aggregation and ranked genes">
</p>

ARISE scores every gene in three layers of evidence for regulation by AR and combines the three
scores into one ranked gene list with a permutation false discovery rate (FDR).

## Contents

- [Overview](#overview)
- [Repository layout](#repository-layout)
- [System requirements](#system-requirements)
- [Installation](#installation)
- [Demo](#demo)
- [Use on your own data](#use-on-your-own-data)
- [Reproducing the screen of the paper](#reproducing-the-screen-of-the-paper)
- [AlphaGenome](#alphagenome)
- [Tests](#tests) · [Documentation](#documentation) · [License](#license) · [Citation](#citation)

## Overview

### Three layers

| Layer | Question | Data | Score |
|---|---|---|---|
| ![Reach](https://img.shields.io/badge/Reach-1f8dd6?style=flat-square) | Do AR-bound regulatory elements control the gene? | AR ChIP-seq, ATAC-seq and H3K27ac ChIP-seq of LNCaP cells; AlphaGenome 2 in silico perturbation of every AR site | Set network over all AR sites within 1 Mb of the transcription start site |
| ![Response](https://img.shields.io/badge/Response-17b3a3?style=flat-square) | Does the gene go up when cells are treated with androgen? | Transcriptomes of prostate cancer cell lines with and without androgen | Multilayer perceptron on the response features of the gene |
| ![Relevance](https://img.shields.io/badge/Relevance-f28e1c?style=flat-square) | Does the gene follow AR in tumors? | Transcriptomes of metastatic castration-resistant prostate tumors (SU2C) | t statistic of AR mRNA in a regression with biopsy site as covariate |

Both neural networks are trained on a positive gene set (in the paper, the Hallmark androgen
response genes) by positive-unlabeled bagging. Every gene is scored only by networks trained
without the genes of its chromosome.

### Integration

Each layer is converted to a percentile among all genes. The ARISE score is the product of the
three percentiles, so a gene ranks high only when it is high in all three layers. Permutations
of the percentiles within groups of similar expression level give the FDR; genes with an FDR
below 0.05 are selected. In the paper the screen covers 12,641 genes and selects 50.

### Five stages

Each stage is a sub-command of `arise` and a module of the package.

| Stage | Command | Computes | Documentation |
|:-:|---|---|---|
| 1 | `arise sites` | AR sites; AlphaGenome 2 prediction of the effect of scrambling each site on the genes around it | [stage1_sites.md](docs/stage1_sites.md) |
| 2 | `arise reach` | Gene–site pairs; Reach score from the set network | [stage2_reach.md](docs/stage2_reach.md) |
| 3 | `arise response` | Response features; Response score from the multilayer perceptron | [stage3_response.md](docs/stage3_response.md) |
| 4 | `arise relevance` | Relevance t statistic | [stage4_relevance.md](docs/stage4_relevance.md) |
| 5 | `arise integrate` | Product of the three percentiles, permutation FDR, ranked gene list | [stage5_integration.md](docs/stage5_integration.md) |
| 1–5 | `arise run` | Stages 1 to 5 in order | |

## Repository layout

```
ARISE/
├── src/arise/              Python package
│   ├── cli.py              command-line interface (arise <stage> --config ...)
│   ├── config.py           config file, parameters and their defaults
│   ├── io.py               readers of the input tables, format validation
│   ├── bagging.py          chromosome folds and training draws shared by both networks
│   ├── sites.py            stage 1: regulatory sites and AlphaGenome perturbation
│   ├── reach.py            stage 2: gene–site pairs and set network
│   ├── response.py         stage 3: response features and multilayer perceptron
│   ├── relevance.py        stage 4: regression on AR mRNA in tumors
│   └── integrate.py        stage 5: product of the three percentiles and permutation FDR
├── config/
│   ├── example.yaml        config template with every parameter and its default
│   └── paper.yaml          config of the screen of the paper
├── demo/
│   ├── make_toy_data.py    generator of the toy dataset (fixed seed)
│   ├── data/               toy dataset: simulated values in the formats of the real inputs
│   ├── config.yaml         config of the demo run
│   └── expected/           expected output of the demo
├── docs/                   one page per stage, inputs, outputs, reproduction of the paper screen
├── tests/                  pytest tests
├── assets/                 logo and workflow schematic
├── pyproject.toml          package metadata and dependencies
├── environment.yml         conda environment with the tested versions
├── requirements-lock.txt   every package of the tested environment, with its version
├── CITATION.cff
└── LICENSE
```

## System requirements

| Requirement | Specification |
|---|---|
| Operating system | Pure Python, no operating-system-specific code; tested on macOS. |
| Python | 3.12 or later |
| Hardware | Desktop or laptop computer; no GPU. |
| Network | Internet access and an AlphaGenome API key for stage 1 when it sends requests |

**Packages.** NumPy, pandas, scikit-learn, PyTorch and PyYAML; `alphagenome` and `twobitreader`
for stage 1. `pyproject.toml` fixes their versions, and `requirements-lock.txt` lists every
package of the tested environment.

## Installation

With conda, which installs Python 3.12 and the tested package versions:

```bash
git clone https://github.com/YANGCUI0612/ARISE.git
cd ARISE
conda env create -f environment.yml
conda activate arise
arise --version
```

With pip, in any Python 3.12 environment:

```bash
pip install -e .                  # ARISE and its dependencies
pip install -e ".[test]"          # adds pytest
pip install -e ".[alphagenome]"   # adds alphagenome and twobitreader for stage 1
```

**Typical install time:** about 5 minutes on a desktop computer, most of it the download of
PyTorch.

## Demo

The demo runs all five stages on a toy dataset of 600 genes in [demo/data](demo/data). All
values are simulated by [demo/make_toy_data.py](demo/make_toy_data.py) with a fixed seed and
stored in the formats of the real inputs. The AlphaGenome results of stage 1 are simulated as
well, so the demo needs no API key and no download.

```bash
arise run --config demo/config.yaml
```

| | |
|---|---|
| **Run time** | about 1 minute |
| **Output** | `demo/results/arise_ranking.tsv`, the ranked gene list, and the per-stage tables ([outputs.md](docs/outputs.md)) |
| **Log** | per stage: 917 sites, 17,302 gene–site pairs, 105 tumors, 45 genes selected |
| **Expected ranking** | [demo/expected/arise_ranking.tsv](demo/expected/arise_ranking.tsv) |

First rows of the expected ranking:

| gene | pct_reach | pct_response | pct_relevance | score | FDR | rank | p_reach | p_response | relevance_t | positive | selected |
|---|---|---|---|---|---|---|---|---|---|---|---|
| GENE063 | 0.9975 | 0.98083 | 0.99083 | 0.96941 | 0.0036667 | 1 | 0.90714 | 0.9596 | 17.263 | True | True |
| GENE041 | 0.97417 | 0.99583 | 0.99583 | 0.96607 | 0.0036667 | 2 | 0.86921 | 0.97071 | 17.502 | False | True |
| GENE547 | 0.98583 | 0.9975 | 0.97917 | 0.96288 | 0.0036667 | 3 | 0.87719 | 0.97301 | 16.203 | True | True |

The toy dataset contains 45 planted AR targets: genes with strong AR sites whose scrambling
lowers their expression, induction by androgen and correlation with AR in the tumors. Thirty of
them form the positive gene set (`demo/data/positives.txt`); the other fifteen are listed in
`demo/data/planted_targets.txt` and are unknown to the pipeline. The run selects 45 genes at
FDR < 0.05: the 30 positive genes and the 15 other planted targets. Genes that carry the signal
of one layer only are not selected.

On the tested system, with the package versions fixed in `pyproject.toml`, the ranking is
identical to the expected file:

```bash
diff demo/results/arise_ranking.tsv demo/expected/arise_ranking.tsv
```

With other versions of PyTorch the Reach scores can differ in the third decimal place, which
changes the order of genes with nearly equal scores.

The demo config uses 500 set networks instead of the default 2,500 to keep the run short; all
other parameters are the defaults.

## Use on your own data

**1. Inputs.** [docs/inputs.md](docs/inputs.md) defines every table; the files in
[demo/data](demo/data) are examples of every format.

| Config entry | Content | Stage |
|---|---|:-:|
| `genes` | Gene table: the genes to rank | 2–5 |
| `positives` | Positive gene set | 2, 3, 5 |
| `elements` | Regulatory elements with ATAC, H3K27ac and AR signal | 1 |
| `ar_peaks` | AR consensus peaks | 1 |
| `chrom_sizes` | Chromosome sizes | 1 |
| `genome` | Genome sequence, 2bit | 1 |
| `contrasts` | log2 fold changes, androgen versus no androgen | 3 |
| `tumor_expression` | Tumor expression matrix | 4 |
| `tumor_samples` | Clinical sample table of the tumors | 4 |

**2. Configuration.** Copy [config/example.yaml](config/example.yaml), set the paths and change
the parameters that differ from the defaults. Paths are relative to the config file. The
regulator (`relevance: regulator`), the AlphaGenome condition (`sites: condition`) and the
cell-line groups of the Response layer (`response: groups`) are parameters of the config file.

**3. AlphaGenome key** for stage 1:

```bash
export ALPHAGENOME_API_KEY=...
```

**4. Run** all stages, or one stage at a time:

```bash
arise run --config my_run.yaml
```

```bash
arise sites     --config my_run.yaml
arise reach     --config my_run.yaml
arise response  --config my_run.yaml
arise relevance --config my_run.yaml
arise integrate --config my_run.yaml
```

Stage 1 writes the AlphaGenome results in chunks of 500 sites and skips chunks that are already
present, so an interrupted run continues where it stopped.

**5. Outputs** in `output_dir` ([docs/outputs.md](docs/outputs.md)):

| File | Stage | Content |
|---|:-:|---|
| `arise_ranking.tsv` | 5 | One row per gene: three percentiles, score, FDR, rank, `selected` flag |
| `sites.tsv` | 1 | AR sites and their signals |
| `alphagenome/chunk_NNNNN.tsv.gz` | 1 | AlphaGenome log fold changes, 500 sites per file |
| `reach_pairs.tsv.gz`, `reach_scores.tsv` | 2 | Gene–site pairs; Reach score |
| `response_features.tsv`, `response_scores.tsv` | 3 | Response features; Response score |
| `relevance.tsv` | 4 | Relevance t statistic |

## Reproducing the screen of the paper

[docs/reproduce_paper.md](docs/reproduce_paper.md) lists the public datasets, describes how the
input tables are built from them and gives the expected output.
[config/paper.yaml](config/paper.yaml) is the config of the screen. The input tables are built
as described there, or are available from the authors on request.

```bash
pip install -e ".[alphagenome]"
export ALPHAGENOME_API_KEY=...
arise run --config config/paper.yaml
```

## AlphaGenome

Stage 1 uses AlphaGenome 2 through the AlphaGenome API: module `alphagenome.models.v2` of the
Python client `alphagenome` 2.0.0 with the default model version (`ALL_FOLDS`, the model trained
on all folds).

- AlphaGenome 2: Gayoso A, et al. AlphaGenome 2 predicts regulatory activity and variant effects
  across cell states. bioRxiv 2026. doi:[10.64898/2026.11.11.765857](https://doi.org/10.64898/2026.11.11.765857)
- AlphaGenome: Avsec Ž, et al. Advancing regulatory variant effect prediction with AlphaGenome.
  Nature 2026;649:1206–1218. doi:[10.1038/s41586-025-10014-0](https://doi.org/10.1038/s41586-025-10014-0)

The API is called with your own API key, which is read from the environment variable
`ALPHAGENOME_API_KEY`; keys are personal and are not shared. Use of the API is governed
by the [AlphaGenome Services Additional Terms of Service](https://deepmind.google.com/science/alphagenome/terms).
AlphaGenome outputs and results derived from them are subject to the
[AlphaGenome Output Terms of Use](https://deepmind.google.com/science/alphagenome/output-terms).

## Tests

```bash
pip install -e ".[test]"
pytest
```

The tests cover the percentile product, the permutation FDR, the forward pass of the set
network, the site selection, the regression, the validation of the inputs and of the config
file, and the demo as an end-to-end run. They take about 1 minute.

## Documentation

| Page | Content |
|---|---|
| [docs/stage1_sites.md](docs/stage1_sites.md) | Stage 1: regulatory sites and AlphaGenome perturbation |
| [docs/stage2_reach.md](docs/stage2_reach.md) | Stage 2: gene–site pairs and set network |
| [docs/stage3_response.md](docs/stage3_response.md) | Stage 3: response features and multilayer perceptron |
| [docs/stage4_relevance.md](docs/stage4_relevance.md) | Stage 4: association with AR mRNA in tumors |
| [docs/stage5_integration.md](docs/stage5_integration.md) | Stage 5: product of the three percentiles and permutation FDR |
| [docs/inputs.md](docs/inputs.md) | Input tables and their columns |
| [docs/outputs.md](docs/outputs.md) | Output tables and their columns |
| [docs/reproduce_paper.md](docs/reproduce_paper.md) | Public datasets, input tables and command of the paper screen |

## License

MIT License, Copyright (c) 2026 Mu Lab, Yale University. See [LICENSE](LICENSE).

## Citation

If you use ARISE, please cite:

> _Reference of the paper: to be added on publication._

Citation metadata: [CITATION.cff](CITATION.cff).
