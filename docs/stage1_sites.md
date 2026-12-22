# Stage 1. Regulatory sites and AlphaGenome perturbation

Command: `arise sites --config CONFIG` · Module: `arise.sites`

## What it does

**Site selection.** A site is a regulatory element that is accessible and bound by AR, and whose
midpoint lies inside an AR consensus peak. Every element of the element table gets the weight

```
w = [ATAC > q75(ATAC)] × H3K27ac × max(0, AR − q90(AR))
```

where `q75` and `q90` are the 75th and 90th percentiles over all elements of the table. Elements
with `w > 0` whose midpoint lies inside a consensus peak (`s ≤ mid ≤ e`) are the sites. Sites on
sequences that are absent from the chromosome size table, or whose name contains an underscore,
are dropped. Sites are sorted by chromosome name and start and numbered from 0.

**In silico perturbation.** For every site:

1. The reference sequence of the site, `genome[chr][s:e]`, is read from the 2bit file.
2. The alternate sequence is the same bases in random order (Python `random.Random(site).shuffle`,
   seeded with the site number), so base composition and length are unchanged.
3. The sequence window is 1,048,576 bp long and centered on the site midpoint; near a chromosome
   end it is shifted to stay inside the chromosome.
4. AlphaGenome 2 scores the replacement of the reference by the alternate sequence within the
   window: `score_variant` with the scorer `GeneMaskLFCScorer(requested_output=RNA_SEQ,
   aggregation_type=DIFF_MEAN)` and the condition `EFO:0005726` (LNCaP).
5. For every gene in the window, the predicted log fold change (alternate versus reference) is
   averaged over the RNA-seq tracks of the condition.

Results are written in chunks of 500 sites. A chunk whose file exists is not computed again, so
an interrupted run continues where it stopped. When every chunk file is present, the stage
selects the sites and makes no request.

A site whose sequence contains `N` or is shorter than 20 bp is recorded with `gene_id` `SKIP`.
A request that fails six times in a row (with pauses of 5, 10, 15, 20 and 25 s) is recorded
with `gene_id` `ERROR`. Stage 2 requires a prediction for every site: delete chunk files that
contain `ERROR` rows and run the stage again; remove elements marked `SKIP` from the element table.

## AlphaGenome API

This stage uses AlphaGenome 2: module `alphagenome.models.v2` of the Python client `alphagenome`
2.0.0 with the default model version (`ALL_FOLDS`, the model trained on all folds). It calls the
AlphaGenome API with your own API key, which is read from the environment
variable `ALPHAGENOME_API_KEY`; keys are personal and are not shared. Use of the API is governed
by the [AlphaGenome Services Additional Terms of Service](https://deepmind.google.com/science/alphagenome/terms).
AlphaGenome outputs and results derived from them are subject to the
[AlphaGenome Output Terms of Use](https://deepmind.google.com/science/alphagenome/output-terms).

```bash
pip install -e ".[alphagenome]"          # alphagenome and twobitreader
export ALPHAGENOME_API_KEY=...           # your key
arise sites --config CONFIG
```

## Inputs

| Config entry | File | Columns used |
|---|---|---|
| `inputs: elements` | Regulatory element table | `chr`, `s`, `e`, `mid`, `atac`, `k27ac`, `ar` |
| `inputs: ar_peaks` | AR consensus peaks | `chr`, `s`, `e` |
| `inputs: chrom_sizes` | Chromosome sizes | name, length (no header) |
| `inputs: genome` | Genome sequence in 2bit format | read only when a request is made |

Column definitions: [inputs.md](inputs.md).

## Outputs

| File | Content |
|---|---|
| `<output_dir>/sites.tsv` | One row per site |
| `<alphagenome_dir>/chunk_NNNNN.tsv.gz` | AlphaGenome results of sites NNNNN to NNNNN + 499 |
| `<alphagenome_dir>/progress.log` | One line per finished chunk |

`alphagenome_dir` defaults to `<output_dir>/alphagenome`.

`sites.tsv`

| Column | Definition |
|---|---|
| `site` | Site number, from 0; links the site to the AlphaGenome results |
| `chr`, `s`, `e`, `mid` | Chromosome, start, end and midpoint of the element |
| `atac`, `k27ac`, `ar` | Signals of the element, as in the element table |
| `w` | Weight of the element (formula above) |

`chunk_NNNNN.tsv.gz`

| Column | Definition |
|---|---|
| `site` | Site number |
| `gene_id` | Gene identifier returned by AlphaGenome; `SKIP` or `ERROR` for a site without prediction |
| `gene_name` | Gene symbol; the reason for a `SKIP` or `ERROR` row |
| `gene_type` | Gene biotype |
| `lfc` | Predicted log fold change of the gene when the site is scrambled, mean over the RNA-seq tracks; empty for `SKIP` and `ERROR` rows |

The site table is tied to the AlphaGenome results by the site number. A change of the element
table, the peaks or the thresholds gives another set of sites and needs a new output directory.
Stored results are not checked against the condition, the sequence window, the genome or the
model, so a change of any of these needs a new directory as well.

## Parameters (`sites:` section)

| Parameter | Default | Meaning |
|---|---|---|
| `atac_quantile` | 0.75 | Elements with ATAC signal above this quantile count as accessible |
| `ar_quantile` | 0.90 | AR signal above this quantile counts as AR binding |
| `window` | 1048576 | Length of the sequence given to AlphaGenome (bp) |
| `condition` | `EFO:0005726` | AlphaGenome condition (LNCaP) |
| `min_length` | 20 | Shortest site that is perturbed (bp) |
| `chunk_size` | 500 | Sites per output file |
| `workers` | 4 | Parallel requests to the API |
| `timeout` | 120 | Seconds to wait for the connection to the API |
| `attempts` | 6 | Requests tried for one site before it is recorded as `ERROR` |

## Run time

Site selection takes about one second. The AlphaGenome requests for the 36,931 sites of the
paper took about two hours with four workers.
