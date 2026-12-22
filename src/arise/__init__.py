"""ARISE: Androgen Receptor Integrative Screening of Effectors.

A three-layer screen for androgen receptor (AR) target genes.

Reach
    AR-bound regulatory sites around each gene, described by measured AR, ATAC and H3K27ac signal
    and by the AlphaGenome 2 prediction of the effect of scrambling each site, scored by a set network.
Response
    Change in expression after androgen treatment of prostate cancer cell lines, scored by a small
    multilayer perceptron.
Relevance
    Association of each gene with AR mRNA in tumors, from a regression with biopsy site as covariate.

The three layers are converted to percentiles and multiplied. A permutation false discovery rate
gives the cutoff of the ranked gene list.
"""

__version__ = "1.0.0"
