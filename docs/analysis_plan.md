# Audit: immunoglobulin transcripts in non-B cells (cancer-derived Ig) vs ambient plasma-cell RNA

Fixed before any extraction result.

## Question
Immunoglobulin (Ig) transcripts detected in epithelial and malignant cells by droplet scRNA-seq are
reported as non-B-cell (cancer-derived) Ig. Plasma cells carry very high Ig mRNA, and cell-free RNA
from them enters every droplet of the same sample. If epithelial Ig is ambient, it must carry the
plasma-cell signature of the same sample; intrinsic Ig has no reason to.

## Data
CELLxGENE Census 2025-11-08 source h5ad files of the 74 datasets with >= 50 primary plasma cells and
>= 500 primary epithelial cells (list in config/datasets.tsv). Raw counts only, primary cells only.

## Units
Sample = dataset x donor_id (x library/sample column when present). Evaluable sample: >= 20 plasma
cells and >= 50 epithelial cells, epithelial cell Ig constant-region UMIs >= 20.
Cell classes from cell_type: plasma (plasma cell, plasmablast), B (other B cells), epithelial
(epithelial, keratinocyte, hepatocyte, enterocyte, malignant, alveolar, basal, club, goblet, ductal,
luminal, tubule), comparator non-B non-epithelial classes (T/NK, fibroblast, endothelial, myeloid).

## Measures (per evaluable sample)
1. Plasma-marker ratio. Q = Ig constant UMIs / (JCHAIN + MZB1 + DERL3 + TNFRSF17 UMIs), pooled over
   cells of a class. L = log2(Q_epithelial / Q_plasma). Ambient predicts L near 0; intrinsic Ig
   without plasma-cell programme predicts L >> 0.
2. Repertoire fingerprint (primary). Vector of IGHV, IGKV, IGLV and constant-region UMIs, square-root
   transformed. Cosine similarity of the epithelial vector with the plasma vector of the same sample
   and with plasma vectors of every other sample of the same dataset. Own-match = own sample ranks
   first. Cross-sample null: chance rank-1 probability = 1 / number of samples compared.
3. Comparator classes: Ig CPM in epithelial vs T/NK, fibroblast, endothelial cells of the same sample.

## Verdict
- AMBIENT (audit GO): own-match in >= 70% of evaluable samples and above the cross-sample chance rate
  (one-sided binomial P < 0.001), median L within [-1, 1], and both hold in >= 3 tissues including
  >= 1 cancer dataset.
- INTRINSIC signal: in cancer epithelium, median L > 2 and own-match <= 2 x chance.
- Otherwise INCONCLUSIVE.
Analyses by tissue, disease, malignant vs normal epithelium and plasma-free samples are exploratory.
