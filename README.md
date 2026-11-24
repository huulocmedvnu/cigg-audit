# cigg-audit

Immunoglobulin transcripts in non-B cells of droplet single-cell atlases, tested against ambient RNA from
plasma cells of the same sample.

Plasma cells carry very high immunoglobulin (Ig) mRNA, and cell-free RNA released in a sample enters every
droplet of that sample. Ig transcripts detected in epithelial or malignant cells have been reported as
non-B-cell ("cancer-derived") Ig. This repository tests, with internal controls, whether such signal carries
the plasma-cell signature of the same sample:

- **Plasma-marker ratio (L).** Ambient Ig arrives together with the plasma-cell programme genes JCHAIN, MZB1,
  DERL3 and TNFRSF17 at the ratio found in that sample's plasma cells (L near 0). Ig made by a non-B cell has
  no reason to carry them (L >> 0).
- **Repertoire fingerprint.** The isotype and V-gene composition of Ig in non-B cells is compared with the
  plasma cells of the same sample and of every other sample of the dataset (cross-sample null).
- **Load dependence.** Ig in each non-B class scales with the Ig share of plasma cells in the sample.
- **Plasma-free samples.** Samples without plasma and B cells.
- **Cells that cannot make Ig.** T/NK cells of the same sample, at matched sequencing depth, as the reference
  for the "Ig-high malignant cell" state.

The analysis plan and its amendments (`docs/analysis_plan.md`) fix every criterion before the corresponding
analysis; the git history records the order.

## Data

| Source | Use | Access |
|---|---|---|
| CELLxGENE Census 2025-11-08, 74 datasets (`config/datasets.tsv`, pinned by dataset version id) | atlas-wide tests | open |
| LuCA extended atlas (Salcher et al. 2022), one of the 74 | replication of the Ig-high malignant cell claim | open |
| PRJNA903556 (Wu et al. 2023, Cell Discovery), 10 scRNA-seq libraries | reanalysis of the original SCLC data | open (NCBI SRA) |
| GSE154826 (Leader et al. 2021, Cancer Cell), 20 hashtag-pooled CITE-seq lanes | lane-shared ambient pool, protein tests | open (NCBI GEO) |
| Cell Model Passports RNA-seq (2022-06-24), ProCan-DepMapSanger proteomics (Goncalves et al. 2022), CCLE proteomics (Nusinow et al. 2020) | cancer cell lines without plasma cells | open |
| ENCODE DNase-seq of cell lines (207 experiments, `config/encode_dnase_peaks.tsv`) | Ig locus accessibility | open |
| GSE315628, GSE164715, GSE303201, GSE222791, GSE235216, GSE254890, GSE314386 (`config/pdx_samples.tsv`) | xenografts on a combined human and mouse reference | open (NCBI GEO) |
| GSE201349 (Becker et al. 2022) scATAC fragments, published cell labels (scCRC_continuum) | Ig locus accessibility in colorectal cancer | open (NCBI GEO, Google Drive, md5 checked) |
| Ensembl 110 GTF | gene panel and query regions for the SCLC libraries, Ig J-C elements | open |

Datasets were selected by `scripts/select_datasets.py` (>= 50 primary plasma cells and >= 500 primary
epithelial cells per dataset); the committed `config/datasets.tsv` is its output.

## Requirements

- Linux x86_64, network access, about 60 GB free disk (the largest h5ad is 45 GB; each file is deleted after
  extraction), 32 GB RAM (`sam-dump` region queries use up to about 10 GB per process).
- Rust 1.94 or later (`cargo`).
- `curl` and `bash`. HDF5 1.14 and sra-tools are installed by step 0 into a private prefix.
- Optional, only to rebuild the dataset list: Python 3.12 with cellxgene-census 1.18.0 and pandas.

The h5ad reader requires HDF5 >= 1.14 (`H5Dchunk_iter`); step 0 installs it.

## Reproduce

All paths are set in `workflow/config.sh` (`ROOT` for working data, `TOOLS` for the conda prefix,
`RAYON_NUM_THREADS`). Each step is resumable and can run unattended (for example inside `tmux`).

```bash
bash workflow/00_setup.sh        # HDF5 1.14 + sra-tools (micromamba), cargo build --release --features h5_114
bash workflow/01_extract.sh      # 74 datasets: download -> igx -> delete            (~300 GB transferred)
bash workflow/02_atlas_tests.sh  # primary plan (igfit) and Amendment 1 (igamb)        (seconds)
bash workflow/03_luca.sh         # Amendments 2 and 3 on LuCA (igluca, igcell, igmeta) (17.6 GB transferred)
bash workflow/04_sclc.sh         # SCLC libraries: cSRA region queries -> samig -> sclcfit (network bound)
bash workflow/05_checks.sh       # Amendment 5: positive control, suspension type, doublets, SCLC sensitivity (seconds)
bash workflow/06_cite.sh         # Amendment 6: GSE154826 CITE-seq lanes -> citefit (2.3 GB transferred)
bash workflow/07_celllines.sh    # Amendments 7-8: cell-line RNA-seq and proteomics -> cellfit, cellref (1.2 GB transferred)
bash workflow/08_chromatin.sh    # Amendment 9: ENCODE DNase-seq peaks at the Ig loci -> chromfit (0.4 GB transferred)
bash workflow/09_xeno_atac.sh    # Amendment 10: xenografts (pdxfit) and colorectal cancer scATAC (atacfit) (about 17 GB transferred)
bash workflow/10_figures.sh      # article figures from the result tables (python3 + plotly + kaleido, rsvg-convert)
```

Optional: `python scripts/select_datasets.py config/datasets_rebuilt.tsv` rebuilds the dataset list from the
Census release.

## Outputs

| Step | Files under `$ROOT/results` | Plan section |
|---|---|---|
| 2 | `primary/summary.txt`, `primary/samples.tsv` | primary verdict |
| 2 | `widened/summary_widened.txt`, `widened/sample_class.tsv` | Amendment 1 |
| 3 | `luca_amendment2/luca_summary.txt`, `luca_samples.tsv` | Amendment 2 |
| 3 | `luca_amendment3/meta_summary.txt`, `meta_samples.tsv` | Amendment 3 |
| 4 | `sclc/sclc_summary.txt`, `sclc/sclc_libraries.tsv` (per-barcode tables in `$ROOT/sclc/out`) | Amendment 4 |
| 5 | `amendment5/amendment5_atlas.txt`, `p1_samples.tsv`, `n1_sample_class.tsv`, `doublet_summary.txt`, `doublet_samples.tsv`, `sclc_plasma_definition.txt`, `sclc_noDERL3/` | Amendment 5 |
| 6 | `cite/cite_summary.txt`, `cite/cite_lanes.tsv` | Amendment 6 |
| 7 | `cell_lines/cellline_summary.txt`, `cellline_lines.tsv`, `rna_protein_reference.txt`, `rna_protein_genes.tsv` | Amendments 7 and 8 |
| 8 | `chromatin/chromatin_summary.txt`, `chromatin_lines.tsv`, `chromatin_experiments.tsv` | Amendment 9 |
| 9 | `xeno/pdx_summary.txt`, `xeno/pdx_samples.tsv`, `atac/atac_summary.txt`, `atac/atac_groups.tsv` | Amendment 10 |
| 10 | `$ROOT/figures/fig1_design` to `fig7_xeno_atac`, `figS1_procan` (PNG and PDF) | article figures |

The summaries produced for the study are in `results/`.

## Programs (`src/bin`)

| Program | Input | Output |
|---|---|---|
| `igx` | CELLxGENE h5ad | per group (cell type, tissue, disease, donor/sample, assay) sums of an Ig and marker panel; per primary cell: total UMI, Ig constant UMI, plasma-marker UMI, epithelial-marker UMI |
| `igcell` | CELLxGENE h5ad | per cell: total UMI and single-gene counts of a 24-gene panel; all obs columns |
| `igfit` | `igx` outputs | primary plan: L, repertoire fingerprint vs cross-sample null, comparator classes |
| `igamb` | `igx` outputs | Amendment 1: L and load slope (dataset fixed effects) per non-B class, plasma-free samples |
| `igluca` | `igx` outputs of LuCA | Amendment 2: Ig-high malignant fraction vs plasma load, malignant vs T/NK at matched depth, L |
| `igmeta` | `igcell` outputs of LuCA | Amendment 3: per-gene definition, CD274 contrast, metastasis model |
| `mkpanel` | Ensembl GTF | SCLC panel exons and merged query regions (`config/sclc_*` hold the files used) |
| `samig` | SAM text from `sam-dump` | per-barcode UMI counts of the panel genes (primary, MAPQ 255, UMI deduplicated per gene) |
| `igcheck` | `igx` outputs | Amendment 5: in-silico positive control (P1), nucleus vs cell suspensions (N1) |
| `igdoublet` | `igcell` outputs of LuCA | Amendment 5: doublet tests (D1, D2) |
| `citefit` | GSE154826 raw feature-barcode matrices | Amendment 6: lane-shared pool (blood vs tumour T/NK), antibody-tag doublet test, L |
| `cellfit` | Cell Model Passports RNA-seq, ProCan and CCLE TMT protein tables | Amendment 7: Ig constant RNA and protein in carcinoma vs myeloma lines |
| `cellref` | same tables as `cellfit` | Amendment 8: genome-wide reference for the RNA-protein correlation |
| `chromfit` | ENCODE DNase-seq narrowPeak files, Ensembl GTF | Amendment 9: accessibility of Ig J-C elements in B-cell vs carcinoma lines |
| `pdxfit` | 10x matrices of xenografts (combined human and mouse reference) | Amendment 10 X: species of Ig in human tumour cells, mapping control in hosts without B cells |
| `atacfit` | scATAC fragment files, published cell labels, Ensembl GTF | Amendment 10 A: enrichment of fragments in Ig J-C elements per cell group vs random windows |
| `sclcfit` | `samig` outputs | Amendment 4: L, repertoire and soup fingerprints, fibroblast/endothelial Ig, ASCL1 contrast vs T/NK reference |

Shared code: `src/fastcsr.rs` (parallel h5ad CSR reader), `src/lib.rs` (cell-class and tissue mapping, pooling).

## License

MIT, see `LICENSE`.
