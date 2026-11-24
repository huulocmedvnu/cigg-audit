# cigg-audit

Immunoglobulin (Ig) transcripts in non-B cells of droplet single-cell data, tested against ambient RNA from the
plasma cells of the same sample, and Ig production by carcinoma cells tested without plasma-cell RNA (cell lines,
xenografts, chromatin).

Every number, table and figure of the article is produced by the workflow in `workflow/`. All analyses are
written in Rust. Two isolated helpers use Python: `figures/make_figures.py` draws the figures from the result
tables (plotly, no computation), and `scripts/select_datasets.py` rebuilds the dataset list from the CELLxGENE
Census API (its output, `config/datasets.tsv`, is committed). The decision criteria of every analysis are fixed
in `docs/analysis_plan.md`.

## Repository layout

| Path | Content |
|---|---|
| `src/bin/` | one Rust program per analysis (table below) |
| `src/lib.rs`, `src/fastcsr.rs` | cell-class and tissue mapping, CSV parser, chunked HDF5 CSR reader |
| `workflow/` | numbered steps, `run_all.sh`, `verify.sh`, `check_inputs.sh`, `config.sh` |
| `config/` | dataset list, download manifests (`pdx_samples.tsv`, `encode_dnase_peaks.tsv`, `sclc_runs.tsv`), `inputs.md5` |
| `results/` | result tables of the study, compared with a new run by `verify.sh` (see `results/README.md`) |
| `figures/` | figure script, its design-system module (`theme.py`), pinned requirements and the Figure 1 schematic |
| `docs/analysis_plan.md` | analysis plan and amendments |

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

Census h5ad files are pinned by version id and byte size in `config/datasets.tsv` and deleted after extraction.
All other downloads are kept under `$ROOT` and listed with their md5 in `config/inputs.md5`
(`bash workflow/check_inputs.sh`).

## Requirements

- Linux x86_64 with network access. The reference run used 2 x Intel Xeon Platinum 8168 (96 threads), 125 GB RAM
  and NVMe storage.
- Disk: about 60 GB while step 1 runs (largest h5ad 45 GB, deleted after extraction) and about 30 GB of kept
  inputs (`$ROOT`), of which 13 GB are scATAC fragments.
- RAM: 16 GB is enough for every step (peak 9 GB in step 7). `sam-dump` region queries in step 4 use up to
  about 10 GB per process.
- Rust 1.94 or later. `curl`, `bash`, `md5sum`, `bc`, GNU `time`. HDF5 1.14 and sra-tools are installed by step 0
  into a private micromamba prefix (the h5ad reader needs HDF5 >= 1.14 for `H5Dchunk_iter`).
- Figures only: Python 3 with `figures/requirements.txt` and `rsvg-convert`.

## Configuration

`workflow/config.sh` sets `ROOT` (working data, default `./run`), `TOOLS` (micromamba prefix, default `./tools`),
`RAYON_NUM_THREADS` (default 16) and `NICE` (default 19). Override them as environment variables. No path is
hard-coded in the programs; every input and output is a command-line argument.

## Reproduce

Single entry point (runs steps 0 to 11, records time and memory in `$ROOT/timing.tsv`, then runs `verify.sh`):

```bash
ROOT=/data/cigg TOOLS=/data/cigg_tools bash workflow/run_all.sh
```

Steps can also be run one by one, or selected with `STEPS="02_atlas_tests 05_checks" bash workflow/run_all.sh` once
the inputs of earlier steps exist. Every step is resumable.

| Step | Script | Programs | Transfer | Wall time* | Peak RAM* |
|---|---|---|---|---|---|
| 0 | `00_setup.sh` | micromamba, cargo build | 0.3 GB | minutes | not measured |
| 1 | `01_extract.sh` | `igx` | about 300 GB | network bound (hours) | not measured |
| 2 | `02_atlas_tests.sh` | `igfit`, `igamb` | none | 4 s | 0.1 GB |
| 3 | `03_luca.sh` | `igluca`, `igcell`, `igmeta` | 17.6 GB | 6 min | 3.5 GB |
| 4 | `04_sclc.sh` | `mkpanel`, `samig`, `sclcfit` | region queries of 10 SRA runs | network bound | 10 GB |
| 5 | `05_checks.sh` | `igcheck`, `igdoublet`, `sclcfit` | none | 1 min | 0.1 GB |
| 6 | `06_cite.sh` | `citefit` | 2.3 GB | 1 min after download | 0.3 GB |
| 7 | `07_celllines.sh` | `cellfit`, `cellref` | 1.2 GB | 37 s after download | 9 GB |
| 8 | `08_chromatin.sh` | `chromfit` | 0.4 GB | 22 s after download | 0.1 GB |
| 9 | `09_xeno_atac.sh` | `pdxfit`, `atacfit` | about 17 GB | 11 min after download | 0.1 GB |
| 11 | `11_review_checks.sh` | `pdxgenes`, `lineig`, `citesoup`, `lucaumi`, `igamb`, `cellcount` | none | 36 s | 6.6 GB |
| 10 | `10_figures.sh` | `figures/make_figures.py` | none | 5 s | 0.1 GB (Python process) |

\*Measured on the reference server with inputs already downloaded (steps 2 to 11) and `RAYON_NUM_THREADS=16`.

## Verification

`bash workflow/verify.sh` compares the result tables under `$ROOT/results` with `results/` (rows sorted, since a
few tables are written in hash order) and exits with status 1 on any difference. A complete rerun of steps 2 to 11
from the kept inputs reproduced every file, and step 10 reproduced every figure pixel for pixel. Random windows
for the chromatin analyses come from a fixed-seed xorshift generator, and `Cargo.lock` pins every crate version.
Code style is checked with `cargo fmt --check` and `cargo clippy --release --features h5_114 -- -D warnings`
(lints switched off are listed with their reason in `Cargo.toml`).

## Outputs

| Step | Files under `$ROOT/results` | Plan section |
|---|---|---|
| 2 | `primary/summary.txt`, `primary/samples.tsv` | primary verdict |
| 2 | `widened/summary_widened.txt`, `widened/sample_class.tsv` | Amendment 1 |
| 3 | `luca_amendment2/`, `luca_amendment3/` | Amendments 2 and 3 |
| 4 | `sclc/sclc_summary.txt`, `sclc_libraries.tsv`, `sclc_derl3.tsv` | Amendment 4, Amendment 5 E |
| 5 | `amendment5/` | Amendment 5 |
| 6 | `cite/` | Amendment 6 |
| 7 | `cell_lines/` | Amendments 7 and 8 |
| 8 | `chromatin/` | Amendment 9 |
| 9 | `xeno/`, `atac/` | Amendment 10 |
| 11 | `amendment11/` | Amendment 11 (exploratory) |
| 10 | `$ROOT/figures/` (PDF and SVG at print size, 600 dpi PNG) | article figures |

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
| `pdxgenes` | xenograft matrices of one series | Amendment 11 E2: human Ig by gene and by cell |
| `lineig` | same tables as `cellfit` | Amendment 11 E3: Ig-locus genes and proteins of the lines with the most Ig RNA |
| `citesoup` | GSE154826 raw feature-barcode matrices | Amendment 11 E4: empty-droplet ambient profile per lane |
| `lucaumi` | `igcell` outputs of LuCA | Amendment 11 E5: UMI dispersion of malignant and T/NK cells |
| `cellcount` | step 1 and step 3 tables, result tables of steps 2 to 9 | numbers of samples and cells per atlas dataset and cell class, and per cohort |
| `sclcfit` | `samig` outputs | Amendment 4: L, repertoire and soup fingerprints, fibroblast/endothelial Ig, ASCL1 contrast vs T/NK reference |

Shared code: `src/fastcsr.rs` (parallel h5ad CSR reader), `src/lib.rs` (cell-class and tissue mapping, pooling).

## License

MIT, see `LICENSE`.
