# cigg-audit

Code and derived tables for the article *Ambient plasma cell transcripts as the source of immunoglobulin in cancer cells from
droplet sequencing*.

Immunoglobulin (Ig) transcripts in malignant and other non-B cells of droplet single-cell RNA-seq are tested against
ambient RNA released by the plasma cells of the same sample: their plasma-marker ratio, repertoire and dependence
on plasma-cell load in 58 CELLxGENE atlases, single cells of the lung cancer atlas LuCA, hashtag-pooled CITE-seq
runs and the original small cell lung cancer libraries. Ig production by carcinoma cells is then tested without
plasma-cell RNA, in cancer cell lines (RNA and two proteomic datasets), in xenografts whose stroma is of mouse
origin and at the chromatin of the Ig loci (ENCODE DNase-seq, colorectal cancer scATAC-seq).

Every number, table and figure of the article is computed from public data by the workflow in this repository.
The decision rule of every pre-specified test was fixed before its outcome was known (`docs/analysis_plan.md`,
machine-readable in `config/criteria.tsv`).

## Quick start: verify the results in minutes (Tier 1)

The derived tables of the study are committed under `results/` (6 MB). Without any download, the following command
checks the outcome of all 21 pre-specified tests against `config/criteria.tsv` and redraws every figure from the
committed tables into `out/fast/figures`:

```bash
pip install -r figures/requirements.txt     # plotly 5.24.1, kaleido 0.2.1
make verify-fast                            # needs python3 and rsvg-convert
```

`docs/provenance.md` lists the table behind every figure panel, table and number of the article.

## Full reproduction from public data (Tier 2)

```bash
export ROOT=/data/cigg TOOLS=/data/cigg_tools   # working data and private tool prefix
make all                                         # steps 0 to 12, then a file-by-file comparison with results/
```

`make all` runs `workflow/run_all.sh`, which executes the numbered steps in `workflow/`, records the wall time and
peak memory of each step in `$ROOT/timing.tsv` and finally runs `workflow/verify.sh`. That script compares every
table under `$ROOT/results` with the committed copy at the same path in `results/` and then checks the decision
lines against `config/criteria.tsv`. Every step resumes where it stopped, and `STEPS="02_atlas_tests 05_checks"
make all` reruns selected steps once the inputs of earlier steps exist.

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
| 11 | `11_review_checks.sh` | `pdxgenes`, `lineig`, `citesoup`, `lucaumi`, `igfit`, `igamb`, `igcheck`, `citefit`, `cellcount` | none | 36 s | 6.6 GB |
| 12 | `12_plate.sh` | `plate_extract.py`, `plate_tests.py` | not measured | not measured | not measured |
| 10 | `10_figures.sh` | `figures/make_figures.py` | none | 5 s | 0.1 GB |

\*Measured on the reference server (2 x Intel Xeon Platinum 8168, 96 threads, 125 GB RAM, NVMe) with inputs already
downloaded and `RAYON_NUM_THREADS=16`.

## Requirements

- Linux x86_64 with network access for Tier 2. Tier 1 runs on any system with Python 3 and `rsvg-convert`.
- Disk: about 60 GB while step 1 runs (the largest h5ad is 45 GB and is deleted after extraction) and about 30 GB of
  kept inputs, of which 13 GB are scATAC fragments.
- RAM: 16 GB suffices for every step. Thread use is set by `RAYON_NUM_THREADS` and nothing assumes a core count.
- Rust 1.94.1, pinned in `rust-toolchain.toml`, with every crate version pinned in `Cargo.lock`.
- External libraries and tools, installed by step 0 into a private micromamba prefix: HDF5 1.14.6 (the h5ad reader
  needs `H5Dchunk_iter`, available from 1.14) and sra-tools 3.4.1. Also `curl`, `bash`, `md5sum`, `bc`, GNU `time`.
- Building outside step 0 needs the HDF5 prefix, for example
  `HDF5_DIR=$TOOLS/mamba/envs/h5 RUSTFLAGS="-C link-args=-Wl,-rpath,$TOOLS/mamba/envs/h5/lib" make check`.
- Figures: Python 3 with `figures/requirements.txt` and `rsvg-convert`. Python draws the figures and runs the
  plate-based versus droplet comparison (`workflow/12_plate.sh`). `scripts/select_datasets.py` queried the CELLxGENE Census API once to list the datasets; its output,
  `config/datasets.tsv`, is committed.

## Configuration

`workflow/config.sh` sets `ROOT` (working data, default `./run`), `TOOLS` (tool prefix, default `./tools`),
`RAYON_NUM_THREADS` (default 16) and `NICE` (default 19). All can be overridden as environment variables. The
programs take every input and output as a command-line argument and contain no paths.

## Data

`config/sources.tsv` lists every public resource with its identifier, release or genome build, download endpoint,
item manifest and integrity check. In short:

| Source | Use |
|---|---|
| CELLxGENE Census release 2025-11-08, 60 datasets (`config/datasets.tsv`), 58 with Ig counts | atlas tests |
| LuCA extended atlas (Salcher et al. 2022), one of the 60 | single-cell tests of the Ig-high malignant state |
| PRJNA903556 (Wu et al. 2023), 10 scRNA-seq libraries | reanalysis of the small cell lung cancer claim |
| GSE154826 (Leader et al. 2021), 20 hashtag-pooled CITE-seq runs | pooled blood and tumour cells, antibody tags, empty droplets |
| Cell Model Passports RNA-seq (Sanger and Broad lines, organoids excluded), ProCan-DepMapSanger and CCLE proteomics | cancer cell lines |
| ENCODE DNase-seq of cell lines (`config/encode_dnase_peaks.tsv`) | Ig locus accessibility in cell lines |
| Seven xenograft series on combined human and mouse references (`config/pdx_samples.tsv`, libraries deposited in two series marked in `duplicate_of` and counted once) | species of Ig in human tumour cells |
| GSE201349 (Becker et al. 2022) scATAC fragments and cell labels | Ig locus accessibility in colorectal cancer |
| Ensembl release 110 (GRCh38) | gene panel, query regions and Ig J-C elements |

Census files are pinned by version id and byte size and deleted after extraction. All other downloads are kept
under `$ROOT` and checked against `config/inputs.md5` (441 files) by `bash workflow/check_inputs.sh`.

## Determinism

Random genomic windows (cell-line and tumour chromatin analyses) come from a xorshift generator with the fixed seed
`0x9E3779B97F4A7C15` (`src/bin/chromfit.rs`, `src/bin/atacfit.rs`). Point jitter in the figures uses a
deterministic golden-ratio sequence. A rerun of steps 2 to 11 from the kept inputs reproduces every committed table,
and step 10 reproduces every figure file.

## Code quality

`make check` runs `cargo fmt --check`, `cargo clippy --all-targets -D warnings` and the unit tests of the
statistical primitives in `src/lib.rs`: medians, the pseudocount ratio behind $L$, cosine similarity, the
Poisson-binomial tail of the own-match test, mid-ranks and Spearman correlation, the complementary error function,
the t test, the Mann-Whitney test and the fixed-effects slope. Lints switched off are listed with their reason in
`Cargo.toml`.

## Repository layout

| Path | Content |
|---|---|
| `src/lib.rs` | cell-class and tissue mapping, pooling, shared statistics with unit tests |
| `src/fastcsr.rs` | parallel chunked reader of h5ad CSR matrices |
| `src/bin/` | one Rust program per analysis (below) |
| `workflow/` | numbered steps, `run_all.sh`, `verify.sh`, `check_criteria.sh`, `check_inputs.sh`, `config.sh` |
| `config/` | data manifests (`sources.tsv`, `datasets.tsv`, `pdx_samples.tsv`, `encode_dnase_peaks.tsv`, `sclc_*`), `inputs.md5`, `criteria.tsv` |
| `results/` | every derived table of the study, at the paths written under `$ROOT/results` (see `results/README.md`) |
| `figures/` | data-figure script (`make_figures.py`), schematic scripts (Figures 1 and 2, Supplementary Figures 1, 5 and 6), the design module (`theme.py`) and pinned requirements |
| `docs/` | `analysis_plan.md` (pre-specified rules and amendments), `provenance.md` (figure and table sources) |
| `scripts/` | `select_datasets.py`, the Census query that produced `config/datasets.tsv`; `cell_classes.py`, the label-to-class rules shared by the Python scripts; `shared_barcodes.py`, the overlap of cell barcodes between xenograft libraries; `plate_extract.py` and `plate_tests.py`, the plate-based versus droplet comparison (Amendment 12, results in `results/plate/`) |

## Programs (`src/bin`)

| Program | Step | Analysis |
|---|---|---|
| `igx` | 1 | extraction of Ig, plasma-marker and class sums per cell group from CELLxGENE h5ad files |
| `igcell` | 3 | per-cell counts of a 24-gene panel and all cell annotations of LuCA |
| `igfit` | 2 | epithelial $L$ and repertoire own-match in the atlases |
| `igamb` | 2, 11 | $L$ and load slope of five non-B classes, plasma-free samples, plasma markers left out in turn |
| `igluca` | 3 | Ig-high malignant fraction against plasma-cell load, malignant against T/NK at matched depth |
| `igmeta` | 3 | four-gene definition, CD274 contrast, site model |
| `mkpanel` | 4 | gene panel and query regions of the SCLC libraries |
| `samig` | 4 | per-barcode UMI counts of the panel genes from aligned reads |
| `sclcfit` | 4, 5 | $L$, repertoire, ASCL1 contrast and DERL3 share in the SCLC libraries |
| `igcheck` | 5 | in silico positive control, nucleus and cell suspensions |
| `igdoublet` | 5 | doublet and depth tests in LuCA |
| `citefit` | 6 | pooled runs, antibody-tag doublet test, $L$ in the CITE-seq cohort |
| `cellfit` | 7 | Ig constant RNA and protein in cell lines |
| `cellref` | 7 | genome-wide reference of RNA-protein correlations |
| `chromfit` | 8 | Ig J-C element accessibility in ENCODE DNase-seq |
| `pdxfit` | 9 | species of Ig in human tumour cells of xenografts |
| `atacfit` | 9 | scATAC enrichment and coverage of the Ig J-C elements |
| `pdxgenes`, `lineig`, `citesoup`, `lucaumi` | 11 | exploratory checks (hepatocellular xenografts, Ig-locus genes of lines, empty droplets, UMI dispersion) |
| `cellcount` | 11 | numbers of samples and cells per dataset, class and cohort |

## License and citation

Code: MIT (`LICENSE`). Derived tables in `results/`: CC BY 4.0. Please cite the article and this repository
(`CITATION.cff`).
