# Provenance of every figure and table

Each figure panel and table of the article is listed with the workflow step and program that compute it, the result
table it is drawn from (paths under `results/`, identical to `$ROOT/results/` after a full run) and the drawing code.
All figures are drawn by `figures/make_figures.py` in step 10 (`workflow/10_figures.sh`), except the Figure 1
schematic. Decision rules of the pre-specified tests are in `config/criteria.tsv` and `docs/analysis_plan.md`.

## Main figures

| Figure | Content | Step and program | Result table |
|---|---|---|---|
| 1 | Study design schematic and test table | none (drawn by hand) | `figures/fig1_design.svg` |
| 2a | $L$ of five non-B classes | 02, `igamb` | `widened/sample_class.tsv` |
| 2b | Epithelial Ig CPM against plasma-cell Ig load, slope | 02, `igamb` | `widened/sample_class.tsv`, `widened/summary_widened.txt` |
| 2c | Repertoire own-match against chance | 02, `igfit` | `primary/samples.tsv` |
| 2d | Ig CPM with and without plasma cells | 02, `igamb` | `widened/sample_class.tsv`, `widened/summary_widened.txt` |
| 3a to 3c | Positive control | 05, `igcheck` | `checks/atlas_checks.txt` (lines P1) |
| 3d | Nucleus and cell suspensions | 05, `igcheck` | `checks/n1_sample_class.tsv`, `checks/atlas_checks.txt` (lines N1) |
| 4a, 4b | Ig-high malignant and T/NK fractions | 03, `igluca` | `luca_ighigh/luca_samples.tsv`, `luca_ighigh/luca_summary.txt` |
| 4c | UMIs of Ig-high and Ig-low cells | 05, `igdoublet` | `checks/doublet_samples.tsv` |
| 4d | Ig-high fractions by site | 03, `igmeta` | `luca_sites/meta_samples.tsv` |
| 5a, 5b | Pooled CITE-seq runs, Ig level and $L$ | 06, `citefit` | `cite/cite_lanes.tsv` |
| 5c | CD38 tag shares | 06, `citefit` | `cite/cite_summary.txt` (lines C2) |
| 6a | $L$ of SCLC tumour cells with and without DERL3 | 04 and 05, `sclcfit` | `sclc/sclc_libraries.tsv`, `checks/sclc_noDERL3/sclc_libraries.tsv` |
| 6b | Ig constant RNA of cell lines | 07, `cellfit` | `cell_lines/rna_lines.tsv` |
| 6c | RNA-protein reference, tandem mass tag set | 07, `cellref` | `cell_lines/rna_protein_genes.tsv`, `cell_lines/rna_protein_reference.txt` |
| 7a, 7b | Xenografts | 09, `pdxfit` | `xeno/pdx_samples.tsv`, `xeno/pdx_summary.txt` |
| 7c | ENCODE DNase-seq of cell lines | 08, `chromfit` | `chromatin/chromatin_summary.txt` |
| 7d to 7f | scATAC enrichment of the Ig J-C elements | 09, `atacfit` | `atac/atac_groups.tsv` |
| 8 | Every test against both predictions | 02 to 09 | `primary/summary.txt`, `widened/summary_widened.txt`, `checks/atlas_checks.txt`, `luca_ighigh/luca_summary.txt`, `luca_sites/meta_summary.txt`, `cite/cite_summary.txt`, `sclc/sclc_summary.txt`, `cell_lines/cellline_summary.txt`, `cell_lines/rna_protein_reference.txt`, `xeno/pdx_summary.txt`, `atac/atac_summary.txt` |

## Supplementary figures and tables

| Item | Content | Step and program | Result table |
|---|---|---|---|
| Figure S1 | RNA-protein reference, ProCan | 07, `cellref` | `cell_lines/rna_protein_genes.tsv` |
| Figure S2 | Ig observed against Ig expected from plasma markers | 02, `igamb` | `widened/sample_class.tsv` |
| Figure S3 | scATAC coverage over the Ig J-C elements | 09, `atacfit` | `atac/atac_tracks.tsv`, `atac/atac_track_genes.tsv`, `atac/atac_summary.txt` |
| Table 1 | Tests, criteria and outcomes | 02 to 09 | decision lines listed in `config/criteria.tsv` |
| Table S1 | LuCA results per Ig gene and threshold | 03, `igmeta` | `luca_sites/meta_summary.txt` (lines G1) |
| Table S2 | SCLC libraries | 04, `sclcfit` | `sclc/sclc_libraries.tsv` |
| Table S3 | Samples and cells per atlas dataset | 11, `cellcount` | `cell_counts/cell_counts_datasets.tsv` |

## Numbers quoted in the text

| Analysis | Step and program | Result table |
|---|---|---|
| Cell numbers of every cohort | 11, `cellcount` | `cell_counts/cell_counts_summary.txt` |
| Nucleus suspension datasets | 05, `igcheck` | `checks/atlas_checks.txt` |
| Ig threshold of SCLC plasma cells | 05, `sclcfit` | `checks/sclc_plasma_definition.txt` |
| DERL3 shares | 04, `sclcfit` | `sclc/sclc_derl3.tsv` |
| Doublet measure and author doublet calls | 05, `igdoublet` | `checks/doublet_summary.txt` |
| Hepatocellular xenografts by gene and cell (exploratory) | 11, `pdxgenes` | `exploratory/pdx_genes_GSE222791.txt` |
| Ig-locus genes of carcinoma lines (exploratory) | 11, `lineig` | `exploratory/line_ig_genes.txt` |
| Empty-droplet ambient profile (exploratory) | 11, `citesoup` | `exploratory/cite_soup_summary.txt`, `exploratory/cite_soup_lanes.tsv` |
| UMI dispersion in LuCA (exploratory) | 11, `lucaumi` | `exploratory/luca_umi_summary.txt` |
| Plasma markers left out in turn (exploratory) | 11, `igamb` | `exploratory/plasma_marker_leave_one_out.txt` |
