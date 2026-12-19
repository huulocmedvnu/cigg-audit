# Provenance of every figure and table

Each figure panel and table of the article is listed with the workflow step and program that compute it, the result
table it is drawn from (paths under `results/`, identical to `$ROOT/results/` after a full run) and the drawing code.
Figures are drawn in step 10 (`workflow/10_figures.sh`), the schematics by `figures/fig1_design.py`,
`figures/method_schematics.py` and `figures/method_schematics_cohorts.py`, and the others by `figures/make_figures.py`. Decision rules of the pre-specified tests are in `config/criteria.tsv` and `docs/analysis_plan.md`.

## Main figures

| Figure | Content | Step and program | Result table |
|---|---|---|---|
| 1 | Study design schematic and test table | 10, `fig1_design.py` | none |
| 2 | Schematic of the atlas measures | 10, `method_schematics.py` | `checks/atlas_checks.txt` (lines P1, panel d) |
| 3a | $L$ of five non-B classes | 02, `igamb` | `widened/sample_class.tsv` |
| 3b | Epithelial Ig CPM against plasma-cell Ig load, slope | 02, `igamb` | `widened/sample_class.tsv`, `widened/summary_widened.txt` |
| 3d | Repertoire own-match against chance | 02, `igfit` | `primary/samples.tsv` |
| 3c | Ig CPM with and without plasma cells | 02, `igamb` | `widened/sample_class.tsv`, `widened/summary_widened.txt` |
| 4a to 4c | Positive control | 05, `igcheck` | `checks/atlas_checks.txt` (lines P1) |
| 4d | Nucleus and cell suspensions | 05, `igcheck` | `checks/n1_sample_class.tsv`, `checks/atlas_checks.txt` (lines N1) |
| 5a, 5b | Ig-high malignant and T/NK fractions | 03, `igluca` | `luca_ighigh/luca_samples.tsv`, `luca_ighigh/luca_summary.txt` |
| 5d | UMIs of Ig-high and Ig-low cells | 05, `igdoublet` | `checks/doublet_samples.tsv` |
| 5c | Ig-high fractions by site | 03, `igmeta` | `luca_sites/meta_samples.tsv` |
| 6a, 6b | Pooled CITE-seq runs, Ig level and $L$ | 06, `citefit` | `cite/cite_lanes.tsv` |
| 6c | CD38 tag shares | 06, `citefit` | `cite/cite_summary.txt` (lines C2) |
| 6d | Plate and droplet libraries, matched pairs | 12, `plate_tests.py` | `plate/ts_pairs.tsv` |
| 6e, 6f | Plate and droplet units of LuCA | 12, `plate_tests.py` | `plate/luca_units.tsv` |
| 7a | $L$ of SCLC tumour cells with and without DERL3 | 04 and 05, `sclcfit` | `sclc/sclc_libraries.tsv`, `checks/sclc_noDERL3/sclc_libraries.tsv` |
| 7b | Ig constant RNA of cell lines | 07, `cellfit` | `cell_lines/rna_lines.tsv` |
| 7c | RNA-protein reference, tandem mass tag set | 07, `cellref` | `cell_lines/rna_protein_genes.tsv`, `cell_lines/rna_protein_reference.txt` |
| 8a, 8b | Xenografts | 09, `pdxfit` | `xeno/pdx_samples.tsv`, `xeno/pdx_summary.txt` |
| 8c | ENCODE DNase-seq of cell lines | 08, `chromfit` | `chromatin/chromatin_summary.txt` |
| 8d to 8f | scATAC enrichment of the Ig J-C elements | 09, `atacfit` | `atac/atac_groups.tsv` |
| 9 | Every test against both predictions | 02 to 09, 12 | `primary/summary.txt`, `widened/summary_widened.txt`, `checks/atlas_checks.txt`, `luca_ighigh/luca_summary.txt`, `luca_sites/meta_summary.txt`, `cite/cite_summary.txt`, `sclc/sclc_summary.txt`, `cell_lines/cellline_summary.txt`, `cell_lines/rna_protein_reference.txt`, `xeno/pdx_summary.txt`, `atac/atac_summary.txt` |

## Supplementary figures and tables

| Item | Content | Step and program | Result table |
|---|---|---|---|
| Figure S1 | Schematic of the single-cell and library-type measures | 10, `method_schematics.py` | none |
| Figures S5 and S6 | Schematics of the single-cohort computations | 10, `method_schematics_cohorts.py` | none |
| Figure S2 | Ig observed against Ig expected from plasma markers | 02, `igamb` | `widened/sample_class.tsv` |
| Figure S3 | RNA-protein reference, ProCan | 07, `cellref` | `cell_lines/rna_protein_genes.tsv` |
| Figure S4 | scATAC coverage over the Ig J-C elements | 09, `atacfit` | `atac/atac_tracks.tsv`, `atac/atac_track_genes.tsv`, `atac/atac_summary.txt` |
| Table 1 | Tests, criteria and outcomes | 02 to 09, 12 | decision lines listed in `config/criteria.tsv` |
| Table S2 | LuCA results per Ig gene and threshold | 03, `igmeta` | `luca_sites/meta_summary.txt` (lines G1) |
| Table S3 | SCLC libraries | 04, `sclcfit` | `sclc/sclc_libraries.tsv` |
| Table S1 | Samples and cells per atlas dataset | 11, `cellcount` | `cell_counts/cell_counts_datasets.tsv` |

## Numbers quoted in the text

| Analysis | Step and program | Result table |
|---|---|---|
| Cell numbers of every cohort | 11, `cellcount` | `cell_counts/cell_counts_summary.txt` |
| Nucleus suspension datasets | 05, `igcheck` | `checks/atlas_checks.txt` |
| Ig threshold of SCLC plasma cells | 05, `sclcfit` | `checks/sclc_plasma_definition.txt` |
| DERL3 shares | 04, `sclcfit` | `sclc/sclc_derl3.tsv` |
| Doublet measure and author doublet calls | 05, `igdoublet` | `checks/doublet_summary.txt` |
| Hepatocellular xenografts by gene and cell (exploratory) | 11, `pdxgenes` | `exploratory/pdx_genes_GSE222791.txt` |
| Carcinoma lines without problematic lines (exploratory) | `scripts/problematic_lines.py` | `exploratory/problematic_lines.txt`, `exploratory/problematic_lines.tsv` |
| Ig-locus genes of carcinoma lines (exploratory) | 11, `lineig` | `exploratory/line_ig_genes.txt` |
| Empty-droplet ambient profile (exploratory) | 11, `citesoup` | `exploratory/cite_soup_summary.txt`, `exploratory/cite_soup_lanes.tsv` |
| UMI dispersion in LuCA (exploratory) | 11, `lucaumi` | `exploratory/luca_umi_summary.txt` |
| Plasma markers left out in turn (exploratory) | 11, `igamb` | `exploratory/plasma_marker_leave_one_out.txt` |
| Epithelial types of the analysis plan (sensitivity) | 11, `igfit`, `igamb`, `igcheck` | `exploratory/plan_labels/` |
| Atlases with the datasets without Ig counts (sensitivity) | 11, `igamb` | `exploratory/keep_no_ig/summary_widened.txt` |
| Stricter assignment rules in the CITE-seq runs (exploratory) | 11, `citefit` | `exploratory/cite_*/cite_summary.txt` |
| Site model by platform (exploratory) | 03, `igmeta` | `luca_sites/meta_summary.txt` (lines M1 sensitivity) |
| Cell barcodes shared between xenograft libraries | 09, `shared_barcodes.py` | `xeno/shared_barcodes.tsv` |
