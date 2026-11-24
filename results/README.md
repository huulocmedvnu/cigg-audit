# Results

Summaries produced by the workflow for the study (inputs: Census 2025-11-08 datasets in `config/datasets.tsv`).

| File | Produced by | Plan section |
|---|---|---|
| `primary_summary.txt` | `workflow/02_atlas_tests.sh` (igfit) | primary verdict |
| `widened_summary.txt` | `workflow/02_atlas_tests.sh` (igamb) | Amendment 1 |
| `luca_amendment2.txt` | `workflow/03_luca.sh` (igluca) | Amendment 2 |
| `luca_meta.txt` | `workflow/03_luca.sh` (igmeta) | Amendment 3 |
| `sclc_amendment4.txt`, `sclc_libraries.tsv` | `workflow/04_sclc.sh` (sclcfit) | Amendment 4 |
| `amendment5_atlas.txt` | `workflow/05_checks.sh` (igcheck) | Amendment 5 P1, N1 |
| `amendment5_luca_doublets.txt` | `workflow/05_checks.sh` (igdoublet) | Amendment 5 D |
| `amendment6_cite.txt`, `amendment6_cite_lanes.tsv` | `workflow/06_cite.sh` (citefit) | Amendment 6 |
| `amendment7_cell_lines.txt`, `amendment7_cell_lines.tsv` | `workflow/07_celllines.sh` (cellfit) | Amendment 7 |
| `amendment8_rna_protein_reference.txt` | `workflow/07_celllines.sh` (cellref) | Amendment 8 |
| `amendment9_chromatin_summary.txt`, `amendment9_chromatin_lines.tsv`, `amendment9_chromatin_experiments.tsv` | `workflow/08_chromatin.sh` (chromfit) | Amendment 9 |
| `amendment5_sclc_plasma_definition.txt` | `workflow/05_checks.sh` (sclcfit, varied plasma definition and marker set) | Amendment 5 E (exploratory) |
| `amendment5_sclc_derl3.tsv` | `workflow/04_sclc.sh` (sclcfit) | Amendment 5 E (exploratory, DERL3 in tumour cells) |
| `amendment7_rna_lines.tsv` | `workflow/07_celllines.sh` (cellfit) | Amendment 7 R1, all lines with RNA-seq |
| `amendment10_xenograft.txt`, `amendment10_xenograft_samples.tsv` | `workflow/09_xeno_atac.sh` (pdxfit) | Amendment 10 X |
| `amendment10_atac.txt`, `amendment10_atac_groups.tsv` | `workflow/09_xeno_atac.sh` (atacfit) | Amendment 10 A |
| `amendment10_atac_tracks.tsv.gz`, `amendment10_atac_track_genes.tsv` | `workflow/09_xeno_atac.sh` (atacfit) | fragment coverage over the Ig J-C elements, Figure S3 |
| `amendment11_pdx_genes.txt` | `workflow/11_review_checks.sh` (pdxgenes) | Amendment 11 E2 |
| `amendment11_line_ig_genes.txt` | `workflow/11_review_checks.sh` (lineig) | Amendment 11 E3 |
| `amendment11_cite_soup.txt`, `amendment11_cite_soup_lanes.tsv` | `workflow/11_review_checks.sh` (citesoup) | Amendment 11 E4 |
| `amendment11_luca_umi.txt` | `workflow/11_review_checks.sh` (lucaumi) | Amendment 11 E5 |
| `cell_counts_summary.txt`, `cell_counts_datasets.tsv` | `workflow/11_review_checks.sh` (cellcount) | numbers of cells analysed, Additional file 2: Table S3 |
| `amendment11_marker_loo.txt` | `workflow/11_review_checks.sh` (igamb, one marker left out) | Amendment 11 E6 |

`workflow/verify.sh` compares a new run with these files.

Per-sample tables are written next to each summary under `$ROOT/results` when the workflow is run.
