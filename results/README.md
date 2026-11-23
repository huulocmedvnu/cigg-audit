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
| `amendment5_sclc_exploratory.txt` | `workflow/05_checks.sh` (sclcfit, varied plasma definition) | Amendment 5 E (exploratory) |

Per-sample tables are written next to each summary under `$ROOT/results` when the workflow is run.
