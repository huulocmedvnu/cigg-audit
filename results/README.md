# Results

Summaries produced by the workflow for the study (inputs: Census 2025-11-08 datasets in `config/datasets.tsv`).

| File | Produced by | Plan section |
|---|---|---|
| `primary_summary.txt` | `workflow/02_atlas_tests.sh` (igfit) | primary verdict |
| `widened_summary.txt` | `workflow/02_atlas_tests.sh` (igamb) | Amendment 1 |
| `luca_amendment2.txt` | `workflow/03_luca.sh` (igluca) | Amendment 2 |
| `luca_meta.txt` | `workflow/03_luca.sh` (igmeta) | Amendment 3 |
| `sclc_amendment4.txt`, `sclc_libraries.tsv` | `workflow/04_sclc.sh` (sclcfit) | Amendment 4 |

Per-sample tables are written next to each summary under `$ROOT/results` when the workflow is run.
