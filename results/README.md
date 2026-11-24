# Derived tables

Every table written by the workflow, at the path it has under `$ROOT/results` after a full run. `workflow/verify.sh`
compares a new run with these files, and `make verify-fast` draws all figures from them. `docs/provenance.md` maps
the tables to figures and tables of the article, and `docs/analysis_plan.md` gives the plan section of each
analysis. Tables are tab-separated with a header row. Summary files (`*.txt`) hold one line per estimate, with the
decision lines of pre-specified tests beginning with `VERDICT` (listed in `config/criteria.tsv`).

| Folder | Step and program | Content | Plan section |
|---|---|---|---|
| `primary/` | 2, `igfit` | epithelial $L$ and repertoire own-match per sample (`samples.tsv`) and by tissue (`summary.txt`) | primary analysis |
| `widened/` | 2, `igamb` | $L$, Ig CPM and plasma-cell Ig load per sample and class, slopes and plasma-free medians | Amendment 1 |
| `luca_ighigh/` | 3, `igluca` | Ig-high fractions, matched-depth ratio and $L$ per LuCA sample at three thresholds | Amendment 2 |
| `luca_sites/` | 3, `igmeta` | per-gene definitions, CD274 contrast and site model in LuCA | Amendment 3 |
| `sclc/` | 4, `sclcfit` | small cell lung cancer libraries and DERL3 shares | Amendment 4 |
| `checks/` | 5, `igcheck`, `igdoublet`, `sclcfit` | positive control and suspension type (`atlas_checks.txt`, `p1_samples.tsv`, `n1_sample_class.tsv`), doublet tests, SCLC plasma-cell definitions and the analysis without DERL3 | Amendment 5 |
| `cite/` | 6, `citefit` | pooled CITE-seq runs, antibody tags, $L$ per run, sample and class | Amendment 6 |
| `cell_lines/` | 7, `cellfit`, `cellref` | Ig RNA and protein per line, RNA-protein reference per gene | Amendments 7 and 8 |
| `chromatin/` | 8, `chromfit` | Ig J-C element accessibility per ENCODE experiment and line | Amendment 9 |
| `xeno/` | 9, `pdxfit` | species of Ig in human tumour cells per xenograft sample | Amendment 10 |
| `atac/` | 9, `atacfit` | scATAC enrichment per tumour, group and element, coverage tracks | Amendment 10 |
| `exploratory/` | 11, `pdxgenes`, `lineig`, `citesoup`, `lucaumi`, `igamb` | exploratory checks without decision rules, including $L$ with each plasma marker left out (`loo_*`) | Amendment 11 |
| `cell_counts/` | 11, `cellcount` | samples and cells per atlas dataset and class (Table S3) and per cohort | data description |

License of the tables: CC BY 4.0.
