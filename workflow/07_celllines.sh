#!/bin/bash
# Step 7: Amendment 7, Ig constant RNA and protein in cancer cell lines (Cell Model Passports RNA-seq, ProCan,
# CCLE TMT proteomics; about 1.2 GB transferred) -> cellfit.
set -o pipefail
source "$(dirname "$0")/config.sh"
D=$ROOT/prot; mkdir -p $D; cd $D
S=https://cog.sanger.ac.uk/cmp/download
[ -s model_list_latest.csv.gz ] || curl -sfO $S/model_list_latest.csv.gz
[ -s Protein_matrix_averaged_20221214.tsv ] || { curl -sfO $S/Proteomics_20221214.zip && unzip -o -q Proteomics_20221214.zip Protein_matrix_averaged_20221214.tsv; }
[ -s rnaseq_tpm_20220624.csv ] || { curl -sfO $S/rnaseq_all_20220624.zip && unzip -o -q rnaseq_all_20220624.zip rnaseq_tpm_20220624.csv; }
[ -s Table_S2_Protein_Quant_Normalized.xlsx ] || curl -sfO https://gygi.hms.harvard.edu/data/ccle/Table_S2_Protein_Quant_Normalized.xlsx
nice -n $NICE $BIN/cellfit model_list_latest.csv.gz rnaseq_tpm_20220624.csv Protein_matrix_averaged_20221214.tsv \
  Table_S2_Protein_Quant_Normalized.xlsx $ROOT/results/cell_lines
nice -n $NICE $BIN/cellref model_list_latest.csv.gz rnaseq_tpm_20220624.csv Protein_matrix_averaged_20221214.tsv \
  Table_S2_Protein_Quant_Normalized.xlsx $ROOT/results/cell_lines
