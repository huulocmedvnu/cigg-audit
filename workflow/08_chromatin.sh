#!/bin/bash
# Step 8: Amendment 9, Ig locus accessibility in ENCODE DNase-seq peaks of cell lines (about 0.4 GB) -> chromfit.
set -o pipefail
source "$(dirname "$0")/config.sh"
D=$ROOT/encode; mkdir -p $D/peaks
GTF=${GTF:-$ROOT/Homo_sapiens.GRCh38.110.gtf.gz}
[ -s $GTF ] || curl -sfL -o $GTF https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.gtf.gz
tail -n +2 $REPO/config/encode_dnase_peaks.tsv | cut -f3 | while read f; do
  [ -s $D/peaks/$f.bed.gz ] || curl -sfL --retry 5 -o $D/peaks/$f.bed.gz https://www.encodeproject.org/files/$f/@@download/$f.bed.gz
done
nice -n $NICE $BIN/chromfit $GTF $REPO/config/encode_dnase_peaks.tsv $D/peaks $ROOT/prot/model_list_latest.csv.gz \
  $ROOT/prot/rnaseq_tpm_20220624.csv $ROOT/results/chromatin
