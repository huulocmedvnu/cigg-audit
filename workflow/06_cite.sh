#!/bin/bash
# Step 6: Amendment 6, CITE-seq lanes of GSE154826 (raw feature-barcode matrices, about 2.3 GB) -> citefit.
set -o pipefail
source "$(dirname "$0")/config.sh"
D=$ROOT/cite; mkdir -p $D
G=https://ftp.ncbi.nlm.nih.gov/geo/series/GSE154nnn/GSE154826/suppl
[ -s $D/sample_annots.csv ] || curl -sf $G/GSE154826_sample_annots.csv.gz | gunzip > $D/sample_annots.csv
for b in 342 343 344 345 346 347 348 48 51 52 53 54 55 56 88 89 90 91 92 93; do
  [ -s $D/$b.done ] && continue
  curl -sf --retry 5 -o $D/$b.tar.gz $G/GSE154826_amp_batch_ID_$b.tar.gz && mkdir -p $D/$b && tar xzf $D/$b.tar.gz -C $D/$b \
    && rm $D/$b.tar.gz && echo ok > $D/$b.done && echo "lane $b"
done
nice -n $NICE $BIN/citefit $D $ROOT/results/cite
