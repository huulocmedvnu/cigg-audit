#!/bin/bash
# Step 3: LuCA replication of the Ig-high malignant cell definition.
# Amendment 2 (igluca) uses the step-1 per-cell sums; Amendment 3 (igmeta) re-extracts LuCA with single-gene
# per-cell counts and all author obs columns (igcell), then deletes the h5ad.
set -o pipefail
source "$(dirname "$0")/config.sh"
LUCA=1e6a6ef9-7ec9-4c90-bbfb-2ad3c3165fd1
D=$ROOT/luca; mkdir -p $D
$BIN/igluca $ROOT/x/$LUCA $ROOT/results/luca_amendment2
read ver bytes < <(awk -F'\t' -v i=$LUCA '$1==i{print $2, $3}' $REPO/config/datasets.tsv)
[ "$(stat -c %s $D/luca.h5ad 2>/dev/null)" = "$bytes" ] || bash $REPO/workflow/fastdl.sh https://datasets.cellxgene.cziscience.com/$ver.h5ad $D/luca.h5ad 12
nice -n $NICE $BIN/igcell $D/luca.h5ad $D/luca && rm -f $D/luca.h5ad
$BIN/igmeta $D/luca $ROOT/results/luca_amendment3
