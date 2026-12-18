#!/bin/bash
# Step 1: for each Census dataset (config/datasets.tsv, smallest first): download the source h5ad,
# extract per-group Ig/marker sums and per-cell records with igx, delete the h5ad. Resumable (done markers).
# Peak disk use = largest h5ad (45 GB). Output: $ROOT/x/<dataset_id>.{groups.tsv,pb.tsv,cells.bin,info.txt}
source "$(dirname "$0")/config.sh"
R=$ROOT; mkdir -p $R/h5ad $R/x $R/done $R/logs
log(){ echo "$(date -u +%FT%TZ) $*" >> $R/logs/extract.log; }
tail -n +2 $REPO/config/datasets.tsv | while IFS=$'\t' read id ver bytes rest; do
  [ -e $R/done/$id ] && continue
  f=$R/h5ad/$id.h5ad
  if [ "$(stat -c %s $f 2>/dev/null)" != "$bytes" ]; then
    for t in 1 2 3; do bash $REPO/workflow/fastdl.sh https://datasets.cellxgene.cziscience.com/$ver.h5ad $f 12 && break; sleep 30; done
  fi
  [ "$(stat -c %s $f 2>/dev/null)" = "$bytes" ] || { log "FETCH FAIL $id"; rm -f $f*; continue; }
  if nice -n $NICE $BIN/igx $f $R/x/$id 2>> $R/logs/igx.err; then touch $R/done/$id; log "OK $id $bytes"; else log "IGX FAIL $id"; fi
  rm -f $f
done
for id in $(tail -n +2 $REPO/config/datasets.tsv | cut -f1); do
  [ -e $R/done/$id ] || { log "INCOMPLETE $id"; echo "dataset $id is incomplete, see $R/logs/extract.log"; exit 1; }
done
log "ALL DONE"
