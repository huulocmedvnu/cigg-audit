#!/bin/bash
# Step 9: Amendment 10. X: xenograft scRNA-seq on a combined human and mouse reference (about 4 GB) -> pdxfit.
# A: colorectal cancer scATAC fragments of Becker et al. 2022 (GSE201349, about 13 GB) with the published cell
# labels (immune and epithelial ATAC cell-type tables linked from github.com/winstonbecker/scCRC_continuum) -> atacfit.
set -o pipefail
source "$(dirname "$0")/config.sh"
GTF=${GTF:-$ROOT/Homo_sapiens.GRCh38.110.gtf.gz}
# X
X=$ROOT/xeno; mkdir -p $X
tail -n +2 $REPO/config/pdx_samples.tsv | while IFS=$'\t' read se sa pr ho fb mb rd; do
  [ "$fb" -gt 500000 ] || continue            # human-only references are not downloaded
  d=$X/${pr%[_.]}; mkdir -p $d
  if [[ $pr == GSE* ]]; then base=https://ftp.ncbi.nlm.nih.gov/geo/series/${se:0:${#se}-3}nnn/$se/suppl
  else base=https://ftp.ncbi.nlm.nih.gov/geo/samples/${sa:0:${#sa}-3}nnn/$sa/suppl; fi
  for f in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz; do
    for t in 1 2 3 4 5; do
      gzip -t $d/$f 2>/dev/null && break
      curl -sfL -m 3600 -o $d/$f "$base/${pr}$f"; sleep 5
    done
  done
done
nice -n $NICE $BIN/pdxfit $REPO/config/pdx_samples.tsv $X $ROOT/results/xeno
nice -n $NICE python3 $REPO/scripts/shared_barcodes.py $REPO/config/pdx_samples.tsv $X $ROOT/results/xeno/shared_barcodes.tsv
# A
A=$ROOT/atac; mkdir -p $A/frag
GD=https://drive.usercontent.google.com/download
for x in immune_celltypes_atac.tsv:17a9JlMDXzfB0_uzQRWd316GuH-ED6lwq:80ebc08485c56f50d95108567f1da4ca \
         epithelial_celltypes_atac.tsv:1Jc6K84-rQARHeZnjnCy1VzmlFVTUZQbV:c24b86ba794f0b95705337b272dd5277; do
  IFS=: read f id md <<< "$x"
  [ "$(md5sum < $A/$f 2>/dev/null | cut -d' ' -f1)" = "$md" ] || curl -sfL -o $A/$f "$GD?id=$id&export=download&confirm=t"
  [ "$(md5sum < $A/$f | cut -d' ' -f1)" = "$md" ] || { echo "label file $f does not match the published version"; exit 1; }
done
B=https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6058nnn
ARGS=()
for x in GSM6058842:CRC-1-8810-D:20200917 GSM6058843:CRC-2-15564-D:20200917 GSM6058844:CRC-3-11773-D:20200917 \
         GSM6058845:CRC-4-8456-D:20200917 GSM6058785:A001-C-218-D:20200214 GSM6058812:A014-C-002-D:20200811; do
  IFS=: read g s dt <<< "$x"; f=${g}_${s}_${dt}_fragments.tsv.gz
  for t in 1 2 3 4 5; do gzip -t $A/frag/$f 2>/dev/null && break; curl -sfL -C - -m 7200 -o $A/frag/$f $B/$g/suppl/$f; sleep 5; done
  ARGS+=("$s=$A/frag/$f")
done
nice -n $NICE $BIN/atacfit $GTF $A/immune_celltypes_atac.tsv,$A/epithelial_celltypes_atac.tsv $ROOT/results/atac "${ARGS[@]}"
