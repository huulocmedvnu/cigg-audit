#!/bin/bash
# Step 4: SCLC dataset of Wu et al. 2023 (PRJNA903556). The aligned SRA runs carry the Cell Ranger CB/UB tags;
# reads in the panel regions are retrieved with sam-dump --aligned-region and counted per barcode with samig.
# Panel and regions come from Ensembl 110 via mkpanel (config/ holds the files used).
set -o pipefail
source "$(dirname "$0")/config.sh"
D=$ROOT/sclc; mkdir -p $D/out $D/done; cd $D
GTF=${GTF:-$D/Homo_sapiens.GRCh38.110.gtf.gz}
[ -s $GTF ] || curl -sL -o $GTF https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/Homo_sapiens.GRCh38.110.gtf.gz
$BIN/mkpanel $GTF panel_exons.tsv regions.txt
args=$(sed 's/^/--aligned-region /' regions.txt | tr '\n' ' ')
log(){ echo "$(date -u +%FT%TZ) $*" >> $D/run.log; }
one(){ set -o pipefail; r=$1; n=$2; [ -e done/$r ] && return
  for t in 1 2 3; do
    if nice -n $NICE $SRAENV/bin/sam-dump $args $r 2>> out/$r.err | nice -n $NICE $BIN/samig panel_exons.tsv out/${r}_$n 2>> out/$r.err; then touch done/$r; log "OK $r $n"; return; fi
    log "RETRY $r $t"; sleep 60; done; log "FAIL $r"; }
export -f one log; export D SRAENV BIN NICE args
grep -P '\tsc_' $REPO/config/sclc_runs.tsv | xargs -P 2 -L 1 bash -c 'one "$0" "$1"'
for r in $(grep -P '\tsc_' $REPO/config/sclc_runs.tsv | cut -f1); do
  [ -e done/$r ] || { log "INCOMPLETE $r"; echo "run $r is incomplete, see $D/run.log"; exit 1; }
done
log "SCLC ALL DONE"
$BIN/sclcfit $D/out $REPO/config/sclc_runs.tsv $ROOT/results/sclc
