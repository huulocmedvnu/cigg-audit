#!/bin/bash
# Runs every step in order, records wall time and peak memory of each step in $ROOT/timing.tsv, then compares
# the new result tables with the committed ones (workflow/verify.sh).
set -o pipefail
source "$(dirname "$0")/config.sh"
mkdir -p $ROOT/logs
[ -s $ROOT/timing.tsv ] || printf "step\texit\twall_s\tpeak_rss_mb\n" > $ROOT/timing.tsv
# STEPS selects a subset, for example STEPS="02_atlas_tests 05_checks" when the inputs of earlier steps exist.
STEPS=${STEPS:-"00_setup 01_extract 02_atlas_tests 03_luca 04_sclc 05_checks 06_cite 07_celllines 08_chromatin 09_xeno_atac 11_review_checks 12_plate 10_figures"}
for s in $STEPS; do
  /usr/bin/time -f "%e %M" -o $ROOT/logs/$s.time bash $REPO/workflow/$s.sh > $ROOT/logs/$s.log 2>&1; e=$?
  read w m < $ROOT/logs/$s.time
  printf "%s\t%s\t%.0f\t%.0f\n" $s $e $w $(echo "$m / 1024" | bc -l) >> $ROOT/timing.tsv
  [ $e -eq 0 ] || { echo "step $s failed, see $ROOT/logs/$s.log"; exit 1; }
done
bash $REPO/workflow/verify.sh
