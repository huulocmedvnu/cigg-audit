#!/bin/bash
# Step 5: Amendment 5 (positive control and suspension type on the atlas tables, doublets in LuCA,
# SCLC plasma definition sensitivity). Uses outputs of steps 1, 3 and 4 only (seconds).
source "$(dirname "$0")/config.sh"
$BIN/igcheck $ROOT/x $REPO/config/datasets.tsv $ROOT/results/checks
$BIN/igdoublet $ROOT/luca/luca $ROOT/results/checks
E=$ROOT/results/checks/sclc_plasma_definition.txt; : > $E
for pm_ig in "5 20" "5 50" "5 100" "5 300" "5 1000" "10 0"; do
  set -- $pm_ig
  SCLC_PC_PM=$1 SCLC_PC_IG=$2 $BIN/sclcfit $ROOT/sclc/out $REPO/config/sclc_runs.tsv $ROOT/results/checks/sclc_pm$1_ig$2 2>/dev/null
  { echo "plasma markers >= $1, Ig constant >= $2"; grep -E '^patient' $ROOT/results/checks/sclc_pm$1_ig$2/sclc_summary.txt; } >> $E
done
cat $E
# plasma-marker set without DERL3 (expressed by neuroendocrine tumour cells)
SCLC_PM_GENES=JCHAIN,MZB1,TNFRSF17 $BIN/sclcfit $ROOT/sclc/out $REPO/config/sclc_runs.tsv $ROOT/results/checks/sclc_noDERL3 2>/dev/null
{ echo "plasma markers JCHAIN, MZB1, TNFRSF17 (no DERL3) >= 5, Ig constant >= 100"; grep -E '^patient|own-match' $ROOT/results/checks/sclc_noDERL3/sclc_summary.txt; } >> $E
