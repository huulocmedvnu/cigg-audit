#!/bin/bash
# Step 11: Amendment 11 exploratory checks (no verdicts) and the numbers of cells analysed (cellcount). Uses inputs of steps 1, 3, 6, 7 and 9 only (minutes).
set -eo pipefail
source "$(dirname "$0")/config.sh"
O=$ROOT/results/exploratory; mkdir -p $O
nice -n $NICE $BIN/pdxgenes $REPO/config/pdx_samples.tsv $ROOT/xeno GSE222791 $O                              # E2
P=$ROOT/prot
nice -n $NICE $BIN/lineig $P/model_list_latest.csv.gz $P/rnaseq_tpm_20220624.csv $P/Protein_matrix_averaged_20221214.tsv \
  $P/Table_S2_Protein_Quant_Normalized.xlsx $O                                                                    # E3
nice -n $NICE $BIN/citesoup $ROOT/cite $O                                                                         # E4
nice -n $NICE $BIN/lucaumi $ROOT/luca/luca $O                                                                     # E5
: > $O/plasma_marker_leave_one_out.txt                                                                            # E6
for drop in JCHAIN MZB1 DERL3 TNFRSF17; do
  keep=$(echo JCHAIN,MZB1,DERL3,TNFRSF17 | tr ',' '\n' | grep -vx $drop | paste -sd,)
  CIGG_PLASMA_GENES=$keep nice -n $NICE $BIN/igamb $ROOT/x $REPO/config/datasets.tsv $O/loo_$drop 2>/dev/null
  { echo "without $drop"; grep -E '^(Epi|Tnk|Fib|Endo|Mye)\s' $O/loo_$drop/summary_widened.txt; } >> $O/plasma_marker_leave_one_out.txt
done
nice -n $NICE $BIN/cellcount $ROOT/x $REPO/config/datasets.tsv $ROOT/results $ROOT/luca/luca.obs.tsv.gz \
  $ROOT/results/cell_counts                                                                                       # cell numbers
