#!/bin/bash
# Step 11: Amendment 11 exploratory checks (no verdicts) and the numbers of cells analysed (cellcount). Uses the inputs of steps 1, 3, 6, 7 and 9 and the
# result tables of steps 2 to 9.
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
X="$ROOT/x $REPO/config/datasets.tsv"                                                                              # sensitivity analyses
CIGG_KEEP_NO_IG=1 nice -n $NICE $BIN/igamb $X $O/keep_no_ig 2>/dev/null; rm -f $O/keep_no_ig/sample_class.tsv
for p in igfit:primary igamb:widened igcheck:checks; do
  CIGG_EPI=plan nice -n $NICE $BIN/${p%%:*} $X $O/plan_labels/${p##*:} 2>/dev/null
done
CITE_HTO_FOLD=10 nice -n $NICE $BIN/citefit $ROOT/cite $O/cite_hto10
CITE_CLASS_MIN=6 nice -n $NICE $BIN/citefit $ROOT/cite $O/cite_cls6
CITE_PC_SHARE=0.05 nice -n $NICE $BIN/citefit $ROOT/cite $O/cite_pc5
CITE_HTO_FOLD=10 CITE_CLASS_MIN=6 CITE_PC_SHARE=0.05 nice -n $NICE $BIN/citefit $ROOT/cite $O/cite_all
rm -f $O/cite_{hto10,cls6,pc5,all}/*.tsv
nice -n $NICE $BIN/cellcount $ROOT/x $REPO/config/datasets.tsv $ROOT/results $ROOT/luca/luca.obs.tsv.gz \
  $ROOT/results/cell_counts                                                                                       # cell numbers
[ -s $P/cellosaurus_problematic.txt ] || curl -sfG https://api.cellosaurus.org/search/cell-line -o $P/cellosaurus_problematic.txt \
  --data-urlencode 'q=cc:"Problematic cell line"' -d 'fields=id,sy,ac,cc,dr&format=txt&rows=2000'
python3 $REPO/scripts/problematic_lines.py $P/cellosaurus_problematic.txt $P/model_list_latest.csv.gz $ROOT/results          # problematic lines
