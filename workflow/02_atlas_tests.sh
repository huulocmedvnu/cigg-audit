#!/bin/bash
# Step 2: atlas-wide tests on the extracted tables (seconds). Primary plan: igfit; Amendment 1: igamb.
source "$(dirname "$0")/config.sh"
mkdir -p $ROOT/results
$BIN/igfit $ROOT/x $REPO/config/datasets.tsv $ROOT/results/primary
$BIN/igamb $ROOT/x $REPO/config/datasets.tsv $ROOT/results/widened
