#!/bin/bash
# Checks the decision line of every pre-specified test (config/criteria.tsv, mirroring Table 1) in the result tables
# of $RESULTS (default $ROOT/results). Prints OK or DRIFT per test and exits 1 if any outcome changed.
source "$(dirname "$0")/config.sh"
R=${RESULTS:-$ROOT/results}; bad=0
while IFS=$'\t' read -r id test status file line expected criterion; do
  [ "$id" = id ] && continue
  got=$(grep -m1 -E "$(printf %b "$line")" "$R/$file" 2>/dev/null)
  if [ -n "$got" ] && grep -qF "$expected" <<< "$got"; then echo "OK     $id $test: $expected"; else echo "DRIFT  $id $test: expected '$expected'"; bad=1; fi
done < $REPO/config/criteria.tsv
exit $bad
