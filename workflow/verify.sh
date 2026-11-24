#!/bin/bash
# Compares every result table under $ROOT/results with the committed copy at the same path in results/ (rows
# sorted, since a few tables are written in hash order). Prints SAME, DIFF or MISSING per file and exits 1 on any
# difference. Then checks the decision lines against config/criteria.tsv (workflow/check_criteria.sh).
source "$(dirname "$0")/config.sh"
R=$ROOT/results; C=$REPO/results; bad=0; n=0
while IFS= read -r f; do
  n=$((n + 1))
  if [ ! -s "$R/$f" ]; then echo "MISSING $f"; bad=1; continue; fi
  if cmp -s <(sort "$R/$f") <(sort "$C/$f"); then echo "SAME  $f"; else echo "DIFF  $f"; bad=1; fi
done < <(cd "$C" && find . -type f ! -name README.md | sed 's#^\./##' | sort)
echo "$n tables compared"
RESULTS=$R bash $REPO/workflow/check_criteria.sh || bad=1
exit $bad
