#!/bin/bash
# Step 12: plate-based versus droplet libraries in Tabula Sapiens and LuCA (Amendment 12). Needs a Python 3.12
# environment with cellxgene-census, pandas and SciPy, given by CENSUS_PY (default python3).
set -eo pipefail
source "$(dirname "$0")/config.sh"
PY=${CENSUS_PY:-python3}; mkdir -p $ROOT/plate $ROOT/results/plate
nice -n $NICE $PY $REPO/scripts/plate_extract.py $ROOT/plate
nice -n $NICE $PY $REPO/scripts/plate_tests.py $ROOT/plate $ROOT/results/plate
