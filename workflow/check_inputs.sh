#!/bin/bash
# Checks downloaded inputs under $ROOT against config/inputs.md5 (files kept after their step: cell-line tables,
# CITE-seq lanes, ENCODE peaks, xenograft matrices, scATAC fragments and labels, Ensembl GTF). Census h5ad files
# are deleted after extraction and are pinned instead by version id and size in config/datasets.tsv.
source "$(dirname "$0")/config.sh"
cd $ROOT && md5sum -c --quiet $REPO/config/inputs.md5 && echo "all listed inputs match"
