#!/bin/bash
# Step 10: figures of the article from the result tables of steps 2-9 (python3 with plotly and kaleido; rsvg-convert
# for the schematic). Collects the tables of $RESULTS (default $ROOT/results; set RESULTS=results to draw from the
# committed tables) into $ROOT/figdata and writes PDF, SVG and 600 dpi PNG files to $ROOT/figures.
set -eo pipefail
source "$(dirname "$0")/config.sh"
R=${RESULTS:-$ROOT/results}; F=$ROOT/figdata; O=$ROOT/figures; mkdir -p $F $O
cp $R/primary/samples.tsv $F/primary_samples.tsv
cp $R/primary/summary.txt $F/primary_summary.txt
cp $R/widened/sample_class.tsv $F/widened_sample_class.tsv
cp $R/luca_ighigh/luca_samples.tsv $F/luca_samples.tsv
cp $R/luca_ighigh/luca_summary.txt $F/luca_summary.txt
cp $R/luca_sites/meta_samples.tsv $F/meta_samples.tsv
cp $R/widened/summary_widened.txt $F/widened_summary.txt
cp $R/checks/atlas_checks.txt $R/checks/n1_sample_class.tsv $R/checks/doublet_samples.tsv $R/checks/p1_samples.tsv $F/
cp $R/sclc/sclc_libraries.tsv $F/sclc_libraries.tsv
cp $R/checks/sclc_noDERL3/sclc_libraries.tsv $F/sclc_noDERL3_libraries.tsv
cp $R/cite/cite_lanes.tsv $F/cite_lanes.tsv
cp $R/cite/cite_summary.txt $F/cite_summary.txt
cp $R/cell_lines/rna_protein_genes.tsv $F/rna_protein_genes.tsv
cp $R/cell_lines/rna_lines.tsv $F/rna_lines.tsv
cp $R/cell_lines/rna_protein_reference.txt $F/rna_protein_reference.txt
cp $R/chromatin/chromatin_summary.txt $F/chromatin_summary.txt
cp $R/xeno/pdx_samples.tsv $F/xeno_samples.tsv
cp $R/xeno/pdx_summary.txt $F/pdx_summary.txt
cp $R/atac/atac_groups.tsv $F/atac_groups.tsv
cp $R/atac/atac_summary.txt $R/atac/atac_tracks.tsv $R/atac/atac_track_genes.tsv $F/
cp $R/sclc/sclc_summary.txt $F/sclc_summary.txt
cp $R/luca_sites/meta_summary.txt $F/meta_summary.txt
cp $R/cell_lines/cellline_summary.txt $F/cellline_summary.txt
cp $R/plate/ts_pairs.tsv $F/plate_ts_pairs.tsv
cp $R/plate/luca_units.tsv $F/plate_luca_units.tsv
cp $R/plate/plate_summary.txt $F/plate_summary.txt
FIGDATA=$F FIGOUT=$O python3 $REPO/figures/make_figures.py
python3 $REPO/figures/method_schematics.py $F $O
rsvg-convert -d 600 -p 600 $REPO/figures/fig1_design.svg -o $O/fig1_design.png
rsvg-convert -f pdf $REPO/figures/fig1_design.svg -o $O/fig1_design.pdf
