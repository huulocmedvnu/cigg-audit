#!/bin/bash
# Compares the result tables under $ROOT/results with the committed copies in results/ (rows sorted, since a few
# tables are written in hash order). Prints SAME or DIFF per file and exits 1 if any file differs.
source "$(dirname "$0")/config.sh"
R=$ROOT/results; C=$REPO/results; bad=0
while read new old; do
  [ -z "$new" ] && continue
  if [ ! -s "$R/$new" ]; then echo "MISSING $new"; bad=1; continue; fi
  if cmp -s <(sort "$R/$new") <(sort "$C/$old"); then echo "SAME  $new"; else echo "DIFF  $new"; bad=1; fi
done <<'LIST'
primary/summary.txt primary_summary.txt
widened/summary_widened.txt widened_summary.txt
luca_amendment2/luca_summary.txt luca_amendment2.txt
luca_amendment3/meta_summary.txt luca_meta.txt
sclc/sclc_summary.txt sclc_amendment4.txt
sclc/sclc_libraries.tsv sclc_libraries.tsv
amendment5/amendment5_atlas.txt amendment5_atlas.txt
amendment5/doublet_summary.txt amendment5_luca_doublets.txt
amendment5/sclc_plasma_definition.txt amendment5_sclc_plasma_definition.txt
sclc/sclc_derl3.tsv amendment5_sclc_derl3.tsv
cite/cite_summary.txt amendment6_cite.txt
cite/cite_lanes.tsv amendment6_cite_lanes.tsv
cell_lines/cellline_summary.txt amendment7_cell_lines.txt
cell_lines/cellline_lines.tsv amendment7_cell_lines.tsv
cell_lines/rna_lines.tsv amendment7_rna_lines.tsv
cell_lines/rna_protein_reference.txt amendment8_rna_protein_reference.txt
chromatin/chromatin_summary.txt amendment9_chromatin_summary.txt
chromatin/chromatin_lines.tsv amendment9_chromatin_lines.tsv
chromatin/chromatin_experiments.tsv amendment9_chromatin_experiments.tsv
xeno/pdx_summary.txt amendment10_xenograft.txt
xeno/pdx_samples.tsv amendment10_xenograft_samples.tsv
atac/atac_summary.txt amendment10_atac.txt
atac/atac_groups.tsv amendment10_atac_groups.tsv
atac/atac_track_genes.tsv amendment10_atac_track_genes.tsv
amendment11/pdx_genes_GSE222791.txt amendment11_pdx_genes.txt
amendment11/line_ig_genes.txt amendment11_line_ig_genes.txt
amendment11/cite_soup_summary.txt amendment11_cite_soup.txt
amendment11/cite_soup_lanes.tsv amendment11_cite_soup_lanes.tsv
amendment11/luca_umi_summary.txt amendment11_luca_umi.txt
amendment11/plasma_marker_leave_one_out.txt amendment11_marker_loo.txt
cell_counts/cell_counts_summary.txt cell_counts_summary.txt
cell_counts/cell_counts_datasets.tsv cell_counts_datasets.tsv
LIST
exit $bad
