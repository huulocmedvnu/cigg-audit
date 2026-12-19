# Audit: immunoglobulin transcripts in non-B cells (cancer-derived Ig) vs ambient plasma-cell RNA

Fixed before any extraction result.

## Question
Immunoglobulin (Ig) transcripts detected in epithelial and malignant cells by droplet scRNA-seq are
reported as non-B-cell (cancer-derived) Ig. Plasma cells carry very high Ig mRNA, and cell-free RNA
from them enters every droplet of the same sample. If epithelial Ig is ambient, it must carry the
plasma-cell signature of the same sample; intrinsic Ig has no reason to.

## Data
CELLxGENE Census 2025-11-08 source h5ad files of the 74 datasets with >= 50 primary plasma cells and
>= 500 primary epithelial cells (list in config/datasets.tsv). Raw counts only, primary cells only.

## Units
Sample = dataset x donor_id (x library/sample column when present). Evaluable sample: >= 20 plasma
cells and >= 50 epithelial cells, epithelial cell Ig constant-region UMIs >= 20.
Cell classes from cell_type: plasma (plasma cell, plasmablast), B (other B cells), epithelial
(epithelial, keratinocyte, hepatocyte, enterocyte, malignant, alveolar, basal, club, goblet, ductal,
luminal, tubule), comparator non-B non-epithelial classes (T/NK, fibroblast, endothelial, myeloid).

## Measures (per evaluable sample)
1. Plasma-marker ratio. Q = Ig constant UMIs / (JCHAIN + MZB1 + DERL3 + TNFRSF17 UMIs), pooled over
   cells of a class. L = log2(Q_epithelial / Q_plasma). Ambient predicts L near 0; intrinsic Ig
   without plasma-cell programme predicts L >> 0.
2. Repertoire fingerprint (primary). Vector of IGHV, IGKV, IGLV and constant-region UMIs, square-root
   transformed. Cosine similarity of the epithelial vector with the plasma vector of the same sample
   and with plasma vectors of every other sample of the same dataset. Own-match = own sample ranks
   first. Cross-sample null: chance rank-1 probability = 1 / number of samples compared.
3. Comparator classes: Ig CPM in epithelial vs T/NK, fibroblast, endothelial cells of the same sample.

## Verdict
- AMBIENT (audit GO): own-match in >= 70% of evaluable samples and above the cross-sample chance rate
  (one-sided binomial P < 0.001), median L within [-1, 1], and both hold in >= 3 tissues including
  >= 1 cancer dataset.
- INTRINSIC signal: in cancer epithelium, median L > 2 and own-match <= 2 x chance.
- Otherwise INCONCLUSIVE.
Analyses by tissue, disease, malignant vs normal epithelium and plasma-free samples are exploratory.

## Amendment 1 (widened scope, fixed before the full 74-dataset result)
Disclosure: an interim run of `igfit` on the first 17 datasets (126 samples) had been looked at. It used
the original rules only. The original primary verdict stays as above and is reported unchanged.

Widened question: are Ig transcripts in ANY non-B cell class explained by ambient plasma-cell RNA?
Classes: epithelial, T/NK, fibroblast/stromal, endothelial, myeloid (cell_type mapping as above).

Measures per sample x class (class >= 20 cells; sample >= 20 plasma cells):
1. L_class = log2(Q_class / Q_plasma) as above.
2. Ambient load A = plasma-cell Ig constant UMIs / all UMIs of the sample (Ig share of the soup).
   Ambient predicts Ig CPM of each non-B class proportional to A: slope b of log10(CPM_class) on
   log10(A) across samples, per class, from ordinary least squares with dataset fixed effects.
3. Plasma-free control: samples with 0 plasma and 0 B cells; Ig CPM of non-B classes.

Widened verdict:
- AMBIENT-GENERAL: in every class with >= 30 evaluable samples, median L_class within [-1, 1] and
  b in [0.5, 1.5] with 95% CI excluding 0.
- CLASS-SPECIFIC SIGNAL: a class with median L_class > 2 (Ig without the plasma programme), reported
  by class and tissue.
- Otherwise INCONCLUSIVE.

## Amendment 2: replication of the "Ig-high malignant cell" claim in LuCA (fixed before LuCA analysis)
Target claim (Nat Commun 2026, PMID 41975179, controlled-access data): NSCLC malignant cells with high Ig
(IGHG4/IGHG1/IGHA1/IGHG2) form an Ig-high state linked to lymph node metastasis and PD-L1.
Data: LuCA extended atlas in the 74-dataset extraction (primary cells, raw counts, per-cell records).
Only per-cell sums are used (cell UMIs N, Ig constant UMIs, plasma marker UMIs).

Definitions per sample (donor x sample): malignant = cell_type "malignant cell"; T/NK reference = T and NK
classes (cells that cannot make Ig). Ig-high cell: Ig constant CPM >= 1000 (sensitivity 300, 3000).
Plasma load A as in Amendment 1. Evaluable sample: >= 50 malignant, >= 50 T/NK, >= 10 plasma cells.

Tests:
T1 Ig-high fraction of malignant cells vs A across samples: Spearman rho.
T2 R = log2(Ig-high fraction malignant / Ig-high fraction T/NK) in the same sample, computed within
   matched cell-UMI bins (quartiles of N pooled over both classes) and averaged with bin weights.
T3 L of the pooled Ig-high malignant cells of a sample (Ig / plasma markers vs plasma cells).

Verdict:
- AMBIENT-EXPLAINED: rho > 0.5 with P < 0.001, median R within [-1, 1], median L within [-1, 1].
- INTRINSIC: median R > 2 and median L > 2.
- Otherwise INCONCLUSIVE. Tissue (lung vs metastatic sites) and histology splits are exploratory.

## Amendment 3: per-gene definition and metastasis contrast in LuCA (fixed before these analyses)
Re-extraction of LuCA with per-cell counts of single Ig genes (IGHG1-4, IGHA1-2, IGHM, IGKC, IGLC*),
plasma markers, CD274 and all author obs columns (origin, stage, sample).
G1 (per-gene, replicating the target definition): Ig-high malignant cell = CPM >= 1000 for any of IGHG4,
   IGHG1, IGHA1, IGHG2 (sensitivity 300, 3000), and per single gene. Tests T1-T3 of Amendment 2 rerun
   with this definition; same verdict rules.
G2 (CD274): within sample and matched UMI quartile, CD274 detection in Ig-high vs Ig-low malignant cells,
   and the same contrast in T/NK cells; reported as exploratory.
M1 (metastasis): Ig-high malignant fraction by origin/site (primary tumour, metastatic lymph node, other
   metastases, adjacent normal epithelium) and by stage when present. Logistic model of Ig-high status
   of malignant cells with sample-clustered terms: group, then group + log10(A) + T/NK Ig-high fraction.
   AMBIENT-MEDIATED if the group effect shrinks by >= 50% after adjustment and the T/NK Ig-high fraction
   differs between groups in the same direction; otherwise reported as unexplained.

## Amendment 4: reanalysis of the SCLC libraries of Wu et al. 2023 (fixed before the full SCLC analysis)
Disclosure: a marker-based class summary of one library (sc_P3_203) was looked at while the extraction ran.
Input: per-barcode UMI counts of the panel (Ig constant and V genes, plasma markers, lineage and SCLC markers)
from the 10 scRNA-seq libraries (3 patients, 5 sites). Total UMIs per barcode are not available.
Barcodes: cell = >= 10 UMIs of non-Ig, non-plasma-marker, non-haemoglobin panel genes ("marker UMIs");
soup = barcodes with 1-5 panel UMIs in total (empty droplets).
Classes (largest marker score, minimum 3): tumour (INSM1, CHGA, SYP, NEUROD1, ASCL1), epithelial, T/NK,
myeloid, fibroblast, endothelial, B; plasma = plasma-marker UMIs >= 5 and Ig constant UMIs >= 100.
Ig-high tumour cell = >= 20 Ig constant UMIs.

Tests per library:
S1 L of pooled tumour cells and of Ig-high tumour cells versus plasma cells of the same library.
S2 Repertoire fingerprint (Ig constant + V genes, square root, cosine) of tumour cells against the plasma cells
   of the same library and of the libraries of the other two patients; own-match = own library ranks first.
S3 Cosine of the tumour Ig profile with the soup Ig profile of the same library versus soups of the other
   patients' libraries.
S4 Ig UMIs per marker UMI in fibroblast and endothelial cells relative to tumour cells (the source paper
   reports negligible fibroblast and endothelial Ig).
S5 ASCL1 detection in Ig-high versus Ig-low tumour cells within marker-UMI quartiles; the same contrast for
   CD3E in Ig-high versus Ig-low T/NK cells as the reference for an artefactual anticorrelation.

Verdict:
- AMBIENT: tumour L within [-1, 1] in >= 2 of 3 patients, own-match (S2) in >= 70% of libraries, and S5
  tumour contrast not more negative than the T/NK contrast by more than 1 log2 unit.
- INTRINSIC: tumour Ig-high L > 2 in >= 2 of 3 patients and own-match <= 50%.
- Otherwise INCONCLUSIVE.

## Amendment 5: sensitivity, doublets and suspension type (fixed before these analyses)
No result of P1, D1-D2 or N1 had been computed when this section was written.

P1 Positive control (atlas, igfit evaluable samples). Intrinsic Ig is added in silico to the epithelial pool of
   every evaluable sample at a fixed CPM c_m = m x (median epithelial Ig constant CPM over evaluable samples),
   m in {0.3, 1, 3, 10, 30}, with no plasma-marker UMIs. Two profiles: (a) monoclonal, the pooled atlas plasma
   profile with each family (heavy constant, kappa/lambda constant, IGHV, IGKV/IGLV) concentrated on its most
   abundant gene; (b) foreign polyclonal, the pooled plasma profile of another dataset. L, own-match and the
   load slope of Amendment 1 (epithelial class) are recomputed at each m with the original code paths.
   POWERED if at m = 10 the median L > 2 for both profiles and the load slope falls below 0.5.

D  Doublets (LuCA, Amendment 2 evaluable samples, Ig-high = Ig constant CPM >= 1000).
   D1 = log2(median cell UMIs of Ig-high / Ig-low malignant cells) per sample; the same in T/NK cells.
   D2 = fraction of Ig-high malignant cells whose Ig constant UMIs are >= 10% of the median Ig constant UMIs
        of plasma cells of the same sample (a plasma-tumour doublet carries a whole plasma cell transcriptome).
   DOUBLET-DOMINANT if median D2 >= 0.5 and median D1 >= 0.5. AMBIENT-CONSISTENT if median D2 <= 0.1 and
   |median D1 (malignant) - median D1 (T/NK)| <= 0.5. Otherwise MIXED. Author doublet scores, when present,
   are compared between Ig-high and Ig-low cells as exploratory.

N1 Suspension type (atlas, Amendment 1 sample x class units, sample suspension = majority of its cells).
   D = log2(Ig constant CPM of the class / Ig constant CPM of plasma cells). Nucleus preparations release
   cytoplasmic Ig mRNA into the suspension while plasma nuclei retain mostly nascent Ig, so ambient Ig predicts
   higher D in nucleus than in cell samples; intrinsic Ig predicts no difference. Contrast = median D(nucleus)
   - median D(cell), per class, with a Mann-Whitney test, overall and within tissues that have both types.
   AMBIENT-CONSISTENT if the epithelial contrast > 1 with P < 0.001 and the contrast is positive in >= 3 of 5
   classes; INTRINSIC-CONSISTENT if the epithelial contrast is within [-0.5, 0.5] with >= 30 nucleus samples;
   otherwise INCONCLUSIVE.

E  Exploratory, no verdict: SCLC L of tumour cells with the plasma definition varied (Ig constant UMIs >= 20, 50,
   100, 300, 1000 with plasma markers >= 5; and plasma markers >= 10 without an Ig threshold).

## Amendment 6: CITE-seq cohort with pooled lanes (GSE154826, Leader et al. 2021; fixed before analysis)
Only the feature list of one lane had been read when this section was written.
Data: the 20 hashtag-multiplexed CITE-seq lanes of GSE154826 (raw feature-barcode matrices, 8 NSCLC patients,
87 antibody-derived tags including CD138, CD38, CD27, CD19, CD20, EPCAM, IgD, IgG4, PD-L1). In the 11 lanes of
patients 695 and 706 (dead-cell depletion, no CD45 enrichment), tumour, non-involved lung and blood (PBMC)
samples of the same patient were pooled in one droplet run; the other 9 lanes hold CD45-enriched tumour and
normal lung. Mouse A20 cells (spike-in) are excluded.
Cells: barcodes with >= 500 RNA UMIs; hashtag call = top hashtag >= 10 counts and >= 2 x the second; barcodes
whose top two hashtags belong to different samples are cross-sample doublets and are excluded from C1-C3.
Classes from RNA as in Amendment 4 (plasma = plasma markers >= 5 and Ig constant >= 100; otherwise largest
marker score among epithelial, T/NK, myeloid, B, fibroblast, endothelial).

C1 Lane-shared ambient pool (primary for this cohort; lanes with PBMC). Blood T/NK cells cannot carry the
   repertoire of tissue plasma cells unless it reaches them in the droplet suspension. Per lane:
   ratio = log2(Ig constant CPM of PBMC T/NK / Ig constant CPM of tumour T/NK), and repertoire fingerprint of PBMC
   T/NK Ig against tissue plasma cells of the same lane and of every lane of the other patient (own-match = same
   lane ranks first). LANE-SHARED if own-match in >= 80% of lanes and median ratio within [-1, 1];
   SAMPLE-SPECIFIC if median ratio < -2; otherwise INCONCLUSIVE.
C2 Protein test for doublets (all lanes). For T/NK and epithelial cells, Ig-high (Ig constant CPM >= 1000) vs
   Ig-low: f = (mean CD138 tag share Ig-high - Ig-low) / (plasma - Ig-low), tag share = tag counts / all antibody
   tag counts of the cell (hashtags excluded); CD38 and CD27 as secondary tags. DOUBLET if median f >= 0.3;
   AMBIENT-CONSISTENT if |median f| <= 0.05 for CD138 in both classes; otherwise MIXED.
C3 RNA tests of the main plan in this cohort (sample = lane x hashtag sample): L of epithelial and T/NK cells vs
   plasma cells of the same lane, reported with the Amendment 1 thresholds (median within [-1, 1]).
C4 Exploratory: IgG4 and PD-L1 tag share in IGHG4-high vs IGHG4-low epithelial cells, with the same contrast in
   T/NK cells as reference.

## Amendment 7: cancer cell lines (no plasma cells in culture), RNA and proteomics (fixed before analysis)
Disclosure: the first six rows of the long-format ProCan table were seen while checking the file format
(IGLV3-10 and TRBV19 intensities in four non-lymphoid lines). No other value had been read.
Rationale: cultured cancer cell lines contain no plasma cells, so Ig transcripts or Ig protein in carcinoma lines
cannot come from plasma-cell ambient RNA. Foetal bovine serum in culture medium carries bovine IgG and serum
proteins, some of whose peptides are shared with human proteins.
Data: ProCan-DepMapSanger (Goncalves et al. 2022) averaged protein matrix (949 lines, DIA-MS); CCLE proteomics
(Nusinow et al. 2020, TMT, 375 lines) for replication; Cell Model Passports RNA-seq TPM; lineage from the Cell
Model Passports model list. Positive controls: plasma cell myeloma lines and B-cell lymphoma lines. Test group:
carcinoma lines (cancer_type containing carcinoma or adenocarcinoma, or one of the solid epithelial cancer types).
Readouts per line: Ig constant RNA (sum of TPM of IGHG1-4, IGHA1-2, IGHM, IGKC, IGLC1-3, IGLC7); Ig constant
protein (same genes, log2 intensity; detected = quantified); serum-carryover index = mean log2 intensity of ALB,
AHSG and APOA1 (hepatic lines excluded from tests that use it).
R1 RNA: median Ig constant TPM in carcinoma vs myeloma lines; fraction of carcinoma lines with TPM >= 10.
P1 Protein: detection rate and median intensity of Ig constant protein in carcinoma vs myeloma lines.
P2 Within carcinoma lines: Spearman rho of Ig constant protein with Ig constant RNA and with the serum index.
Verdict:
- NO INTRINSIC IG IN CARCINOMA LINES: carcinoma median Ig RNA < 1% of the myeloma median, < 10% of carcinoma lines
  with TPM >= 10, and carcinoma Ig protein either < 1% of the myeloma median (6.6 log2 units below) or not
  correlated with Ig RNA (rho < 0.2).
- INTRINSIC-SUPPORTED: >= 30% of carcinoma lines with TPM >= 10 and Ig protein correlated with Ig RNA (rho >= 0.3,
  P < 0.001).
- Otherwise INCONCLUSIVE. The CCLE TMT set is analysed with the same rules as replication.

## Amendment 8: reference for the RNA-protein correlation of Amendment 7 (reference and rule fixed before analysis)
The Ig RNA-protein correlation itself was known from Amendment 7 when this rule was written. The distribution of the
reference genes was not.
Question: is the Ig constant RNA-protein correlation in carcinoma lines (P2) lower than expected for proteins
whose RNA and protein were measured in separate experiments on the same lines?
Reference: for every gene quantified by protein in >= 100 carcinoma lines that also have RNA-seq, Spearman rho of
protein log2 intensity with log2(TPM + 0.01) over the carcinoma lines where the protein is quantified (the same
rule as for Ig). Matched reference = genes whose RNA standard deviation (log2 scale, same lines) lies within
0.75 to 1.33 times that of the Ig constant sum. Named reference: VIM, CDH1, EPCAM, KRT7, KRT20, CEACAM5, LCN2,
S100P, AGR2, TFF1.
Rule, per proteomics set: NOT TRACKING if the Ig rho lies below the 5th percentile of the matched reference;
TRACKING if it lies above the median of the matched reference; otherwise INTERMEDIATE.

## Amendment 9: chromatin accessibility of the Ig loci in cell lines (ENCODE DNase-seq; fixed before analysis)
Rationale: ambient RNA changes the RNA content of a droplet but not the chromatin of the cell. Ig transcription by
a cell requires accessible Ig loci (J-C regions with the kappa intronic enhancer and the heavy-chain intronic
enhancer Emu). Only the list of ENCODE DNase-seq cell lines had been read when this section was written.
Data: all released ENCODE DNase-seq experiments on human cell lines with GRCh38 peak files (narrowPeak);
lineage from the ENCODE biosample and the Cell Model Passports model list. Positive controls: myeloma lines
(MM.1S, RPMI8226, NCI-H929) and B-cell lines (lymphoblastoid GM lines, Karpas-422, OCI-LY7, NAMALWA).
Test group: carcinoma lines (including small cell lung carcinoma lines). Other lines are reported separately.
Elements (from the Ensembl 110 GTF): IGK-JC = IGKJ cluster to IGKC (kappa J-C intron); IGH-JCmu = IGHJ cluster to
the start of IGHM (Emu and switch mu); reference elements GAPDH promoter (TSS +/- 1 kb) and CD79A promoter.
An element is active in an experiment if a peak overlapping it has signalValue >= the median signalValue of all
peaks of that experiment. A line has active Ig loci if both IGK-JC and IGH-JCmu are active (in >= half of its
experiments). Chance rate: the same rule applied to 1,000 pairs of random windows of the same sizes on the same
chromosomes in each experiment.
Verdict: CLOSED IN CARCINOMA if >= 80% of positive-control lines have active Ig loci and the carcinoma rate is
<= the mean chance rate + 0.05; OPEN IN CARCINOMA if the carcinoma rate is >= 0.3 and exceeds chance (one-sided
binomial P < 0.001); otherwise INCONCLUSIVE. Exploratory: Ig constant RNA (Amendment 7) of carcinoma lines with
and without active loci; SCLC lines reported separately.
Note added after the Amendment 9 result (exploratory, not part of the verdict): the pre-specified rule required the
kappa J-C element, which lambda-expressing B-cell lines can lose by kappa-deleting rearrangement; the heavy-chain
element alone, and the heavy-chain element with either light-chain J-C element (IGLJ cluster to IGLC7), are reported
as exploratory.

## Amendment 10: xenografts (mouse host plasma cells) and tumour chromatin in vivo (fixed before analysis)
Disclosure: while the data were located, Ig counts were read in seven xenograft samples (PDX F659 of GSE315628,
HBCx39 and HBCx172 naive tumours of GSE164715, HBCx221 naive and HBCx218 AC of GSE303201, one SW480 orthotopic
replicate of GSE254890 and the Can sample of GSE222791); they are flagged in config/pdx_samples.tsv. These seven samples are reported with the rest, and the verdict is also given for the
samples that had not been read (confirmation subset). For the chromatin data, only cell-type labels and file
lists had been read.

### X: human tumour xenografts in mice
Rationale: in a xenograft the tumour cells are human and the plasma cells of the stroma are mouse. Ambient
plasma-cell RNA predicts mouse Ig in human tumour cells and human Ig only at the low background of the graft.
Ig made by the tumour cells predicts human Ig in human tumour cells regardless of the host. Hosts without B cells
(NSG, NOD/SCID) give the negative control for mouse Ig in human cells, including cross-species mapping.
Data: droplet scRNA-seq series of carcinoma xenografts quantified against a combined human and mouse reference:
GSE315628, GSE164715, GSE303201, GSE222791, GSE235216 (nude hosts) and GSE254890, GSE314386 (NSG or NOD/SCID).
Eligible sample: features include both species and both IGKC and mouse Igkc, >= 300 human cells.
Species call per barcode (>= 500 UMI): human if mouse UMI < 10% of the total, mouse if human UMI < 10%, otherwise
mixed (excluded). Human graft-derived plasma cells: human cells with JCHAIN >= 1 and MZB1 >= 1 UMI and human Ig
constant >= 1% of UMI, excluded from the tumour set and counted. Mouse plasma cells: mouse cells with Jchain >= 1
UMI and mouse Ig constant >= 1% of UMI. Plasma-rich sample: >= 20 mouse plasma cells.
Ig constant genes: human IGHG1-4, IGHA1-2, IGHM, IGKC, IGLC1-3, IGLC7; mouse Ighg1, Ighg2b, Ighg2c, Ighg3, Igha,
Ighm, Igkc, Iglc1-3 (those present in the reference).
Readouts in pooled human tumour cells of each sample: M = mouse Ig constant CPM, H = human Ig constant CPM,
mouse share s = M / (M + H) (samples with M + H = 0 have no share), fraction of tumour cells with >= 1 mouse
Ig UMI and with >= 1 human Ig UMI.
Reference level: the median epithelial Ig constant CPM of the 74 patient atlases (294 CPM, Amendment 5).
Verdict:
- Mapping control fails (INCONCLUSIVE) if the median M of eligible B-cell-deficient hosts is > 5 CPM.
- AMBIENT-CONSISTENT: in plasma-rich samples of nude hosts, s >= 0.8 in >= 2/3 of samples, and the median H
  over all eligible samples is < 29 CPM (10% of the patient level).
- INTRINSIC-SUPPORTED: median H over eligible samples >= 147 CPM (50% of the patient level) and s < 0.5 in
  most plasma-rich samples.
- Otherwise INCONCLUSIVE.
Exploratory: L computed with mouse Ig and mouse plasma markers (Jchain, Mzb1, Derl3, Tnfrsf17) in human tumour
cells; Spearman rho of M with the mouse plasma-cell fraction across nude samples.

### A: Ig locus chromatin in primary tumours (scATAC-seq)
Rationale: ambient RNA does not enter chromatin accessibility. Amendment 9 (cell lines) found the heavy-chain J-C
element (IGHJ cluster to the IGHM start) open in 20 of 21 B lines and in 0 of 22 carcinoma lines (exploratory);
this element is the primary readout here, in tumour tissue.
Data, primary: Becker et al. 2022 colorectal cancer scATAC (GSE201349) with the published cell labels; the four
CRC samples. Cell groups per sample: epithelial (all epithelial labels), B lineage (Plasma, Memory B, Naive B,
GC), T (CD4+, CD4+ 2, CD4+ 3, CD8+, Tregs, Exhausted T cells, Naive T, NK, ILCs).
Readout per group and sample: enrichment E = fragments overlapping the element / mean fragments over 1,000 random
windows of the same length on the same chromosome (excluding 2 Mb around the Ig loci), with the same random
windows for all groups of the sample. Also the fraction of cells with >= 1 fragment in the element.
Positive control valid if the B lineage has E >= 4 and E >= 2 times that of T cells in >= 3 of 4 samples;
otherwise INCONCLUSIVE.
Verdict, per tumour set:
- CLOSED IN TUMOUR CELLS: epithelial log2(E / E of T cells) <= 0.5 in >= 3 of 4 samples and epithelial E < 25%
  of the B-lineage E in every sample.
- OPEN IN TUMOUR CELLS: epithelial log2(E / E of T cells) >= 1 in >= 3 of 4 samples.
- Otherwise INCONCLUSIVE.
Secondary and exploratory: the same readouts for IGK-JC and IGL-JC; polyp and normal colon samples of the same
series; Satpathy et al. 2019 basal cell carcinoma scATAC (GSE129785), with clusters assigned to tumour, B lineage
and T by accessibility at KRT5/KRT14, MS4A1/CD79A and CD3E promoters (exploratory, hg19 coordinates).

## Amendment 11: additional exploratory checks (written before the analyses; no verdicts)
All analyses in this section are exploratory and descriptive. None changes a pre-specified verdict.
E1 Cell-line RNA (figure input): Ig constant TPM of every line with RNA-seq by lineage group, as reported in R1
(Amendment 7), written as a table so that the figure shows the same lines as the text.
E2 Xenograft human Ig: in the eligible samples of GSE222791, human Ig constant UMIs in human tumour cells by gene,
the share held by the 10 and 1% most Ig-rich cells, and plasma, B and immune markers (JCHAIN, MZB1, TNFRSF17,
CD79A, MS4A1, PTPRC) in those cells.
E3 Cell-line Ig genes: for the ten carcinoma lines with the highest Ig constant TPM (including DMS-79), TPM of
every IGH, IGK and IGL gene, split into constant, joining, variable and IGLL genes, with the quantified Ig
proteins of the same lines in both proteomics sets.
E4 Empty droplets of the CITE-seq lanes: barcodes with 10 to 100 RNA UMIs form the ambient profile of each lane.
Per lane, L of the ambient profile against the plasma cells of the lane, L of epithelial and T/NK cells against
the ambient profile, repertoire cosine of epithelial and T/NK Ig with the ambient profile of the same lane and
of other lanes, and the ratio of the apparent contamination fraction of Ig (class Ig CPM / ambient Ig CPM) to
that of haemoglobin genes (HBB, HBA1, HBA2), which neither class expresses.
E5 LuCA UMI dispersion: per sample, the standard deviation of log2 UMI per cell in malignant and in T/NK cells,
and the fraction of malignant cells below the T/NK median UMI.
E6 Plasma-marker leave-one-out: median L per non-B class in the atlas samples of Amendment 1 with each of the
four plasma markers left out in turn.

## Amendment 12: plate-based versus droplet libraries (fixed before analysis)
Rationale: in droplet libraries every cell of a channel shares one suspension of cell-free RNA; in plate-based
full-length libraries (Smart-seq2) each sorted cell is lysed in its own well. Ambient Ig predicts a lower Ig
contamination ratio in plate libraries; intrinsic Ig predicts no platform dependence.
Disclosure: the Smart-seq2 cells of LuCA (Maynard et al. 2020) and of Tabula Sapiens were part of the
extractions of Amendments 1 and 2, where they entered as sort-plate units without a platform split. Eight
Maynard samples appear in the Amendment 2 table (Ig-high malignant fraction 0 to 0.05). No platform-stratified
value was computed before this amendment.
Data: CELLxGENE Census 2025-11-08, primary cells, raw counts. (a) Tabula Sapiens, donors with Smart-seq2 cells;
(b) LuCA extended atlas, all cells. Genes: the Ig constant panel, the four plasma markers, epithelial reference
genes EPCAM, KRT8, KRT18, KRT19. Cell totals from the Census raw_sum field.
Unit: donor x tissue x platform (plate = Smart-seq2; droplet = 10x assays), pooling all plates or channels.
Classes as in Amendment 1 (malignant cells form the epithelial class in LuCA tumour samples).
Measure: contamination ratio K_c = (Ig constant CPM pooled over class c) / (Ig constant CPM pooled over plasma
cells of the same unit), for c = epithelial and T/NK.
Reference check: per unit, epithelial CPM of the summed reference genes; platform difference
Dref = log10(plate) - log10(droplet).
P1 (primary, Tabula Sapiens matched pairs): donor x tissue units with >= 10 plasma and >= 20 epithelial cells in
both platforms. D = log10 K_epi(plate) - log10 K_epi(droplet) per pair.
- PLATFORM-DEPENDENT (ambient): >= 4 pairs, median D <= -1, D < 0 in >= 80% of pairs, median |Dref| <= 0.5.
- PLATFORM-INDEPENDENT (intrinsic): >= 4 pairs, median D within [-0.3, 0.3], median |Dref| <= 0.5.
- Otherwise INCONCLUSIVE (including median |Dref| > 0.5 or fewer than 4 pairs).
P2 (secondary, LuCA tumour units, unpaired): units with >= 10 plasma and >= 20 malignant cells. Median log10
K_mal in plate units vs droplet units (Mann-Whitney), and within plate units log10(K_mal / K_T/NK).
Same thresholds on the difference of medians (<= -1 dependent; within [-0.3, 0.3] independent).
Exploratory: the same readouts for T/NK in both sets; Ig-high (CPM >= 1000) fractions by platform.

## Corrections (version 1.2.2; criteria unchanged)
All results of version 1.2.1 had been seen before these corrections.
Cell classes. Versions up to 1.2.1 matched cell_type labels by partial name, which misplaced plasmacytoid dendritic
cells (plasma), mast cells, myofibroblasts, tuft cells and trophoblasts (T/NK), alveolar macrophages, alveolar
fibroblasts, alveolar capillary endothelial cells and intraepithelial lymphocytes (epithelial) and club cells (B), and
counted malignant cells of lymphoma, glioma and melanoma as epithelial. Every label of the Census release is now
assigned to one class (config/label_classes.tsv, `classify` in src/lib.rs, scripts/cell_classes.py). The epithelial
class holds all epithelial types and the malignant cells of carcinomas. "Units" above names fewer types; that list is
kept as a sensitivity analysis (results/exploratory/plan_labels). With the unchanged eligibility rule (>= 50 plasma,
>= 500 epithelial cells), 60 datasets of the whole release qualify, 58 of them with Ig counts.
LuCA per-gene counts (Amendments 3 and 5 D). Per-cell counts were capped at 65,535, which truncated Smart-seq2
plasma cells. They are now stored in full.
Positive control (Amendment 5). The dataset that supplies the foreign profile is always one with Ig counts, and the load
slope adds only the constant-region part of the dose, as L does.
Blood T/NK repertoire (C1 of Amendment 6). The comparator is the one planned, the lanes of the other patient with
blood samples. The lanes of all other patients are an exploratory line.
Cell-line chromatin (Amendment 9). 8988T, HuH-7.5 and RCC are grouped with the carcinoma lines.
Outcomes that changed: lymph node comparison (46% to 75%, met), C1 (8 of 11 to 11 of 11, met), four-gene definition at
3,000 CPM (met), single-gene definition IGHG4 at 1,000 CPM (inconclusive) and nucleus versus cell (P = 4.4e-3 against the threshold of 0.001, inconclusive).
Exploratory additions: site model in 10x samples only with sample-level resampling, stricter assignment rules in the
CITE-seq lanes (results/exploratory/cite_*), atlases with the two datasets without Ig counts.
The H thresholds of Amendment 10 stay at 29 and 147 CPM.

## Cell line records (version 1.2.3; exploratory, not planned in advance)
The cell lines were compared with the problematic cell line records of Cellosaurus (release 57.0), which include the
ICLAC register. Of the 742 carcinoma lines, 39 have a record. All lines were kept, and Ig RNA, the RNA-protein
correlation and the DNase-seq result were recomputed without them (`results/exploratory/problematic_lines.txt`). No
outcome changed.
