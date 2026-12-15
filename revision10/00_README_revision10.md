# Myocardial C1QTNF9 and matrix-related gene expression across and within diagnostic groups in ventricular disease

Supplementary source data for JMCC, revision 10, 15 December 2026

## Start here

Extract the archive into an empty directory. Run all commands below in that directory. Verify the files before running any scripts.

    shasum -a 256 -c SHA256SUMS_revision10
    shasum -a 256 -c analysis/jmcc_revision10/fig4/inputs.sha256

SOURCE_INDEX_revision10.tsv gives the path, size in bytes, SHA-256 digest, provenance and purpose of each file except the index and its checksum list. SHA256SUMS_revision10 also covers the index. All 309 files from revision 9 remain byte-identical. The original SOURCE_INDEX.tsv retains the 53 entries cited in the supplementary methods. Older indexes and checksum lists cover their own versions only.

This revision changes the presentation of Figure 4. The analysis tables, gene membership and statistical tests are unchanged. For Table S14 and Figures 1, 5, 6, S10 and S11, use the relevant sections of 00_README_revision9.md. The revision 9 commands and captions for Figure 4 refer to its earlier layout. The current figure legend is in the manuscript.

## Reproduce Figure 4 from derived tables

Use R 4.4.3 with ggplot2 4.0.4, patchwork 1.3.2, svglite 2.2.2, ragg 1.5.2, png 0.1-9, grid and Arial. The reviewed PDF used the Quartz device on macOS. R builds without Quartz use Cairo. If the PDF check flags non-TrueType fonts, use the original macOS environment to reproduce the reviewed PDF. The checks also use xml2, shasum and Poppler utilities. Plotting uses the archived measurements to draw least-squares lines. The source expression matrices and a network connection are unnecessary.

    Rscript --vanilla analysis/jmcc_revision10/fig4/fig4.R export
    Rscript --vanilla analysis/jmcc_revision10/fig4/check.R

The script writes Figure_4.png, Figure_4.tiff, Figure_4.svg and Figure_4.pdf next to fig4.R. Use the SVG to edit text. Rendering libraries, installed fonts and PDF creation dates can affect file hashes on other systems.

## What the panels show

**a.** The GSE36761 discovery network used 30 myocardial samples from 26 individuals, including paired right and left ventricular specimens from four adult donors. The figure uses only the 26 right ventricles. It shows the first principal component of the 79 fixed ME4 genes for 22 children with tetralogy of Fallot and four adult donors. The two groups differ in age and diagnosis. See analysis/jmcc_recheck/rv4_participants.tsv and rv4_summary.tsv in the same directory.

**b.** GSE36761 ME4 contained 79 genes. GSE57338 left ventricular module 3 contained 789 genes, including C1QTNF9. The two networks had 3,690 genes in common. Of those, 29 belonged to ME4 and 473 to module 3. The intersection contained 11 genes. The label “prespecified” in analysis/wgcna_ECM_module_overlap_summary.tsv refers to the single fixed module pair used for the overlap calculation. This comparison was exploratory and post hoc in the overall study. The one-sided Fisher exact P value of 0.000539 is unadjusted and tests the overlap. No gene-wise test is implied by the heatmap colors.

In analysis/jmcc_recheck/membership.tsv, TOF, ICM and DCM give mean log2 expression differences from the respective controls for tetralogy of Fallot, ischemic cardiomyopathy and dilated cardiomyopathy. Ten genes had higher means in all three groups. Four genes belong to the NABA matrisome and only FMOD belongs to the Reactome extracellular matrix organization set used here. The NABA column identifies membership. These 11 shared genes do not constitute a validated fibrosis score.

**c–f.** The shared column in analysis/ecm_followup/1_LV.tsv and 1_RV.tsv averages the standardized expression of the 11 genes with equal weights. The target column contains C1QTNF9 expression. Each row represents one person. Panels c and d use the same 313 left ventricles before and after centering both measures within diagnosis. In e and f, the original scaling is retained after excluding donors. Panel e adjusts for etiology among 177 patients with left ventricular failure. Panel f uses an unadjusted correlation among 22 children with tetralogy of Fallot. The intervals and tests are in analysis/jmcc_revision9/stats/correlations.tsv and tests.tsv. Table S14 applies Holm correction to the two patient correlation tests and the three-group left ventricular slope interaction.

Figure S11b uses a separate score, the first principal component of the 788 genes left after removing C1QTNF9 from module 3. The module was selected for containing C1QTNF9. This selection still affects the 788-gene score. Neither score directly measures collagen deposition.

## Scope of the archive

The archive provides selected derived data, code and historical documentation. Full preprocessing requires the original public resources and additional project files. Some historical input lists under focused/ identify upstream files by checksum only. These files are not required for Figure 4. The manuscript identifies the data accessions and prior code release. Third-party resources remain subject to their own terms.
