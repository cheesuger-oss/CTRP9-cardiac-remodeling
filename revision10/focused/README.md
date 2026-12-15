# Figure 5 and focused sensitivity checks

Work in this folder (`focused/`) after unzipping. All relative paths below start here. The 53 entries in the original SOURCE_INDEX.tsv at the archive root are unchanged. The root SHA256SUMS covers all members except itself. Local SHA256SUMS covers the files here except that list itself.

## Portable verification

Use Python 3.9 with numpy 2.0.2, pandas 2.3.3, scipy 1.13.1 and statsmodels 0.14.6. No network, private data, local research tools or large count matrices are needed for the following commands.

    shasum -a 256 -c SHA256SUMS
    python -B verify_focused.py

The second command uses a temporary directory for computations and compares its results with the supplied tables. It checks the adjusted adult RV models, original three-test Holm family, 10,000 stratified bootstrap draws, alternative adjustments, gene and patient omissions, Huber fit, the plotted correlations and intervals, and the two TOF fibroblast score calculations. It does not independently validate upstream normalization or biological interpretation.

To regenerate the figure directly from its tables, install R with ggplot2, patchwork, svglite, ragg, png, grid, Cairo PDF support and Arial. The numerical checks are independent of the local font installation. The plotting command reads shared functions from scripts/40_redesign_fig1_fig6.R. Run it as follows.

    Rscript analysis/jmcc_fig5_final/fig5.R export

The preview and PDF, SVG, TIFF and PNG exports are written to analysis/jmcc_fig5_final/. Rendering can vary with fonts and graphics libraries. Run the checks before regenerating any files.

## What the files contain

* adult.tsv contains the 12 DESeq2-normalized gene counts, functional group, a code-match flag, two technical indicators and 21 original surrogate variables for 142 public GSE345645 RV samples. It excludes sample identifiers. Codes matching a GSE57338 sample label were flagged as a precaution. This does not establish shared identity. The 133 rows without matches define the fixed z-score scales for 11 genes. C1QTNF9 is the response and is excluded from the mean score. The log transformation is log2(1 + normalized count).
* analysis/jmcc_literature_transfer/gene_check.tsv and audit.json record gene coverage and overlap checks. analysis/jmcc_focused_check/primary.tsv contains the three original adult estimates and Holm adjustments. The patient regression includes 73 preserved RV and 32 failing RV samples, functional group and 21 surrogate variables. Comparisons including the 28 donors are separate. Technical adjustment uses the two binary indicators in place of the surrogate variables.
* analysis/jmcc_fig5_final/stats/plot.tsv contains unadjusted measurements for 133 people and paired residuals for the 105 patients. summary.tsv compares OLS with a Huber M-estimator. loo.tsv contains all patient omissions ordered as in the patient subset of plot.tsv. The omission range describes sensitivity to one person at a time. Inference uses the original HC3 analysis. The Huber interval is an approximate, pointwise H1 normal interval. No additional P values were assigned.
* analysis/jmcc_fig5_final/forest/intervals.py uses the supplied GSE36761 and GSE57338 pairs from analysis/ecm_followup/ and the archived GSE345645 adult interval. The forest/plot.tsv rows have different adjustment sets. Their individual 95% intervals do not test differences between cohorts.
* tof.tsv contains eight fibroblast marker values and average ranks among 19,662 genes for the 26 RV specimens from GSE36761. Rows represent 22 children with TOF and four adult donors. analysis/jmcc_focused_check/fibro/ contains the individual marker, omission and running-range summaries. The two scoring methods use the same eight markers. The historical custom statistic skips fractional ranks and visits a tied integer rank once. No cell counts can be inferred from these scores. The prior two sets of ten tests had separate Benjamini–Hochberg corrections. The decomposition has no additional tests.
* analysis/jmcc_focused_check/marker_context.tsv summarizes GSE345646 adult RV single nuclei by donor and annotated cell type. Use the 20-nucleus threshold separately within each donor and cell type. This descriptive adult reference is not an independent TOF validation. The portable checks exclude reaggregation of raw single nuclei.

## Rebuilding the upstream inputs

The original scripts are included for provenance. They assume the full project layout, including the original R environment for adult.py. They need additional inputs when starting from public data. The compact files above are sufficient for downstream verification.

* For GSE345645 obtain the GEO series matrix, transcript-to-gene map, surrogate variables and 142 Kallisto H5 files. Use the directory names in scripts/36_gse345645_tximport_deseq2.R. Its output object belongs under analysis/new_figure_feasibility/gse345645_deseq2/. Reconstruct data/processed/GSE57338_titles.tsv with the original GEO sample titles in the sample column. extract.R builds adult.tsv from the saved DESeq2 object and public metadata. The DESeq2 fit and original surrogate variables remain fixed during patient omissions. The gene audit additionally uses the original three full contrast files, membership and convergence summaries, as listed in analysis/jmcc_literature_transfer/audit_inputs.sha256.
* To rebuild tof.tsv, put the GEO file GSE36761_gene_expression_levels_normalized.txt.gz in data/raw/ and run `python extract_tof.py --from-geo`. This uses the supplied symbol mapping and keeps the first row for each of 19,661 genes. The supplied C1QTNF9 transcript sum supplies one additional row. The script calculates log2(1 + expression) before ranking all 19,662 genes. The default command uses the corresponding full-project matrix. Complete reanalysis of all 10 cell populations additionally uses the files in analysis/jmcc_focused_check/fibro/inputs.sha256. The root archive contains the original verification scripts and MCP-counter license.
* For adult cell localization obtain GSE345646 and rebuild the filtered count and clustering objects using scripts/19 through 22, the supplied cluster annotation and the analysis/external_validation/GSE345646/ layout. Then run analysis/jmcc_focused_check/marker_context.py. No H5AD, raw reads or full DESeq2 object are redistributed.
* Some scripts and comments retain historical figure numbers from their original analyses. Use the current Figure 5 script for the new layout. The upstream inputs.sha256 files record provenance of the full analysis environment. Use the two SHA256SUMS files to check this distribution.
