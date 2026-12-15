# JMCC supplementary source data · revision 9

Extract the ZIP into an empty directory. Use that directory as the working directory for every command below. The entry point for this revision is 00_README_revision9.md. SOURCE_INDEX_revision9.tsv identifies all scripts, tables, legends and input manifests used here. SHA256SUMS_revision9 covers every entry except itself, including the original archive's manifest. Verify checksums before running scripts because some scripts regenerate their output files.

    shasum -a 256 -c SHA256SUMS_revision9

The 270 prior files are preserved byte for byte. The original README.md, SOURCE_INDEX.tsv and SHA256SUMS describe the earlier workflow. Its figure scripts and prior panel numbers are historical. Use the commands below for the revised Figures 1, 4, 5, 6, S10 and S11. The archive contains derived data and code. Complete third-party expression matrices and raw reads are excluded.

## Table S14 and the patient estimates in Figures 1 and 4

Use R 4.5.3 with sandwich 3.1.3. The statistics environment was named r_env. The following commands assume its Rscript is on PATH.

    shasum -a 256 -c analysis/jmcc_revision9/stats/inputs.sha256
    Rscript --vanilla analysis/jmcc_revision9/stats/patients.R
    shasum -a 256 -c analysis/jmcc_revision9/stats/digests.sha256

The two fixed input tables are analysis/ecm_followup/1_LV.tsv (GSE57338) and 1_RV.tsv (GSE36761). Each row represents one individual. The shared column contains the original mean standardized expression of 11 genes. The target column contains C1QTNF9 expression. The analysis retains the original cohort scaling and gene selection.

The post hoc analysis estimates an etiology-adjusted correlation among 177 patients with left ventricular failure and a Pearson correlation among 22 patients with tetralogy of Fallot. The three left ventricular diagnostic strata have descriptive correlations. The omnibus HC3 Wald F test compares slopes across all three strata. The Holm family comprises the two patient tests and that interaction. See analysis/jmcc_revision9/stats/plan.md for the estimands, 10,000 within-diagnosis resamples and seed. Outputs are correlations.tsv and tests.tsv in the same directory.

The independent Python implementation checks the estimates, statistics, adjusted P values and bootstrap endpoints numerically. It was tested with Python 3.9.6, NumPy 2.0.2, pandas 2.3.3 and SciPy 1.13.1. Use this check if numerical libraries affect the last printed decimal and therefore the output hashes.

    python3 -B analysis/jmcc_revision9/stats/verify/verify.py

The optional --source argument is only for the full project containing the original expression matrices.

## Figures

Switch to the plotting environment (r_deseq_fig). It used R 4.4.3, ggplot2 4.0.4, patchwork 1.3.2, svglite 2.2.2, ragg 1.5.2, png 0.1.9, grid, Cairo graphics and Arial. Each command below uses the bundled data and creates the print exports alongside its R script. Run from the extracted root.

    Rscript --vanilla analysis/jmcc_revision9/other/overview.R export
    Rscript --vanilla analysis/jmcc_revision9/fig4/fig4.R export
    Rscript --vanilla analysis/jmcc_revision9/other/adult.R export
    Rscript --vanilla analysis/jmcc_revision9/fig6/plot.R
    Rscript --vanilla analysis/jmcc_revision9/other/supp.R export

The scripts produce Figure 1, Figure 4, Figure 5, Figure 6 and Figures S10 and S11, respectively. For Figure 5 the three files under analysis/jmcc_fig5_final duplicate the archived copies under focused/ so that direct plotting from this root is possible. Figure 6 uses six compact input tables and their source checksums in fig6/input/sources.tsv. The optional fig6/extract.R script regenerates the inputs from the original project tables. The earlier archive includes the complete processed overexpression table and a five-row subset of GSE219101_WT_vs_KO.tsv under the original filename. The KO subset contains the same C1qtnf9 row used for Figure 6. To preserve the original source manifest, skip extraction here. The archive version of fig6/check.R accepts the full KO source checksum or verifies the exact archived subset checksum and the matching C1qtnf9 effect, P value and missing adjusted P value. All six plotting tables retain their original checksums.

Optional post-export checks require xml2, shasum, Poppler utilities and tiffinfo. The last command also uses macOS sips. Fonts, PDF metadata and rendering libraries can vary across platforms.

    Rscript --vanilla analysis/jmcc_revision9/fig4/check.R
    Rscript --vanilla analysis/jmcc_revision9/fig6/check.R
    Rscript --vanilla analysis/jmcc_revision9/other/check.R
