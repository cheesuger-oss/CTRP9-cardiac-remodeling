# JMCC supplementary source data and sensitivity analyses

Unzip this archive, enter the directory containing verify.R and run:

    Rscript --vanilla verify.R

The verification uses base R, the included official MCP-counter function and public
expression values. It checks all 260 donor-level MCP-counter scores, ten two-sided
Welch comparisons and their 95% confidence intervals and Benjamini–Hochberg (BH)
adjustments. It also checks the ten custom-score mean differences and Welch/BH
values from archived donor scores. Finally it reproduces all ten pooled PAB
Spearman correlations, exact two-sided P values, tail counts out of 720, and BH
adjustments, and checks the original asymptotic estimates. For Table S8 it verifies
all 626 miRNA Welch comparisons in each sample set, including confidence intervals,
and reproduces the eligible networks, pairwise correlations and BH results.

## Inputs and expected outputs

- GSE36761 (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36761):
  22 TOF and four non-failing RV donors. The expression extract contains every
  available symbol in the union of all ten official marker sets. Values come
  directly from the project's frozen log2(normalized expression + 1) matrix.
  Population membership and coverage are in marker_coverage.tsv. The two
  results compared in Figure S8 are analysis/GSE36761_RV_only_ssgsea.tsv
  (custom) and analysis/major_revision/mcp_counter_check/welch_bh.tsv (standard).
  Only the custom method uses full-transcriptome ranks. Its per-donor scores
  and published stratified bootstrap intervals are supplied; verify.R uses
  the scores to check the contrasts and P values. Original scripts 05 and 18
  document scoring and bootstrap resampling from the complete project.
- GSE210180 (https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE210180):
  six neonatal rat RV samples, three sham and three banded. The 11-gene
  extract includes C1qtnf9 and all ten originally specified transcripts,
  on the frozen log2(FPKM + 1) scale. The results and exact permutation
  enumeration are under analysis/major_revision/pab_exact_spearman/.
- GSE36761 historical gene identifier: analysis/major_revision/tof_gene_id_audit/
  contains the published gene and transcript measurements for each specimen,
  both comparison tables, original scripts, software/input provenance and
  the instructions for checking them. Its annotation/ subdirectory documents
  the historical and current Ensembl identifiers. The portable base R verifier reproduces
  the two normalized RV expression measures, mean differences and nominal
  two-sided Welch P values. The full-project scripts reproduce the bootstrap
  intervals and the 19,662-gene limma refits using the frozen source matrices.
- GSE36759 and GSE36761 (Table S8): the complete Python analysis, its input
  checksums, base R verification script and both full result tables are under
  analysis/major_revision/tof09_sensitivity/. The extracts there contain the 626
  miRNAs and 869 fixed differentially expressed mRNAs in the 26 donor-matched RVs,
  the mRNA effect estimates and all distinct predicted miRNA–gene pairs between
  those two feature lists, before testing either miRNA comparison. The paired
  expression and map extracts suffice to rerun all inferential tests offline.
  Full TargetScan 7.2 site scores remain available from the upstream source
  (https://www.targetscan.org/vert_72/); the full-project Python script shows
  how to derive the prediction map and retains the original input digest.
- Expression extracts have gene or population rows and sample columns. Public donor IDs
  and group assignments retain the original labels. extracts/SOURCES.tsv records
  each source-matrix path, full SHA-256, and subset rule. The full-project scripts
  and input digests are retained under their original paths. Use verify.R for
  this standalone extract. Run the original pipelines in the full project
  when recreating the complete preprocessing and archived tables.
- Official MCP-counter 1.2.0 code, gene signatures and GPL-3 license:
  https://github.com/ebecht/MCPcounter/tree/b6eac73e91c246fcff0bb1a5c68a816cd588fc48 .
  The upstream author is Etienne Becht. Function, signature and full input
  checksums appear in mcp_counter_check/input_sha256.tsv. Original sources,
  hashes and exact test definitions for PAB appear in pab_exact_spearman/provenance.json.
- SHA256SUMS lists every other file in the attachment. From the extracted
  directory, use shasum -a 256 -c SHA256SUMS to check the files.

## Source data for the revised article

SOURCE_INDEX.tsv gives the 53 paths listed in the supplementary document,
with byte counts and SHA-256 checksums. All paths are relative to this archive.
The rest of the attachment supplies analysis code, dependency tables and
selected extracts. Use this version for the revised results. The earlier
repository release is https://github.com/cheesuger-oss/CTRP9-cardiac-remodeling/tree/v0.1.0 .
That version contains background processing code and selected earlier results.
Project code and original derived tables in the earlier release are covered
by MIT and CC BY 4.0 respectively. All reused resources retain their original
terms. Cite the source studies and the relevant data accessions.

Tables are UTF-8, tab-separated, with column headers. NA or empty cells
indicate unavailable or inapplicable estimates. Values labelled log2FC are
log2 fold changes. Donor codes are public study labels. The source labels
NF, pRV and RVF denote non-failing, pressure-loaded with preserved function,
and failing right ventricles. ICM and DCM denote ischemic and dilated
cardiomyopathy. The mouse overexpression control is AAV-luciferase.

### Checks using only this archive

Run the checksum command above first. The base R verifier also checks
the LV age sensitivity from the fixed scores (HC3 slopes, intervals,
interaction and BH), the overlapping RV donors, the Holm adjustments of
the SV models, and the animal-level mouse tests. For further verification,
extract a second copy before running the following commands. Some scripts
regenerate tables at the same paths. Run from the root of that second copy.

    Rscript --vanilla analysis/jmcc_recheck/rv4.R --scores-only
    python analysis/jmcc_round3_review/age_review.py
    python analysis/ecm_followup/check.py
    python analysis/GSE219101_KO_reanalysis/verify_fit.py analysis/GSE219101_KO_reanalysis/primary_archs4 analysis/GSE219101_KO_reanalysis/direct_fit
    python analysis/ecm_specificity/panel.py
    python analysis/ecm_specificity/adult.py

The age sensitivity used Python 3.9, pandas 2.3.3, NumPy 2.0.2, SciPy 1.13.1
and statsmodels 0.14.6. Base R verification was tested with R 4.5.3.
To render Figures 1, 3, 4, 5, 6 and S9 run the following command with
ggplot2, patchwork, svglite, ragg, png, grid and an Arial-compatible font.
The R files embedded by this script contain component definitions.
Use this entry point for the final figure layout.

    Rscript --vanilla analysis/jmcc_recheck/figures.R

### Study design and interpretation

- Figure 4 and Table S4. analysis/jmcc_recheck/rv4_descriptive.tsv contains
  correlations for 30 specimens from 26 people. Four donors contributed
  both ventricles. The table intentionally reports no significance tests.
  rv4.R reads those descriptive correlations and verifies the 26-person
  fixed-score analysis. All four control omissions and 14,950 allocations
  are conditional on the fixed scores. This contrast was a post hoc check.
  Earlier table fields using "prespecified" denote a fixed comparison within
  that analysis. The project was not preregistered.
- Figure 5a. analysis/ecm_followup/2_samples.tsv holds the 313 LV records
  and fixed 788-gene score. analysis/jmcc_round3_review/age_comparison.tsv
  compares the original estimates with the 309 records with age field at
  least 18. BH refers to 313 records and q to 309, each across seven slopes
  and one interaction. The extra two effect fields describe the 309-record
  analysis. The age-model restriction does not resolve the meaning of age 0.
  No modules were reselected. age_descriptive.tsv contains point estimates.
- Figure 5b. analysis/ecm_followup/1_compare.tsv reports RV minus LV
  correlations for the shared and external reference scores. The study
  compares two cohorts. The overlap test uses the common network universe.
- Figure 5c,d and Table S5. All 11 single-nucleus participants (GSE345646)
  belong to the 142-person tissue cohort (GSE345645). The sample table
  supplies public labels and plotting values. The inferential table is
  analysis/major_revision/GSE345645_sv_sensitivity.tsv. The DESeq2 reference
  model used 21 surrogate variables. The other models are sensitivity checks.
  scripts/36_gse345645_tximport_deseq2.R documents the expected original
  atlas inputs. scripts/40_gse345645_sv_audit.R fits the alternative models.
  The 67-gene signature uses mean transcript log2 change and minimum
  transcript FDR. Figure 5d uses converged rankings and Figure S6 the original
  rankings. Run analysis/jmcc_recheck/convergence.R with argument test
  and fgsea to use the supplied nonconverged gene list.
- Figure 6 and Tables S9-S11. analysis/ecm_specificity contains the
  animal scores and estimates, candidate panels and 40-gene transfer
  results. The candidate panel was exploratory. The two knockout fits
  share seven animals. The supplementary GSE219101_WT_vs_KO.tsv extract
  contains the five available markers among the ten queried and the
  four columns used by the R code. Figure 6b shows target depletion.
  analysis/GSE219101_KO_reanalysis/quantification_comparison.tsv reports
  the two separate reanalyses for the target and three collagens.

### Full-data reconstruction

The standalone tests verify a subset of the analyses. Full preprocessing
requires the original data and software specified in the article, including
the GEO series (https://www.ncbi.nlm.nih.gov/geo/), GTEx v8 where applicable,
Ensembl mappings, and MSigDB 2024.1.Hs gene sets. In analysis/ecm_followup
place the c2.cp gene sets in c2.gmt and the NABA_MATRISOME entry from c2.all
in naba.gmt. The full source matrices, H5AD objects, fitted DESeq2 objects,
raw reads and complete third-party gene set collections are not bundled.
Use the public sources under their own access terms.

For the full-data workflow run the project scripts in the original project
layout. In analysis/ecm_specificity run lv.py, extract.py (from the original
GSE219101 spreadsheet), animal.R, panel.py, transfer.py, adult.R and adult.py
in that order. The adult analysis depends on the fitted object produced by
script 36. The original mouse ranking analysis in analysis/ecm_followup/mouse.R
uses both supplied knockout fits and MSigDB. For source definitions and
versions see the manuscript and the headers in the scripts.
