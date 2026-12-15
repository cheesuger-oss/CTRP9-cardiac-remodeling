# GSE36761 fibroblast marker score, standard MCP-counter sensitivity analysis

This post hoc check uses the same 22 tetralogy of Fallot (TOF) patients, four non-failing right ventricular donors and frozen marker lists as Figure S8. The focused question was whether the higher custom fibroblast score could also be detected with the published MCP-counter scoring algorithm. All ten marker sets were tested.

## Reproduction

Run from the project root:

```sh
Rscript analysis/major_revision/mcp_counter_check/run.R
python analysis/major_revision/mcp_counter_check/verify.py
```

The R script sources the unmodified MCPcounter 1.2.0 upstream function from commit `b6eac73e91c246fcff0bb1a5c68a816cd588fc48` and checks the R source and frozen gene-signature file against their pinned SHA-256 digests. The vendored R file retains its upstream GPL-3 license; see `upstream/License`. [Upstream function](https://github.com/ebecht/MCPcounter/blob/b6eac73e91c246fcff0bb1a5c68a816cd588fc48/Source/R/MCPcounter.R). [Signature table at the same commit](https://github.com/ebecht/MCPcounter/blob/b6eac73e91c246fcff0bb1a5c68a816cd588fc48/Signatures/genes.txt). [Becht et al., Genome Biology (2016)](https://doi.org/10.1186/s13059-016-1070-5).

Inputs, including the original figure summary and donor assignment table, are listed in `input_sha256.tsv`. Session information is in `session.txt`. The official `MCPcounter.estimate` function was called with `featuresType="HUGO_symbols"` and the frozen `genes` table. At this step the expression matrix already contained log₂(normalized expression + 1). The estimator averages those log-expression measurements over the available markers within each sample. Each person contributed one right ventricular sample. Selectors were NH-02/04/06/08 and TOF-01 through TOF-22. All eight fibroblast markers were present. `marker_coverage.tsv` lists coverage for every marker.

The contrast in `welch_bh.tsv` is TOF minus non-failing. The analysis used two-sided Welch tests with nominal Welch–Satterthwaite 95% intervals and BH adjustment across ten cell-type comparisons. `scores_by_donor.tsv` gives the 260 underlying scores. The output flags sign concordance with the custom score. Score differences are in method-specific units.

## Findings and interpretation

Mean MCP-counter fibroblast scores were 9.7432 in TOF and 9.8733 in non-failing right ventricles (difference −0.1301, 95% CI −0.6309 to 0.3707; two-sided P = 0.5901, BH-adjusted P = 0.8804). None of the ten comparisons met BH-adjusted P < 0.05. The previously reported higher custom fibroblast score was sensitive to scoring method. These estimates do not support consistent elevation of the fibroblast score across methods and cannot quantify fibroblast counts. The independent unit here is the individual donor; this comparison reuses the same cohort and does not externally replicate either result.

