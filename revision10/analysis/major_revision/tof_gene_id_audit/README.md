# GSE36761 historical identifier check

This post hoc check compares the project's two-transcript estimate of *C1QTNF9* with the gene-level row ENSG00000205850 in the original investigators' normalized expression table. That historic identifier occurs once in the deposited gene matrix and has no entry in the project's frozen Ensembl-to-symbol mapping. Its values and those of the two-transcript sum are distinct. The two-transcript sum is the project’s primary estimate. The original study used Ensembl release 54 on hg18. The historical gene model and transcript identifiers are documented in the [annotation audit](annotation/). [Original gene and transcript tables](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36761) · [Source data processing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM900476)

For each specimen we summed the deposited normalized abundances for ENST00000382071 and ENST00000332018, matching the project's archived estimate before taking log₂(x + 1). For the alternative we took log₂(x + 1) directly from the original normalized gene-level row. The 26 right-ventricular specimens each came from a different person (22 TOF and four non-failing donor RVs). The four donor LV specimens appear only in the source table and were excluded from both group contrasts.

The [focused estimates](focused_contrasts.tsv) report the mean TOF-minus-donor difference on the log₂ scale, Hedges g, a nominal two-sided Welch P value and a percentile 95% CI from 20,000 within-group bootstrap samples (seed 20260823, reset for each measurement). The [limma comparisons](limma_contrasts.tsv) use the same group-only model, empirical Bayes step and 19,662-gene BH adjustment as the archived project analysis. We changed only the measurements in the *C1QTNF9* row before refitting limma in the alternative branch. The limma intervals are nominal 95% moderated model intervals. The focused and limma tests use distinct variance estimators and have different raw P values. No test compares the two alternative definitions.

The existing and historical-row definitions gave group differences of +0.759 and +0.734, respectively (Welch P = 0.405 and 0.408, limma BH P = 0.5425 and 0.5417). Their per-specimen log₂ expression estimates had a descriptive Pearson correlation of 0.995 across the 26 RVs. These findings address sensitivity of the TOF expression contrast only.

Run both commands from the project root:

```sh
python analysis/major_revision/tof_gene_id_audit/compare_focused.py
Rscript --vanilla analysis/major_revision/tof_gene_id_audit/compare_limma.R
```

The input paths, SHA-256 digests and analysis settings are in [provenance.json](provenance.json). The input sample identities, tissue, group, two transcript values, deposited gene value and both transformed estimates are in [source_values_by_sample.tsv](source_values_by_sample.tsv). The Python script checks the original frozen transcript sum and archived focused statistics. The R script reproduces the archived limma fold changes, P values and BH-adjusted P values for all 19,662 rows before fitting the historical-row model. Verified with the project Python 3.9 environment, R 4.5.3 and limma 3.66.0. The two nominal Welch P values were cross-checked with base R. No frozen files were modified.

The [read-only expression-matrix verifier](verify_expression_inputs.py) checks the submitted normalized mRNA and mature miRNA data against the frozen matrices in all 30 matched specimens. From the project root, run `python analysis/major_revision/tof_gene_id_audit/verify_expression_inputs.py`.
