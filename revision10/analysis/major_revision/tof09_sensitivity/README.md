# GSE36759 sensitivity to the exclusion of TOF-09

The original investigators identified TOF-09 as an outlier in their small-RNA analysis. We examined its influence on the ancillary miRNA results of the present study by repeating the project's chamber-matched workflow in the same right ventricular samples after omitting this individual. NH-03, also identified as a small-RNA outlier by the source investigators, is a left ventricular specimen and was already excluded. [Grunert et al., Figure 1 and Methods](https://doi.org/10.1038/s41598-019-55570-4) · [GSE36759 small RNA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36759) · [Matched GSE36761 mRNA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36761)

## Analysis and results

One RV specimen per person was included. The reference comparison used 22 children with tetralogy of Fallot and four adult non-failing donors. The sensitivity comparison used 21 children and the same four donors. The unit of analysis was the individual, and the two comparisons share most individuals.

We tested the difference in mean log₂(normalized miRNA expression + 1) between cases and controls using two-sided Welch tests. Positive differences indicate higher expression in TOF. Benjamini–Hochberg (BH) adjustment covered the same 626 mature miRNAs in each run. The signal retention threshold was adjusted P < 0.05. The two-sided 95% Welch intervals are pointwise.

| RV miRNA analysis | With TOF-09 | Without TOF-09 |
| --- | ---: | ---: |
| Cases / controls | 22 / 4 | 21 / 4 |
| miRNAs tested | 626 | 626 |
| miRNAs with BH-adjusted P < 0.05 | 164 | 151 |
| Higher / lower in TOF among these miRNAs | 156 / 8 | 140 / 11 |
| Unique eligible TargetScan pairs tested | 275 | 267 |
| Inversely correlated pairs passing the full screen | 12 | 17 |

Of the 164 significant miRNAs, 148 retained significance and direction and 16 had adjusted P ≥ 0.05 after exclusion. Three additional miRNAs reached the threshold. All 13 miRNAs with opposite effect signs between runs had adjusted P ≥ 0.05 in both. The Spearman correlation of the mean differences across all 626 miRNAs was 0.9932. This is a descriptive comparison of overlapping analyses.

The primary mRNA analysis and its eligible target list were held fixed because the published outlier designation concerned small-RNA profiles. The 869 mRNAs passed the original genome-wide limma BH screen. For each run we intersected those mRNAs and the BH-significant miRNAs with the archived TargetScan Human 7.2 default predictions. Sites were collapsed to unique miRNA–gene pairs using the same procedure as in the [original analysis script](../../../scripts/18_gse36761_rv_only_sensitivity.py). For each pair we calculated a two-sided Pearson correlation across the matched RV specimens, omitting TOF-09 from **both** the miRNA and mRNA expression vectors in the sensitivity run. We applied BH separately to all eligible pairwise correlation tests in each run. Retained pairs required a negative correlation, an adjusted P < 0.05 and opposite directions of differential expression of the miRNA and mRNA. Correlation intervals are pointwise Fisher 95% intervals.

All 12 original pairs remained eligible and passed the same screen. Five additional pairs passed after exclusion. All five had already been tested in the reference run. For example, miR-28-3p and *FHL5* had r = −0.753 (adjusted P = 0.00254) across the original 26 samples and r = −0.755 (95% CI −0.886 to −0.513, adjusted P = 0.00292) across 25. Both analyses calculate correlations across cases and controls together. The retained pairs are candidate relationships, and the results do not identify direct miRNA regulation or separate age effects from TOF status.

## Reproduction

Run from the project root using its Python environment.

```sh
python analysis/major_revision/tof09_sensitivity/analyze.py
```

The script checks the donor units, chamber labels, case and control counts, finite miRNA values and size of the eligible mRNA set. Before writing any results it recomputes and verifies all original miRNA tests, all original candidate-pair tests, and all retained pair identities and numeric results against the three archived reference tables. The only output directory is this folder. The calculation is deterministic and uses no resampling.

- [analyze.py](analyze.py) lists all source paths relative to the project root. [summary.json](summary.json) records input SHA-256 checksums, sample IDs, software versions and summary statistics.
- [mirna_comparison.tsv](mirna_comparison.tsv) gives effect sizes, confidence intervals, two-sided P, BH-adjusted P, significance transitions and direction changes for all 626 miRNAs.
- [candidate_pair_comparison.tsv](candidate_pair_comparison.tsv) gives all unique eligible pairs for either run, their correlations, intervals, tests, pair-specific selection criteria and status. The column suffixes `all` and `omit09` refer to the 26- and 25-specimen runs, respectively. `NA` indicates ineligibility for a given screening run. The group-level mRNA effect is taken from the fixed reference fit.

