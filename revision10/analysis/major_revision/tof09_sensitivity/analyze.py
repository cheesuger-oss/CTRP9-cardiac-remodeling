#!/usr/bin/env python3
"""Recompute RV miRNA and matched TargetScan screens with and without TOF-09."""
import hashlib
import json
import platform
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import statsmodels
from scipy import stats
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
INPUTS = {
    "miRNA": "data/processed/GSE36759_mirna_log2_matrix.tsv",
    "mRNA": "data/processed/GSE36761_log2_matrix.tsv",
    "mRNA_DE": "analysis/GSE36761_RV_only_limma.tsv",
    "provenance": "analysis/GSE36761_sample_provenance_corrected.tsv",
    "TargetScan": "analysis/TargetScanHuman_7.2_default_context_predictions.zip",
    "original_miRNA": "analysis/GSE36759_RV_only_mirna_DE.tsv",
    "original_pairs": "analysis/GSE36761_RV_only_candidate_network_all.tsv",
    "original_edges": "analysis/GSE36761_RV_only_candidate_network_edges.tsv",
}
MEMBER = "Predicted_Targets_Context_Scores.default_predictions.txt"
FDR = 0.05


def read_table(key, **kwargs):
    return pd.read_csv(ROOT / INPUTS[key], sep="\t", **kwargs)


def mirna_tests(expression, cases, controls):
    affected = expression[cases].to_numpy()
    unaffected = expression[controls].to_numpy()
    test = stats.ttest_ind(affected, unaffected, axis=1, equal_var=False)
    intervals = test.confidence_interval()
    return pd.DataFrame({
        "log2FC": affected.mean(axis=1) - unaffected.mean(axis=1),
        "CI_low": intervals.low, "CI_high": intervals.high,
        "PValue": test.pvalue,
        "BH_FDR": multipletests(test.pvalue, method="fdr_bh")[1],
    }, index=expression.index.rename("miRNA"))


def candidate_pairs(mir_tests, diff_genes, predictions, mir, gene, samples):
    eligible = predictions[predictions.miRNA.isin(mir_tests.index[mir_tests.BH_FDR < FDR])]
    pairs = eligible.groupby(["miRNA", "Gene Symbol"], sort=True).agg(
        n_predicted_sites=("Site Type", "size"),
        max_weighted_context_percentile=("weighted context++ score percentile", "max"),
    )
    pairs.index.names = ["miRNA", "target"]
    rows = []
    for mir_name, gene_name in pairs.index:
        test = stats.pearsonr(mir.loc[mir_name, samples], gene.loc[gene_name, samples])
        ci = test.confidence_interval()
        rows.append((mir_tests.at[mir_name, "log2FC"], diff_genes.at[gene_name, "logFC"],
                     test.statistic, ci.low, ci.high, test.pvalue))
    pairs[["mir_log2FC", "gene_log2FC", "pearson_r", "CI_low", "CI_high", "PValue"]] = rows
    pairs["opposite_group_direction"] = pairs.mir_log2FC * pairs.gene_log2FC < 0
    pairs["n_matched_samples"] = len(samples)
    pairs["BH_FDR"] = multipletests(pairs.PValue, method="fdr_bh")[1]
    pairs["passes_network_filter"] = (
        pairs.opposite_group_direction & (pairs.pearson_r < 0) & (pairs.BH_FDR < FDR)
    )
    return pairs


def verify_baseline(mir, pairs):
    for values, key in ((mir, "original_miRNA"), (pairs, "original_pairs"),
                        (pairs.loc[pairs.passes_network_filter], "original_edges")):
        original = read_table(key).set_index(values.index.names).sort_index()
        values = values.sort_index()
        pd.testing.assert_index_equal(original.index, values.index)
        pd.testing.assert_frame_equal(values[original.columns], original, check_dtype=False,
                                      check_exact=False, rtol=1e-9, atol=1e-13)


def compare(baseline, excluded, baseline_sig, excluded_sig):
    table = baseline.add_suffix("_all").join(excluded.add_suffix("_omit09"), how="outer")
    before = table.index.isin(baseline.index[baseline_sig])
    after = table.index.isin(excluded.index[excluded_sig])
    table["status"] = np.select(
        [before & after, before & ~after, ~before & after], ["retained", "lost", "gained"],
        default="neither",
    )
    return table


def main():
    mir = read_table("miRNA", index_col=0)
    gene = read_table("mRNA", index_col=0)
    provenance = read_table("provenance")
    rv = provenance.loc[provenance.chamber.eq("RV")]
    if rv.donor_unit.duplicated().any():
        raise ValueError("Expected one RV specimen per donor.")
    controls = rv.loc[rv.group.eq("NH"), "sample"].tolist()
    cases = rv.loc[rv.group.eq("TOF"), "sample"].tolist()
    if len(controls) != 4 or len(cases) != 22 or "TOF-09" not in cases:
        raise ValueError("Unexpected chamber-matched sample labels.")
    if mir.shape[0] != 626 or not np.isfinite(mir.loc[:, controls + cases]).all().all():
        raise ValueError("Expected 626 finite miRNA rows.")
    diff_genes = read_table("mRNA_DE", index_col="gene")
    diff_genes = diff_genes.loc[diff_genes["adj.P.Val"] < FDR]
    if len(diff_genes) != 869 or "C1QTNF9" in diff_genes.index:
        raise ValueError("Frozen RV mRNA screen disagrees with the reference.")
    with zipfile.ZipFile(ROOT / INPUTS["TargetScan"]) as archive:
        with archive.open(MEMBER) as target_data:
            predictions = pd.read_csv(target_data, sep="\t", usecols=[
                "miRNA", "Gene Symbol", "Site Type", "weighted context++ score percentile"
            ])
    predictions = predictions.loc[predictions["Gene Symbol"].isin(diff_genes.index)]
    all_mir = mirna_tests(mir, cases, controls)
    all_pairs = candidate_pairs(all_mir, diff_genes, predictions, mir, gene, controls + cases)
    verify_baseline(all_mir, all_pairs)
    kept = [s for s in cases if s != "TOF-09"]
    drop_mir = mirna_tests(mir, kept, controls)
    drop_pairs = candidate_pairs(drop_mir, diff_genes, predictions, mir, gene, controls + kept)
    mir_table = compare(all_mir, drop_mir, all_mir.BH_FDR < FDR, drop_mir.BH_FDR < FDR)
    pair_table = compare(all_pairs, drop_pairs, all_pairs.passes_network_filter,
                         drop_pairs.passes_network_filter)
    mir_table["direction_changed"] = np.sign(mir_table.log2FC_all) != np.sign(mir_table.log2FC_omit09)
    mir_table.to_csv(HERE / "mirna_comparison.tsv", sep="\t")
    pair_table.to_csv(HERE / "candidate_pair_comparison.tsv", sep="\t", na_rep="NA")
    summary = {
        "controls": controls, "baseline_cases": cases, "excluded_sample": "TOF-09",
        "miRNAs_tested_each": len(mir_table), "fixed_DE_mRNAs": len(diff_genes),
        "eligible_pairs_all": len(all_pairs), "eligible_pairs_omit09": len(drop_pairs),
        "eligible_pairs_in_both": len(all_pairs.index.intersection(drop_pairs.index)),
        "miRNA_status": mir_table.status.value_counts().to_dict(),
        "edge_status": pair_table.status.value_counts().to_dict(),
        "miRNA_effect_direction_changed": int(mir_table.direction_changed.sum()),
        "retained_miRNA_direction_changed": int(
            (mir_table.direction_changed & mir_table.status.eq("retained")).sum()),
        "miRNA_effect_spearman": stats.spearmanr(mir_table.log2FC_all, mir_table.log2FC_omit09).statistic,
        "miRNA_effect_pearson": stats.pearsonr(mir_table.log2FC_all, mir_table.log2FC_omit09).statistic,
        "significant_miRNAs_by_direction": {
            label: {"higher": int(((t.BH_FDR < FDR) & (t.log2FC > 0)).sum()),
                    "lower": int(((t.BH_FDR < FDR) & (t.log2FC < 0)).sum())}
            for label, t in [("all", all_mir), ("omit09", drop_mir)]
        },
        "input_sha256": {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in INPUTS.values()},
        "versions": {"python": platform.python_version(), "numpy": np.__version__,
                     "pandas": pd.__version__, "scipy": scipy.__version__,
                     "statsmodels": statsmodels.__version__},
    }
    (HERE / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k not in ["input_sha256", "baseline_cases"]}, indent=2))


if __name__ == "__main__":
    main()

