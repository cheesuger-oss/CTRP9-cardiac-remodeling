"""Pair gene-level estimates for the same mice from two quantification pipelines."""
from pathlib import Path

import numpy as np
import pandas as pd

from verify_fit import verify


def main():
    work = Path(__file__).resolve().parent
    fits = {"archs4": work / "primary_archs4", "direct": work / "direct_fit"}
    columns = ["log2FoldChange", "ci95_low", "ci95_high", "pvalue", "p_Holm_collagens", "p_BH_genome"]
    pieces = []
    sample_profiles = []
    for method, directory in fits.items():
        verify(directory)
        focal = pd.read_csv(directory / "four_genes.tsv", sep="\t").set_index("gene_symbol")
        pieces.append(focal[columns].add_prefix(method + "_"))
        samples = pd.read_csv(directory / "individual_mouse_expression.tsv", sep="\t")
        sample_profiles.append(samples.set_index(["gsm", "genotype", "gene_symbol"])["normalized_count"].rename(method))
    estimates = pd.concat(pieces, axis=1, verify_integrity=True)
    assert len(estimates) == 4 and not estimates.filter(like="log2FoldChange").isna().any().any()
    estimates["same_effect_direction"] = (np.sign(estimates.archs4_log2FoldChange) == np.sign(estimates.direct_log2FoldChange))
    estimates.to_csv(work / "quantification_comparison.tsv", sep="\t", na_rep="NA")
    combined = pd.concat(sample_profiles, axis=1, verify_integrity=True)
    assert len(combined) == 28 and combined.notna().all().all()
    combined.to_csv(work / "individual_mouse_comparison.tsv", sep="\t")


if __name__ == "__main__":
    main()
