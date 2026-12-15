"""Independently verify inferential outputs, all seven animals and the testing families."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests


def verify(directory):
    focus = pd.read_csv(directory / "four_genes.tsv", sep="\t").set_index("gene_symbol")
    all_genes = pd.read_csv(directory / "genome_wide.tsv", sep="\t").set_index("gene_id")
    samples = pd.read_csv(directory / "individual_mouse_expression.tsv", sep="\t")
    qc = pd.read_csv(directory / "sample_qc.tsv", sep="\t").set_index("gsm")
    collagen = ["Col1a1", "Col1a2", "Col3a1"]
    targets = ["C1qtnf9"] + collagen
    assert focus.index.tolist() == targets
    assert qc.index.tolist() == [f"GSM{n}" for n in range(6771537, 6771544)]
    assert qc.genotype.tolist() == ["WT"] * 3 + ["KO"] * 4
    assert qc.run.nunique() == len(qc) == qc.experiment.nunique() == 7
    assert not samples.duplicated(["gsm", "gene_symbol"]).any()
    assert len(samples) == 28 and samples.normalized_count.notnull().all()

    for gene, row in focus.iterrows():
        one = samples[samples.gene_symbol == gene].set_index("gsm").loc[qc.index]
        assert np.array_equal(one.genotype, qc.genotype)
        assert row.beta_converged and row.lfcSE > 0 and not one.input_count.lt(0).any()
        np.testing.assert_allclose(one.normalized_count.mean(), row.baseMean, rtol=1e-10)
        np.testing.assert_allclose(row.pvalue, 2 * norm.sf(abs(row.log2FoldChange / row.lfcSE)),
                                   rtol=1e-9, atol=0)
        np.testing.assert_allclose([row.ci95_low, row.ci95_high],
                                   row.log2FoldChange + np.array([-1,1]) * norm.ppf(0.975) * row.lfcSE)
    corrected = multipletests(focus.loc[collagen, "pvalue"], method="holm")[1]
    np.testing.assert_allclose(corrected, focus.loc[collagen, "p_Holm_collagens"])
    assert np.isnan(focus.loc["C1qtnf9", "p_Holm_collagens"])
    tested = all_genes.dropna(subset=["pvalue"])
    corrected_all = multipletests(tested.pvalue, method="fdr_bh")[1]
    np.testing.assert_allclose(tested.p_BH_genome, corrected_all, rtol=1e-9, atol=0)
    np.testing.assert_allclose(focus.p_BH_genome, tested.loc[focus.gene_id, "p_BH_genome"])
    print(f"{directory.name}: verified sample IDs and group labels, 28 individual values, "
          f"4 Wald tests and intervals, Holm across 3 and BH across {len(tested)} finite P values.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fit_directory", type=Path, nargs="+")
    for fit in parser.parse_args().fit_directory:
        verify(fit)
