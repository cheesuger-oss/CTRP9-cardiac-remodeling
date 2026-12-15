"""Reproduce Figure 5a from the frozen RV profiles, without writing result tables."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[3]


def read_table(path, **kwargs):
    return pd.read_csv(ROOT / path, sep="\t", **kwargs)


def rank_range(marker_ranks, gene_count):
    ranks = np.sort(marker_ranks)
    weights = ranks**0.25
    # The archived algorithm visits each integer rank once. For tied markers,
    # it takes the first hit at that rank but includes every marker in the denominator.
    hits = np.unique(ranks[ranks == np.floor(ranks)])
    first = np.searchsorted(ranks, hits)
    weights_at_hits = np.cumsum(weights[first]) / weights.sum()
    gaps = np.diff(hits, prepend=0) / (gene_count - len(ranks))
    return np.ptp(np.r_[0.0, weights_at_hits - gaps])


def main():
    spec = spec_from_file_location("rv_analysis", ROOT / "scripts/18_gse36761_rv_only_sensitivity.py")
    rv = module_from_spec(spec)
    spec.loader.exec_module(rv)
    expr = read_table("data/processed/GSE36761_log2_matrix.tsv", index_col=0)
    markers = read_table("data/aux/MCPcounter_genes.txt")
    old = read_table("results/ssgsea_GSE36761_human.tsv", index_col=0)
    contrasts = read_table("analysis/GSE36761_RV_only_ssgsea.tsv").set_index("cell_type")
    ranks = expr[rv.RV_CONTROLS + rv.TOF].rank(method="average")
    target = read_table("data/processed/GSE36761_C1QTNF9_transcript_sum.tsv", index_col=0)
    target = np.log2(target.loc["C1QTNF9"] + 1)
    # The original 20,000-resample stream starts with the single-gene endpoint.
    rv.bootstrap_mean_diff(target[rv.TOF], target[rv.RV_CONTROLS])
    p_values = []
    for population in old.index:
        symbols = markers.loc[markers["Cell population"] == population, "HUGO symbols"]
        member_ranks = ranks.loc[ranks.index.intersection(symbols)]
        scores = member_ranks.apply(lambda x: rank_range(x.to_numpy(), len(expr)))
        np.testing.assert_allclose(scores, old.loc[population, scores.index], atol=2e-12, rtol=0)
        case, donor = scores[rv.TOF], scores[rv.RV_CONTROLS]
        p_value = ttest_ind(case, donor, equal_var=False).pvalue
        lo, hi = rv.bootstrap_mean_diff(case, donor)
        values = [case.mean()-donor.mean(), lo, hi, rv.hedges_g(case, donor), p_value]
        columns = ["mean_diff", "CI_low", "CI_high", "hedges_g", "PValue"]
        np.testing.assert_allclose(values, contrasts.loc[population, columns], atol=2e-12)
        p_values.append(p_value)
    np.testing.assert_allclose(multipletests(p_values, method="fdr_bh")[1],
                               contrasts.loc[old.index, "BH_FDR"], atol=2e-12)
    print("PASS: 260 custom scores and all ten RV contrasts, bootstrap intervals, "
          "Hedges g, Welch P values and BH-adjusted P values.")


if __name__ == "__main__":
    main()
