"""Check official R output against direct Python marker means and independent tests."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

out = Path(__file__).resolve().parent
root = out.parents[2]
expr = pd.read_csv(root / "data/processed/GSE36761_log2_matrix.tsv", sep="\t", index_col=0)
markers = pd.read_csv(root / "data/aux/MCPcounter_genes.txt", sep="\t")
samples = pd.read_csv(out / "scores_by_donor.tsv", sep="\t").set_index("sample")
saved = pd.read_csv(out / "welch_bh.tsv", sep="\t").set_index("cell_type")
legacy = pd.read_csv(root / "analysis/GSE36761_RV_only_ssgsea.tsv", sep="\t").set_index("cell_type")
case = [f"TOF-{i:02}" for i in range(1, 23)]
control = ["NH-02", "NH-04", "NH-06", "NH-08"]
assert set(samples.index) == set(case + control)
pvals = []
for cell_type, row in saved.iterrows():
    genes = markers.loc[markers["Cell population"] == cell_type, "HUGO symbols"].unique()
    present = [g for g in genes if g in expr.index]
    np.testing.assert_array_equal([row.n_markers, row.n_mapped], [len(genes), len(present)])
    score = expr.loc[present, samples.index].mean(axis=0)
    np.testing.assert_allclose(score, samples[cell_type], atol=1e-12, rtol=1e-12)
    x, y = score[case], score[control]
    diff = x.mean() - y.mean()
    a, b = x.var(ddof=1) / len(x), y.var(ddof=1) / len(y)
    df = (a + b)**2 / (a*a/(len(x)-1) + b*b/(len(y)-1))
    margin = stats.t.ppf(0.975, df) * np.sqrt(a + b)
    p = stats.ttest_ind(x, y, equal_var=False).pvalue
    np.testing.assert_allclose([x.mean(), y.mean(), diff, diff-margin, diff+margin, df, p],
                               [row.TOF_mean, row.NH_RV_mean, row.mean_diff, row.ci_low,
                                row.ci_high, row.welch_df, row.p_two_sided], atol=1e-12)
    assert np.sign(legacy.at[cell_type, "mean_diff"]) == row.custom_direction
    assert (np.sign(diff) == row.custom_direction) == row.same_direction
    pvals.append(p)
np.testing.assert_allclose(multipletests(pvals, method="fdr_bh")[1], saved.bh_10, atol=1e-12)
print(f"PASS: {len(saved)} marker sets, {len(samples)} donors; all scores, effect estimates, Welch tests, intervals and BH values reproduced.")
