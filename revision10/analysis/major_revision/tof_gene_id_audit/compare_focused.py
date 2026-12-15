"""Compare two GSE36761 expression definitions in the same chamber-matched RVs."""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SOURCES = {
    "transcripts": "data/raw/GSE36761_transcript_expression_levels_normalized.txt.gz",
    "gene_table": "data/raw/GSE36761_gene_expression_levels_normalized.txt.gz",
    "mapping": "data/processed/mapping_human_ensg_symbol.tsv",
    "frozen_sum": "data/processed/GSE36761_C1QTNF9_transcript_sum.tsv",
    "matrix": "data/processed/GSE36761_log2_matrix.tsv",
    "provenance": "analysis/GSE36761_sample_provenance_corrected.tsv",
    "baseline_focused": "analysis/GSE36761_RV_only_C1QTNF9.tsv",
    "baseline_limma": "analysis/GSE36761_RV_only_limma.tsv",
}
HISTORICAL = "ENSG00000205850"
TRANSCRIPTS = ["ENST00000382071", "ENST00000332018"]


def read(key, index=None):
    return pd.read_csv(ROOT / SOURCES[key], sep="\t", index_col=index)


def contrast(vals, cases, controls):
    y, x = vals.loc[cases].to_numpy(), vals.loc[controls].to_numpy()
    test = stats.ttest_ind(y, x, equal_var=False)
    rng = np.random.default_rng(20260823)
    draws = np.array([rng.choice(y, len(y), replace=True).mean()
                      - rng.choice(x, len(x), replace=True).mean() for _ in range(20_000)])
    pooled_sd = np.sqrt(((len(y)-1)*y.var(ddof=1) + (len(x)-1)*x.var(ddof=1)) / (len(y)+len(x)-2))
    hedges = (y.mean() - x.mean()) / pooled_sd * (1 - 3/(4*(len(y)+len(x)-2)-1))
    low, high = np.quantile(draws, [.025, .975])
    return {"mean_NH_RV": x.mean(), "mean_TOF_RV": y.mean(), "mean_difference": y.mean() - x.mean(),
            "bootstrap_CI_low": low, "bootstrap_CI_high": high, "hedges_g": hedges,
            "welch_p": test.pvalue, "n_NH_RV": len(x), "n_TOF_RV": len(y)}


def main():
    tr = read("transcripts", 0)
    gene = read("gene_table", 0)
    assert not tr.index.has_duplicates and not gene.index.has_duplicates
    assert HISTORICAL not in read("mapping", 0).index
    selected = tr.loc[TRANSCRIPTS]
    assert selected.notna().all().all() and tr.columns.equals(gene.columns)
    summed = selected.sum(axis=0)
    np.testing.assert_allclose(summed, read("frozen_sum", 0).loc["C1QTNF9", summed.index])
    old = gene.loc[HISTORICAL, summed.index]
    values = pd.DataFrame({"two_transcript_sum": summed, HISTORICAL: old})
    log_values = np.log2(values + 1)
    provenance = read("provenance").set_index("sample")
    assert set(values.index) == set(provenance.index) and len(values) == 30
    rv = provenance[provenance.chamber.eq("RV")]
    assert not rv.donor_unit.duplicated().any()
    controls = rv.index[rv.group.eq("NH")]; cases = rv.index[rv.group.eq("TOF")]
    assert len(cases)==22 and len(controls)==4
    estimates = pd.DataFrame([contrast(log_values[definition], cases, controls)
                              for definition in log_values.columns], index=log_values.columns)
    saved = read("baseline_focused").iloc[0]
    np.testing.assert_allclose(estimates.loc["two_transcript_sum"].to_numpy(), saved[estimates.columns].to_numpy(float),
                               rtol=1e-12, atol=1e-12)
    sample_table = provenance.join(selected.T).join(values).join(log_values.add_suffix("_log2"))
    sample_table.to_csv(HERE / "source_values_by_sample.tsv", sep="\t")
    estimates.rename_axis("definition").to_csv(HERE / "focused_contrasts.tsv", sep="\t")
    metadata = {
        "input_sha256": {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in SOURCES.values()},
        "correlation_between_log2_estimates_descriptive": {
            "all_30": log_values.iloc[:, 0].corr(log_values.iloc[:, 1]),
            "rv_26": log_values.loc[rv.index].iloc[:, 0].corr(log_values.loc[rv.index].iloc[:, 1]),
        },
        "transform": "log2(normalized expression + 1)",
        "bootstrap": "20000 percentile, sample within group; NumPy default_rng(20260823) reset for each definition",
        "welch_multiplicity": "one two-sided focused test for each alternative measurement; nominal P",
        "limma_multiplicity": "separate BH across 19662 input rows in each branch",
    }
    (HERE / "provenance.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(estimates.to_string())


if __name__ == "__main__":
    main()
