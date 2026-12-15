"""Enumerate the pooled two-sided Spearman null in the six GSE210180 RV samples."""
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
from statsmodels.stats.multitest import multipletests

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
MATRIX = ROOT / "data/processed/GSE210180_log2fpkm_matrix.tsv"
META = ROOT / "data/processed/GSE210180_metadata.tsv"
ORIGINAL = ROOT / "analysis/correlation_multiplicity.tsv"
# From the original marker list in scripts/03_ctrp9_core.py.
MARKERS = ["Nppb", "Myh7", "Myh6", "Acta1", "Col1a1", "Col1a2",
           "Col3a1", "Postn", "Fn1", "Tgfb1"]
SAMPLES = [f"P21_{group}_{i}" for group in ("Sham", "PAB") for i in (1, 2, 3)]


def centered_ranks(values):
    # Twice the centered average rank is integral even when there are ties.
    return (2 * rankdata(values, method="average") - len(values) - 1).astype(int)


def main():
    data = pd.read_csv(MATRIX, sep="\t", index_col=0)
    meta = pd.read_csv(META, sep="\t").set_index("sample")
    legacy = pd.read_csv(ORIGINAL, sep="\t").query('dataset == "GSE210180"').set_index("marker")
    if set(meta.index) != set(SAMPLES) or set(data.columns) != set(SAMPLES):
        raise ValueError("Unexpected GSE210180 samples")
    if meta.loc[SAMPLES, "group"].str.lower().tolist() != ["sham"] * 3 + ["pab"] * 3:
        raise ValueError("Frozen PAB/control labels do not match the six-sample design")
    if set(legacy.index) != set(MARKERS) or not legacy.index.is_unique:
        raise ValueError("Archived comparison does not contain the original ten-marker family")
    genes = data.loc[["C1qtnf9"] + MARKERS, SAMPLES]
    if len(genes) != 11 or not np.isfinite(genes.to_numpy()).all():
        raise ValueError("Missing, non-unique or non-finite expression")
    x = centered_ranks(genes.loc["C1qtnf9"])
    permutations = np.asarray(list(itertools.permutations(x)))
    assert len(permutations) == math.factorial(len(SAMPLES))
    rows = []
    for marker in MARKERS:
        y = centered_ranks(genes.loc[marker])
        score = int(x @ y)
        rho = score / np.sqrt((x @ x) * (y @ y))
        check = spearmanr(genes.loc["C1qtnf9"], genes.loc[marker])
        old = legacy.loc[marker]
        np.testing.assert_allclose([rho, check.pvalue], [old.spearman_rho, old.spearman_p], rtol=1e-10, atol=1e-13)
        extreme = np.count_nonzero(np.abs(permutations @ y) >= abs(score))
        rows.append({"marker": marker, "n_animals": len(SAMPLES), "rho": rho,
                     "observed_extreme_permutations": extreme, "total_permutations": len(permutations),
                     "p_exact": extreme / len(permutations), "p_asymptotic_original": old.spearman_p,
                     "bh_asymptotic_original": old.spearman_fdr_bh})
    results = pd.DataFrame(rows)
    results["bh_exact_10"] = multipletests(results["p_exact"], method="fdr_bh")[1]
    results.to_csv(OUT / "ten_marker_tests.tsv", sep="\t", index=False, float_format="%.15g")
    provenance = {"accession": "GSE210180", "samples": SAMPLES,
                  "inference": "Pooled association; the six independent animal labels for C1qtnf9 ranks are permuted across all animals, including the identity, holding the ten marker vectors fixed. Exact P is the inclusive absolute tail; BH across ten markers. No random seed or Monte Carlo approximation.",
                  "frozen_inputs_and_original_table": {p.relative_to(ROOT).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest() for p in (MATRIX, META, ORIGINAL)}}
    (OUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")


if __name__ == "__main__":
    main()
