"""Read-only check of the paired mRNA and mature miRNA expression inputs to Methods 2.2."""
from pathlib import Path

import numpy as np
import pandas as pd

project = Path(__file__).resolve().parents[3]
raw = project / "data/raw"
processed = project / "data/processed"


def matrix(path):
    return pd.read_csv(path, sep="\t", index_col=0)


genes = matrix(raw / "GSE36761_gene_expression_levels_normalized.txt.gz")
mirnas = matrix(raw / "GSE36759_mature_miRNA_expression_levels_normalized.txt.gz")
frozen_genes = matrix(processed / "GSE36761_log2_matrix.tsv")
frozen_mirnas = matrix(processed / "GSE36759_mirna_log2_matrix.tsv")
mapping = matrix(processed / "mapping_human_ensg_symbol.tsv")["symbol"]
gene_symbols = genes.index.to_series().map(mapping)
unique_mapped = gene_symbols.notna() & ~gene_symbols.duplicated()
mapped = genes.loc[unique_mapped].set_axis(gene_symbols[unique_mapped]).sort_index()
pd.testing.assert_index_equal(genes.columns, mirnas.columns)
pd.testing.assert_index_equal(mapped.index, frozen_genes.drop("C1QTNF9").sort_index().index, check_names=False)
pd.testing.assert_index_equal(mirnas.index.sort_values(), frozen_mirnas.index.sort_values())
for source, frozen in [(mapped, frozen_genes), (mirnas, frozen_mirnas)]:
    pd.testing.assert_index_equal(source.columns, frozen.columns)
    np.testing.assert_allclose(np.log2(source + 1), frozen.loc[source.index], atol=1e-13, rtol=0)
print(f"{len(genes):,} deposited gene rows; {gene_symbols.notna().sum():,} mapped; "
      f"{len(mapped):,} distinct symbols. {len(mirnas)} mature miRNAs. "
      f"Expression values verified in all {len(genes.columns)} matched specimens.")
