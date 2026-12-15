# Myocardial C1QTNF9 and matrix-related gene expression

## Current analysis files · v0.2.0

Start with [the revision 10 guide](revision10/00_README_revision10.md). The [source index](revision10/SOURCE_INDEX_revision10.tsv) documents the files. The [release](https://github.com/cheesuger-oss/CTRP9-cardiac-remodeling/releases/tag/v0.2.0) provides the same 316 files as a stand-alone ZIP. Unpack it in a clean directory. Do not merge it into the repository root. Some small extracts intentionally share file names with more complete inputs in the earlier analysis.

The study compares group differences with relationships among patients. Use the 11 genes shared by the two matrix-enriched modules for the patient-level analysis. The 788-gene left ventricular score and the separate 282-gene reference address different questions.

To verify a full checkout of tag v0.2.0, run the following before generating any outputs.

    python3 -B scripts/build_release_manifest.py --verify
    (cd revision10 && shasum -a 256 -c SHA256SUMS_revision10)

For figure scripts, work inside revision10 following the guide there. For the additional graphical abstract use [these instructions](graphical_abstract/README.md). All tests and expression estimates are based on public datasets. Some derived tables retain public study sample identifiers. This project also uses [GSE345645](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE345645). See the individual input records for details.

## Licensing and provenance

Original project code is under MIT. Original derived tables and documentation are under CC BY 4.0. Upstream data, annotations, gene sets and third-party software retain their respective terms. This includes GEO, GTEx, Ensembl, Reactome and TargetScan. The bundled MCP-counter code retains its original GPL-3 license and attribution. See [data license](DATA_LICENSE.md), [upstream sources](THIRD_PARTY_DATA.md) and [MCP-counter provenance](revision10/analysis/major_revision/mcp_counter_check/README.md).

OpenAI Codex assisted with scripting, analysis checks, visualization and text preparation. The R illustration uses programmatically defined paths and archived study estimates.

## Earlier workflows · v0.1.0

The top-level folders below contain the original analysis and figure versions. The [v0.1.0 snapshot](https://github.com/cheesuger-oss/CTRP9-cardiac-remodeling/tree/v0.1.0) remains available. Use the revision 10 directory above for updated estimates, source files and Figure 4.

## Contents

- `scripts/`: Python and R analysis and figure scripts.
- `data/processed/`: shareable frozen processed matrices and metadata used by the main analyses.
- `data/aux/`: GTEx v8 tissue summary and the predefined MCP-counter gene list.
- `analysis/`: statistical outputs and source tables used in the manuscript.
- `analysis/external_validation/GSE345646/`: donor-level single-nucleus summaries; large H5AD intermediates are not redistributed.
- `results/`: differential-expression, correlation, WGCNA, ssGSEA and ceRNA result tables.
- `figures/`: editable SVG versions of six main and five supplementary figures.
- `docs/`: data dictionary and figure-quality record.

## Public source datasets

GEO accessions: GSE210180, GSE119754, GSE224428, GSE36761, GSE36759, GSE217771, GSE219101, GSE57338 and GSE345646. GTEx v8 was used for tissue-level baseline expression. See `THIRD_PARTY_DATA.md` before redistributing any upstream file.

## Environment

Core analyses were run with Python 3.9 and R 4.5.3. Install the Python packages with:

```bash
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
```

R scripts require `limma` and `WGCNA`. The independent single-nucleus workflow has a separate environment record at `analysis/external_validation/GSE345646/requirements-scanpy.txt`.

## Reproducing key corrected analyses

Run commands from the repository root:

```bash
.venv/bin/python scripts/13_module_overlap.py
.venv/bin/python scripts/14_gse57338_module_trait.py
.venv/bin/python scripts/15_correlation_multiplicity.py
.venv/bin/python scripts/16_wgcna_trait_multiplicity.py
.venv/bin/python scripts/24_cross_cohort_effect_sensitivity.py
```

The ceRNA and chamber-matched sensitivity workflows require the versioned TargetScan 7.2 input described in `THIRD_PARTY_DATA.md`. Large GSE345646 H5AD intermediates must be reconstructed from GEO with scripts 18–22; donor-level outputs required to inspect the reported statistics are included.

