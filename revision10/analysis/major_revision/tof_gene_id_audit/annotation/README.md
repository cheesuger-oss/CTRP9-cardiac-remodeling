# GSE36761 historical gene annotation

The GEO sample records name hg18 and Ensembl release 54. In that release the human gene ENSG00000205850 has the explicit gene_name C1QTNF9. Four transcript identifiers occur under this parent. All four occur in the normalized GSE36761 transcript deposit. The original project estimate used ENST00000332018 and ENST00000382071. For these two identifiers the Ensembl GRCh38 lookup records also identify the current parent, ENSG00000240654, and use the display names C1QTNF9-201 and C1QTNF9-202. The four-member historical list describes release 54. The two current records describe the transcripts used in the project. [GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36761) · [Official release 54 GTF](https://ftp.ensembl.org/pub/release-54/gtf/homo_sapiens/Homo_sapiens.NCBI36.54.gtf.gz) · [UCSC archive 54 track](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg18&g=ensGene) · [NCBI Gene 338872](https://www.ncbi.nlm.nih.gov/gene/338872)

## Archived evidence

- `release54_gene_features.gtf` contains every unmodified feature line whose gene_id equals ENSG00000205850 from the official Ensembl release 54 human GTF, in original file order. The gene_id, gene_name and transcript_id attributes establish the historical assignment directly.
- `historical_transcripts.tsv` lists those four transcript identifiers. Chromosome, strand and half-open coordinates come from the corresponding UCSC hg18 ensGene records. Gene names are independently cross-checked against hg18 ensemblToGeneName.
- `current_transcripts.json` contains the two complete Ensembl REST responses for the project transcript identifiers, serialized with sorted keys.
- `sources.tsv` identifies all source URLs, sizes and SHA-256 checksums of their complete downloaded bytes. The GRCh38 REST records were retrieved on 2026-12-06 (Asia/Shanghai). The REST service can update the data or reorder JSON keys, so comparisons to the archived current records should use JSON fields. The release 54 GTF SHA-256 is e8c8429741fe23f453e476f2d698d9eae3ae747a3d36d3cb372aa21f5ac07066.

## Reproduce

From the directory containing this README, run the following command with Python 3. It downloads the complete public sources to a temporary directory, checks consistency across sources and writes the compact evidence to the specified output directory.

```sh
python3 extract_annotation.py --output reproduced_annotation
```

For an offline rebuild from previously downloaded complete sources, place them under the names in the first column of sources.tsv and add `--inputs PATH_TO_DOWNLOADS`. The packaged extracts and the comparison scripts in the parent directory can be inspected without any network access.
