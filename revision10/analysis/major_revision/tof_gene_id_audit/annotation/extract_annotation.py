"""Extract the annotation underlying the GSE36761 C1QTNF9 identifier audit."""
import argparse
import csv
import gzip
import hashlib
import json
import re
from pathlib import Path
import tempfile
import urllib.request


OLD_GENE = "ENSG00000205850"
CURRENT_GENE = "ENSG00000240654"
MODERN_TRANSCRIPTS = ("ENST00000332018", "ENST00000382071")
UCSC = "https://hgdownload.soe.ucsc.edu/goldenPath/hg18/database"
SOURCES = {
    "gtf.gz": "https://ftp.ensembl.org/pub/release-54/gtf/homo_sapiens/Homo_sapiens.NCBI36.54.gtf.gz",
    "ensGene.txt.gz": f"{UCSC}/ensGene.txt.gz",
    "ensemblToGeneName.txt.gz": f"{UCSC}/ensemblToGeneName.txt.gz",
}
SOURCES.update({
    transcript + ".json": "https://rest.ensembl.org/lookup/id/" + transcript + "?content-type=application/json"
    for transcript in MODERN_TRANSCRIPTS
})


def extract(inputs, output):
    output.mkdir(parents=True, exist_ok=True)
    with gzip.open(inputs / "gtf.gz", "rt") as stream:
        records = [line for line in stream if f'gene_id "{OLD_GENE}"' in line]
    transcripts = {match for row in records for match in re.findall(r'transcript_id "([^"]+)"', row)}
    gene_names = {match for row in records for match in re.findall(r'gene_name "([^"]+)"', row)}
    if gene_names != {"C1QTNF9"}:
        raise ValueError(f"Release 54 gene name mismatch: {gene_names}")
    if not set(MODERN_TRANSCRIPTS).issubset(transcripts) or len(transcripts) != 4:
        raise ValueError("Unexpected release 54 transcript membership")

    with gzip.open(inputs / "ensGene.txt.gz", "rt") as stream:
        positions = {r[1]: r for r in csv.reader(stream, delimiter="\t") if r[12] == OLD_GENE}
    with gzip.open(inputs / "ensemblToGeneName.txt.gz", "rt") as stream:
        symbols = {t: s for t, s in csv.reader(stream, delimiter="\t") if t in transcripts}
    if set(positions) != transcripts or set(symbols) != transcripts or set(symbols.values()) != {"C1QTNF9"}:
        raise ValueError("Historical transcript membership or gene symbol differs across source files")

    (output / "release54_gene_features.gtf").write_text("".join(records), encoding="utf-8")
    with (output / "historical_transcripts.tsv").open("w", newline="") as out:
        table = csv.writer(out, delimiter="\t", lineterminator="\n")
        table.writerow(["release54_gene", "release54_transcript", "release54_symbol",
                        "hg18_chrom", "strand", "start_0based", "end_exclusive"])
        for transcript in sorted(transcripts):
            row = positions[transcript]
            table.writerow([OLD_GENE, transcript, symbols[transcript], *row[2:6]])

    current = {}
    for transcript in MODERN_TRANSCRIPTS:
        record = json.loads((inputs / (transcript + ".json")).read_bytes())
        if (record["id"], record["Parent"], record["assembly_name"]) != (transcript, CURRENT_GENE, "GRCh38"):
            raise ValueError("Current Ensembl parent or assembly has changed. Review before updating the record.")
        current[transcript] = record
    (output / "current_transcripts.json").write_text(json.dumps(current, indent=2, sort_keys=True) + "\n")

    with (output / "sources.tsv").open("w", newline="") as out:
        table = csv.writer(out, delimiter="\t", lineterminator="\n")
        table.writerow(["input", "full_source_bytes", "full_source_sha256", "source_url"])
        for name, url in SOURCES.items():
            data = (inputs / name).read_bytes()
            table.writerow([name, len(data), hashlib.sha256(data).hexdigest(), url])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, help="Read complete original downloads from this directory.")
    parser.add_argument("--output", type=Path, required=True, help="Directory for the reconstructed audit tables.")
    args = parser.parse_args()
    if args.inputs:
        extract(args.inputs, args.output)
    else:
        with tempfile.TemporaryDirectory() as stage:
            staging = Path(stage)
            for filename, url in SOURCES.items():
                urllib.request.urlretrieve(url, staging / filename)
            extract(staging, args.output)
