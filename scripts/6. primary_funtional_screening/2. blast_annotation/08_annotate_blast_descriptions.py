#!/usr/bin/env python3

import csv
import re

DATABASES = [
    (
        "03_Eurytemora_swissprot_best.tsv",
        "uniprot_sprot.fasta",
        "05_Eurytemora_swissprot_annotated.tsv"
    ),
    (
        "04_Eurytemora_copepoda_best.tsv",
        "uniprot_copepoda.fasta",
        "06_Eurytemora_copepoda_annotated.tsv"
    )
]

def parse_fasta_headers(fasta_path):
    annotations = {}

    with open(fasta_path, encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue

            header = line[1:].strip()
            identifier = header.split()[0]

            parts = identifier.split("|")
            accession = parts[1] if len(parts) >= 3 else identifier

            description = header[len(identifier):].strip()
            protein_name = description.split(" OS=")[0]

            organism = re.search(
                r" OS=(.*?)(?= OX=| GN=| PE=| SV=|$)",
                description
            )

            gene = re.search(
                r" GN=(\S+)",
                description
            )

            annotations[identifier] = {
                "accession": accession,
                "protein_name": protein_name,
                "organism": organism.group(1).strip() if organism else "",
                "uniprot_gene_name": gene.group(1) if gene else ""
            }

    return annotations


for best_file, fasta_file, output_file in DATABASES:

    print(f"\nReading {fasta_file}...")
    annotations = parse_fasta_headers(fasta_file)

    total = 0
    matched = 0

    with open(best_file, newline="") as source, \
         open(output_file, "w", newline="") as destination:

        reader = csv.DictReader(source, delimiter="\t")

        extra_columns = [
            "uniprot_accession",
            "protein_name",
            "organism",
            "uniprot_gene_name"
        ]

        writer = csv.DictWriter(
            destination,
            fieldnames=reader.fieldnames + extra_columns,
            delimiter="\t"
        )
        writer.writeheader()

        for row in reader:
            total += 1
            hit = annotations.get(row["sseqid"], {})

            if hit:
                matched += 1

            row["uniprot_accession"] = hit.get("accession", "")
            row["protein_name"] = hit.get("protein_name", "")
            row["organism"] = hit.get("organism", "")
            row["uniprot_gene_name"] = hit.get(
                "uniprot_gene_name", ""
            )

            writer.writerow(row)

    print(f"Output: {output_file}")
    print(f"Proteins: {total:,}")
    print(f"Descriptions matched: {matched:,}")
    print(f"Descriptions unmatched: {total - matched:,}")

print("\nAnnotation extraction completed.")
