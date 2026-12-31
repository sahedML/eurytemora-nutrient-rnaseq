#!/usr/bin/env python3

import csv
import re
from pathlib import Path
from collections import defaultdict

DGE_DIR = Path("../1. protein_prediction")
BLAST_DIR = Path("../2. blast_annotation")

DGE_FILES = [
    ("High_P_vs_Control",
     "1. Eurytemora_High_P_vs_Control_results.csv"),
    ("Moderate_P_vs_Control",
     "2. Eurytemora_Moderate_P_vs_Control_results.csv"),
    ("High_P_vs_Moderate_P",
     "3. Eurytemora_High_P_vs_Moderate_P_results.csv")
]

BLAST_FILES = {
    "swissprot": BLAST_DIR / "09_Eurytemora_swissprot_annotated.tsv",
    "copepoda": BLAST_DIR / "10_Eurytemora_copepoda_annotated.tsv"
}

OUTPUT = "02_Eurytemora_nutrient_master_functional_annotation.csv"

BLAST_COLUMNS = [
    "sseqid", "uniprot_accession", "protein_name",
    "organism", "uniprot_gene_name",
    "pident", "length", "evalue", "bitscore"
]

DGE_COLUMNS = [
    "baseMean", "log2FoldChange", "lfcSE",
    "stat", "pvalue", "padj",
    "significant", "regulation"
]

def parent_transcript(protein_id):
    return re.sub(r"\.p\d+$", "", protein_id)

def load_blast(path):
    annotations = defaultdict(dict)

    with open(path, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            transcript = parent_transcript(row["qseqid"])
            annotations[transcript][row["qseqid"]] = row

    return annotations

print("Loading BLASTP annotations...")
swissprot = load_blast(BLAST_FILES["swissprot"])
copepoda = load_blast(BLAST_FILES["copepoda"])

fieldnames = [
    "gene_id", "comparison", "protein_id"
] + DGE_COLUMNS

for database in BLAST_FILES:
    fieldnames.extend(
        f"{database}_{column}" for column in BLAST_COLUMNS
    )

total_rows = 0
annotated_rows = 0

with open(OUTPUT, "w", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=fieldnames)
    writer.writeheader()

    for comparison, filename in DGE_FILES:
        path = DGE_DIR / filename

        with open(path, newline="") as f:
            reader = csv.DictReader(f)

            for dge in reader:
                gene_id = dge["gene_id"]

                sp_hits = swissprot.get(gene_id, {})
                cp_hits = copepoda.get(gene_id, {})

                protein_ids = sorted(
                    set(sp_hits) | set(cp_hits)
                ) or [""]

                for protein_id in protein_ids:
                    row = {
                        "gene_id": gene_id,
                        "comparison": comparison,
                        "protein_id": protein_id
                    }

                    for column in DGE_COLUMNS:
                        row[column] = dge.get(column, "")

                    for db, hits in [
                        ("swissprot", sp_hits),
                        ("copepoda", cp_hits)
                    ]:
                        hit = hits.get(protein_id, {})

                        for column in BLAST_COLUMNS:
                            row[f"{db}_{column}"] = hit.get(
                                column, ""
                            )

                    writer.writerow(row)
                    total_rows += 1

                    if protein_id:
                        annotated_rows += 1

        print(f"Processed: {comparison}")

print("\nMaster annotation completed.")
print(f"Output: {OUTPUT}")
print(f"Total rows: {total_rows:,}")
print(f"Rows with BLAST hits: {annotated_rows:,}")
