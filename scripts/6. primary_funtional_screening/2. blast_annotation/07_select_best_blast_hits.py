#!/usr/bin/env python3

import csv

datasets = [
    (
        "01_Eurytemora_swissprot.tsv",
        "03_Eurytemora_swissprot_best.tsv"
    ),
    (
        "02_Eurytemora_copepoda.tsv",
        "04_Eurytemora_copepoda_best.tsv"
    )
]

columns = [
    "qseqid", "sseqid", "pident",
    "length", "evalue", "bitscore"
]

for infile, outfile in datasets:

    best_hits = {}

    with open(infile, "r", newline="") as f:
        reader = csv.reader(f, delimiter="\t")

        for row in reader:
            if len(row) != 6:
                continue

            query = row[0]

            # Higher bitscore is better.
            # Lower E-value is better.
            # Higher identity breaks remaining ties.
            score = (
                float(row[5]),
                -float(row[4]),
                float(row[2])
            )

            if (
                query not in best_hits
                or score > best_hits[query][0]
            ):
                best_hits[query] = (score, row)

    with open(outfile, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(columns)

        for query in sorted(best_hits):
            writer.writerow(best_hits[query][1])

    print(
        f"{outfile}: "
        f"{len(best_hits):,} unique proteins"
    )

print("Best-hit selection completed.")
