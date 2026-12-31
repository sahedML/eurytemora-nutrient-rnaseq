#!/usr/bin/env python3

import csv
import re
import statistics
from pathlib import Path
from collections import defaultdict

MASTER = Path("02_Eurytemora_nutrient_master_functional_annotation.csv")
PROTEINS = Path("../2. blast_annotation/03_eurytemora_DGE_transcripts.transdecoder.pep")

OUT_MASTER = "04_Eurytemora_nutrient_transcript_family_master.csv"
OUT_SUMMARY = "05_Eurytemora_nutrient_family_regulation_summary.csv"

# Provisional functional classification rules
FAMILIES = {
    "Heat shock and protein folding": [
        r"heat.shock", r"\bhsp\d", r"chaperon",
        r"chaperonin", r"protein disulfide.isomerase",
        r"\bcalnexin\b", r"\bcalreticulin\b"
    ],
    "Oxidative stress and detoxification": [
        r"superoxide dismutase", r"catalase",
        r"glutathione", r"peroxiredoxin", r"thioredoxin",
        r"cytochrome p450", r"detoxif",
        r"oxidative stress"
    ],
    "Energy metabolism": [
        r"atp synthase", r"atpase subunit",
        r"glycolysis", r"hexokinase", r"pyruvate kinase",
        r"citrate synthase", r"dehydrogenase",
        r"respiratory chain", r"electron transport",
        r"cytochrome c oxidase"
    ],
    "Protein synthesis": [
        r"ribosomal protein", r"translation initiation",
        r"translation elongation", r"aminoacyl.trna",
        r"ribosome biogenesis", r"trna synthetase"
    ],
    "Protein degradation": [
        r"proteasom", r"ubiquitin", r"proteolysis",
        r"cathepsin", r"peptidase", r"protein degradation"
    ],
    "Growth development and molting": [
        r"ecdys", r"molting", r"moulting",
        r"cuticle", r"chitin", r"developmental protein",
        r"juvenile hormone"
    ],
    "Lipid metabolism": [
        r"fatty acid", r"lipase", r"lipid",
        r"phospholipase", r"acyl.coa", r"sterol",
        r"cholesterol", r"triacylglycerol"
    ],
    "DNA repair and cellular signaling": [
        r"dna repair", r"dna damage", r"dna helicase",
        r"receptor kinase", r"signal transduc",
        r"map kinase", r"checkpoint kinase",
        r"cell signaling"
    ],
    "Reproduction": [
        r"vitellogenin", r"oogenesis", r"ovary",
        r"oocyte", r"spermatogen", r"sperm",
        r"fertilization", r"reproductive protein"
    ]
}

PATTERNS = {
    family: [re.compile(p, re.I) for p in patterns]
    for family, patterns in FAMILIES.items()
}

def classify(description):
    if not description:
        return set()
    if re.search(r"uncharacterized|hypothetical|unknown protein", description, re.I):
        return set()
    return {
        family for family, patterns in PATTERNS.items()
        if any(p.search(description) for p in patterns)
    }

def parent(protein):
    return re.sub(r"\.p\d+$", "", protein)

def numeric(value):
    try:
        return float(value)
    except (ValueError, TypeError):
        return None

# Read all predicted proteins, including those without BLAST hits.
proteins = defaultdict(set)
with open(PROTEINS) as handle:
    for line in handle:
        if line.startswith(">"):
            pid = line[1:].split()[0]
            proteins[parent(pid)].add(pid)

print(f"Transcripts with predicted proteins: {len(proteins):,}")

# Collect family assignments from both BLAST annotation sources.
protein_families = defaultdict(set)
dge = {}
all_transcripts = set(proteins)

with open(MASTER, newline="") as handle:
    reader = csv.DictReader(handle)

    for row in reader:
        gene = row["gene_id"]
        comparison = row["comparison"]
        pid = row["protein_id"]

        all_transcripts.add(gene)

        key = (comparison, gene)
        if key not in dge:
            dge[key] = {
                "log2fc": numeric(row["log2FoldChange"]),
                "padj": numeric(row["padj"])
            }

        if not pid:
            continue

        for db in ("swissprot", "copepoda"):
            description = row.get(f"{db}_protein_name", "")
            protein_families[pid].update(classify(description))

# Build transcript-level families.
transcript_families = {}
with open(OUT_MASTER, "w", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow([
        "transcript_id", "protein_count",
        "proteins_with_families",
        "functional_families", "family_count"
    ])

    for gene in sorted(all_transcripts):
        pids = proteins.get(gene, set())
        families = set()
        classified_count = 0

        for pid in pids:
            pf = protein_families.get(pid, set())
            if pf:
                classified_count += 1
                families.update(pf)

        transcript_families[gene] = families

        writer.writerow([
            gene,
            len(pids),
            classified_count,
            "; ".join(sorted(families)),
            len(families)
        ])

print(f"Created: {OUT_MASTER}")

# Summarize regulation by unique transcript.
COMPARISONS = [
    "High_P_vs_Control",
    "Moderate_P_vs_Control",
    "High_P_vs_Moderate_P"
]

SUMMARY_COLUMNS = [
    "contrast", "functional_family", "unique_transcripts",
    "upregulated", "downregulated", "unchanged",
    "regulation_unavailable", "median_log2FoldChange",
    "median_up_log2FoldChange",
    "median_down_log2FoldChange",
    "up_abs_log2FC_ge_1", "down_abs_log2FC_ge_1"
]

def median(values):
    return statistics.median(values) if values else ""

with open(OUT_SUMMARY, "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=SUMMARY_COLUMNS)
    writer.writeheader()

    for comparison in COMPARISONS:
        for family in FAMILIES:
            genes = [
                gene for gene, families in transcript_families.items()
                if family in families
            ]

            up, down, unchanged, unavailable = [], [], 0, 0
            all_fc = []

            for gene in genes:
                values = dge.get((comparison, gene))
                if values is None:
                    unavailable += 1
                    continue

                fc, padj = values["log2fc"], values["padj"]

                if fc is None or padj is None:
                    unavailable += 1
                    continue

                all_fc.append(fc)

                if padj < 0.05 and fc > 0:
                    up.append(fc)
                elif padj < 0.05 and fc < 0:
                    down.append(fc)
                else:
                    unchanged += 1

            writer.writerow({
                "contrast": comparison,
                "functional_family": family,
                "unique_transcripts": len(genes),
                "upregulated": len(up),
                "downregulated": len(down),
                "unchanged": unchanged,
                "regulation_unavailable": unavailable,
                "median_log2FoldChange": median(all_fc),
                "median_up_log2FoldChange": median(up),
                "median_down_log2FoldChange": median(down),
                "up_abs_log2FC_ge_1": sum(x >= 1 for x in up),
                "down_abs_log2FC_ge_1": sum(x <= -1 for x in down)
            })

print(f"Created: {OUT_SUMMARY}")
print("Functional family screening completed.")
