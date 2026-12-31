#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

BASE = Path(__file__).resolve().parent

METADATA = BASE / "3. metadata.csv"
COUNTS = BASE / "2. salmon_counts_matrix.tsv"

OUT_COUNTS = BASE / "5. treatment_count_matrix.tsv"
OUT_METADATA = BASE / "6. treatment_metadata.csv"

# Load metadata
meta = pd.read_csv(METADATA, sep=None, engine="python")
meta.columns = meta.columns.str.strip()

# Accept common sample ID column names
sample_col = next(
    (c for c in ["Sample", "sample", "Sample_ID", "sample_id"]
     if c in meta.columns),
    None
)

if sample_col is None or "Treatment" not in meta.columns:
    raise ValueError(
        f"Check metadata columns: {meta.columns.tolist()}"
    )

meta["original_sample"] = meta[sample_col].astype(str).str.strip()
meta["treatment"] = (
    meta["Treatment"].astype(str).str.strip()
    .replace({"Conrol": "Control"})
)

if meta["original_sample"].duplicated().any():
    raise ValueError("Duplicate sample IDs in metadata")

# Generate treatment-specific replicate names
meta["replicate"] = meta.groupby("treatment").cumcount() + 1
meta["sample"] = (
    meta["treatment"] + "_" + meta["replicate"].astype(str)
)

# Load original Salmon matrix
counts = pd.read_csv(COUNTS, sep="\t")

transcript_col = counts.columns[0]
samples = meta["original_sample"].tolist()

missing = sorted(set(samples) - set(counts.columns))
if missing:
    raise ValueError(f"Samples missing from matrix: {missing}")

excluded = [
    c for c in counts.columns[1:] if c not in samples
]

# Select and rename without modifying expression values
renaming = dict(zip(meta["original_sample"], meta["sample"]))

result = counts[[transcript_col] + samples].copy()
result = result.rename(
    columns={transcript_col: "transcript_id", **renaming}
)

# Save DGE-ready files
result.to_csv(OUT_COUNTS, sep="\t", index=False)

meta[["sample", "original_sample", "treatment", "replicate"]].to_csv(
    OUT_METADATA, index=False
)

print("\nSample mapping:")
print(
    meta[["original_sample", "treatment", "sample"]]
    .to_string(index=False)
)

print("\nExcluded:", excluded)
print("Matrix dimensions:", result.shape)
print("\nCount matrix:", OUT_COUNTS)
print("Metadata:", OUT_METADATA)
