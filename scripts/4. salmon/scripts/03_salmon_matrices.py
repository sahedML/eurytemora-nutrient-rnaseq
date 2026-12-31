#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

BASE = Path(
    "/beegfs/uu/bbd8579/bbd8579/eurytemora_nutrient_denovo"
)

QUANT = BASE / "salmon/quant"
OUT = BASE / "salmon/matrices"
OUT.mkdir(parents=True, exist_ok=True)

samples = [f"Euryt{i}" for i in range(8, 15)]

counts = {}
tpms = {}

for sample in samples:
    file = QUANT / sample / "quant.sf"

    df = pd.read_csv(file, sep="\t")

    assert df["Name"].is_unique, (
        f"Duplicate transcript IDs in {sample}"
    )

    df = df.set_index("Name")

    counts[sample] = df["NumReads"]
    tpms[sample] = df["TPM"]

counts_df = pd.DataFrame(counts)
tpm_df = pd.DataFrame(tpms)

assert counts_df.shape == (220168, 7)
assert tpm_df.shape == (220168, 7)
assert not counts_df.isna().any().any()
assert not tpm_df.isna().any().any()

counts_df.index.name = "transcript_id"
tpm_df.index.name = "transcript_id"

counts_df.to_csv(
    OUT / "salmon_counts_matrix.tsv",
    sep="\t"
)

tpm_df.to_csv(
    OUT / "salmon_tpm_matrix.tsv",
    sep="\t"
)

print("Salmon matrices created successfully")
print("Counts:", counts_df.shape)
print("TPM:", tpm_df.shape)
print("Output:", OUT)
