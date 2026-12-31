#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Differential gene expression for Eurytemora affinis

Input files used by this script:
    1. eurytemora_metadata.csv
    2. counts_matrix_eurytemora.csv

Design:
    ~ treatment

Reference:
    Control

Contrasts:
    High_P vs Control (16:1)
    Moderate_P vs Control (32:1)
    High_P vs Moderate_P (16:1 vs 32:1)

Interpretation:
    log2FoldChange > 0 = higher expression in the test treatment
    log2FoldChange < 0 = lower expression in the test treatment
"""

from __future__ import annotations

import re
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")


# =====================================================
# USER INPUT
# =====================================================

counts_file = "2. counts_matrix_eurytemora.csv"
metadata_file = "1. eurytemora_metadata.csv"

output_dir = "DGE_Eurytemora_treatment"
output_prefix = "Eurytemora"

reference_treatment = "Control"
contrasts = [
    ("16:1", "Control"),
    ("32:1", "Control"),
    ("16:1", "32:1"),
]

alpha = 0.05
log2fc_cutoff = 1.0
min_total_count = 10
top_n_heatmap = 50
pca_top_variable_genes = 500


# =====================================================
# CHECK PYDESEQ2
# =====================================================

try:
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
except ImportError as exc:
    raise ImportError(
        "\nPyDESeq2 is not installed.\n\n"
        "Install it with:\n"
        "pip install pydeseq2 seaborn\n"
    ) from exc


# =====================================================
# HELPER FUNCTIONS
# =====================================================

def safe_name(value: str) -> str:
    value = str(value).strip().replace(":", "to")
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
    return value.strip("_")


def display_treatment(value: str) -> str:
    return {"16:1": "High_P", "32:1": "Moderate_P"}.get(str(value), str(value))


def safe_neglog10(x: pd.Series) -> pd.Series:
    x = pd.to_numeric(x, errors="coerce")
    x = x.replace(0, np.nextafter(0, 1))
    return -np.log10(x)


def make_sample_name(treatment: str, replicate: str) -> str:
    return f"{safe_name(treatment)}_{str(replicate).strip()}"


def load_metadata(path: str | Path) -> pd.DataFrame:
    if not Path(path).exists():
        raise FileNotFoundError(f"Cannot find metadata file: {path}")

    metadata = pd.read_csv(path)
    required_cols = {"treatment", "replicate"}
    missing = required_cols - set(metadata.columns)
    if missing:
        raise ValueError(f"Metadata file is missing required columns: {missing}")

    metadata = metadata.copy()
    metadata["treatment"] = metadata["treatment"].astype(str).str.strip()
    metadata["replicate"] = metadata["replicate"].astype(str).str.strip()
    metadata["sample"] = metadata.apply(
        lambda row: make_sample_name(row["treatment"], row["replicate"]),
        axis=1,
    )

    if metadata["sample"].duplicated().any():
        duplicated = metadata.loc[metadata["sample"].duplicated(), "sample"].tolist()
        raise ValueError(f"Duplicated sample names in metadata: {duplicated}")

    return metadata


def infer_sample_names_from_count_columns(raw_count_cols: list[str]) -> list[str]:
    treatment_seen = {}
    sample_names = []

    for col in raw_count_cols:
        # Pandas mangles repeated column names as Control, Control.1, etc.
        # Strip that suffix so replicate order is inferred from repeated treatments.
        treatment = re.sub(r"\.\d+$", "", str(col).strip())
        treatment_seen[treatment] = treatment_seen.get(treatment, 0) + 1
        replicate = f"r{treatment_seen[treatment]}"
        sample_names.append(make_sample_name(treatment, replicate))

    return sample_names


def load_counts(path: str | Path, metadata: pd.DataFrame) -> tuple[pd.DataFrame, str, pd.DataFrame]:
    if not Path(path).exists():
        raise FileNotFoundError(f"Cannot find count matrix file: {path}")

    counts_df = pd.read_csv(path)
    gene_col = counts_df.columns[0]
    raw_count_cols = list(counts_df.columns[1:])

    sample_names = infer_sample_names_from_count_columns(raw_count_cols)

    expected_samples = set(metadata["sample"])
    observed_samples = set(sample_names)
    if expected_samples != observed_samples:
        raise ValueError(
            "Sample names inferred from count columns do not match metadata.\n"
            f"Expected from metadata: {sorted(expected_samples)}\n"
            f"Observed from count matrix: {sorted(observed_samples)}"
        )

    counts_df.columns = [gene_col] + sample_names

    for sample in sample_names:
        counts_df[sample] = pd.to_numeric(counts_df[sample], errors="coerce").fillna(0)
        counts_df[sample] = counts_df[sample].round().astype(int)

    duplicated_genes = counts_df[gene_col].duplicated().sum()
    if duplicated_genes:
        print(f"Warning: {duplicated_genes} duplicated gene IDs found. Summing duplicated rows.")
        counts_df = counts_df.groupby(gene_col, as_index=False)[sample_names].sum()

    counts_df = counts_df[counts_df[sample_names].sum(axis=1) >= min_total_count].copy()

    metadata = metadata.set_index("sample").loc[sample_names].reset_index()
    return counts_df, gene_col, metadata


def build_dataset(counts_df: pd.DataFrame, metadata: pd.DataFrame, gene_col: str) -> DeseqDataSet:
    sample_names = metadata["sample"].tolist()
    counts_t = counts_df.set_index(gene_col)[sample_names].T

    metadata_dge = metadata.set_index("sample").loc[counts_t.index].copy()
    metadata_dge["treatment"] = pd.Categorical(
        metadata_dge["treatment"],
        categories=[reference_treatment] + [
            treatment
            for treatment in metadata_dge["treatment"].unique()
            if treatment != reference_treatment
        ],
        ordered=True,
    )

    dds = DeseqDataSet(
        counts=counts_t,
        metadata=metadata_dge,
        design_factors="treatment",
        refit_cooks=True,
        quiet=False,
    )

    return dds


def classify_results(res: pd.DataFrame, test_treatment: str) -> pd.DataFrame:
    res = res.copy()
    res["significant"] = (
        (res["padj"] < alpha)
        & (res["log2FoldChange"].abs() >= log2fc_cutoff)
    )

    res["regulation"] = "Not significant"
    res.loc[
        res["significant"] & (res["log2FoldChange"] > 0),
        "regulation",
    ] = f"Upregulated in {display_treatment(test_treatment)}"
    res.loc[
        res["significant"] & (res["log2FoldChange"] < 0),
        "regulation",
    ] = f"Downregulated in {display_treatment(test_treatment)}"

    return res.sort_values("padj", na_position="last")


def save_volcano(res: pd.DataFrame, contrast_label: str, output_path: Path) -> None:
    plot_df = res.copy()
    plot_df["neg_log10_padj"] = safe_neglog10(plot_df["padj"])

    plt.figure(figsize=(8, 6))
    for label, sub in plot_df.groupby("regulation", sort=False):
        if label == "Not significant":
            color = "#9E9E9E"
        elif "Upregulated" in label:
            color = "#D55E00"
        else:
            color = "#0072B2"

        plt.scatter(
            sub["log2FoldChange"],
            sub["neg_log10_padj"],
            s=12,
            alpha=0.75,
            label=label,
            color=color,
        )

    plt.axvline(log2fc_cutoff, linestyle="--", linewidth=1, color="black")
    plt.axvline(-log2fc_cutoff, linestyle="--", linewidth=1, color="black")
    plt.axhline(-np.log10(alpha), linestyle="--", linewidth=1, color="black")
    plt.xlabel(f"log2 fold change: {contrast_label}", fontsize=12)
    plt.ylabel("-log10 adjusted p-value", fontsize=12)
    plt.title(f"Eurytemora: {contrast_label}", fontsize=14)
    plt.legend(frameon=False, fontsize=9)
    plt.tight_layout()
    plt.savefig(output_path, dpi=1200, bbox_inches="tight")
    plt.close()


def save_ma_plot(res: pd.DataFrame, contrast_label: str, output_path: Path) -> None:
    plot_df = res.copy()
    plot_df["log10_baseMean"] = np.log10(plot_df["baseMean"] + 1)

    plt.figure(figsize=(8, 6))
    for label, sub in plot_df.groupby("regulation", sort=False):
        if label == "Not significant":
            color = "#9E9E9E"
        elif "Upregulated" in label:
            color = "#D55E00"
        else:
            color = "#0072B2"

        plt.scatter(
            sub["log10_baseMean"],
            sub["log2FoldChange"],
            s=12,
            alpha=0.75,
            label=label,
            color=color,
        )

    plt.axhline(0, linestyle="--", linewidth=1, color="black")
    plt.axhline(log2fc_cutoff, linestyle="--", linewidth=1, color="black")
    plt.axhline(-log2fc_cutoff, linestyle="--", linewidth=1, color="black")
    plt.xlabel("log10 mean normalized expression", fontsize=12)
    plt.ylabel(f"log2 fold change: {contrast_label}", fontsize=12)
    plt.title(f"Eurytemora MA plot: {contrast_label}", fontsize=14)
    plt.legend(frameon=False, fontsize=9)
    plt.tight_layout()
    plt.savefig(output_path, dpi=1200, bbox_inches="tight")
    plt.close()


def save_heatmap(dds: DeseqDataSet, res: pd.DataFrame, gene_col: str, output_path: Path) -> None:
    try:
        import seaborn as sns
    except ImportError:
        print("Seaborn is not installed; skipping heatmap.")
        return

    top_genes = (
        res.dropna(subset=["padj"])
        .sort_values("padj")
        .head(top_n_heatmap)[gene_col]
        .tolist()
    )

    if not top_genes:
        print("No genes available for heatmap.")
        return

    norm_counts = pd.DataFrame(
        dds.layers["normed_counts"],
        index=dds.obs.index,
        columns=dds.var_names,
    )

    log_norm_counts = np.log2(norm_counts[top_genes] + 1).T
    heatmap_z = log_norm_counts.sub(log_norm_counts.mean(axis=1), axis=0)
    heatmap_z = heatmap_z.div(log_norm_counts.std(axis=1).replace(0, np.nan), axis=0).fillna(0)

    treatment_lookup = dds.obs["treatment"].astype(str).to_dict()
    heatmap_z.columns = [f"{display_treatment(treatment_lookup[col])}_{col.split('_')[-1]}" for col in heatmap_z.columns]

    plt.figure(figsize=(8, 12))
    sns.heatmap(
        heatmap_z,
        cmap="vlag",
        center=0,
        xticklabels=True,
        yticklabels=False,
    )
    plt.xlabel("Samples")
    plt.ylabel("Genes/transcripts")
    plt.title(f"Top {top_n_heatmap} Eurytemora transcripts")
    plt.tight_layout()
    plt.savefig(output_path, dpi=1200, bbox_inches="tight")
    plt.close()


def save_pca_plot(dds: DeseqDataSet, metadata: pd.DataFrame, output_path: Path) -> None:
    norm_counts = pd.DataFrame(
        dds.layers["normed_counts"],
        index=dds.obs.index,
        columns=dds.var_names,
    )

    log_norm_counts = np.log2(norm_counts + 1)
    gene_variance = log_norm_counts.var(axis=0).sort_values(ascending=False)
    top_genes = gene_variance.head(min(pca_top_variable_genes, gene_variance.shape[0])).index
    pca_input = log_norm_counts[top_genes]
    pca_scaled = StandardScaler().fit_transform(pca_input)

    pca = PCA(n_components=2)
    scores = pca.fit_transform(pca_scaled)

    pca_df = pd.DataFrame(
        scores,
        columns=["PC1", "PC2"],
        index=pca_input.index,
    )
    pca_df = pca_df.join(metadata.set_index("sample")[["treatment", "replicate"]])

    palette = {
        "Control": "#440154",
        "16:1": "#31688e",
        "32:1": "#35b779",
        "64:1": "#fde725",
    }

    plt.figure(figsize=(7, 6))
    for treatment, sub in pca_df.groupby("treatment", sort=False):
        plt.scatter(
            sub["PC1"],
            sub["PC2"],
            s=90,
            alpha=0.9,
            color=palette.get(treatment, "#666666"),
            edgecolor="black",
            linewidth=0.6,
            label=display_treatment(treatment),
        )

        for sample, row in sub.iterrows():
            plt.text(
                row["PC1"],
                row["PC2"],
                f" {row['replicate']}",
                fontsize=10,
                va="center",
            )

    pc1 = pca.explained_variance_ratio_[0] * 100
    pc2 = pca.explained_variance_ratio_[1] * 100

    plt.axhline(0, linestyle="--", linewidth=0.8, color="lightgray")
    plt.axvline(0, linestyle="--", linewidth=0.8, color="lightgray")
    plt.xlabel(f"PC1 ({pc1:.1f}% variance)", fontsize=12)
    plt.ylabel(f"PC2 ({pc2:.1f}% variance)", fontsize=12)
    plt.title("PCA of Eurytemora samples", fontsize=14)
    plt.legend(title="Treatment", frameon=False)
    plt.tight_layout()
    plt.savefig(output_path, dpi=1200, bbox_inches="tight")
    plt.close()




def save_dge_summary_barplot(summary: pd.DataFrame, output_path: Path) -> None:
    """Plot significant up/down gene counts for each contrast."""
    labels = summary["contrast"].astype(str).tolist()
    up = summary["upregulated_in_test"].astype(int).to_numpy()
    down = summary["downregulated_in_test"].astype(int).to_numpy()
    x = np.arange(len(labels))
    width = 0.36
    fig, ax = plt.subplots(figsize=(10, 6.5))
    bars_up = ax.bar(x - width / 2, up, width, color="#D55E00", label="Upregulated")
    bars_down = ax.bar(x + width / 2, down, width, color="#0072B2", label="Downregulated")
    ax.bar_label(bars_up, padding=3, fontsize=11)
    ax.bar_label(bars_down, padding=3, fontsize=11)
    ax.set_xticks(x, labels, rotation=12, ha="right")
    ax.set_ylabel("Number of significant genes/transcripts", fontsize=12)
    ax.set_title("Eurytemora affinis: differential expression summary", fontsize=14)
    ax.legend(frameon=False)
    ax.set_ylim(0, max(1, int(max(up.max(), down.max()))) * 1.18 + 1)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(output_path, dpi=1200, bbox_inches="tight")
    plt.close(fig)

# =====================================================
# MAIN
# =====================================================

def main() -> None:
    outdir = Path(output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    metadata = load_metadata(metadata_file)
    counts_df, gene_col, metadata = load_counts(counts_file, metadata)

    print("\nLoaded files:")
    print(f"Count matrix: {counts_file}")
    print(f"Metadata: {metadata_file}")
    print(f"Genes/transcripts after filtering: {counts_df.shape[0]}")
    print("\nSample structure:")
    print(metadata[["sample", "treatment", "replicate"]].assign(treatment=lambda df: df["treatment"].map(display_treatment)))
    print("\nGroup sizes:")
    print(metadata["treatment"].map(display_treatment).value_counts().to_string())

    print("\nRunning PyDESeq2...")
    print("Design: ~ treatment")
    dds = build_dataset(counts_df, metadata, gene_col)
    dds.deseq2()

    pca_png = outdir / f"{output_prefix}_PCA_treatment_replicates.png"
    save_pca_plot(dds, metadata, pca_png)

    summary_rows = []

    for test_treatment, ref_treatment in contrasts:
        contrast_label = f"{display_treatment(test_treatment)} vs {display_treatment(ref_treatment)}"
        contrast_safe = f"{safe_name(display_treatment(test_treatment))}_vs_{safe_name(display_treatment(ref_treatment))}"
        print(f"\nRunning contrast: {contrast_label}")

        stat_res = DeseqStats(
            dds,
            contrast=["treatment", test_treatment, ref_treatment],
            alpha=alpha,
        )
        stat_res.summary()

        res = stat_res.results_df.copy()
        res.index.name = gene_col
        res = res.reset_index()
        res = classify_results(res, test_treatment)

        sig = res[res["significant"]].copy()

        results_csv = outdir / f"{output_prefix}_{contrast_safe}_results.csv"
        sig_csv = outdir / f"{output_prefix}_{contrast_safe}_significant.csv"
        volcano_png = outdir / f"{output_prefix}_{contrast_safe}_volcano.png"
        ma_png = outdir / f"{output_prefix}_{contrast_safe}_MAplot.png"
        heatmap_png = outdir / f"{output_prefix}_{contrast_safe}_top{top_n_heatmap}_heatmap.png"

        res.to_csv(results_csv, index=False)
        sig.to_csv(sig_csv, index=False)
        save_volcano(res, contrast_label, volcano_png)
        save_ma_plot(res, contrast_label, ma_png)
        save_heatmap(dds, res, gene_col, heatmap_png)

        n_up = int((sig["log2FoldChange"] > 0).sum())
        n_down = int((sig["log2FoldChange"] < 0).sum())

        summary_rows.append({
            "contrast": contrast_label,
            "genes_tested": int(res.shape[0]),
            "significant_genes": int(sig.shape[0]),
            "upregulated_in_test": n_up,
            "downregulated_in_test": n_down,
            "alpha": alpha,
            "log2fc_cutoff": log2fc_cutoff,
        })

    summary = pd.DataFrame(summary_rows)
    summary_csv = outdir / f"{output_prefix}_DGE_summary.csv"
    summary_txt = outdir / f"{output_prefix}_DGE_summary.txt"
    summary.to_csv(summary_csv, index=False)
    summary_plot = outdir / f"{output_prefix}_DGE_summary_barplot.png"
    save_dge_summary_barplot(summary, summary_plot)
    print(f"Saved DGE summary bar plot: {summary_plot}")

    with open(summary_txt, "w") as handle:
        handle.write("Eurytemora affinis DGE summary\n\n")
        handle.write("Design: ~ treatment\n")
        handle.write(f"Reference treatment: {reference_treatment}\n")
        handle.write(f"Adjusted p-value cutoff: {alpha}\n")
        handle.write(f"Absolute log2FC cutoff: {log2fc_cutoff}\n")
        handle.write(f"Minimum total count filter: {min_total_count}\n")
        handle.write(f"PCA genes used: top {pca_top_variable_genes} most variable normalized genes\n")
        handle.write(f"Genes/transcripts tested after filtering: {counts_df.shape[0]}\n\n")
        handle.write("Sample structure:\n")
        handle.write(metadata[["sample", "treatment", "replicate"]].assign(treatment=lambda df: df["treatment"].map(display_treatment)).to_string(index=False))
        handle.write("\n\nContrast summary:\n")
        handle.write(summary.to_string(index=False))
        handle.write("\n")

    print("\nDGE summary:")
    print(summary.to_string(index=False))
    print("\nFiles generated in:")
    print(outdir.resolve())


if __name__ == "__main__":
    main()
