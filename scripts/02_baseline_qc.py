
from pathlib import Path

import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns


# ============================================================
# 1. PROJECT PATHS
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT / "data" / "converted"
    / "GSE243639_combined.h5ad"
)

RAW = PROJECT / "data" / "raw" / "GSE243639"

OUTPUT = (
    PROJECT / "data" / "processed" / "01_baseline"
    / "GSE243639_baseline.h5ad"
)

FIGURES = PROJECT / "results" / "figures" / "before"

REPORTS = PROJECT / "results" / "reports"


# Create output directories
FIGURES.mkdir(parents=True, exist_ok=True)
REPORTS.mkdir(parents=True, exist_ok=True)


# ============================================================
# 2. LOAD DATASET
# ============================================================

print("\n" + "=" * 60)
print("LOADING GSE243639 DATASET")
print("=" * 60)

if not INPUT.exists():
    raise FileNotFoundError(f"Input file not found: {INPUT}")

adata = sc.read_h5ad(INPUT)

print("\nDataset loaded successfully.")
print(adata)

print("\nOriginal dataset information:")
print("Samples:", adata.obs["sample_id"].nunique())
print("Nuclei:", adata.n_obs)
print("Genes:", adata.n_vars)


# ============================================================
# 3. RESTORE GENE SYMBOLS FROM FEATURE FILES
# ============================================================

print("\n" + "=" * 60)
print("RESTORING GENE SYMBOL ANNOTATIONS")
print("=" * 60)

feature_files = sorted(
    RAW.glob("*_features.tsv.gz")
)

if len(feature_files) != 29:
    raise ValueError(
        f"Expected 29 feature files, found {len(feature_files)}"
    )

# Read reference feature annotation
reference = pd.read_csv(
    feature_files[0],
    sep="\t",
    header=None,
    dtype=str
)

if reference.shape[1] < 3:
    raise ValueError(
        "Feature files must contain at least three columns."
    )

gene_map = pd.DataFrame({
    "gene_id": reference.iloc[:, 0].values,
    "gene_symbols": reference.iloc[:, 1].values,
    "feature_type": reference.iloc[:, 2].values
})

# Verify annotations across all samples
for feature_file in feature_files[1:]:

    current = pd.read_csv(
        feature_file,
        sep="\t",
        header=None,
        dtype=str
    )

    if current.shape[0] != len(gene_map):
        raise ValueError(
            f"Feature count mismatch: {feature_file.name}"
        )

    if not current.iloc[:, 0].reset_index(drop=True).equals(
        gene_map["gene_id"].reset_index(drop=True)
    ):
        raise ValueError(
            f"Gene ID order mismatch: {feature_file.name}"
        )

    if not current.iloc[:, 1].reset_index(drop=True).equals(
        gene_map["gene_symbols"].reset_index(drop=True)
    ):
        raise ValueError(
            f"Gene symbol mismatch: {feature_file.name}"
        )

# Map Ensembl IDs to gene symbols
symbol_map = dict(
    zip(
        gene_map["gene_id"],
        gene_map["gene_symbols"]
    )
)

mapped_symbols = pd.Series(
    adata.var_names.astype(str)
).map(symbol_map)

if mapped_symbols.isna().any():
    missing_ids = adata.var_names[mapped_symbols.isna()].tolist()

    raise ValueError(
        f"Could not annotate {len(missing_ids)} genes. "
        f"Examples: {missing_ids[:10]}"
    )

adata.var["gene_symbols"] = mapped_symbols.values

# Preserve feature type
feature_type_map = dict(
    zip(
        gene_map["gene_id"],
        gene_map["feature_type"]
    )
)

adata.var["feature_type"] = (
    pd.Series(adata.var_names.astype(str))
    .map(feature_type_map)
    .values
)

print("Gene symbols restored successfully.")
print("Annotated genes:", adata.var["gene_symbols"].notna().sum())


# ============================================================
# 4. IDENTIFY MITOCHONDRIAL AND RIBOSOMAL GENES
# ============================================================

print("\n" + "=" * 60)
print("IDENTIFYING QC GENE CATEGORIES")
print("=" * 60)

gene_symbols = (
    adata.var["gene_symbols"]
    .fillna("")
    .astype(str)
    .str.strip()
    .str.upper()
)

# Mitochondrial protein-coding genes
adata.var["mt"] = gene_symbols.str.startswith("MT-")

# Provisional cytosolic ribosomal protein genes
# Used for baseline QC percentages only.
# This is NOT the final gene deletion list.
adata.var["ribo"] = (
    gene_symbols.str.startswith("RPL")
    | gene_symbols.str.startswith("RPS")
)

print(
    "Mitochondrial genes:",
    int(adata.var["mt"].sum())
)

print(
    "Provisional ribosomal candidates:",
    int(adata.var["ribo"].sum())
)

print("\nMitochondrial gene symbols:")

print(
    adata.var.loc[
        adata.var["mt"], "gene_symbols"
    ].tolist()
)

print("\nProvisional ribosomal gene symbols:")

print(
    adata.var.loc[
        adata.var["ribo"], "gene_symbols"
    ].tolist()
)

# Save gene annotation report
adata.var[
    ["gene_symbols", "feature_type", "mt", "ribo"]
].to_csv(
    REPORTS / "baseline_gene_annotation.csv"
)


# ============================================================
# 5. CALCULATE QC METRICS
# ============================================================

print("\n" + "=" * 60)
print("CALCULATING QC METRICS")
print("=" * 60)

sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt", "ribo"],
    percent_top=None,
    log1p=False,
    inplace=True
)

qc_columns = [
    "n_genes_by_counts",
    "total_counts",
    "pct_counts_mt",
    "pct_counts_ribo"
]

print("QC metrics calculated successfully.")


# ============================================================
# 6. SAVE QC METRICS AND SUMMARIES
# ============================================================

print("\nSaving QC reports...")

qc_data = adata.obs[
    ["sample_id"] + qc_columns
].copy()

qc_data.to_csv(
    REPORTS / "baseline_QC_all_nuclei.csv"
)

summary = adata.obs[qc_columns].describe()

summary.to_csv(
    REPORTS / "baseline_QC_summary.csv"
)

sample_summary = (
    adata.obs.groupby("sample_id")[qc_columns]
    .agg(["median", "mean", "min", "max"])
)

sample_summary.to_csv(
    REPORTS / "baseline_QC_samplewise_summary.csv"
)

print("\nOverall QC summary:")
print(summary)


# ============================================================
# 7. PREPARE PLOTTING DATA
# ============================================================

plot_data = adata.obs[qc_columns].copy()

plot_data.columns = [
    "Feature",
    "Count",
    "MT RNA (%)",
    "Ribosomal RNA (%)"
]


# ============================================================
# 8. PLOT 1: RAW QC VIOLIN PLOTS
# ============================================================

print("\nGenerating raw QC violin plots...")

sns.set_theme(style="whitegrid")

fig, axes = plt.subplots(
    1,
    4,
    figsize=(22, 8)
)

for ax, column in zip(axes, plot_data.columns):

    sns.violinplot(
        y=plot_data[column],
        ax=ax,
        inner="quartile",
        cut=0,
        linewidth=1.2
    )

    ax.set_title(
        column,
        fontsize=15
    )

    ax.set_xlabel("")
    ax.set_ylabel(
        "Value",
        fontsize=12
    )

fig.suptitle(
    "GSE243639: Raw Quality Control Metrics",
    fontsize=20,
    fontweight="bold",
    y=1.03
)

plt.tight_layout()

plt.savefig(
    FIGURES / "01_raw_QC_violin.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("Raw QC violin plot saved.")


# ============================================================
# 9. PLOT 2: COMBINED LOG1P QC VIOLIN PLOT
# ============================================================

print("\nGenerating combined log1p violin plot...")

# Log1p transformation is used only for visualization.
# Original QC values and expression matrix remain unchanged.

log_data = np.log1p(plot_data)

long_data = log_data.melt(
    var_name="QC Features",
    value_name="Log1p-transformed values"
)

fig, ax = plt.subplots(
    figsize=(18, 10)
)

sns.violinplot(
    data=long_data,
    x="QC Features",
    y="Log1p-transformed values",
    inner="quartile",
    cut=0,
    linewidth=1.2,
    ax=ax
)

ax.set_title(
    "GSE243639: Raw QC Metrics Before Preprocessing",
    fontsize=20,
    fontweight="bold"
)

ax.set_xlabel(
    "QC Features",
    fontsize=14
)

ax.set_ylabel(
    "Log1p-transformed values",
    fontsize=14
)

plt.tight_layout()

plt.savefig(
    FIGURES / "02_raw_QC_violin_combined.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("Combined QC violin plot saved.")


# ============================================================
# 10. SAVE BASELINE ANNData
# ============================================================

print("\nSaving baseline AnnData...")

adata.uns["processing_stage"] = (
    "Baseline QC before filtering"
)

adata.uns["dataset"] = "GSE243639"

adata.write_h5ad(
    OUTPUT,
    compression="gzip"
)


# ============================================================
# 11. FINAL VERIFICATION
# ============================================================

print("\n" + "=" * 60)
print("BASELINE QC ANALYSIS COMPLETED")
print("=" * 60)

print("\nDataset information:")
print("Samples:", adata.obs["sample_id"].nunique())
print("Nuclei:", adata.n_obs)
print("Genes:", adata.n_vars)

print("\nGene annotation:")
print(
    "Mitochondrial genes:",
    int(adata.var["mt"].sum())
)

print(
    "Ribosomal candidates:",
    int(adata.var["ribo"].sum())
)

print("\nQC metric ranges:")

for column in qc_columns:

    print(
        f"{column}: "
        f"{adata.obs[column].min():.4f} to "
        f"{adata.obs[column].max():.4f}"
    )

print("\nGenerated figures:")
print(FIGURES / "01_raw_QC_violin.png")
print(FIGURES / "02_raw_QC_violin_combined.png")

print("\nGenerated reports:")
print(REPORTS / "baseline_QC_all_nuclei.csv")
print(REPORTS / "baseline_QC_summary.csv")
print(REPORTS / "baseline_QC_samplewise_summary.csv")
print(REPORTS / "baseline_gene_annotation.csv")

print("\nSaved AnnData:")
print(OUTPUT)

print("\nNo nuclei or genes were removed.")
print("Original expression matrix remains unchanged.")

print("\nBASELINE QC COMPLETE")
