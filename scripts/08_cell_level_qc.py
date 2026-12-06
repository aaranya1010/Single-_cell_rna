
from pathlib import Path
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# --------------------------------------------------
# PATHS
# --------------------------------------------------

BASELINE = Path("data/processed/01_baseline/GSE243639_baseline.h5ad")
GENE_REVIEW = Path("results/reports/final_gene_review.csv")

OUTPUT_DIR = Path("data/processed/02_cell_QC")
REPORT_DIR = Path("results/reports")
BEFORE_DIR = Path("results/figures/before")
AFTER_DIR = Path("results/figures/after")

for folder in [OUTPUT_DIR, REPORT_DIR, BEFORE_DIR, AFTER_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

OUTPUT_FILE = OUTPUT_DIR / "GSE243639_cell_QC.h5ad"

# --------------------------------------------------
# LOAD DATA
# --------------------------------------------------

print("Loading baseline AnnData...")
adata = sc.read_h5ad(BASELINE)

print("Loading final gene review...")
review = pd.read_csv(GENE_REVIEW)

print("Baseline dimensions:", adata.shape)

# --------------------------------------------------
# IDENTIFY VALIDATED RIBOSOMAL GENES
# --------------------------------------------------

required_columns = [
    "input_gene_symbol",
    "review_decision"
]

missing = [c for c in required_columns if c not in review.columns]

if missing:
    raise ValueError(f"Missing columns in gene review: {missing}")

ribo_decisions = [
    "Candidate for ribosomal gene removal",
    "Candidate for mitochondrial ribosomal gene removal"
]

ribo_symbols = set(
    review.loc[
        review["review_decision"].isin(ribo_decisions),
        "input_gene_symbol"
    ].dropna().astype(str)
)

if "gene_symbols" not in adata.var.columns:
    raise ValueError("gene_symbols column is missing from AnnData.")

adata.var["gene_symbols"] = adata.var["gene_symbols"].astype(str)

ribo_mask = adata.var["gene_symbols"].isin(ribo_symbols)

print("Validated ribosomal genes found in AnnData:", int(ribo_mask.sum()))

if int(ribo_mask.sum()) != 166:
    raise ValueError(
        "Expected 166 validated ribosomal genes in AnnData. "
        f"Found {int(ribo_mask.sum())}. Stop and inspect gene mapping."
    )

# --------------------------------------------------
# RECALCULATE QC METRICS
# --------------------------------------------------

print("Calculating QC metrics...")

adata.var["ribo_validated"] = ribo_mask

sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt", "ribo_validated"],
    percent_top=None,
    log1p=False,
    inplace=True
)

adata.obs["pct_counts_ribo"] = adata.obs[
    "pct_counts_ribo_validated"
]

# --------------------------------------------------
# SAVE UPDATED BASELINE QC METRICS
# --------------------------------------------------

qc_columns = [
    "sample_id",
    "n_genes_by_counts",
    "total_counts",
    "pct_counts_mt",
    "pct_counts_ribo"
]

qc_table = adata.obs[qc_columns].copy()
qc_table.to_csv(
    REPORT_DIR / "cell_QC_metrics_before_filtering.csv"
)

# --------------------------------------------------
# SAMPLE-WISE 5 MAD FILTERING
# --------------------------------------------------

print("Applying sample-wise 5 MAD filtering...")

MAD_MULTIPLIER = 5

lower_metrics = [
    "n_genes_by_counts",
    "total_counts"
]

upper_metrics = [
    "pct_counts_mt",
    "pct_counts_ribo"
]

threshold_records = []
cell_filter_records = []

keep_cells = pd.Series(True, index=adata.obs_names)

for sample in sorted(adata.obs["sample_id"].astype(str).unique()):

    sample_mask = adata.obs["sample_id"].astype(str) == sample
    sample_data = adata.obs.loc[sample_mask]

    sample_keep = pd.Series(True, index=sample_data.index)

    print(f"\nProcessing sample: {sample}")
    print("Initial nuclei:", len(sample_data))

    # Minimum total counts
    minimum_count_keep = sample_data["total_counts"] >= 200
    sample_keep &= minimum_count_keep

    threshold_records.append({
        "sample_id": sample,
        "metric": "total_counts",
        "filter_type": "Fixed minimum",
        "median": np.nan,
        "MAD": np.nan,
        "threshold": 200,
        "direction": "Keep >= threshold",
        "zero_MAD": False,
        "filter_applied": True
    })

    # Lower-tail filters
    for metric in lower_metrics:

        values = sample_data[metric].astype(float)
        median = values.median()
        mad = np.median(np.abs(values - median))

        if mad == 0:
            threshold_records.append({
                "sample_id": sample,
                "metric": metric,
                "filter_type": "5 MAD",
                "median": median,
                "MAD": mad,
                "threshold": np.nan,
                "direction": "Lower tail",
                "zero_MAD": True,
                "filter_applied": False
            })
            print(f"  {metric}: MAD is zero. Filter skipped.")
            continue

        threshold = median - MAD_MULTIPLIER * mad
        metric_keep = values >= threshold
        sample_keep &= metric_keep

        threshold_records.append({
            "sample_id": sample,
            "metric": metric,
            "filter_type": "5 MAD",
            "median": median,
            "MAD": mad,
            "threshold": threshold,
            "direction": "Keep >= threshold",
            "zero_MAD": False,
            "filter_applied": True
        })

    # Upper-tail filters
    for metric in upper_metrics:

        values = sample_data[metric].astype(float)
        median = values.median()
        mad = np.median(np.abs(values - median))

        if mad == 0:
            threshold_records.append({
                "sample_id": sample,
                "metric": metric,
                "filter_type": "5 MAD",
                "median": median,
                "MAD": mad,
                "threshold": np.nan,
                "direction": "Upper tail",
                "zero_MAD": True,
                "filter_applied": False
            })
            print(f"  {metric}: MAD is zero. Filter skipped.")
            continue

        threshold = median + MAD_MULTIPLIER * mad
        metric_keep = values <= threshold
        sample_keep &= metric_keep

        threshold_records.append({
            "sample_id": sample,
            "metric": metric,
            "filter_type": "5 MAD",
            "median": median,
            "MAD": mad,
            "threshold": threshold,
            "direction": "Keep <= threshold",
            "zero_MAD": False,
            "filter_applied": True
        })

    keep_cells.loc[sample_data.index] = sample_keep

    removed = int((~sample_keep).sum())

    cell_filter_records.append({
        "sample_id": sample,
        "initial_nuclei": len(sample_data),
        "retained_nuclei": int(sample_keep.sum()),
        "removed_nuclei": removed,
        "retained_percent": (
            sample_keep.sum() / len(sample_data) * 100
        )
    })

    print("Retained nuclei:", int(sample_keep.sum()))
    print("Removed nuclei:", removed)

# --------------------------------------------------
# APPLY FILTER
# --------------------------------------------------

filtered = adata[keep_cells.values].copy()

print("\nCELL QC SUMMARY")
print("Initial nuclei:", adata.n_obs)
print("Retained nuclei:", filtered.n_obs)
print("Removed nuclei:", adata.n_obs - filtered.n_obs)
print("Genes retained:", filtered.n_vars)

# --------------------------------------------------
# SAVE OUTPUTS
# --------------------------------------------------

filtered.write_h5ad(OUTPUT_FILE, compression="gzip")

pd.DataFrame(threshold_records).to_csv(
    REPORT_DIR / "cell_QC_thresholds.csv",
    index=False
)

pd.DataFrame(cell_filter_records).to_csv(
    REPORT_DIR / "cell_QC_sample_summary.csv",
    index=False
)

filtered.obs[qc_columns].to_csv(
    REPORT_DIR / "cell_QC_metrics_after_filtering.csv"
)

# --------------------------------------------------
# BEFORE AND AFTER VIOLIN PLOTS
# --------------------------------------------------

plot_metrics = [
    "n_genes_by_counts",
    "total_counts",
    "pct_counts_mt",
    "pct_counts_ribo"
]

def save_violin(data, filename, title):

    fig, axes = plt.subplots(1, 4, figsize=(20, 5))

    for ax, metric in zip(axes, plot_metrics):

        values = data.obs[metric].astype(float)

        ax.violinplot(
            values,
            showmeans=False,
            showmedians=True
        )

        ax.set_title(metric)
        ax.set_ylabel("Value")
        ax.set_xticks([])

        if metric in ["n_genes_by_counts", "total_counts"]:
            ax.set_yscale("log")

    fig.suptitle(title, fontsize=14)
    plt.tight_layout()

    fig.savefig(filename, dpi=300, bbox_inches="tight")
    plt.close(fig)


save_violin(
    adata,
    BEFORE_DIR / "03_before_cell_QC.png",
    "Before Cell-Level QC"
)

save_violin(
    filtered,
    AFTER_DIR / "03_after_cell_QC.png",
    "After Cell-Level QC"
)

# --------------------------------------------------
# FINAL CHECKS
# --------------------------------------------------

print("\nFINAL CHECKS")
print("Output:", OUTPUT_FILE)
print("Threshold report: results/reports/cell_QC_thresholds.csv")
print("Sample summary: results/reports/cell_QC_sample_summary.csv")
print("Before and after plots saved.")
print("No genes removed in this stage.")
print("Baseline AnnData was not modified.")
print("\nCELL-LEVEL QC COMPLETED.")
