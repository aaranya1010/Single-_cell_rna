
from pathlib import Path

import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np


BASE = Path(__file__).resolve().parents[1]

BASELINE_PATH = BASE / "data/processed/01_baseline/GSE243639_baseline.h5ad"
FINAL_PATH = BASE / "data/processed/06_doublets_removed/GSE243639_doublets_removed.h5ad"
RIBO_PATH = BASE / "results/reports/baseline_corrected_ribosomal_metric.csv"

OUT_DIR = BASE / "results/figures/comparison"
REPORT_DIR = BASE / "results/reports"

OUT_DIR.mkdir(parents=True, exist_ok=True)


print("Loading datasets...")

baseline = sc.read_h5ad(BASELINE_PATH)
final = sc.read_h5ad(FINAL_PATH)

ribo = pd.read_csv(RIBO_PATH, index_col=0)


# Use the corrected baseline ribosomal metric.
baseline.obs["pct_counts_ribo_reviewed"] = ribo.loc[
    baseline.obs_names,
    "pct_counts_ribo_reviewed"
].to_numpy()


# The final dataset already contains the reviewed ribosomal
# percentage calculated during cell-level QC.
if "pct_counts_ribo" not in final.obs.columns:
    raise ValueError("Final dataset is missing pct_counts_ribo.")

final.obs["pct_counts_ribo_reviewed"] = (
    final.obs["pct_counts_ribo"].to_numpy()
)


metrics = [
    "n_genes_by_counts",
    "total_counts",
    "pct_counts_mt",
    "pct_counts_ribo_reviewed"
]


# Validate all metrics.
for metric in metrics:
    if metric not in baseline.obs.columns:
        raise ValueError(f"Baseline missing {metric}")

    if metric not in final.obs.columns:
        raise ValueError(f"Final missing {metric}")


# Prepare comparison data.
baseline_df = baseline.obs[metrics].copy()
baseline_df["stage"] = "Baseline"

final_df = final.obs[metrics].copy()
final_df["stage"] = "Final after doublet removal"

comparison = pd.concat(
    [baseline_df, final_df],
    ignore_index=True
)


# Save comparison data.
comparison.to_csv(
    REPORT_DIR / "final_QC_comparison_corrected.csv",
    index=False
)


# Summary statistics.
summary = comparison.groupby("stage")[metrics].agg(
    ["count", "mean", "median", "std", "min", "max"]
)

summary.to_csv(
    REPORT_DIR / "final_QC_comparison_corrected_summary.csv"
)


# Regular-scale plots.
fig, axes = plt.subplots(2, 2, figsize=(16, 11))

for ax, metric in zip(axes.flat, metrics):

    sns.violinplot(
        data=comparison,
        x="stage",
        y=metric,
        hue="stage",
        legend=False,
        inner="quart",
        cut=0,
        ax=ax
    )

    ax.set_title(metric.replace("_", " ").title())
    ax.set_xlabel("")
    ax.tick_params(axis="x", rotation=10)

fig.suptitle(
    "Baseline vs Final QC, Corrected Metrics",
    fontsize=16
)

plt.tight_layout()

fig.savefig(
    OUT_DIR / "03_baseline_vs_final_QC_corrected.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)


# Log-scale plots.
fig, axes = plt.subplots(2, 2, figsize=(16, 11))

for ax, metric in zip(axes.flat, metrics):

    plot_data = comparison.copy()

    plot_data["log_value"] = np.log10(
        plot_data[metric].astype(float).clip(lower=0) + 1
    )

    sns.violinplot(
        data=plot_data,
        x="stage",
        y="log_value",
        hue="stage",
        legend=False,
        inner="quart",
        cut=0,
        ax=ax
    )

    ax.set_title(f"Log10(1 + {metric})")
    ax.set_xlabel("")
    ax.set_ylabel("Log10 transformed value")
    ax.tick_params(axis="x", rotation=10)

fig.suptitle(
    "Log-Scale Baseline vs Final QC",
    fontsize=16
)

plt.tight_layout()

fig.savefig(
    OUT_DIR / "04_baseline_vs_final_QC_corrected_log.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)


print("\nCORRECTED COMPARISON COMPLETED")
print(f"Baseline nuclei: {baseline.n_obs:,}")
print(f"Final nuclei: {final.n_obs:,}")

print("\nSummary:")
print(summary)

print("\nFigures saved:")
print(OUT_DIR / "03_baseline_vs_final_QC_corrected.png")
print(OUT_DIR / "04_baseline_vs_final_QC_corrected_log.png")

print("\nExisting processed AnnData files remain unchanged.")
