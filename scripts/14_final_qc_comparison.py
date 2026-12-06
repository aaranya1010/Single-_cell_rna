
from pathlib import Path

import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


BASE = Path(__file__).resolve().parents[1]

BASELINE = BASE / "data/processed/01_baseline/GSE243639_baseline.h5ad"
FINAL = BASE / "data/processed/06_doublets_removed/GSE243639_doublets_removed.h5ad"

FIG_DIR = BASE / "results/figures"
AFTER_DIR = FIG_DIR / "after"
COMPARE_DIR = FIG_DIR / "comparison"
REPORT_DIR = BASE / "results/reports"

for folder in [AFTER_DIR, COMPARE_DIR, REPORT_DIR]:
    folder.mkdir(parents=True, exist_ok=True)


# Original QC measurements retained in both datasets
metrics = [
    "n_genes_by_counts",
    "total_counts",
    "pct_counts_mt",
    "pct_counts_ribo"
]

print("Loading baseline and final datasets...")

baseline = sc.read_h5ad(BASELINE)
final = sc.read_h5ad(FINAL)

for name, adata in [("Baseline", baseline), ("Final", final)]:
    missing = set(metrics) - set(adata.obs.columns)
    if missing:
        raise ValueError(
            f"{name} dataset is missing metrics: {sorted(missing)}"
        )

print(f"Baseline: {baseline.n_obs:,} nuclei")
print(f"Final: {final.n_obs:,} nuclei")


# Prepare plotting data
baseline_df = baseline.obs[metrics].copy()
baseline_df["stage"] = "Baseline"

final_df = final.obs[metrics].copy()
final_df["stage"] = "Final after doublet removal"

comparison = pd.concat(
    [baseline_df, final_df],
    ignore_index=True
)

comparison.to_csv(
    REPORT_DIR / "final_QC_comparison_data.csv",
    index=False
)


# Summary statistics
summary = comparison.groupby("stage")[metrics].agg(
    ["count", "mean", "median", "std", "min", "max"]
)

summary.to_csv(
    REPORT_DIR / "final_QC_comparison_summary.csv"
)


# Plot 1: Final dataset violin plots
fig, axes = plt.subplots(2, 2, figsize=(16, 11))

for ax, metric in zip(axes.flatten(), metrics):
    sns.violinplot(
        y=final.obs[metric].astype(float),
        ax=ax,
        inner="quart",
        cut=0
    )

    ax.set_title(metric.replace("_", " ").title())
    ax.set_ylabel(metric)
    ax.set_xlabel("Final dataset")

fig.suptitle(
    "Final QC Metrics After Doublet Removal",
    fontsize=17
)

plt.tight_layout()

fig.savefig(
    AFTER_DIR / "04_final_QC_violin.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)


# Plot 2: Baseline versus final comparison
fig, axes = plt.subplots(2, 2, figsize=(16, 11))

for ax, metric in zip(axes.flatten(), metrics):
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
    ax.set_ylabel(metric)
    ax.tick_params(axis="x", rotation=10)

fig.suptitle(
    "QC Comparison: Baseline vs Final Dataset",
    fontsize=17
)

plt.tight_layout()

fig.savefig(
    COMPARE_DIR / "01_baseline_vs_final_QC.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)


# Plot 3: Log-transformed comparison
fig, axes = plt.subplots(2, 2, figsize=(16, 11))

for ax, metric in zip(axes.flatten(), metrics):
    plot_data = comparison.copy()
    plot_data["log_value"] = (
        plot_data[metric].astype(float).clip(lower=0) + 1
    ).apply(lambda x: __import__("math").log10(x))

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
    "Log-Scale QC Comparison: Baseline vs Final",
    fontsize=17
)

plt.tight_layout()

fig.savefig(
    COMPARE_DIR / "02_baseline_vs_final_QC_log.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)


print("\nFINAL QC PLOTS GENERATED")

print(AFTER_DIR / "04_final_QC_violin.png")
print(COMPARE_DIR / "01_baseline_vs_final_QC.png")
print(COMPARE_DIR / "02_baseline_vs_final_QC_log.png")

print("\nQC summary:")
print(summary)
