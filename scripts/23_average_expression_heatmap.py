
from pathlib import Path

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# --------------------------------------------------
# PATHS
# --------------------------------------------------

INPUT_FILE = Path(
    "results/reports/average_expression/average_expression_by_cluster.csv"
)

OUTPUT_DIR = Path("results/figures/average_expression")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT_PNG = OUTPUT_DIR / "all_genes_average_expression_heatmap.png"
OUTPUT_PDF = OUTPUT_DIR / "all_genes_average_expression_heatmap.pdf"

# --------------------------------------------------
# LOAD DATA
# --------------------------------------------------

print("Loading average expression results...")

df = pd.read_csv(INPUT_FILE)

# Convert long table into gene x cluster matrix
matrix = df.pivot(
    index="feature_id",
    columns="cluster",
    values="mean_expression"
)

# Sort clusters numerically
matrix = matrix.reindex(
    sorted(matrix.columns, key=lambda x: int(x)),
    axis=1
)

print("Matrix dimensions:", matrix.shape)

# --------------------------------------------------
# ROW-WISE Z-SCORE
# --------------------------------------------------

print("Calculating row-wise Z-scores...")

row_mean = matrix.mean(axis=1)
row_std = matrix.std(axis=1).replace(0, np.nan)

z_matrix = matrix.sub(row_mean, axis=0).div(
    row_std, axis=0
)

z_matrix = z_matrix.fillna(0)

# Limit extreme values for colour display
z_matrix = z_matrix.clip(-3, 3)

# --------------------------------------------------
# GENERATE HEATMAP
# --------------------------------------------------

print("Generating heatmap for all genes...")

fig, ax = plt.subplots(figsize=(16, 36))

image = ax.imshow(
    z_matrix.values,
    aspect="auto",
    interpolation="nearest",
    cmap="RdBu_r",
    vmin=-3,
    vmax=3
)

ax.set_title(
    "Average Gene Expression Across Leiden Clusters (Resolution 0.3)",
    fontsize=15,
    pad=15
)

ax.set_xlabel("Leiden Cluster", fontsize=12)
ax.set_ylabel("All 33,359 Genes", fontsize=12)

ax.set_xticks(range(len(z_matrix.columns)))
ax.set_xticklabels(z_matrix.columns)

# Every gene is included. Individual labels are omitted
# because 33,359 labels would be unreadable.
colorbar = fig.colorbar(image, ax=ax)
colorbar.set_label("Row-wise Z-score", fontsize=11)

plt.tight_layout()

plt.savefig(
    OUTPUT_PNG,
    dpi=300,
    bbox_inches="tight"
)

plt.savefig(
    OUTPUT_PDF,
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("\nHEATMAP COMPLETED")
print("Genes included:", z_matrix.shape[0])
print("Clusters included:", z_matrix.shape[1])
print("PNG:", OUTPUT_PNG)
print("PDF:", OUTPUT_PDF)
