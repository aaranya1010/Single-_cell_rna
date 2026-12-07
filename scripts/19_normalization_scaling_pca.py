
from pathlib import Path
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# ============================================================
# PROJECT PATHS
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT / "data" / "processed" /
    "06_doublets_removed" /
    "GSE243639_doublets_removed.h5ad"
)

NORMALIZED_DIR = PROJECT / "data" / "processed" / "07_normalized"
PCA_DIR = PROJECT / "data" / "processed" / "08_PCA"

FIGURE_DIR = PROJECT / "results" / "figures" / "PCA"
REPORT_DIR = PROJECT / "results" / "reports" / "PCA"

for folder in [NORMALIZED_DIR, PCA_DIR, FIGURE_DIR, REPORT_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

# ============================================================
# SETTINGS
# ============================================================

TARGET_SUM = 10000
N_TOP_GENES = 3000
N_PCS = 50
RANDOM_STATE = 42

# ============================================================
# LOAD DATA
# ============================================================

print("\n--- LOADING FINAL PREPROCESSED DATASET ---")

if not INPUT.exists():
    raise FileNotFoundError(INPUT)

adata = sc.read_h5ad(INPUT)

print("Original dimensions:", adata.shape)

# Confirm raw integer counts
if np.any(adata.X.data < 0) if hasattr(adata.X, "data") else np.any(adata.X < 0):
    raise ValueError("Negative values detected.")

# ============================================================
# STEP 1: NORMALISATION
# ============================================================

print("\n--- STEP 1: NORMALISATION ---")

sc.pp.normalize_total(
    adata,
    target_sum=TARGET_SUM
)

print("Total-count normalisation completed.")

# ============================================================
# STEP 2: LOG TRANSFORMATION
# ============================================================

print("\n--- STEP 2: LOG TRANSFORMATION ---")

sc.pp.log1p(adata)

print("Log1p transformation completed.")

# ============================================================
# STEP 3: HIGHLY VARIABLE GENES
# ============================================================

print("\n--- STEP 3: HIGHLY VARIABLE GENES ---")

sc.pp.highly_variable_genes(
    adata,
    flavor="seurat",
    n_top_genes=N_TOP_GENES
)

hvg_count = int(adata.var["highly_variable"].sum())

print("Highly variable genes selected:", hvg_count)

# Save full normalised dataset with HVG annotations
normalized_file = (
    NORMALIZED_DIR / "GSE243639_normalized.h5ad"
)

adata.write_h5ad(normalized_file, compression="gzip")

print("Saved:", normalized_file)

# ============================================================
# STEP 4: SUBSET HIGHLY VARIABLE GENES
# ============================================================

print("\n--- STEP 4: SUBSETTING HIGHLY VARIABLE GENES ---")

adata = adata[:, adata.var["highly_variable"]].copy()

print("HVG dataset dimensions:", adata.shape)

# ============================================================
# STEP 5: SCALING
# ============================================================

print("\n--- STEP 5: SCALING ---")

sc.pp.scale(
    adata,
    zero_center=True,
    max_value=10
)

print("Scaling completed.")

# ============================================================
# STEP 6: PCA
# ============================================================

print("\n--- STEP 6: PCA ---")

sc.tl.pca(
    adata,
    n_comps=N_PCS,
    svd_solver="arpack",
    random_state=RANDOM_STATE
)

print("PCA completed.")
print("Number of PCs:", adata.obsm["X_pca"].shape[1])

# ============================================================
# STEP 7: EXPLAINED VARIANCE REPORT
# ============================================================

variance = adata.uns["pca"]["variance_ratio"]

pca_report = pd.DataFrame({
    "PC": np.arange(1, len(variance) + 1),
    "Explained_variance_ratio": variance,
    "Explained_variance_percent": variance * 100,
    "Cumulative_variance_percent": np.cumsum(variance) * 100
})

pca_report.to_csv(
    REPORT_DIR / "PCA_explained_variance.csv",
    index=False
)

# ============================================================
# STEP 8: PCA ELBOW PLOT
# ============================================================

print("\n--- GENERATING PCA ELBOW PLOTS ---")

plt.figure(figsize=(10, 6))

plt.plot(
    pca_report["PC"],
    pca_report["Explained_variance_percent"],
    marker="o"
)

plt.xlabel("Principal Component")
plt.ylabel("Explained Variance (%)")
plt.title("PCA Elbow Plot")
plt.xticks(range(0, N_PCS + 1, 5))
plt.grid(alpha=0.3)

plt.tight_layout()

plt.savefig(
    FIGURE_DIR / "01_PCA_elbow_plot.png",
    dpi=300
)

plt.close()

# ============================================================
# STEP 9: CUMULATIVE VARIANCE PLOT
# ============================================================

plt.figure(figsize=(10, 6))

plt.plot(
    pca_report["PC"],
    pca_report["Cumulative_variance_percent"],
    marker="o"
)

plt.xlabel("Number of Principal Components")
plt.ylabel("Cumulative Explained Variance (%)")
plt.title("Cumulative PCA Explained Variance")
plt.xticks(range(0, N_PCS + 1, 5))
plt.grid(alpha=0.3)

plt.tight_layout()

plt.savefig(
    FIGURE_DIR / "02_PCA_cumulative_variance.png",
    dpi=300
)

plt.close()

# ============================================================
# SAVE PCA DATASET
# ============================================================

pca_file = (
    PCA_DIR / "GSE243639_scaled_PCA.h5ad"
)

adata.write_h5ad(pca_file, compression="gzip")

print("\n--- PROCESS COMPLETED ---")
print("Normalized dataset:", normalized_file)
print("PCA dataset:", pca_file)
print("Elbow plot:", FIGURE_DIR / "01_PCA_elbow_plot.png")
print("Variance report:", REPORT_DIR / "PCA_explained_variance.csv")
print("Final PCA dimensions:", adata.shape)
