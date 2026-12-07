
from pathlib import Path
import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt

# =====================================================
# PATHS
# =====================================================

PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT / "data" / "processed" /
    "08_PCA" / "GSE243639_scaled_PCA.h5ad"
)

OUTPUT_DIR = (
    PROJECT / "data" / "processed" /
    "09_clustering"
)

FIGURE_DIR = (
    PROJECT / "results" / "figures" /
    "clustering"
)

REPORT_DIR = (
    PROJECT / "results" / "reports" /
    "clustering"
)

for folder in [OUTPUT_DIR, FIGURE_DIR, REPORT_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

# =====================================================
# PARAMETERS
# =====================================================

N_PCS = 20
N_NEIGHBORS = 15
RESOLUTIONS = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7]

RANDOM_STATE = 42
NEIGHBORS_KEY = "neighbors_20PCs"

# =====================================================
# LOAD PCA DATASET
# =====================================================

print("\n--- LOADING PCA DATASET ---")

if not INPUT.exists():
    raise FileNotFoundError(INPUT)

adata = sc.read_h5ad(INPUT)

print("Dataset dimensions:", adata.shape)
print("Available PCA:", adata.obsm["X_pca"].shape)

if adata.obsm["X_pca"].shape[1] < N_PCS:
    raise ValueError("The dataset has fewer PCs than requested.")

# =====================================================
# STEP 1: NEIGHBOURHOOD GRAPH
# =====================================================

print("\n--- CONSTRUCTING NEIGHBOURHOOD GRAPH ---")

sc.pp.neighbors(
    adata,
    n_neighbors=N_NEIGHBORS,
    n_pcs=N_PCS,
    use_rep="X_pca",
    metric="euclidean",
    random_state=RANDOM_STATE,
    key_added=NEIGHBORS_KEY
)

print("Neighbourhood graph completed.")
print("Number of neighbours:", N_NEIGHBORS)
print("Number of PCs:", N_PCS)

# =====================================================
# STEP 2: LEIDEN CLUSTERING
# =====================================================

print("\n--- RUNNING LEIDEN CLUSTERING ---")

summary = []

for resolution in RESOLUTIONS:

    key = f"leiden_{resolution:.1f}"

    print(f"\nRunning resolution: {resolution}")

    sc.tl.leiden(
    adata,
    resolution=resolution,
    random_state=RANDOM_STATE,
    key_added=key,
    neighbors_key=NEIGHBORS_KEY,
    flavor="igraph",
    n_iterations=2,
    directed=False
    )   

    counts = adata.obs[key].value_counts()

    number_clusters = len(counts)

    print("Number of clusters:", number_clusters)

    for cluster, size in counts.items():
        summary.append({
            "resolution": resolution,
            "cluster": str(cluster),
            "n_nuclei": int(size)
        })

# =====================================================
# STEP 3: SAVE CLUSTER COUNTS
# =====================================================

print("\n--- SAVING CLUSTER SUMMARIES ---")

cluster_df = pd.DataFrame(summary)

cluster_df.to_csv(
    REPORT_DIR / "cluster_sizes_by_resolution.csv",
    index=False
)

cluster_summary = (
    cluster_df.groupby("resolution")
    .agg(
        number_of_clusters=("cluster", "nunique"),
        total_nuclei=("n_nuclei", "sum"),
        smallest_cluster=("n_nuclei", "min"),
        largest_cluster=("n_nuclei", "max")
    )
    .reset_index()
)

cluster_summary.to_csv(
    REPORT_DIR / "clustering_resolution_summary.csv",
    index=False
)

print("\nCLUSTERING SUMMARY")
print(cluster_summary.to_string(index=False))

# =====================================================
# STEP 4: RESOLUTION VS NUMBER OF CLUSTERS
# =====================================================

plt.figure(figsize=(9, 6))

plt.plot(
    cluster_summary["resolution"],
    cluster_summary["number_of_clusters"],
    marker="o"
)

plt.xlabel("Leiden Resolution")
plt.ylabel("Number of Clusters")
plt.title("Number of Clusters Across Leiden Resolutions")
plt.xticks(RESOLUTIONS)
plt.grid(alpha=0.3)

plt.tight_layout()

plt.savefig(
    FIGURE_DIR / "01_resolution_vs_cluster_count.png",
    dpi=300
)

plt.close()

# =====================================================
# STEP 5: CLUSTER SIZE COMPARISON
# =====================================================

plt.figure(figsize=(12, 6))

for resolution in RESOLUTIONS:

    subset = cluster_df[
        cluster_df["resolution"] == resolution
    ]

    plt.plot(
        range(1, len(subset) + 1),
        sorted(subset["n_nuclei"], reverse=True),
        marker="o",
        label=f"{resolution:.1f}"
    )

plt.xlabel("Cluster rank")
plt.ylabel("Number of nuclei")
plt.title("Cluster Size Distribution Across Resolutions")
plt.legend(title="Resolution")
plt.grid(alpha=0.3)

plt.tight_layout()

plt.savefig(
    FIGURE_DIR / "02_cluster_size_comparison.png",
    dpi=300
)

plt.close()

# =====================================================
# STEP 6: SAVE FINAL CLUSTERED DATASET
# =====================================================

OUTPUT = (
    OUTPUT_DIR / "GSE243639_leiden_clustered.h5ad"
)

adata.write_h5ad(OUTPUT, compression="gzip")

print("\n--- COMPLETED ---")
print("Clustered dataset:", OUTPUT)
print("Cluster summary:", REPORT_DIR)
print("Figures:", FIGURE_DIR)
print("\nNo UMAP or marker-gene analysis was performed.")
