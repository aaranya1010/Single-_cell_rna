
import os
import pandas as pd
import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns

# ============================================================
# 1. PATHS AND SETTINGS
# ============================================================

NORMALIZED_FILE = (
    "data/processed/07_normalized/"
    "GSE243639_normalized.h5ad"
)

CLUSTERED_FILE = (
    "data/processed/09_clustering/"
    "GSE243639_leiden_clustered.h5ad"
)

OUTPUT_DIR = "results/reports/relative_abundance"
FIGURE_DIR = "results/figures/relative_abundance"

CLUSTER_COLUMN = "leiden_0.3"
SAMPLE_COLUMN = "sample_id"

os.makedirs(OUTPUT_DIR, exist_ok=True)
os.makedirs(FIGURE_DIR, exist_ok=True)

# ============================================================
# 2. LOAD DATA
# ============================================================

print("\nLoading normalized dataset...")
adata = sc.read_h5ad(NORMALIZED_FILE)

print("\nLoading clustered dataset...")
clustered = sc.read_h5ad(CLUSTERED_FILE)

print("\nNormalized dimensions:", adata.shape)
print("Clustered dimensions:", clustered.shape)

# ============================================================
# 3. VALIDATE REQUIRED METADATA
# ============================================================

if SAMPLE_COLUMN not in adata.obs.columns:
    raise ValueError(
        f"'{SAMPLE_COLUMN}' not found in normalized dataset."
    )

if CLUSTER_COLUMN not in clustered.obs.columns:
    raise ValueError(
        f"'{CLUSTER_COLUMN}' not found in clustered dataset."
    )

if not adata.obs_names.is_unique:
    raise ValueError("Duplicate nucleus IDs in normalized dataset.")

if not clustered.obs_names.is_unique:
    raise ValueError("Duplicate nucleus IDs in clustered dataset.")

missing = adata.obs_names.difference(clustered.obs_names)

if len(missing) > 0:
    raise ValueError(
        f"{len(missing)} nuclei are missing from clustering dataset."
    )

# ============================================================
# 4. MATCH CLUSTER LABELS
# ============================================================

print("\nMatching cluster labels to nuclei...")

cluster_labels = clustered.obs[CLUSTER_COLUMN].reindex(
    adata.obs_names
)

if cluster_labels.isna().any():
    raise ValueError("Missing cluster labels detected.")

adata.obs["cluster"] = cluster_labels.astype(str).values

adata.obs[SAMPLE_COLUMN] = (
    adata.obs[SAMPLE_COLUMN].astype(str)
)

# ============================================================
# 5. CHECK SAMPLES AND CLUSTERS
# ============================================================

samples = sorted(adata.obs[SAMPLE_COLUMN].unique())

clusters = sorted(
    adata.obs["cluster"].unique(),
    key=lambda x: int(x)
)

print("\nNumber of samples:", len(samples))
print("Number of clusters:", len(clusters))

print("\nSamples:")
print(samples)

print("\nClusters:")
print(clusters)

# ============================================================
# 6. CALCULATE NUCLEI COUNTS
# ============================================================

print("\nCalculating nuclei counts per sample and cluster...")

count_matrix = pd.crosstab(
    adata.obs[SAMPLE_COLUMN],
    adata.obs["cluster"]
)

count_matrix = count_matrix.reindex(
    index=samples,
    columns=clusters,
    fill_value=0
)

count_matrix.index.name = "sample_id"

count_output = os.path.join(
    OUTPUT_DIR,
    "nuclei_counts_by_sample_and_cluster.csv"
)

count_matrix.to_csv(count_output)

# ============================================================
# 7. CALCULATE RELATIVE ABUNDANCE
# ============================================================

print("\nCalculating relative abundance percentages...")

sample_totals = count_matrix.sum(axis=1)

relative_abundance = (
    count_matrix
    .div(sample_totals, axis=0)
    * 100
)

relative_abundance.index.name = "sample_id"

percentage_output = os.path.join(
    OUTPUT_DIR,
    "relative_abundance_by_sample_and_cluster.csv"
)

relative_abundance.to_csv(percentage_output)

# ============================================================
# 8. CREATE LONG-FORMAT RESULTS
# ============================================================

print("\nCreating long-format results...")

long_counts = (
    count_matrix
    .reset_index()
    .melt(
        id_vars="sample_id",
        var_name="cluster",
        value_name="nuclei_count"
    )
)

long_percentages = (
    relative_abundance
    .reset_index()
    .melt(
        id_vars="sample_id",
        var_name="cluster",
        value_name="relative_abundance_percent"
    )
)

long_results = long_counts.merge(
    long_percentages,
    on=["sample_id", "cluster"]
)

long_output = os.path.join(
    OUTPUT_DIR,
    "relative_abundance_long_format.csv"
)

long_results.to_csv(long_output, index=False)

# ============================================================
# 9. SAVE SAMPLE TOTALS
# ============================================================

sample_summary = pd.DataFrame({
    "sample_id": sample_totals.index,
    "total_nuclei": sample_totals.values
})

sample_summary_output = os.path.join(
    OUTPUT_DIR,
    "sample_nuclei_totals.csv"
)

sample_summary.to_csv(
    sample_summary_output,
    index=False
)

# ============================================================
# 10. GENERATE RELATIVE ABUNDANCE HEATMAP
# ============================================================

print("\nGenerating relative abundance heatmap...")

plt.figure(figsize=(16, 10))

sns.heatmap(
    relative_abundance.T,
    cmap="YlOrRd",
    annot=True,
    fmt=".1f",
    linewidths=0.4,
    linecolor="white",
    cbar_kws={
        "label": "Relative abundance (%)"
    }
)

plt.title(
    "Relative Abundance of Leiden Clusters Across Samples",
    fontsize=15,
    pad=18
)

plt.xlabel("Samples", fontsize=12)
plt.ylabel("Leiden Clusters", fontsize=12)

plt.xticks(rotation=45)
plt.yticks(rotation=0)

plt.tight_layout()

heatmap_png = os.path.join(
    FIGURE_DIR,
    "relative_abundance_heatmap.png"
)

heatmap_pdf = os.path.join(
    FIGURE_DIR,
    "relative_abundance_heatmap.pdf"
)

plt.savefig(
    heatmap_png,
    dpi=300,
    bbox_inches="tight"
)

plt.savefig(
    heatmap_pdf,
    bbox_inches="tight"
)

plt.close()

# ============================================================
# 11. VALIDATION
# ============================================================

print("\nValidating results...")

# Each sample should total approximately 100%
row_sums = relative_abundance.sum(axis=1)

assert all(
    abs(value - 100) < 1e-6
    for value in row_sums
), "Relative abundance percentages do not sum to 100."

assert len(samples) == 29, (
    f"Expected 29 samples, found {len(samples)}."
)

assert len(clusters) == 15, (
    f"Expected 15 clusters, found {len(clusters)}."
)

assert count_matrix.values.sum() == adata.n_obs, (
    "Count matrix total does not match total nuclei."
)

print("\nAll validation checks passed.")

# ============================================================
# 12. FINAL SUMMARY
# ============================================================

print("\n" + "=" * 55)
print("RELATIVE ABUNDANCE ANALYSIS COMPLETED")
print("=" * 55)

print("\nSamples:", len(samples))
print("Clusters:", len(clusters))
print("Total nuclei:", int(count_matrix.values.sum()))

print("\nCount matrix dimensions:", count_matrix.shape)
print("Percentage matrix dimensions:", relative_abundance.shape)

print("\nPercentage totals per sample:")
print(row_sums.round(4))

print("\nGenerated files:")

print("1.", count_output)
print("2.", percentage_output)
print("3.", long_output)
print("4.", sample_summary_output)
print("5.", heatmap_png)
print("6.", heatmap_pdf)
