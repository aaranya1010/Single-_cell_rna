
import os
import scanpy as sc
import pandas as pd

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

OUTPUT_DIR = "results/reports/marker_genes"

CLUSTER_COLUMN = "leiden_0.3"

os.makedirs(OUTPUT_DIR, exist_ok=True)

# ============================================================
# 2. LOAD DATA
# ============================================================

print("\nLoading normalized expression data...")
adata = sc.read_h5ad(NORMALIZED_FILE)

print("\nLoading Leiden clustering data...")
clustered = sc.read_h5ad(CLUSTERED_FILE)

print("\nNormalized dimensions:", adata.shape)
print("Clustered dimensions:", clustered.shape)

# ============================================================
# 3. VALIDATE AND MATCH CLUSTER LABELS
# ============================================================

if CLUSTER_COLUMN not in clustered.obs.columns:
    raise ValueError(
        f"{CLUSTER_COLUMN} not found in clustered dataset."
    )

if not adata.obs_names.is_unique:
    raise ValueError("Duplicate nucleus IDs in normalized data.")

if not clustered.obs_names.is_unique:
    raise ValueError("Duplicate nucleus IDs in clustered data.")

missing = adata.obs_names.difference(clustered.obs_names)

if len(missing) > 0:
    raise ValueError(
        f"{len(missing)} nuclei are missing cluster labels."
    )

cluster_labels = clustered.obs[CLUSTER_COLUMN].reindex(
    adata.obs_names
)

if cluster_labels.isna().any():
    raise ValueError("Missing cluster labels detected.")

adata.obs["cluster"] = cluster_labels.astype(str).values

clusters = sorted(
    adata.obs["cluster"].unique(),
    key=lambda x: int(x)
)

print("\nClusters:", clusters)
print("Number of clusters:", len(clusters))

# ============================================================
# 4. CHECK EXPRESSION DATA
# ============================================================

if adata.n_obs != 144833:
    raise ValueError(
        f"Unexpected nucleus count: {adata.n_obs}"
    )

if adata.n_vars != 33359:
    raise ValueError(
        f"Unexpected feature count: {adata.n_vars}"
    )

if "gene_symbols" in adata.var.columns:
    adata.var["gene_symbols"] = (
        adata.var["gene_symbols"]
        .fillna("")
        .astype(str)
    )

print("\nExpression data dimensions verified.")

# ============================================================
# 5. RUN MARKER GENE ANALYSIS
# ============================================================

print("\nRunning Wilcoxon marker gene analysis...")
print("Comparison: Each cluster versus all remaining nuclei")
print("Method: Wilcoxon rank-sum test")

sc.tl.rank_genes_groups(
    adata,
    groupby="cluster",
    groups=clusters,
    reference="rest",
    method="wilcoxon",
    corr_method="benjamini-hochberg",
    use_raw=False,
    pts=True,
    tie_correct=True
)

# ============================================================
# 6. EXTRACT ALL MARKER RESULTS
# ============================================================

print("\nExtracting marker gene results...")

all_results = []

for cluster in clusters:

    print(f"Extracting cluster {cluster}...")

    result = sc.get.rank_genes_groups_df(
        adata,
        group=cluster
    )

    result["cluster"] = cluster

    all_results.append(result)

markers = pd.concat(
    all_results,
    ignore_index=True
)

# Add gene symbols using unique feature IDs
if "gene_symbols" in adata.var.columns:

    gene_lookup = pd.DataFrame({
        "feature_id": adata.var_names.astype(str),
        "gene": adata.var["gene_symbols"].values
    })

    gene_lookup["gene"] = gene_lookup["gene"].replace(
        "", pd.NA
    )

    markers["feature_id"] = markers["names"].astype(str)

    markers = markers.merge(
        gene_lookup,
        on="feature_id",
        how="left",
        validate="many_to_one"
    )

else:
    markers["feature_id"] = markers["names"].astype(str)
    markers["gene"] = markers["names"].astype(str)

# ============================================================
# 7. SAVE COMPLETE MARKER TABLE
# ============================================================

all_markers_file = os.path.join(
    OUTPUT_DIR,
    "all_cluster_marker_genes.csv"
)

markers.to_csv(
    all_markers_file,
    index=False
)

# ============================================================
# 8. FILTER SIGNIFICANT MARKERS
# ============================================================

significant_markers = markers[
    (markers["pvals_adj"] < 0.05) &
    (markers["logfoldchanges"] > 0.25)
].copy()

significant_markers = significant_markers.sort_values(
    ["cluster", "pvals_adj", "logfoldchanges"],
    ascending=[True, True, False]
)

significant_file = os.path.join(
    OUTPUT_DIR,
    "significant_cluster_markers.csv"
)

significant_markers.to_csv(
    significant_file,
    index=False
)

# ============================================================
# 9. SAVE TOP 20 MARKERS PER CLUSTER
# ============================================================

top_markers = (
    significant_markers
    .sort_values(
        ["cluster", "logfoldchanges"],
        ascending=[True, False]
    )
    .groupby("cluster", group_keys=False)
    .head(20)
)

top_file = os.path.join(
    OUTPUT_DIR,
    "top20_markers_per_cluster.csv"
)

top_markers.to_csv(
    top_file,
    index=False
)

# ============================================================
# 10. SAVE INDIVIDUAL CLUSTER FILES
# ============================================================

individual_dir = os.path.join(
    OUTPUT_DIR,
    "individual_clusters"
)

os.makedirs(individual_dir, exist_ok=True)

for cluster in clusters:

    cluster_data = markers[
        markers["cluster"] == cluster
    ]

    cluster_file = os.path.join(
        individual_dir,
        f"cluster_{cluster}_all_markers.csv"
    )

    cluster_data.to_csv(
        cluster_file,
        index=False
    )

# ============================================================
# 11. CREATE CLUSTER SUMMARY
# ============================================================

summary = []

for cluster in clusters:

    all_count = len(
        markers[markers["cluster"] == cluster]
    )

    significant_count = len(
        significant_markers[
            significant_markers["cluster"] == cluster
        ]
    )

    summary.append({
        "cluster": cluster,
        "total_ranked_features": all_count,
        "significant_positive_markers": significant_count
    })

summary_df = pd.DataFrame(summary)

summary_file = os.path.join(
    OUTPUT_DIR,
    "marker_gene_summary_by_cluster.csv"
)

summary_df.to_csv(
    summary_file,
    index=False
)

# ============================================================
# 12. FINAL VALIDATION
# ============================================================

print("\nValidating marker results...")

assert len(markers) == adata.n_vars * len(clusters)

assert markers["cluster"].nunique() == len(clusters)

assert not markers.empty

print("\n" + "=" * 55)
print("MARKER GENE ANALYSIS COMPLETED")
print("=" * 55)

print("\nTotal ranked results:", len(markers))
print("Features per cluster:", adata.n_vars)
print("Clusters analysed:", len(clusters))
print("Significant positive markers:", len(significant_markers))

print("\nMarker summary:")
print(summary_df.to_string(index=False))

print("\nGenerated files:")
print("1.", all_markers_file)
print("2.", significant_file)
print("3.", top_file)
print("4.", summary_file)
print("5.", individual_dir)

print("\nAll validation checks passed.")
