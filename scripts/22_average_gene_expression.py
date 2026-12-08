
import os
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

# ============================================================
# 1. PROJECT PATHS
# ============================================================

NORMALIZED_FILE = (
    "data/processed/07_normalized/"
    "GSE243639_normalized.h5ad"
)

CLUSTERED_FILE = (
    "data/processed/09_clustering/"
    "GSE243639_leiden_clustered.h5ad"
)

OUTPUT_DIR = "results/reports/average_expression"

os.makedirs(OUTPUT_DIR, exist_ok=True)

LONG_OUTPUT = os.path.join(
    OUTPUT_DIR,
    "average_expression_by_cluster.csv"
)

WIDE_OUTPUT = os.path.join(
    OUTPUT_DIR,
    "average_expression_by_cluster_wide.csv"
)

COUNTS_OUTPUT = os.path.join(
    OUTPUT_DIR,
    "cluster_cell_counts.csv"
)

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
# 3. VERIFY CLUSTER INFORMATION
# ============================================================

print("\nAvailable Leiden columns:")

leiden_columns = [
    col for col in clustered.obs.columns
    if col.startswith("leiden_")
]

print(leiden_columns)

CLUSTER_COLUMN = "leiden_0.3"

if CLUSTER_COLUMN not in clustered.obs.columns:
    raise ValueError(
        f"{CLUSTER_COLUMN} not found in clustering data."
    )

# ============================================================
# 4. MATCH NUCLEI BETWEEN DATASETS
# ============================================================

if not adata.obs_names.is_unique:
    raise ValueError("Normalized dataset has duplicate nucleus IDs.")

if not clustered.obs_names.is_unique:
    raise ValueError("Clustered dataset has duplicate nucleus IDs.")

missing_nuclei = adata.obs_names.difference(
    clustered.obs_names
)

if len(missing_nuclei) > 0:
    raise ValueError(
        f"{len(missing_nuclei)} nuclei are missing from clustering data."
    )

# Match cluster labels to the normalized dataset
cluster_labels = clustered.obs[CLUSTER_COLUMN].reindex(
    adata.obs_names
)

if cluster_labels.isna().any():
    raise ValueError("Missing cluster labels detected.")

adata.obs["cluster_0.3"] = cluster_labels.astype(str).values

print("\nUsing clustering column:", CLUSTER_COLUMN)

print("\nNuclei per cluster:")

cluster_counts = (
    adata.obs["cluster_0.3"]
    .value_counts()
)

cluster_counts.index = cluster_counts.index.astype(str)

cluster_counts = cluster_counts.sort_index(
    key=lambda x: x.astype(int)
)

print(cluster_counts)

# Save cluster counts
cluster_counts.rename_axis("cluster").reset_index(
    name="nuclei"
).to_csv(COUNTS_OUTPUT, index=False)

# ============================================================
# 5. GET GENE INFORMATION
# ============================================================

feature_ids = adata.var_names.astype(str).to_numpy()

if "gene_symbols" in adata.var.columns:
    gene_names = (
        adata.var["gene_symbols"]
        .fillna("")
        .astype(str)
        .to_numpy()
    )
else:
    print(
        "\nWARNING: gene_symbols column not found. "
        "Using feature IDs as gene names."
    )
    gene_names = feature_ids.copy()

# Replace empty gene symbols with feature IDs
gene_names = np.where(
    gene_names == "",
    feature_ids,
    gene_names
)

print("\nTotal features:", len(feature_ids))
print("Unique gene symbols:", len(set(gene_names)))

# ============================================================
# 6. CALCULATE AVERAGE EXPRESSION PER CLUSTER
# ============================================================

print("\nCalculating average expression...")

clusters = sorted(
    adata.obs["cluster_0.3"].unique(),
    key=lambda x: int(x)
)

results = []

for cluster in clusters:

    print(f"Processing cluster {cluster}...")

    mask = (
        adata.obs["cluster_0.3"].values == cluster
    )

    cluster_expression = adata.X[mask, :]

    mean_expression = np.asarray(
        cluster_expression.mean(axis=0)
    ).ravel()

    for feature_id, gene, value in zip(
        feature_ids,
        gene_names,
        mean_expression
    ):

        results.append({
            "feature_id": feature_id,
            "gene": gene,
            "cluster": cluster,
            "mean_expression": float(value)
        })

# Create long-format DataFrame
df = pd.DataFrame(results)

# Save long-format CSV
df.to_csv(LONG_OUTPUT, index=False)

print("\nLong-format CSV saved:", LONG_OUTPUT)

# ============================================================
# 7. CREATE WIDE-FORMAT MATRIX
# ============================================================

print("\nCreating wide-format average expression matrix...")

wide_matrix = df.pivot(
    index="feature_id",
    columns="cluster",
    values="mean_expression"
)

# Ensure numerical cluster order
wide_matrix = wide_matrix.reindex(
    columns=clusters
)

# Rename cluster columns
wide_matrix.columns = [
    f"Cluster_{cluster}"
    for cluster in wide_matrix.columns
]

# Add gene symbols as the first column
gene_lookup = (
    df[["feature_id", "gene"]]
    .drop_duplicates(subset="feature_id")
    .set_index("feature_id")
)

wide_matrix.insert(
    0,
    "gene",
    gene_lookup.loc[wide_matrix.index, "gene"]
)

# Save wide-format matrix
wide_matrix.to_csv(
    WIDE_OUTPUT,
    index_label="feature_id"
)

# ============================================================
# 8. FINAL VALIDATION
# ============================================================

print("\n" + "=" * 55)
print("AVERAGE EXPRESSION ANALYSIS COMPLETED")
print("=" * 55)

print("\nDataset information:")
print("Nuclei:", adata.n_obs)
print("Features:", adata.n_vars)
print("Unique gene symbols:", df["gene"].nunique())
print("Clusters:", len(clusters))

print("\nLong-format results:")
print("Rows:", len(df))
print("Columns:", list(df.columns))

print("\nWide-format matrix:")
print("Dimensions:", wide_matrix.shape)
print("Gene column: gene")
print("Expression columns:", list(wide_matrix.columns[1:]))

print("\nOutput files:")
print("1.", LONG_OUTPUT)
print("2.", WIDE_OUTPUT)
print("3.", COUNTS_OUTPUT)

# Check expected dimensions
expected_rows = adata.n_vars * len(clusters)

assert len(df) == expected_rows
assert wide_matrix.shape[0] == adata.n_vars
assert wide_matrix.shape[1] == len(clusters) + 1

print("\nAll validation checks passed.")
