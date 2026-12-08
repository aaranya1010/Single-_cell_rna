
from pathlib import Path

import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt

# --------------------------------------------------
# PATHS
# --------------------------------------------------

adata_file = Path(
    "data/processed/07_normalized/GSE243639_normalized.h5ad"
)

cluster_file = Path(
    "data/processed/09_clustering/GSE243639_leiden_clustered.h5ad"
)

marker_file = Path(
    "results/reports/marker_genes/filtered_markers_min10pct.csv"
)

output_dir = Path("results/figures/marker_genes")
output_dir.mkdir(parents=True, exist_ok=True)

cluster_key = "leiden_0.3"

# --------------------------------------------------
# LOAD DATA
# --------------------------------------------------

print("Loading normalized AnnData...")
adata = sc.read_h5ad(adata_file)

print("Normalized dimensions:", adata.shape)

print("Loading clustered AnnData...")
clustered = sc.read_h5ad(cluster_file)

print("Clustered dimensions:", clustered.shape)

# --------------------------------------------------
# TRANSFER CLUSTER LABELS
# --------------------------------------------------

print("\nMatching nuclei between datasets...")

if not adata.obs_names.is_unique:
    raise ValueError("Normalized AnnData has duplicate nucleus IDs.")

if not clustered.obs_names.is_unique:
    raise ValueError("Clustered AnnData has duplicate nucleus IDs.")

if cluster_key not in clustered.obs.columns:
    raise ValueError(f"{cluster_key} missing from clustered AnnData.")

if not adata.obs_names.isin(clustered.obs_names).all():
    raise ValueError("Some normalized nuclei are missing from clustered AnnData.")

cluster_labels = clustered.obs.loc[
    adata.obs_names, cluster_key
]

adata.obs[cluster_key] = pd.Categorical(
    cluster_labels.astype(str)
)

print("Cluster labels transferred successfully.")
print("Clusters:", adata.obs[cluster_key].nunique())

# --------------------------------------------------
# LOAD FILTERED MARKERS
# --------------------------------------------------

print("\nLoading filtered marker genes...")
markers = pd.read_csv(marker_file)

markers["cluster"] = markers["cluster"].astype(str)

# --------------------------------------------------
# SELECT TOP 10 MARKERS PER CLUSTER
# --------------------------------------------------

top_markers = (
    markers.sort_values(
        ["cluster", "pvals_adj", "logfoldchanges"],
        ascending=[True, True, False]
    )
    .groupby("cluster", sort=False)
    .head(10)
    .drop_duplicates(subset=["cluster", "feature_id"])
    .copy()
)

print("Selected markers:", len(top_markers))
print("Clusters represented:", top_markers["cluster"].nunique())

# --------------------------------------------------
# VALIDATE FEATURES
# --------------------------------------------------

available_features = set(adata.var_names.astype(str))

top_markers = top_markers[
    top_markers["feature_id"].astype(str).isin(available_features)
].copy()

if top_markers.empty:
    raise ValueError("No selected markers match the normalized dataset.")

gene_order = top_markers["feature_id"].astype(str).tolist()

print("Markers matching AnnData:", len(gene_order))

# --------------------------------------------------
# GENERATE DOT PLOT
# --------------------------------------------------

print("\nGenerating marker-gene dot plot...")

plot = sc.pl.dotplot(
    adata,
    var_names=gene_order,
    groupby=cluster_key,
    use_raw=False,
    standard_scale="var",
    dendrogram=False,
    show=False,
    return_fig=True
)

plot.savefig(
    output_dir / "01_top10_markers_dotplot.png",
    dpi=300
)

plot.savefig(
    output_dir / "01_top10_markers_dotplot.pdf"
)

plt.close("all")

# --------------------------------------------------
# SAVE SELECTED MARKERS
# --------------------------------------------------

selected_file = output_dir / "top10_markers_selected_for_dotplot.csv"

top_markers.to_csv(selected_file, index=False)

# --------------------------------------------------
# VALIDATION
# --------------------------------------------------

print("\nDOT PLOT VALIDATION")
print("Nuclei:", adata.n_obs)
print("Genes:", adata.n_vars)
print("Clusters:", adata.obs[cluster_key].nunique())
print("Selected markers:", len(top_markers))

print("\nSaved files:")
print(output_dir / "01_top10_markers_dotplot.png")
print(output_dir / "01_top10_markers_dotplot.pdf")
print(selected_file)

print("\nDot plot generation completed successfully.")

from pathlib import Path

import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt

# --------------------------------------------------
# PATHS
# --------------------------------------------------

adata_file = Path(
    "data/processed/07_normalized/GSE243639_normalized.h5ad"
)

cluster_file = Path(
    "data/processed/09_clustering/GSE243639_leiden_clustered.h5ad"
)

marker_file = Path(
    "results/reports/marker_genes/filtered_markers_min10pct.csv"
)

output_dir = Path("results/figures/marker_genes")
output_dir.mkdir(parents=True, exist_ok=True)

cluster_key = "leiden_0.3"

# --------------------------------------------------
# LOAD DATA
# --------------------------------------------------

print("Loading normalized AnnData...")
adata = sc.read_h5ad(adata_file)

print("Normalized dimensions:", adata.shape)

print("Loading clustered AnnData...")
clustered = sc.read_h5ad(cluster_file)

print("Clustered dimensions:", clustered.shape)

# --------------------------------------------------
# TRANSFER CLUSTER LABELS
# --------------------------------------------------

print("\nMatching nuclei between datasets...")

if not adata.obs_names.is_unique:
    raise ValueError("Normalized AnnData has duplicate nucleus IDs.")

if not clustered.obs_names.is_unique:
    raise ValueError("Clustered AnnData has duplicate nucleus IDs.")

if cluster_key not in clustered.obs.columns:
    raise ValueError(f"{cluster_key} missing from clustered AnnData.")

if not adata.obs_names.isin(clustered.obs_names).all():
    raise ValueError("Some normalized nuclei are missing from clustered AnnData.")

cluster_labels = clustered.obs.loc[
    adata.obs_names, cluster_key
]

adata.obs[cluster_key] = pd.Categorical(
    cluster_labels.astype(str)
)

print("Cluster labels transferred successfully.")
print("Clusters:", adata.obs[cluster_key].nunique())

# --------------------------------------------------
# LOAD FILTERED MARKERS
# --------------------------------------------------

print("\nLoading filtered marker genes...")
markers = pd.read_csv(marker_file)

markers["cluster"] = markers["cluster"].astype(str)

# --------------------------------------------------
# SELECT TOP 10 MARKERS PER CLUSTER
# --------------------------------------------------

top_markers = (
    markers.sort_values(
        ["cluster", "pvals_adj", "logfoldchanges"],
        ascending=[True, True, False]
    )
    .groupby("cluster", sort=False)
    .head(10)
    .drop_duplicates(subset=["cluster", "feature_id"])
    .copy()
)

print("Selected markers:", len(top_markers))
print("Clusters represented:", top_markers["cluster"].nunique())

# --------------------------------------------------
# VALIDATE FEATURES
# --------------------------------------------------

available_features = set(adata.var_names.astype(str))

top_markers = top_markers[
    top_markers["feature_id"].astype(str).isin(available_features)
].copy()

if top_markers.empty:
    raise ValueError("No selected markers match the normalized dataset.")

gene_order = top_markers["feature_id"].astype(str).tolist()

print("Markers matching AnnData:", len(gene_order))

# --------------------------------------------------
# GENERATE DOT PLOT
# --------------------------------------------------

print("\nGenerating marker-gene dot plot...")

plot = sc.pl.dotplot(
    adata,
    var_names=gene_order,
    groupby=cluster_key,
    use_raw=False,
    standard_scale="var",
    dendrogram=False,
    show=False,
    return_fig=True
)

plot.savefig(
    output_dir / "01_top10_markers_dotplot.png",
    dpi=300
)

plot.savefig(
    output_dir / "01_top10_markers_dotplot.pdf"
)

plt.close("all")

# --------------------------------------------------
# SAVE SELECTED MARKERS
# --------------------------------------------------

selected_file = output_dir / "top10_markers_selected_for_dotplot.csv"

top_markers.to_csv(selected_file, index=False)

# --------------------------------------------------
# VALIDATION
# --------------------------------------------------

print("\nDOT PLOT VALIDATION")
print("Nuclei:", adata.n_obs)
print("Genes:", adata.n_vars)
print("Clusters:", adata.obs[cluster_key].nunique())
print("Selected markers:", len(top_markers))

print("\nSaved files:")
print(output_dir / "01_top10_markers_dotplot.png")
print(output_dir / "01_top10_markers_dotplot.pdf")
print(selected_file)

print("\nDot plot generation completed successfully.")

from pathlib import Path

import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt

# --------------------------------------------------
# PATHS
# --------------------------------------------------

adata_file = Path(
    "data/processed/07_normalized/GSE243639_normalized.h5ad"
)

cluster_file = Path(
    "data/processed/09_clustering/GSE243639_leiden_clustered.h5ad"
)

marker_file = Path(
    "results/reports/marker_genes/filtered_markers_min10pct.csv"
)

output_dir = Path("results/figures/marker_genes")
output_dir.mkdir(parents=True, exist_ok=True)

cluster_key = "leiden_0.3"

# --------------------------------------------------
# LOAD DATA
# --------------------------------------------------

print("Loading normalized AnnData...")
adata = sc.read_h5ad(adata_file)

print("Normalized dimensions:", adata.shape)

print("Loading clustered AnnData...")
clustered = sc.read_h5ad(cluster_file)

print("Clustered dimensions:", clustered.shape)

# --------------------------------------------------
# TRANSFER CLUSTER LABELS
# --------------------------------------------------

print("\nMatching nuclei between datasets...")

if not adata.obs_names.is_unique:
    raise ValueError("Normalized AnnData has duplicate nucleus IDs.")

if not clustered.obs_names.is_unique:
    raise ValueError("Clustered AnnData has duplicate nucleus IDs.")

if cluster_key not in clustered.obs.columns:
    raise ValueError(f"{cluster_key} missing from clustered AnnData.")

if not adata.obs_names.isin(clustered.obs_names).all():
    raise ValueError("Some normalized nuclei are missing from clustered AnnData.")

cluster_labels = clustered.obs.loc[
    adata.obs_names, cluster_key
]

adata.obs[cluster_key] = pd.Categorical(
    cluster_labels.astype(str)
)

print("Cluster labels transferred successfully.")
print("Clusters:", adata.obs[cluster_key].nunique())

# --------------------------------------------------
# LOAD FILTERED MARKERS
# --------------------------------------------------

print("\nLoading filtered marker genes...")
markers = pd.read_csv(marker_file)

markers["cluster"] = markers["cluster"].astype(str)

# --------------------------------------------------
# SELECT TOP 10 MARKERS PER CLUSTER
# --------------------------------------------------

top_markers = (
    markers.sort_values(
        ["cluster", "pvals_adj", "logfoldchanges"],
        ascending=[True, True, False]
    )
    .groupby("cluster", sort=False)
    .head(10)
    .drop_duplicates(subset=["cluster", "feature_id"])
    .copy()
)

print("Selected markers:", len(top_markers))
print("Clusters represented:", top_markers["cluster"].nunique())

# --------------------------------------------------
# VALIDATE FEATURES
# --------------------------------------------------

available_features = set(adata.var_names.astype(str))

top_markers = top_markers[
    top_markers["feature_id"].astype(str).isin(available_features)
].copy()

if top_markers.empty:
    raise ValueError("No selected markers match the normalized dataset.")

gene_order = top_markers["feature_id"].astype(str).tolist()

print("Markers matching AnnData:", len(gene_order))

# --------------------------------------------------
# GENERATE DOT PLOT
# --------------------------------------------------

print("\nGenerating marker-gene dot plot...")

plot = sc.pl.dotplot(
    adata,
    var_names=gene_order,
    groupby=cluster_key,
    use_raw=False,
    standard_scale="var",
    dendrogram=False,
    show=False,
    return_fig=True
)

plot.savefig(
    output_dir / "01_top10_markers_dotplot.png",
    dpi=300
)

plot.savefig(
    output_dir / "01_top10_markers_dotplot.pdf"
)

plt.close("all")

# --------------------------------------------------
# SAVE SELECTED MARKERS
# --------------------------------------------------

selected_file = output_dir / "top10_markers_selected_for_dotplot.csv"

top_markers.to_csv(selected_file, index=False)

# --------------------------------------------------
# VALIDATION
# --------------------------------------------------

print("\nDOT PLOT VALIDATION")
print("Nuclei:", adata.n_obs)
print("Genes:", adata.n_vars)
print("Clusters:", adata.obs[cluster_key].nunique())
print("Selected markers:", len(top_markers))

print("\nSaved files:")
print(output_dir / "01_top10_markers_dotplot.png")
print(output_dir / "01_top10_markers_dotplot.pdf")
print(selected_file)

print("\nDot plot generation completed successfully.")
