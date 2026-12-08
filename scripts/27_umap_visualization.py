
from pathlib import Path

import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt

# --------------------------------------------------
# PATHS
# --------------------------------------------------

input_file = Path(
    "data/processed/09_clustering/GSE243639_leiden_clustered.h5ad"
)

output_dir = Path("data/processed/10_umap")
figure_dir = Path("results/figures/UMAP")

output_dir.mkdir(parents=True, exist_ok=True)
figure_dir.mkdir(parents=True, exist_ok=True)

output_file = output_dir / "GSE243639_UMAP.h5ad"

# --------------------------------------------------
# LOAD DATA
# --------------------------------------------------

print("Loading clustered dataset...")
adata = sc.read_h5ad(input_file)

print("Dataset dimensions:", adata.shape)

# --------------------------------------------------
# VERIFY EXISTING NEIGHBOUR GRAPH
# --------------------------------------------------

connectivity_key = "neighbors_20PCs_connectivities"
distance_key = "neighbors_20PCs_distances"
neighbor_metadata_key = "neighbors_20PCs"

required_keys = [
    connectivity_key,
    distance_key,
    neighbor_metadata_key
]

for key in required_keys:
    if key not in adata.obsp and key not in adata.uns:
        raise ValueError(f"Required neighbour graph component missing: {key}")

print("Existing 20-PC neighbour graph found.")
print("Connectivities:", adata.obsp[connectivity_key].shape)
print("Distances:", adata.obsp[distance_key].shape)

# --------------------------------------------------
# CALCULATE UMAP USING EXISTING GRAPH
# --------------------------------------------------

print("\nCalculating UMAP using the existing neighbour graph...")

sc.tl.umap(
    adata,
    neighbors_key=neighbor_metadata_key,
    random_state=42,
    min_dist=0.5,
    spread=1.0
)

print("UMAP calculation completed.")

# --------------------------------------------------
# SAVE UMAP DATA
# --------------------------------------------------

adata.write_h5ad(output_file)

print("Saved UMAP AnnData:", output_file)

# --------------------------------------------------
# PLOT 1: UMAP BY LEIDEN 0.3
# --------------------------------------------------

print("\nGenerating UMAP coloured by Leiden 0.3...")

sc.pl.umap(
    adata,
    color="leiden_0.3",
    title="GSE243639 UMAP by Leiden Clusters (Resolution 0.3)",
    legend_loc="on data",
    frameon=False,
    show=False
)

plt.savefig(
    figure_dir / "01_UMAP_Leiden_0.3.png",
    dpi=300,
    bbox_inches="tight"
)

plt.savefig(
    figure_dir / "01_UMAP_Leiden_0.3.pdf",
    bbox_inches="tight"
)

plt.close("all")

# --------------------------------------------------
# PLOT 2: UMAP BY SAMPLE
# --------------------------------------------------

print("Generating UMAP coloured by sample...")

sc.pl.umap(
    adata,
    color="sample_id",
    title="GSE243639 UMAP by Sample",
    frameon=False,
    show=False
)

plt.savefig(
    figure_dir / "02_UMAP_by_sample.png",
    dpi=300,
    bbox_inches="tight"
)

plt.savefig(
    figure_dir / "02_UMAP_by_sample.pdf",
    bbox_inches="tight"
)

plt.close("all")

# --------------------------------------------------
# EXPORT UMAP COORDINATES
# --------------------------------------------------

print("Exporting UMAP coordinates...")

umap_coordinates = pd.DataFrame(
    adata.obsm["X_umap"],
    index=adata.obs_names,
    columns=["UMAP_1", "UMAP_2"]
)

umap_coordinates["sample_id"] = adata.obs["sample_id"].values
umap_coordinates["leiden_0.3"] = (
    adata.obs["leiden_0.3"].astype(str).values
)

coordinates_file = output_dir / "GSE243639_UMAP_coordinates.csv"

umap_coordinates.to_csv(coordinates_file)

# --------------------------------------------------
# VALIDATION
# --------------------------------------------------

print("\nUMAP VALIDATION")
print("UMAP dimensions:", adata.obsm["X_umap"].shape)
print("Nuclei:", adata.n_obs)
print("Samples:", adata.obs["sample_id"].nunique())
print("Clusters:", adata.obs["leiden_0.3"].nunique())

assert adata.obsm["X_umap"].shape == (adata.n_obs, 2)
assert not pd.isna(adata.obsm["X_umap"]).any()

print("\nAll UMAP checks passed.")
print("Figures saved in:", figure_dir)
print("Coordinates saved in:", coordinates_file)
