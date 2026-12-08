
import scanpy as sc

files = {
    "PCA": "data/processed/08_PCA/GSE243639_scaled_PCA.h5ad",
    "Clustering": "data/processed/09_clustering/GSE243639_leiden_clustered.h5ad"
}

for name, path in files.items():
    print("\n" + "=" * 50)
    print(name)
    print("=" * 50)

    adata = sc.read_h5ad(path)

    print("Dimensions:", adata.shape)
    print("Available obsm:", list(adata.obsm.keys()))
    print("Available obsp:", list(adata.obsp.keys()))
    print("Available uns:", list(adata.uns.keys()))

    if "X_pca" in adata.obsm:
        print("PCA coordinates:", adata.obsm["X_pca"].shape)

    if "neighbors" in adata.uns:
        print("Neighbour metadata found.")

    if "connectivities" in adata.obsp:
        print("Connectivities found:", adata.obsp["connectivities"].shape)

    if "distances" in adata.obsp:
        print("Distances found:", adata.obsp["distances"].shape)
