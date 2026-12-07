
from pathlib import Path
import scanpy as sc
import numpy as np
from scipy import sparse

PROJECT = Path(__file__).resolve().parents[1]

input_file = (
    PROJECT
    / "data"
    / "processed"
    / "06_doublets_removed"
    / "GSE243639_doublets_removed.h5ad"
)

print("\n--- FINAL DATASET INSPECTION ---")

if not input_file.exists():
    raise FileNotFoundError(f"Dataset not found: {input_file}")

adata = sc.read_h5ad(input_file)

print("Dataset:", input_file.name)
print("Shape:", adata.shape)
print("Nuclei:", adata.n_obs)
print("Genes:", adata.n_vars)
print("Observation columns:", list(adata.obs.columns))
print("Variable columns:", list(adata.var.columns))
print("Layers:", list(adata.layers.keys()))
print("Has raw:", adata.raw is not None)

X = adata.X

if sparse.issparse(X):
    values = X.data
else:
    values = np.asarray(X).ravel()

print("Minimum expression:", values.min())
print("Maximum expression:", values.max())
print("Integer-valued counts:", np.allclose(values, np.round(values)))
print("Negative values present:", np.any(values < 0))

print("\n--- INSPECTION COMPLETE ---")
