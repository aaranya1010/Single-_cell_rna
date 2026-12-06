
from pathlib import Path
import scanpy as sc
import pandas as pd
import scipy.io
import gzip

PROJECT = Path(__file__).resolve().parents[1]

RAW = PROJECT / "data" / "raw" / "GSE243639"
OUTPUT = PROJECT / "data" / "converted" / "GSE243639_combined.h5ad"

sample_files = sorted(RAW.glob("*_matrix.mtx.gz"))

if len(sample_files) != 29:
    raise ValueError(
        f"Expected 29 matrix files, found {len(sample_files)}"
    )

adatas = []

for matrix_file in sample_files:

    sample_id = matrix_file.name.replace(
        "_matrix.mtx.gz", ""
    )

    features_file = RAW / f"{sample_id}_features.tsv.gz"
    barcodes_file = RAW / f"{sample_id}_barcodes.tsv.gz"

    if not features_file.exists() or not barcodes_file.exists():
        raise FileNotFoundError(
            f"Missing files for {sample_id}"
        )

    print(f"Processing {sample_id}")

    with gzip.open(matrix_file, "rb") as f:
        matrix = scipy.io.mmread(f).tocsr()

    features = pd.read_csv(
        features_file,
        sep="\t",
        header=None,
        dtype=str
    )

    barcodes = pd.read_csv(
        barcodes_file,
        sep="\t",
        header=None,
        dtype=str
    )

    if matrix.shape != (len(features), len(barcodes)):
        raise ValueError(
            f"Dimension mismatch in {sample_id}: "
            f"{matrix.shape}, {len(features)}, {len(barcodes)}"
        )

    # 10x matrix format: genes x barcodes.
    # AnnData format: nuclei x genes.
    adata = sc.AnnData(X=matrix.T.tocsr())

    adata.var_names = features.iloc[:, 0].astype(str).values
    adata.obs_names = barcodes.iloc[:, 0].astype(str).values

    if features.shape[1] >= 2:
        adata.var["gene_symbols"] = (
            features.iloc[:, 1].astype(str).values
        )

    if adata.var_names.has_duplicates:
        raise ValueError(
            f"Duplicate feature IDs in {sample_id}"
        )

    adata.obs["sample_id"] = sample_id

    adata.obs_names = [
        f"{sample_id}_{barcode}"
        for barcode in adata.obs_names
    ]

    adatas.append(adata)

combined = sc.concat(
    adatas,
    join="outer",
    label="sample_batch",
    keys=[a.obs["sample_id"].iloc[0] for a in adatas],
    index_unique=None,
    fill_value=0
)

combined.var_names_make_unique()

combined.uns["dataset"] = "GSE243639"
combined.uns["source"] = "GEO 10x Genomics raw matrices"

combined.write_h5ad(OUTPUT, compression="gzip")

print("\nCONVERSION COMPLETE")
print("Samples:", combined.obs["sample_id"].nunique())
print("Nuclei:", combined.n_obs)
print("Genes:", combined.n_vars)
print("Output:", OUTPUT)
