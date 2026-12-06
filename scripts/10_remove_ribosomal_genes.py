
from pathlib import Path
import scanpy as sc
import pandas as pd

# --------------------------------------------------
# PATHS
# --------------------------------------------------

INPUT = Path(
    "data/processed/03_mitochondrial_removed/"
    "GSE243639_mitochondrial_removed.h5ad"
)

GENE_REVIEW = Path(
    "results/reports/final_gene_review.csv"
)

OUTPUT_DIR = Path(
    "data/processed/04_ribosomal_removed"
)

REPORT_DIR = Path("results/reports")

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
REPORT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT = OUTPUT_DIR / "GSE243639_ribosomal_removed.h5ad"

# --------------------------------------------------
# LOAD DATA
# --------------------------------------------------

print("Loading mitochondrial-filtered dataset...")
adata = sc.read_h5ad(INPUT)

print("Loading final gene review...")
review = pd.read_csv(GENE_REVIEW)

print("Input dimensions:", adata.shape)

# --------------------------------------------------
# IDENTIFY VALIDATED RIBOSOMAL GENES
# --------------------------------------------------

cyto_decision = "Candidate for ribosomal gene removal"
mito_decision = "Candidate for mitochondrial ribosomal gene removal"

cyto = review[review["review_decision"] == cyto_decision]
mito = review[review["review_decision"] == mito_decision]

if len(cyto) != 89:
    raise ValueError(
        f"Expected 89 cytosolic ribosomal genes, found {len(cyto)}"
    )

if len(mito) != 77:
    raise ValueError(
        f"Expected 77 mitochondrial ribosomal genes, found {len(mito)}"
    )

ribo_review = pd.concat([cyto, mito], ignore_index=True)

if len(ribo_review) != 166:
    raise ValueError(
        f"Expected 166 total ribosomal genes, found {len(ribo_review)}"
    )

ribo_ids = set(ribo_review["gene_id"].astype(str))

# --------------------------------------------------
# VERIFY GENE IDENTIFIERS
# --------------------------------------------------

present_ids = ribo_ids.intersection(
    set(adata.var_names.astype(str))
)

missing_ids = sorted(ribo_ids - set(adata.var_names.astype(str)))

if len(present_ids) != 166:
    raise ValueError(
        f"Expected all 166 ribosomal genes. "
        f"Found {len(present_ids)}. Missing: {missing_ids}"
    )

print("Verified cytosolic ribosomal genes:", len(cyto))
print("Verified mitochondrial ribosomal genes:", len(mito))
print("Verified total ribosomal genes:", len(present_ids))

# --------------------------------------------------
# SAVE REMOVAL AUDIT
# --------------------------------------------------

audit_columns = [
    "gene_id",
    "input_gene_symbol",
    "gene_biotype",
    "description",
    "review_decision"
]

audit = ribo_review[audit_columns].copy()
audit["removal_stage"] = "Ribosomal gene removal"

audit.to_csv(
    REPORT_DIR / "ribosomal_gene_removal_audit.csv",
    index=False
)

# --------------------------------------------------
# REMOVE ONLY VERIFIED RIBOSOMAL GENES
# --------------------------------------------------

keep_mask = ~adata.var_names.astype(str).isin(ribo_ids)

filtered = adata[:, keep_mask].copy()

# --------------------------------------------------
# SUMMARY
# --------------------------------------------------

print("\nRIBOSOMAL REMOVAL SUMMARY")

print("Input nuclei:", adata.n_obs)
print("Output nuclei:", filtered.n_obs)

print("Input genes:", adata.n_vars)
print("Output genes:", filtered.n_vars)

print("Genes removed:", adata.n_vars - filtered.n_vars)

# --------------------------------------------------
# SAVE OUTPUT
# --------------------------------------------------

filtered.write_h5ad(
    OUTPUT,
    compression="gzip"
)

print("\nSaved:", OUTPUT)

print(
    "Audit:",
    REPORT_DIR / "ribosomal_gene_removal_audit.csv"
)

print("Nuclei removed: 0")
print("Only the 166 reviewed ribosomal genes were removed.")
print("Previous QC and mitochondrial removal stages remain unchanged.")

print("\nRIBOSOMAL GENE REMOVAL COMPLETED.")
