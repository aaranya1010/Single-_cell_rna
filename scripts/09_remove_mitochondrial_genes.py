
from pathlib import Path
import scanpy as sc
import pandas as pd

# Paths
INPUT = Path("data/processed/02_cell_QC/GSE243639_cell_QC.h5ad")
GENE_REVIEW = Path("results/reports/final_gene_review.csv")

OUTPUT_DIR = Path("data/processed/03_mitochondrial_removed")
REPORT_DIR = Path("results/reports")

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
REPORT_DIR.mkdir(parents=True, exist_ok=True)

OUTPUT = OUTPUT_DIR / "GSE243639_mitochondrial_removed.h5ad"

# Load data
print("Loading cell-QC dataset...")
adata = sc.read_h5ad(INPUT)

print("Loading reviewed gene list...")
review = pd.read_csv(GENE_REVIEW)

# Extract the 13 reviewed mitochondrial protein-coding genes
mito_review = review[
    review["review_decision"] == "Candidate for mitochondrial gene removal"
].copy()

if len(mito_review) != 13:
    raise ValueError(
        f"Expected 13 mitochondrial genes, found {len(mito_review)}"
    )

mito_ids = set(mito_review["gene_id"].astype(str))

# Verify IDs against AnnData
present_ids = mito_ids.intersection(set(adata.var_names.astype(str)))

if len(present_ids) != 13:
    missing = sorted(mito_ids - set(adata.var_names.astype(str)))
    raise ValueError(
        f"Expected all 13 genes in AnnData. Missing: {missing}"
    )

# Save removal audit
removal_audit = mito_review[
    ["gene_id", "input_gene_symbol", "gene_biotype", "description"]
].copy()

removal_audit["removal_stage"] = "Mitochondrial gene removal"
removal_audit.to_csv(
    REPORT_DIR / "mitochondrial_gene_removal_audit.csv",
    index=False
)

# Remove only the 13 verified genes
keep_mask = ~adata.var_names.astype(str).isin(mito_ids)
filtered = adata[:, keep_mask].copy()

# Summary
print("\nMITOCHONDRIAL REMOVAL SUMMARY")
print("Input nuclei:", adata.n_obs)
print("Output nuclei:", filtered.n_obs)
print("Input genes:", adata.n_vars)
print("Output genes:", filtered.n_vars)
print("Genes removed:", adata.n_vars - filtered.n_vars)

# Save output
filtered.write_h5ad(OUTPUT, compression="gzip")

print("\nSaved:", OUTPUT)
print("Audit:", REPORT_DIR / "mitochondrial_gene_removal_audit.csv")
print("Nuclei were not removed in this stage.")
print("Cell-level QC results were preserved.")
print("\nMITOCHONDRIAL GENE REMOVAL COMPLETED.")
