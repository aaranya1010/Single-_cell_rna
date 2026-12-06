
from pathlib import Path

import scanpy as sc
import pandas as pd
import numpy as np
from scipy import sparse


BASE = Path(__file__).resolve().parents[1]

BASELINE_PATH = (
    BASE / "data/processed/01_baseline/"
    "GSE243639_baseline.h5ad"
)

FINAL_PATH = (
    BASE / "data/processed/06_doublets_removed/"
    "GSE243639_doublets_removed.h5ad"
)

REVIEW_PATH = (
    BASE / "results/reports/final_gene_review.csv"
)

OUTPUT_DIR = BASE / "results/reports"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------
# LOAD FILES
# --------------------------------------------------

print("Loading baseline dataset...")
baseline = sc.read_h5ad(BASELINE_PATH)

print("Loading final dataset...")
final = sc.read_h5ad(FINAL_PATH)

review = pd.read_csv(REVIEW_PATH)


# --------------------------------------------------
# IDENTIFY THE 166 REVIEWED RIBOSOMAL GENES
# --------------------------------------------------

ribo_decisions = [
    "Candidate for ribosomal gene removal",
    "Candidate for mitochondrial ribosomal gene removal"
]

ribo_ids = set(
    review.loc[
        review["review_decision"].isin(ribo_decisions),
        "gene_id"
    ].dropna().astype(str)
)

print(f"\nReviewed ribosomal genes: {len(ribo_ids)}")

if len(ribo_ids) != 166:
    raise ValueError(
        f"Expected 166 ribosomal genes, found {len(ribo_ids)}"
    )


# --------------------------------------------------
# VERIFY GENE ID MATCHING
# --------------------------------------------------

baseline_ids = set(baseline.var_names.astype(str))
final_ids = set(final.var_names.astype(str))

baseline_matched = ribo_ids.intersection(baseline_ids)
final_matched = ribo_ids.intersection(final_ids)

if len(baseline_matched) != 166:
    raise ValueError(
        f"Baseline matched {len(baseline_matched)} of 166 genes."
    )

if len(final_matched) != 0:
    raise ValueError(
        "Some reviewed ribosomal genes remain in the final dataset."
    )

print("All 166 genes match the baseline.")
print("All 166 genes are absent from the final dataset.")


# --------------------------------------------------
# CALCULATE BASELINE RIBOSOMAL PERCENTAGE
# --------------------------------------------------

print("\nCalculating corrected baseline ribosomal percentage...")

ordered_ids = [
    gene_id for gene_id in baseline.var_names
    if str(gene_id) in ribo_ids
]

ribo_matrix = baseline[:, ordered_ids].X

if sparse.issparse(ribo_matrix):
    ribo_counts = np.asarray(
        ribo_matrix.sum(axis=1)
    ).ravel()
else:
    ribo_counts = np.asarray(
        ribo_matrix.sum(axis=1)
    ).ravel()

total_counts = np.asarray(
    baseline.X.sum(axis=1)
).ravel()

baseline.obs["pct_counts_ribo_reviewed"] = np.divide(
    ribo_counts * 100,
    total_counts,
    out=np.zeros_like(ribo_counts, dtype=float),
    where=total_counts > 0
)


# --------------------------------------------------
# VERIFY FINAL METRIC
# --------------------------------------------------

if "pct_counts_ribo" not in final.obs.columns:
    raise ValueError(
        "Final dataset is missing pct_counts_ribo."
    )

baseline_summary = baseline.obs[
    "pct_counts_ribo_reviewed"
].describe()

final_summary = final.obs[
    "pct_counts_ribo"
].describe()


# --------------------------------------------------
# SAVE SUMMARY
# --------------------------------------------------

summary = pd.DataFrame({
    "baseline_reviewed_ribosomal": baseline_summary,
    "final_reviewed_ribosomal": final_summary
})

summary.to_csv(
    OUTPUT_DIR / "corrected_ribosomal_metric_summary.csv"
)


# Save baseline metric separately.
baseline.obs[
    ["sample_id", "pct_counts_ribo_reviewed"]
].to_csv(
    OUTPUT_DIR / "baseline_corrected_ribosomal_metric.csv"
)


# --------------------------------------------------
# DISPLAY RESULTS
# --------------------------------------------------

print("\nCORRECTED RIBOSOMAL METRIC SUMMARY")
print(summary)

print("\nBaseline median:")
print(
    baseline.obs["pct_counts_ribo_reviewed"].median()
)

print("\nFinal median:")
print(final.obs["pct_counts_ribo"].median())

print("\nNo AnnData files were modified.")
print("Corrected metrics saved in results/reports.")
