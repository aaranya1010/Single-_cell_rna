
from pathlib import Path

import scanpy as sc
import pandas as pd
import numpy as np
from scipy import sparse
import json


# --------------------------------------------------
# PATHS
# --------------------------------------------------

BASE = Path(__file__).resolve().parents[1]

FINAL_PATH = (
    BASE / "data/processed/06_doublets_removed/"
    "GSE243639_doublets_removed.h5ad"
)

REVIEW_PATH = (
    BASE / "results/reports/final_gene_review.csv"
)

DOUBLET_SUMMARY_PATH = (
    BASE / "results/reports/doublet_removal_sample_summary.csv"
)

REPORT_DIR = BASE / "results/reports"

OUTPUT_REPORT = REPORT_DIR / "final_validation_report.json"
OUTPUT_SAMPLE_CHECK = REPORT_DIR / "final_validation_sample_check.csv"


# --------------------------------------------------
# LOAD FILES
# --------------------------------------------------

print("Loading final dataset...")

adata = sc.read_h5ad(FINAL_PATH)
review = pd.read_csv(REVIEW_PATH)
doublet_summary = pd.read_csv(DOUBLET_SUMMARY_PATH)

results = {}


def record_check(name, passed, details):
    results[name] = {
        "status": "PASS" if passed else "FAIL",
        "details": str(details)
    }

    symbol = "PASS" if passed else "FAIL"
    print(f"[{symbol}] {name}: {details}")


# --------------------------------------------------
# 1. DATASET DIMENSIONS
# --------------------------------------------------

record_check(
    "Final dimensions",
    adata.n_obs == 144833 and adata.n_vars == 33359,
    f"{adata.n_obs:,} nuclei x {adata.n_vars:,} genes"
)


# --------------------------------------------------
# 2. SAMPLE REPRESENTATION
# --------------------------------------------------

if "sample_id" not in adata.obs.columns:
    raise ValueError("sample_id is missing from final AnnData.")

sample_counts = (
    adata.obs.groupby("sample_id", observed=True)
    .size()
    .rename("final_nuclei")
    .reset_index()
)

expected_samples = set(doublet_summary["sample_id"].astype(str))
observed_samples = set(sample_counts["sample_id"].astype(str))

record_check(
    "All 29 samples represented",
    len(observed_samples) == 29 and observed_samples == expected_samples,
    f"Expected 29 samples, found {len(observed_samples)}"
)


# --------------------------------------------------
# 3. SAMPLE-WISE RETENTION COUNTS
# --------------------------------------------------

sample_check = sample_counts.merge(
    doublet_summary[
        ["sample_id", "retained_nuclei", "predicted_doublets"]
    ],
    on="sample_id",
    how="outer",
    validate="one_to_one"
)

sample_check["count_matches"] = (
    sample_check["final_nuclei"] ==
    sample_check["retained_nuclei"]
)

record_check(
    "Sample-wise retained counts",
    sample_check["count_matches"].all(),
    f"{sample_check['count_matches'].sum()} of "
    f"{len(sample_check)} sample counts match"
)

sample_check.to_csv(OUTPUT_SAMPLE_CHECK, index=False)


# --------------------------------------------------
# 4. NO PREDICTED DOUBLET REMAINS
# --------------------------------------------------

if "predicted_doublet" in adata.obs.columns:
    remaining_doublets = int(
        adata.obs["predicted_doublet"].astype(bool).sum()
    )

    record_check(
        "No predicted doublets remain",
        remaining_doublets == 0,
        f"{remaining_doublets} predicted doublets remain"
    )
else:
    record_check(
        "No predicted doublets remain",
        False,
        "predicted_doublet column is missing"
    )


# --------------------------------------------------
# 5. MITOCHONDRIAL GENES REMOVED
# --------------------------------------------------

mito_decision = "Candidate for mitochondrial gene removal"

mito_ids = set(
    review.loc[
        review["review_decision"] == mito_decision,
        "gene_id"
    ].dropna().astype(str)
)

final_gene_ids = set(adata.var_names.astype(str))

mito_remaining = mito_ids.intersection(final_gene_ids)

record_check(
    "Mitochondrial gene removal",
    len(mito_ids) == 13 and len(mito_remaining) == 0,
    f"{len(mito_ids)} reviewed genes, "
    f"{len(mito_remaining)} remain"
)


# --------------------------------------------------
# 6. RIBOSOMAL GENES REMOVED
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

ribo_remaining = ribo_ids.intersection(final_gene_ids)

record_check(
    "Ribosomal gene removal",
    len(ribo_ids) == 166 and len(ribo_remaining) == 0,
    f"{len(ribo_ids)} reviewed genes, "
    f"{len(ribo_remaining)} remain"
)


# --------------------------------------------------
# 7. RAW COUNT MATRIX CHECK
# --------------------------------------------------

X = adata.X

if sparse.issparse(X):
    values = X.data
else:
    values = np.asarray(X).ravel()

nonnegative = bool(np.all(values >= 0))
integer_like = bool(
    np.all(np.isclose(values, np.round(values)))
)

record_check(
    "Raw count matrix",
    nonnegative and integer_like,
    f"Nonnegative: {nonnegative}, "
    f"integer-valued: {integer_like}"
)


# --------------------------------------------------
# 8. EXPECTED OBSERVATION METRICS
# --------------------------------------------------

required_obs = [
    "sample_id",
    "doublet_score",
    "scrublet_threshold",
    "predicted_doublet",
    "n_genes_by_counts",
    "total_counts",
    "pct_counts_mt",
    "pct_counts_ribo"
]

missing_obs = [
    column for column in required_obs
    if column not in adata.obs.columns
]

record_check(
    "Required observation metadata",
    len(missing_obs) == 0,
    "Missing columns: " + str(missing_obs)
)


# --------------------------------------------------
# 9. REQUIRED REPORTS AND OUTPUTS
# --------------------------------------------------

required_files = [
    "results/reports/baseline_QC_summary.csv",
    "results/reports/baseline_QC_samplewise_summary.csv",
    "results/reports/ensembl_validated_gene_annotations.csv",
    "results/reports/corrected_gene_classification.csv",
    "results/reports/final_gene_review.csv",
    "results/reports/cell_QC_thresholds.csv",
    "results/reports/cell_QC_sample_summary.csv",
    "results/reports/mitochondrial_gene_removal_audit.csv",
    "results/reports/ribosomal_gene_removal_audit.csv",
    "results/reports/scrublet_cell_predictions.csv",
    "results/reports/scrublet_sample_summary.csv",
    "results/reports/doublet_removal_sample_summary.csv",
    "results/reports/doublet_removal_audit.csv",
    "results/reports/final_QC_comparison_corrected.csv",
    "results/reports/final_QC_comparison_corrected_summary.csv",
    "results/figures/comparison/03_baseline_vs_final_QC_corrected.png",
    "results/figures/comparison/04_baseline_vs_final_QC_corrected_log.png"
]

missing_files = [
    file for file in required_files
    if not (BASE / file).exists()
]

record_check(
    "Required reports and figures",
    len(missing_files) == 0,
    f"{len(required_files) - len(missing_files)} of "
    f"{len(required_files)} files found. Missing: {missing_files}"
)


# --------------------------------------------------
# 10. FINAL VALIDATION STATUS
# --------------------------------------------------

passed = sum(
    item["status"] == "PASS"
    for item in results.values()
)

failed = sum(
    item["status"] == "FAIL"
    for item in results.values()
)

validation = {
    "dataset": "GSE243639",
    "final_nuclei": int(adata.n_obs),
    "final_genes": int(adata.n_vars),
    "checks_passed": passed,
    "checks_failed": failed,
    "overall_status": "PASS" if failed == 0 else "REVIEW REQUIRED",
    "checks": results
}

with open(OUTPUT_REPORT, "w", encoding="utf-8") as f:
    json.dump(validation, f, indent=4)

print("\n" + "=" * 55)
print("FINAL VALIDATION SUMMARY")
print("=" * 55)
print(f"Checks passed: {passed}")
print(f"Checks failed: {failed}")
print(f"Overall status: {validation['overall_status']}")

print(f"\nValidation report: {OUTPUT_REPORT}")
print(f"Sample check: {OUTPUT_SAMPLE_CHECK}")
print("\nNo existing AnnData files were modified.")
