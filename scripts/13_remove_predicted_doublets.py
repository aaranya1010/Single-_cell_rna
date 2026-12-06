
from pathlib import Path

import scanpy as sc
import pandas as pd


# --------------------------------------------------
# PATHS
# --------------------------------------------------

BASE = Path(__file__).resolve().parents[1]

INPUT_H5AD = (
    BASE / "data/processed/05_scrublet/"
    "GSE243639_scrublet_scored.h5ad"
)

PREDICTIONS_CSV = (
    BASE / "results/reports/"
    "scrublet_cell_predictions.csv"
)

OUTPUT_DIR = BASE / "data/processed/06_doublets_removed"
REPORT_DIR = BASE / "results/reports"

OUTPUT_H5AD = (
    OUTPUT_DIR / "GSE243639_doublets_removed.h5ad"
)

OUTPUT_SUMMARY = (
    REPORT_DIR / "doublet_removal_sample_summary.csv"
)

OUTPUT_AUDIT = (
    REPORT_DIR / "doublet_removal_audit.csv"
)


# --------------------------------------------------
# CREATE OUTPUT DIRECTORIES
# --------------------------------------------------

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
REPORT_DIR.mkdir(parents=True, exist_ok=True)


# --------------------------------------------------
# LOAD INPUT DATA
# --------------------------------------------------

print("Loading Scrublet-scored AnnData...")

adata = sc.read_h5ad(INPUT_H5AD)

print("Loading Scrublet prediction table...")

predictions = pd.read_csv(PREDICTIONS_CSV)


# --------------------------------------------------
# VALIDATE INPUTS
# --------------------------------------------------

required_columns = {
    "cell_id",
    "sample_id",
    "doublet_score",
    "predicted_doublet",
    "scrublet_threshold"
}

missing = required_columns - set(predictions.columns)

if missing:
    raise ValueError(
        f"Missing prediction columns: {sorted(missing)}"
    )

if not adata.obs_names.is_unique:
    raise ValueError("AnnData cell IDs are not unique.")

if not predictions["cell_id"].is_unique:
    raise ValueError("Prediction cell IDs are not unique.")

adata_ids = set(adata.obs_names)
prediction_ids = set(predictions["cell_id"])

if adata_ids != prediction_ids:
    raise ValueError(
        "AnnData and prediction cell IDs do not match. "
        f"AnnData only: {len(adata_ids - prediction_ids)}. "
        f"Predictions only: {len(prediction_ids - adata_ids)}."
    )

if not adata.obs["sample_id"].astype(str).equals(
    predictions.set_index("cell_id")
    .loc[adata.obs_names, "sample_id"]
    .astype(str)
    .rename("sample_id")
):
    raise ValueError("Sample IDs do not match between files.")


# --------------------------------------------------
# TRANSFER SCRUBLET RESULTS TO ANNData
# --------------------------------------------------

prediction_lookup = predictions.set_index("cell_id").loc[
    adata.obs_names
]

adata.obs["doublet_score"] = (
    prediction_lookup["doublet_score"].to_numpy()
)

adata.obs["scrublet_threshold"] = (
    prediction_lookup["scrublet_threshold"].to_numpy()
)

adata.obs["predicted_doublet"] = (
    prediction_lookup["predicted_doublet"]
    .astype(bool)
    .to_numpy()
)


# --------------------------------------------------
# COUNT PREDICTIONS
# --------------------------------------------------

initial_nuclei = adata.n_obs

doublet_mask = adata.obs["predicted_doublet"].to_numpy()

predicted_doublets = int(doublet_mask.sum())
predicted_singlets = int((~doublet_mask).sum())

print("\nDOUBLETS IDENTIFIED")
print(f"Initial nuclei: {initial_nuclei:,}")
print(f"Predicted doublets: {predicted_doublets:,}")
print(f"Predicted singlets: {predicted_singlets:,}")


# --------------------------------------------------
# SAMPLE-WISE SUMMARY
# --------------------------------------------------

summary = (
    adata.obs.groupby("sample_id", observed=True)
    .agg(
        initial_nuclei=("predicted_doublet", "size"),
        predicted_doublets=("predicted_doublet", "sum")
    )
    .reset_index()
)

summary["retained_nuclei"] = (
    summary["initial_nuclei"] -
    summary["predicted_doublets"]
)

summary["predicted_doublet_percent"] = (
    summary["predicted_doublets"] /
    summary["initial_nuclei"] * 100
)

summary["retained_percent"] = (
    summary["retained_nuclei"] /
    summary["initial_nuclei"] * 100
)

summary.to_csv(OUTPUT_SUMMARY, index=False)


# --------------------------------------------------
# AUDIT TABLE
# --------------------------------------------------

audit = predictions.copy()

audit["removal_action"] = audit[
    "predicted_doublet"
].map({
    True: "Removed",
    False: "Retained"
})

audit.to_csv(OUTPUT_AUDIT, index=False)


# --------------------------------------------------
# REMOVE PREDICTED DOUBLET NUCLEI
# --------------------------------------------------

print("\nRemoving predicted doublets...")

adata_final = adata[~doublet_mask].copy()

print(f"Final nuclei: {adata_final.n_obs:,}")
print(f"Genes retained: {adata_final.n_vars:,}")


# --------------------------------------------------
# SAVE FINAL DATASET
# --------------------------------------------------

adata_final.write_h5ad(OUTPUT_H5AD)

print("\nDOUBLEt REMOVAL COMPLETED")
print(f"Saved AnnData: {OUTPUT_H5AD}")
print(f"Saved summary: {OUTPUT_SUMMARY}")
print(f"Saved audit: {OUTPUT_AUDIT}")

print("\nFinal dimensions:")
print(adata_final.shape)

print("\nAll previous processing stages remain unchanged.")
