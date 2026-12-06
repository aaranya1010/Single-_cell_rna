
from pathlib import Path
import scanpy as sc
import scrublet as scr
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy import sparse

# --------------------------------------------------
# PATHS
# --------------------------------------------------

INPUT = Path(
    "data/processed/04_ribosomal_removed/"
    "GSE243639_ribosomal_removed.h5ad"
)

OUTPUT_DIR = Path("data/processed/05_scrublet")
REPORT_DIR = Path("results/reports")
FIGURE_DIR = Path("results/figures")

for folder in [OUTPUT_DIR, REPORT_DIR, FIGURE_DIR]:
    folder.mkdir(parents=True, exist_ok=True)

SCORE_FILE = REPORT_DIR / "scrublet_cell_predictions.csv"
SAMPLE_FILE = REPORT_DIR / "scrublet_sample_summary.csv"

# --------------------------------------------------
# LOAD DATA
# --------------------------------------------------

print("Loading ribosomal-filtered dataset...")
adata = sc.read_h5ad(INPUT)

print("Dataset dimensions:", adata.shape)
print("Samples:", adata.obs["sample_id"].nunique())

# Preserve original count matrix
if sparse.issparse(adata.X):
    counts = adata.X.tocsr()
else:
    counts = sparse.csr_matrix(adata.X)

# --------------------------------------------------
# SCRUBLET PARAMETERS
# --------------------------------------------------

EXPECTED_DOUBLET_RATE = 0.06
SIM_DOUBLET_RATIO = 2.0
MIN_COUNTS = 2
MIN_CELLS = 3
MIN_GENE_VARIABILITY_PCT = 85
N_PRIN_COMPS = 30

# --------------------------------------------------
# SAMPLE-WISE SCRUBLET
# --------------------------------------------------

all_predictions = []
sample_summaries = []
score_plots = []

samples = sorted(adata.obs["sample_id"].astype(str).unique())

for sample in samples:

    print("\n" + "=" * 55)
    print("Processing:", sample)

    sample_mask = adata.obs["sample_id"].astype(str) == sample
    sample_indices = np.where(sample_mask)[0]

    sample_counts = counts[sample_indices, :]

    print("Nuclei:", sample_counts.shape[0])
    print("Genes:", sample_counts.shape[1])

    if sample_counts.shape[0] < 100:
        print("Sample too small. Skipping Scrublet.")
        continue

    # Initialize Scrublet
    scrub = scr.Scrublet(
        sample_counts,
        expected_doublet_rate=EXPECTED_DOUBLET_RATE,
        sim_doublet_ratio=SIM_DOUBLET_RATIO
    )

    try:
        doublet_scores, predicted_doublets = scrub.scrub_doublets(
            min_counts=MIN_COUNTS,
            min_cells=MIN_CELLS,
            min_gene_variability_pctl=MIN_GENE_VARIABILITY_PCT,
            n_prin_comps=N_PRIN_COMPS,
            verbose=False
        )

        threshold = scrub.threshold_

        if threshold is None or not np.isfinite(threshold):
            raise ValueError("Scrublet returned an invalid threshold.")

        if len(doublet_scores) != len(sample_indices):
            raise ValueError("Score count does not match sample nuclei.")

        # Cell-level prediction report
        sample_result = pd.DataFrame({
            "cell_id": adata.obs_names[sample_indices],
            "sample_id": sample,
            "doublet_score": doublet_scores,
            "predicted_doublet": predicted_doublets,
            "scrublet_threshold": threshold
        })

        all_predictions.append(sample_result)

        predicted_count = int(np.sum(predicted_doublets))
        total_count = len(predicted_doublets)

        sample_summaries.append({
            "sample_id": sample,
            "nuclei": total_count,
            "scrublet_threshold": threshold,
            "predicted_doublets": predicted_count,
            "predicted_singlets": total_count - predicted_count,
            "predicted_doublet_percent": (
                predicted_count / total_count * 100
            ),
            "status": "Completed"
        })

        # Score distribution plot
        fig, ax = plt.subplots(figsize=(7, 5))

        ax.hist(doublet_scores, bins=50)
        ax.axvline(
            threshold,
            linestyle="--",
            label=f"Threshold = {threshold:.4f}"
        )

        ax.set_title(f"Scrublet scores: {sample}")
        ax.set_xlabel("Doublet score")
        ax.set_ylabel("Number of nuclei")
        ax.legend()

        plot_path = FIGURE_DIR / f"scrublet_{sample}.png"
        fig.tight_layout()
        fig.savefig(plot_path, dpi=200)
        plt.close(fig)

        score_plots.append(plot_path)

        print("Threshold:", threshold)
        print("Predicted doublets:", predicted_count)
        print(
            "Doublet percentage:",
            f"{predicted_count / total_count * 100:.2f}%"
        )

    except Exception as error:

        sample_summaries.append({
            "sample_id": sample,
            "nuclei": sample_counts.shape[0],
            "scrublet_threshold": np.nan,
            "predicted_doublets": np.nan,
            "predicted_singlets": np.nan,
            "predicted_doublet_percent": np.nan,
            "status": f"Failed: {error}"
        })

        print("Scrublet failed for this sample:", error)

# --------------------------------------------------
# COMBINE RESULTS
# --------------------------------------------------

if not all_predictions:
    raise RuntimeError("Scrublet produced no successful sample results.")

predictions = pd.concat(all_predictions, ignore_index=True)
summary = pd.DataFrame(sample_summaries)

predictions.to_csv(SCORE_FILE, index=False)
summary.to_csv(SAMPLE_FILE, index=False)

# --------------------------------------------------
# ADD RESULTS TO ANNData
# --------------------------------------------------

prediction_map = predictions.set_index("cell_id")

adata.obs["scrublet_score"] = (
    prediction_map["doublet_score"]
    .reindex(adata.obs_names)
    .to_numpy()
)

adata.obs["scrublet_predicted_doublet"] = (
    prediction_map["predicted_doublet"]
    .reindex(adata.obs_names)
    .astype("boolean")
    .to_numpy()
)

adata.obs["scrublet_threshold"] = (
    prediction_map["scrublet_threshold"]
    .reindex(adata.obs_names)
    .to_numpy()
)

# --------------------------------------------------
# SAVE SCORED DATASET
# --------------------------------------------------

OUTPUT_FILE = OUTPUT_DIR / "GSE243639_scrublet_scored.h5ad"

adata.write_h5ad(OUTPUT_FILE, compression="gzip")

# --------------------------------------------------
# FINAL SUMMARY
# --------------------------------------------------

successful = summary[summary["status"] == "Completed"]

print("\n" + "=" * 55)
print("SCRUBLET SUMMARY")
print("Samples processed:", len(samples))
print("Samples completed:", len(successful))
print("Samples failed:", len(samples) - len(successful))
print("Nuclei with scores:", len(predictions))
print(
    "Total predicted doublets:",
    int(predictions["predicted_doublet"].sum())
)
print(
    "Total predicted singlets:",
    int((~predictions["predicted_doublet"]).sum())
)

print("\nSaved scored dataset:", OUTPUT_FILE)
print("Cell predictions:", SCORE_FILE)
print("Sample summary:", SAMPLE_FILE)
print("Score plots:", FIGURE_DIR)

print("\nNo nuclei were removed in this stage.")
print("Predictions are computational classifications.")
print("\nSCRUBLET COMPLETED.")
