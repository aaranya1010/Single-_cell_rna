
import os
import pandas as pd

# ============================================================
# 1. PATHS AND SETTINGS
# ============================================================

INPUT_FILE = (
    "results/reports/marker_genes/"
    "all_cluster_marker_genes.csv"
)

OUTPUT_DIR = "results/reports/marker_genes"

# Marker selection thresholds
ADJUSTED_P_VALUE = 0.05
MIN_LOG_FOLD_CHANGE = 0.25
MIN_PERCENT_EXPRESSED = 10.0

TOP_N = 20

os.makedirs(OUTPUT_DIR, exist_ok=True)

# ============================================================
# 2. LOAD ORIGINAL MARKER RESULTS
# ============================================================

print("\nLoading original marker gene results...")

markers = pd.read_csv(INPUT_FILE)

print("Total marker records:", len(markers))
print("Available columns:", markers.columns.tolist())

# ============================================================
# 3. VALIDATE REQUIRED COLUMNS
# ============================================================

required_columns = [
    "gene",
    "feature_id",
    "cluster",
    "logfoldchanges",
    "pvals_adj",
    "pct_nz_group",
    "pct_nz_reference"
]

missing_columns = [
    col for col in required_columns
    if col not in markers.columns
]

if missing_columns:
    raise ValueError(
        f"Missing required columns: {missing_columns}"
    )

# ============================================================
# 4. CLEAN AND VALIDATE VALUES
# ============================================================

numeric_columns = [
    "logfoldchanges",
    "pvals_adj",
    "pct_nz_group",
    "pct_nz_reference"
]

for col in numeric_columns:
    markers[col] = pd.to_numeric(
        markers[col],
        errors="coerce"
    )

markers = markers.dropna(
    subset=numeric_columns + ["cluster"]
).copy()

# pct_nz_group is stored as a fraction between 0 and 1.
# Convert it into a percentage between 0 and 100.

markers["pct_expressed_cluster"] = (
    markers["pct_nz_group"] * 100
)

markers["pct_expressed_reference"] = (
    markers["pct_nz_reference"] * 100
)

# ============================================================
# 5. FILTER SIGNIFICANT POSITIVE MARKERS
# ============================================================

print("\nApplying marker selection criteria...")

print("Adjusted p-value <", ADJUSTED_P_VALUE)
print("Log fold change >", MIN_LOG_FOLD_CHANGE)
print("Cluster expression >=", MIN_PERCENT_EXPRESSED, "%")

filtered = markers[
    (markers["pvals_adj"] < ADJUSTED_P_VALUE) &
    (markers["logfoldchanges"] > MIN_LOG_FOLD_CHANGE) &
    (markers["pct_expressed_cluster"] >= MIN_PERCENT_EXPRESSED)
].copy()

# Sort results
filtered = filtered.sort_values(
    ["cluster", "logfoldchanges"],
    ascending=[True, False]
)

# ============================================================
# 6. SAVE FILTERED MARKER RESULTS
# ============================================================

FILTERED_FILE = os.path.join(
    OUTPUT_DIR,
    "filtered_markers_min10pct.csv"
)

filtered.to_csv(
    FILTERED_FILE,
    index=False
)

# ============================================================
# 7. SELECT TOP 20 MARKERS PER CLUSTER
# ============================================================

print("\nSelecting top 20 markers per cluster...")

top_markers = (
    filtered
    .sort_values(
        ["cluster", "logfoldchanges", "pvals_adj"],
        ascending=[True, False, True]
    )
    .groupby("cluster", group_keys=False)
    .head(TOP_N)
    .copy()
)

TOP_FILE = os.path.join(
    OUTPUT_DIR,
    "top20_markers_per_cluster_filtered.csv"
)

top_markers.to_csv(
    TOP_FILE,
    index=False
)

# ============================================================
# 8. CREATE CLUSTER-WISE SUMMARY
# ============================================================

clusters = sorted(
    markers["cluster"].unique(),
    key=lambda x: int(x)
)

summary = []

for cluster in clusters:

    original_count = len(
        markers[markers["cluster"] == cluster]
    )

    significant_count = len(
        markers[
            (markers["cluster"] == cluster) &
            (markers["pvals_adj"] < ADJUSTED_P_VALUE) &
            (markers["logfoldchanges"] > MIN_LOG_FOLD_CHANGE)
        ]
    )

    filtered_count = len(
        filtered[filtered["cluster"] == cluster]
    )

    top_count = len(
        top_markers[top_markers["cluster"] == cluster]
    )

    summary.append({
        "cluster": cluster,
        "total_ranked_features": original_count,
        "significant_positive_markers": significant_count,
        "markers_after_10pct_filter": filtered_count,
        "top_markers_exported": top_count
    })

summary_df = pd.DataFrame(summary)

SUMMARY_FILE = os.path.join(
    OUTPUT_DIR,
    "filtered_marker_summary.csv"
)

summary_df.to_csv(
    SUMMARY_FILE,
    index=False
)

# ============================================================
# 9. FINAL VALIDATION
# ============================================================

print("\nValidating filtered marker results...")

assert len(clusters) == 15

assert (
    filtered["pvals_adj"] < ADJUSTED_P_VALUE
).all()

assert (
    filtered["logfoldchanges"] > MIN_LOG_FOLD_CHANGE
).all()

assert (
    filtered["pct_expressed_cluster"] >= MIN_PERCENT_EXPRESSED
).all()

assert (
    top_markers.groupby("cluster").size() <= TOP_N
).all()

assert filtered["cluster"].nunique() == 15

# ============================================================
# 10. DISPLAY RESULTS
# ============================================================

print("\n" + "=" * 60)
print("MARKER FILTERING COMPLETED")
print("=" * 60)

print("\nOriginal ranked results:", len(markers))
print("Filtered marker results:", len(filtered))
print("Top markers exported:", len(top_markers))
print("Clusters analysed:", len(clusters))

print("\nCluster-wise summary:")
print(summary_df.to_string(index=False))

print("\nGenerated files:")
print("1.", FILTERED_FILE)
print("2.", TOP_FILE)
print("3.", SUMMARY_FILE)

print("\nAll validation checks passed.")
