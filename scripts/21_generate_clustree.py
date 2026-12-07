
from pathlib import Path
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from matplotlib.patches import FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib import cm
from matplotlib.colors import to_hex

# =====================================================
# 1. PATHS AND SETTINGS
# =====================================================

PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT / "data" / "processed" /
    "09_clustering" /
    "GSE243639_leiden_clustered.h5ad"
)

FIGURE_DIR = PROJECT / "results" / "figures" / "clustering"
REPORT_DIR = PROJECT / "results" / "reports" / "clustering"

FIGURE_DIR.mkdir(parents=True, exist_ok=True)
REPORT_DIR.mkdir(parents=True, exist_ok=True)

RESOLUTIONS = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7]

EDGE_THRESHOLD = 0.02
RANDOM_STATE = 42

# =====================================================
# 2. LOAD DATA
# =====================================================

print("\n--- LOADING CLUSTERED DATASET ---")

adata = sc.read_h5ad(INPUT)

print("Dataset dimensions:", adata.shape)

cluster_keys = [f"leiden_{r:.1f}" for r in RESOLUTIONS]

for key in cluster_keys:
    if key not in adata.obs.columns:
        raise KeyError(f"Missing clustering column: {key}")

# =====================================================
# 3. NODE INFORMATION
# =====================================================

nodes = []

for resolution, key in zip(RESOLUTIONS, cluster_keys):

    counts = adata.obs[key].astype(str).value_counts()

    for cluster, size in counts.items():
        nodes.append({
            "resolution": resolution,
            "cluster": str(cluster),
            "size": int(size)
        })

node_df = pd.DataFrame(nodes)

# =====================================================
# 4. EDGE INFORMATION
# =====================================================

edges = []

for i in range(len(RESOLUTIONS) - 1):

    source_resolution = RESOLUTIONS[i]
    target_resolution = RESOLUTIONS[i + 1]

    source_key = cluster_keys[i]
    target_key = cluster_keys[i + 1]

    source_labels = adata.obs[source_key].astype(str)
    target_labels = adata.obs[target_key].astype(str)

    overlap = pd.crosstab(source_labels, target_labels)

    source_sizes = source_labels.value_counts()
    target_sizes = target_labels.value_counts()

    for source_cluster in overlap.index:
        for target_cluster in overlap.columns:

            shared = int(overlap.loc[source_cluster, target_cluster])

            if shared == 0:
                continue

            in_prop = shared / int(target_sizes[target_cluster])
            out_prop = shared / int(source_sizes[source_cluster])

            edges.append({
                "source_resolution": source_resolution,
                "source_cluster": str(source_cluster),
                "target_resolution": target_resolution,
                "target_cluster": str(target_cluster),
                "shared_nuclei": shared,
                "in_prop": in_prop,
                "out_prop": out_prop
            })

edge_df = pd.DataFrame(edges)

node_df.to_csv(
    REPORT_DIR / "clustree_node_information.csv",
    index=False
)

edge_df.to_csv(
    REPORT_DIR / "clustree_edge_information.csv",
    index=False
)

# =====================================================
# 5. LINEAGE COLOURS
# =====================================================

print("\n--- ASSIGNING LINEAGE COLOURS ---")

palette = plt.get_cmap("tab20")

lineage_colours = {}

first_resolution = RESOLUTIONS[0]

first_clusters = sorted(
    node_df.loc[
        node_df["resolution"] == first_resolution,
        "cluster"
    ].tolist(),
    key=lambda x: int(x)
)

for i, cluster in enumerate(first_clusters):
    lineage_colours[(first_resolution, cluster)] = to_hex(
        palette(i % 20)
    )

# Each later cluster inherits the colour of its strongest parent.
for i in range(1, len(RESOLUTIONS)):

    resolution = RESOLUTIONS[i]
    previous_resolution = RESOLUTIONS[i - 1]

    current_nodes = node_df[
        node_df["resolution"] == resolution
    ]

    current_edges = edge_df[
        edge_df["target_resolution"] == resolution
    ]

    for _, node in current_nodes.iterrows():

        cluster = node["cluster"]

        incoming = current_edges[
            current_edges["target_cluster"] == cluster
        ]

        if incoming.empty:
            lineage_colours[(resolution, cluster)] = "#808080"
            continue

        dominant = incoming.sort_values(
            ["shared_nuclei", "in_prop"],
            ascending=False
        ).iloc[0]

        parent = (
            previous_resolution,
            dominant["source_cluster"]
        )

        lineage_colours[(resolution, cluster)] = (
            lineage_colours.get(parent, "#808080")
        )

# Save lineage colour assignments
colour_rows = []

for (resolution, cluster), colour in lineage_colours.items():
    colour_rows.append({
        "resolution": resolution,
        "cluster": cluster,
        "lineage_colour": colour
    })

pd.DataFrame(colour_rows).to_csv(
    REPORT_DIR / "clustree_lineage_colours.csv",
    index=False
)

# =====================================================
# 6. LINEAGE-BASED NODE POSITIONS
# =====================================================

print("\n--- CALCULATING LINEAGE-BASED POSITIONS ---")

positions = {}

# First column: arrange by cluster size.
first_nodes = node_df[
    node_df["resolution"] == first_resolution
].sort_values("size", ascending=False)

for rank, (_, node) in enumerate(first_nodes.iterrows()):

    y = (len(first_nodes) - 1) / 2 - rank

    positions[
        (first_resolution, node["cluster"])
    ] = (0, y)

# Later columns: calculate weighted parent-position averages.
for i in range(1, len(RESOLUTIONS)):

    resolution = RESOLUTIONS[i]
    previous_resolution = RESOLUTIONS[i - 1]

    current_nodes = node_df[
        node_df["resolution"] == resolution
    ].copy()

    current_edges = edge_df[
        edge_df["target_resolution"] == resolution
    ]

    barycentres = {}

    for _, node in current_nodes.iterrows():

        cluster = node["cluster"]

        incoming = current_edges[
            current_edges["target_cluster"] == cluster
        ]

        weighted_positions = []
        weights = []

        for _, edge in incoming.iterrows():

            parent_key = (
                previous_resolution,
                edge["source_cluster"]
            )

            if parent_key not in positions:
                continue

            parent_y = positions[parent_key][1]

            weighted_positions.append(parent_y)
            weights.append(edge["shared_nuclei"])

        if weights:
            barycentres[cluster] = np.average(
                weighted_positions,
                weights=weights
            )
        else:
            barycentres[cluster] = 0

    current_nodes["barycentre"] = (
        current_nodes["cluster"].map(barycentres)
    )

    current_nodes = current_nodes.sort_values(
        ["barycentre", "size"],
        ascending=[False, False]
    )

    for rank, (_, node) in enumerate(current_nodes.iterrows()):

        y = (len(current_nodes) - 1) / 2 - rank

        positions[
            (resolution, node["cluster"])
        ] = (i, y)

# =====================================================
# 7. DRAW CLUSTREE
# =====================================================

print("\n--- DRAWING IMPROVED CLUSTREE ---")

fig, ax = plt.subplots(figsize=(23, 15))

# Draw edges
for _, edge in edge_df.iterrows():

    if edge["in_prop"] < EDGE_THRESHOLD:
        continue

    source_key = (
        edge["source_resolution"],
        edge["source_cluster"]
    )

    target_key = (
        edge["target_resolution"],
        edge["target_cluster"]
    )

    x1, y1 = positions[source_key]
    x2, y2 = positions[target_key]

    proportion = edge["in_prop"]

    source_colour = lineage_colours[source_key]

    arrow = FancyArrowPatch(
        (x1 + 0.07, y1),
        (x2 - 0.07, y2),
        arrowstyle="-|>",
        mutation_scale=11,
        linewidth=0.5 + 4.5 * proportion,
        color=source_colour,
        alpha=0.65,
        connectionstyle="arc3,rad=0.04",
        zorder=1
    )

    ax.add_patch(arrow)

# Draw nodes
for _, node in node_df.iterrows():

    resolution = node["resolution"]
    cluster = node["cluster"]
    size = node["size"]

    x, y = positions[(resolution, cluster)]

    node_size = 35 + np.sqrt(size) * 5

    ax.scatter(
        x,
        y,
        s=node_size,
        color=lineage_colours[(resolution, cluster)],
        edgecolors="black",
        linewidths=0.6,
        zorder=3
    )

    ax.text(
        x,
        y,
        cluster,
        ha="center",
        va="center",
        fontsize=7,
        color="black",
        zorder=4
    )

# =====================================================
# 8. LEGENDS
# =====================================================

# Node size legend
size_values = [100, 1000, 10000, 40000]

size_handles = []

for value in size_values:

    marker_size = 35 + np.sqrt(value) * 5

    size_handles.append(
        ax.scatter(
            [],
            [],
            s=marker_size,
            color="lightgrey",
            edgecolors="black",
            label=f"{value:,} nuclei"
        )
    )

legend_size = ax.legend(
    handles=size_handles,
    title="Cluster size",
    loc="upper left",
    bbox_to_anchor=(1.01, 1.0),
    frameon=True
)

ax.add_artist(legend_size)

# Edge proportion legend
edge_values = [0.25, 0.50, 0.75, 1.00]

edge_handles = []

for value in edge_values:

    edge_handles.append(
        Line2D(
            [0],
            [0],
            color="#7251A5",
            linewidth=0.5 + 4.5 * value,
            label=f"{value:.2f}"
        )
    )

ax.legend(
    handles=edge_handles,
    title="Proportion of destination cluster",
    loc="upper left",
    bbox_to_anchor=(1.01, 0.55),
    frameon=True
)

# =====================================================
# 9. FORMATTING
# =====================================================

ax.set_xticks(range(len(RESOLUTIONS)))

ax.set_xticklabels(
    [str(r) for r in RESOLUTIONS],
    fontsize=12
)

ax.set_xlabel("Leiden resolution", fontsize=14)
ax.set_ylabel("Cluster position by lineage", fontsize=12)

ax.set_title(
    "Clustree: Cluster Relationships Across Leiden Resolutions",
    fontsize=17,
    pad=18
)

ax.set_xlim(-0.4, len(RESOLUTIONS) - 0.6)
ax.set_yticks([])

ax.grid(
    axis="x",
    linestyle="--",
    alpha=0.3
)

for spine in ["top", "right", "left"]:
    ax.spines[spine].set_visible(False)

plt.tight_layout()

# =====================================================
# 10. SAVE FIGURE
# =====================================================

output = FIGURE_DIR / "04_Clustree_improved.png"

plt.savefig(
    output,
    dpi=300,
    bbox_inches="tight"
)

plt.close()

print("\n--- CLUSTREE COMPLETED ---")
print("Nodes:", len(node_df))
print("Observed edges:", len(edge_df))
print(
    "Displayed edges:",
    int((edge_df["in_prop"] >= EDGE_THRESHOLD).sum())
)
print("Figure:", output)
print("Lineage colours:", REPORT_DIR / "clustree_lineage_colours.csv")

print("\nOriginal clustering assignments remain unchanged.")
print("No UMAP or marker-gene analysis performed.")
