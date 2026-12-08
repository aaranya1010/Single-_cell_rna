
import pandas as pd

path = "results/reports/marker_genes/filtered_markers_min10pct.csv"

df = pd.read_csv(path)

print("\nDataset dimensions:", df.shape)

print("\nColumn names:")
print(df.columns.tolist())

print("\nFirst five rows:")
print(df.head().to_string())

print("\nMarkers per cluster:")
print(df.groupby("group").size() if "group" in df.columns
      else "Cluster column not identified.")
