import pandas as pd

path = "results/reports/scrublet_cell_predictions.csv"
df = pd.read_csv(path)

samples = [
    "GSM7792142_s_0131",
    "GSM7792144_s_0147",
    "GSM7792148_s_0154"
]

print("AVAILABLE COLUMNS:")
print(df.columns.tolist())

for sample in samples:
    sub = df[df["sample_id"] == sample].copy()

    print(f"\n--- {sample} ---")

    score_col = next(
        (c for c in sub.columns if "score" in c.lower()),
        None
    )

    if score_col is None:
        print("No score column found.")
        continue

    print(sub[score_col].describe(
        percentiles=[0.90, 0.95, 0.99, 0.995, 0.999]
    ))

    print("\nHighest 15 scores:")
    print(sub.nlargest(15, score_col).to_string(index=False))
