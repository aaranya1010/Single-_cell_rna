import pandas as pd
from pathlib import Path

source = Path(
    "results/reports/corrected_gene_classification.csv"
)

output = Path(
    "results/reports/final_gene_review.csv"
)

df = pd.read_csv(source)

# Exclude non-structural ribosomal candidates
df.loc[
    df["input_gene_symbol"].eq("RPS19BP1"),
    "review_decision"
] = "Retain, not a structural ribosomal protein"

# Exclude ambiguous fusion annotation
df.loc[
    df["input_gene_symbol"].eq("AC092647.5"),
    "review_decision"
] = "Retain, ambiguous annotation requiring review"

# Count revised categories
cyto = (
    df["review_decision"]
    == "Candidate for ribosomal gene removal"
)

mito_ribo = (
    df["review_decision"]
    == "Candidate for mitochondrial ribosomal gene removal"
)

mito = (
    df["review_decision"]
    == "Candidate for mitochondrial gene removal"
)

print("FINAL REVIEW COUNTS")
print("Cytosolic ribosomal candidates:", int(cyto.sum()))
print("Mitochondrial ribosomal candidates:", int(mito_ribo.sum()))
print("Mitochondrial protein-coding candidates:", int(mito.sum()))
print("Total candidates:", int(cyto.sum() + mito_ribo.sum() + mito.sum()))

df.to_csv(output, index=False)

print("\nSaved:", output)
print("No genes or nuclei removed.")