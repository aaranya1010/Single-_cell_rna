import pandas as pd
from pathlib import Path

input_file = Path(
    "results/reports/corrected_gene_classification.csv"
)

df = pd.read_csv(input_file)

columns = [
    "gene_id",
    "input_gene_symbol",
    "ensembl_gene_symbol",
    "gene_biotype",
    "description",
    "chromosome"
]

categories = [
    "Cytosolic ribosomal protein",
    "Mitochondrial ribosomal protein",
    "Mitochondrial protein-coding gene"
]

for category in categories:
    print(f"\n{'=' * 80}")
    print(category)
    print("=" * 80)

    subset = df[df["review_category"] == category]
    print(subset[columns].to_string(index=False))

print("\nRNA-RELATED BIOTYPES")
print("=" * 80)

rna = df[
    df["gene_biotype"].astype(str).str.contains(
        "rna", case=False, na=False
    )
]

print(rna[columns].to_string(index=False))

print("\nMITOCHONDRIAL RNA SYMBOLS")
print("=" * 80)

mt_rna = df[
    df["input_gene_symbol"].astype(str).str.match(
        r"^MT-RNR", case=False, na=False
    )
]

print(mt_rna[columns].to_string(index=False))

print("\nInspection completed. No data modified.")