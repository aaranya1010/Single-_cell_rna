from pathlib import Path
import pandas as pd

input_file = Path(
    "results/reports/ensembl_validated_gene_annotations.csv"
)

output_file = Path(
    "results/reports/corrected_gene_classification.csv"
)

df = pd.read_csv(input_file)

df["review_category"] = df["validated_category"]
df["review_decision"] = "Retain pending review"

description = df["description"].fillna("").str.lower()
biotype = df["gene_biotype"].fillna("").str.lower()

# Exclude S6 kinase-related genes from structural ribosomal proteins
kinase_mask = (
    df["validated_category"].eq("Cytosolic ribosomal protein")
    & description.str.contains("kinase", regex=False)
)

df.loc[kinase_mask, "review_category"] = "Ribosomal kinase, not structural ribosomal protein"
df.loc[kinase_mask, "review_decision"] = "Retain"

# Structural cytosolic ribosomal proteins
cyto_mask = (
    df["validated_category"].eq("Cytosolic ribosomal protein")
    & ~kinase_mask
)

df.loc[cyto_mask, "review_decision"] = "Candidate for ribosomal gene removal"

# Mitochondrial ribosomal proteins
mito_ribo_mask = df["validated_category"].eq(
    "Mitochondrial ribosomal protein"
)

df.loc[mito_ribo_mask, "review_decision"] = (
    "Candidate for mitochondrial ribosomal gene removal"
)

# Mitochondrial protein-coding genes
mito_mask = df["validated_category"].eq(
    "Mitochondrial protein-coding gene"
)

df.loc[mito_mask, "review_decision"] = (
    "Candidate for mitochondrial gene removal"
)

# Keep unmapped genes for manual review
unmapped_mask = df["validated_category"].eq("Unmapped or review")

df.loc[unmapped_mask, "review_decision"] = "Retain, manual review required"

# Identify any explicitly annotated rRNA biotypes
rrna_mask = biotype.str.contains("rrna", regex=False)

df.loc[rrna_mask, "review_category"] = "rRNA"
df.loc[rrna_mask, "review_decision"] = "Candidate for rRNA removal"

df.to_csv(output_file, index=False)

print("\nCORRECTED CLASSIFICATION")
print(df["review_category"].value_counts().to_string())

print("\nREVIEW DECISIONS")
print(df["review_decision"].value_counts().to_string())

print("\nKINASE GENES EXCLUDED FROM STRUCTURAL RIBOSOMAL CATEGORY")
print(
    df.loc[kinase_mask, ["gene_id", "input_gene_symbol", "description"]]
    .to_string(index=False)
)

print(f"\nSaved report: {output_file}")
print("\nNo genes or nuclei were removed.")