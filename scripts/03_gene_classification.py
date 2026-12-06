
from pathlib import Path
import scanpy as sc
import pandas as pd
import re

# ============================================================
# 1. PROJECT PATHS
# ============================================================

PROJECT = Path(__file__).resolve().parents[1]

INPUT = (
    PROJECT / "data" / "processed" / "01_baseline"
    / "GSE243639_baseline.h5ad"
)

OUTPUT = (
    PROJECT / "results" / "reports"
    / "gene_classification_report.csv"
)

OUTPUT.parent.mkdir(parents=True, exist_ok=True)


# ============================================================
# 2. LOAD BASELINE DATASET
# ============================================================

print("\nLoading baseline AnnData...")

adata = sc.read_h5ad(INPUT)

if "gene_symbols" not in adata.var.columns:
    raise ValueError("Gene symbols are missing.")

symbols = (
    adata.var["gene_symbols"]
    .fillna("")
    .astype(str)
    .str.strip()
    .str.upper()
)


# ============================================================
# 3. DEFINE GENE CLASSIFICATION RULES
# ============================================================

# Known unrelated RPS-prefixed kinase genes
kinase_pattern = re.compile(
    r"^RPS6K(A|B|C|L)"
)

# Ambiguous fusion, antisense and readthrough symbols
ambiguous_pattern = re.compile(
    r"-AS\d*$|-[A-Z0-9]+$"
)

# Candidate gene classes
records = []

for gene_id, symbol in zip(adata.var_names, symbols):

    category = "Other"
    decision = "Retain"
    reason = "No matching removal category"

    if not symbol:
        category = "Unclassified"
        reason = "Missing gene symbol"

    elif symbol.startswith("MT-"):

        category = "Mitochondrial gene"
        decision = "Review for removal"
        reason = "Mitochondrial gene symbol"

    elif symbol in ["MT-RNR1", "MT-RNR2"]:

        category = "Mitochondrial rRNA"
        decision = "Review for removal"
        reason = "Mitochondrial ribosomal RNA"

    elif symbol.startswith(("MRPL", "MRPS")):

        if ambiguous_pattern.search(symbol):
            category = "Ambiguous mitochondrial ribosomal candidate"
            reason = "Antisense, fusion or readthrough symbol"
        else:
            category = "Mitochondrial ribosomal protein candidate"
            reason = "MRPL/MRPS symbol"

        decision = "Review for removal"

    elif symbol.startswith(("RPL", "RPS")):

        if kinase_pattern.match(symbol):
            category = "Excluded kinase"
            decision = "Retain"
            reason = "RPS6K family kinase, not a ribosomal protein"

        elif ambiguous_pattern.search(symbol):
            category = "Ambiguous cytosolic ribosomal candidate"
            decision = "Review manually"
            reason = "Antisense, fusion or readthrough symbol"

        else:
            category = "Cytosolic ribosomal protein candidate"
            decision = "Review for removal"
            reason = "RPL/RPS symbol"

    elif "RNR" in symbol or "RRNA" in symbol:
        category = "Other rRNA candidate"
        decision = "Review manually"
        reason = "RNA-related gene symbol"

    records.append({
        "gene_id": gene_id,
        "gene_symbol": symbol,
        "category": category,
        "decision": decision,
        "reason": reason
    })


# ============================================================
# 4. CREATE CLASSIFICATION REPORT
# ============================================================

report = pd.DataFrame(records)

report.to_csv(OUTPUT, index=False)

print("\nGene classification completed.")

print("\nCategory counts:")
print(report["category"].value_counts().to_string())

print("\nDecision counts:")
print(report["decision"].value_counts().to_string())


# ============================================================
# 5. DISPLAY IMPORTANT GENE GROUPS
# ============================================================

for category in [
    "Mitochondrial gene",
    "Mitochondrial ribosomal protein candidate",
    "Mitochondrial rRNA",
    "Cytosolic ribosomal protein candidate",
    "Ambiguous cytosolic ribosomal candidate",
    "Ambiguous mitochondrial ribosomal candidate",
    "Excluded kinase",
    "Other rRNA candidate"
]:

    subset = report[
        report["category"] == category
    ]

    print(f"\n{category}: {len(subset)}")

    if not subset.empty:
        print(
            ", ".join(subset["gene_symbol"].tolist())
        )


# ============================================================
# 6. FINAL VERIFICATION
# ============================================================

print("\n" + "=" * 55)
print("GENE CLASSIFICATION REPORT COMPLETE")
print("=" * 55)

print("Total genes inspected:", len(report))
print("Nuclei:", adata.n_obs)
print("Genes:", adata.n_vars)
print("Report:", OUTPUT)

print("\nNo genes were removed.")
print("No nuclei were removed.")
