from pathlib import Path
from datetime import datetime, timezone
import json
import time
import requests
import pandas as pd
import scanpy as sc

# --------------------------------------------------
# PATHS
# --------------------------------------------------

ROOT = Path(__file__).resolve().parents[1]

INPUT_H5AD = ROOT / "data/processed/01_baseline/GSE243639_baseline.h5ad"
CLASSIFICATION_CSV = ROOT / "results/reports/gene_classification_report.csv"

OUTPUT_CSV = ROOT / "results/reports/ensembl_validated_gene_annotations.csv"
OUTPUT_SUMMARY = ROOT / "results/reports/ensembl_annotation_summary.csv"
OUTPUT_METADATA = ROOT / "results/reports/ensembl_annotation_metadata.json"

ENSEMBL_URL = "https://rest.ensembl.org/lookup/id"
ENSEMBL_INFO_URL = "https://rest.ensembl.org/info/data"

BATCH_SIZE = 500
MAX_RETRIES = 5

# --------------------------------------------------
# CHECK INPUTS
# --------------------------------------------------

for path in [INPUT_H5AD, CLASSIFICATION_CSV]:
    if not path.exists():
        raise FileNotFoundError(f"Required input not found: {path}")

OUTPUT_CSV.parent.mkdir(parents=True, exist_ok=True)

print("Loading baseline AnnData...")
adata = sc.read_h5ad(INPUT_H5AD)

print(f"Nuclei: {adata.n_obs:,}")
print(f"Genes: {adata.n_vars:,}")

if "gene_symbols" not in adata.var.columns:
    raise ValueError("gene_symbols column is missing from baseline AnnData.")

if "gene_id" in adata.var.columns:
    gene_ids = adata.var["gene_id"].astype(str)
else:
    gene_ids = pd.Series(adata.var_names.astype(str), index=adata.var_names)

# Remove Ensembl version suffixes for API lookup.
# Preserve original IDs separately for matching.
original_ids = gene_ids.astype(str)
lookup_ids = original_ids.str.replace(r"\.\d+$", "", regex=True)

unique_ids = sorted(set(lookup_ids))

print(f"Unique Ensembl IDs: {len(unique_ids):,}")

# --------------------------------------------------
# GET ENSEMBL RELEASE INFORMATION
# --------------------------------------------------

session = requests.Session()
session.headers.update({
    "Content-Type": "application/json",
    "Accept": "application/json",
    "User-Agent": "GSE243639-research-QC/1.0"
})

print("\nChecking Ensembl service and release...")

release_response = session.get(ENSEMBL_INFO_URL, timeout=30)
release_response.raise_for_status()

release_data = release_response.json()

print("Ensembl release information retrieved.")

# --------------------------------------------------
# BATCH LOOKUP
# --------------------------------------------------

annotations = {}

total_batches = (len(unique_ids) + BATCH_SIZE - 1) // BATCH_SIZE

for batch_number, start in enumerate(
    range(0, len(unique_ids), BATCH_SIZE), start=1
):
    batch = unique_ids[start:start + BATCH_SIZE]

    print(
        f"\nProcessing batch {batch_number}/{total_batches} "
        f"({len(batch)} IDs)"
    )

    payload = {"ids": batch}

    for attempt in range(1, MAX_RETRIES + 1):
        try:
            response = session.post(
                ENSEMBL_URL,
                json=payload,
                timeout=120
            )

            if response.status_code == 429 or response.status_code >= 500:
                wait_time = min(10 * attempt, 60)
                print(f"Server busy. Waiting {wait_time} seconds.")
                time.sleep(wait_time)
                continue

            response.raise_for_status()

            batch_result = response.json()
            annotations.update(batch_result)
            break

        except requests.RequestException as error:
            if attempt == MAX_RETRIES:
                raise RuntimeError(
                    f"Ensembl lookup failed on batch {batch_number}: {error}"
                )

            wait_time = min(5 * attempt, 30)
            print(f"Request failed. Retrying in {wait_time} seconds.")
            time.sleep(wait_time)

    time.sleep(0.2)

print("\nEnsembl lookup completed.")

# --------------------------------------------------
# BUILD ANNOTATION TABLE
# --------------------------------------------------

gene_symbols = adata.var["gene_symbols"].astype(str).tolist()

rows = []

for original_id, lookup_id, symbol in zip(
    original_ids.tolist(),
    lookup_ids.tolist(),
    gene_symbols
):
    record = annotations.get(lookup_id)

    if record is None:
        rows.append({
            "gene_id": original_id,
            "lookup_id": lookup_id,
            "input_gene_symbol": symbol,
            "ensembl_gene_symbol": None,
            "gene_biotype": None,
            "description": None,
            "chromosome": None,
            "annotation_status": "Unmapped",
            "validated_category": "Unmapped or review",
            "decision": "Do not remove"
        })
        continue

    ensembl_symbol = record.get("display_name")
    biotype = record.get("biotype")
    description = record.get("description") or ""
    chromosome = str(record.get("seq_region_name", ""))

    description_lower = description.lower()
    biotype_lower = str(biotype).lower()

    category = "Other"
    decision = "Retain"

    # --------------------------------------------------
    # CONSERVATIVE CLASSIFICATION
    # --------------------------------------------------

    if "rrna" in biotype_lower:
        if chromosome.upper() == "MT" or biotype_lower.startswith("mt_"):
            category = "Mitochondrial rRNA"
            decision = "Review for removal"
        else:
            category = "Other rRNA"
            decision = "Review for removal"

    elif (
        biotype_lower == "protein_coding"
        and chromosome.upper() == "MT"
    ):
        category = "Mitochondrial protein-coding gene"
        decision = "Review for removal"

    elif (
        biotype_lower == "protein_coding"
        and "ribosomal protein" in description_lower
    ):
        if "mitochondrial" in description_lower:
            category = "Mitochondrial ribosomal protein"
        else:
            category = "Cytosolic ribosomal protein"

        decision = "Review for removal"

    elif "pseudogene" in biotype_lower:
        category = "Pseudogene"
        decision = "Retain pending review"

    elif biotype is None:
        category = "Unmapped or review"
        decision = "Do not remove"

    rows.append({
        "gene_id": original_id,
        "lookup_id": lookup_id,
        "input_gene_symbol": symbol,
        "ensembl_gene_symbol": ensembl_symbol,
        "gene_biotype": biotype,
        "description": description,
        "chromosome": chromosome,
        "annotation_status": "Mapped",
        "validated_category": category,
        "decision": decision
    })

result = pd.DataFrame(rows)

# --------------------------------------------------
# COMPARE WITH ORIGINAL CLASSIFICATION
# --------------------------------------------------

old_report = pd.read_csv(CLASSIFICATION_CSV)

result = result.merge(
    old_report[["gene_id", "category", "decision"]].rename(
        columns={
            "category": "previous_heuristic_category",
            "decision": "previous_heuristic_decision"
        }
    ),
    on="gene_id",
    how="left"
)

# --------------------------------------------------
# SAVE REPORTS
# --------------------------------------------------

result.to_csv(OUTPUT_CSV, index=False)

summary = (
    result.groupby(
        ["validated_category", "decision"],
        dropna=False
    )
    .size()
    .reset_index(name="gene_count")
)

summary.to_csv(OUTPUT_SUMMARY, index=False)

metadata = {
    "project": "GSE243639",
    "species": "Homo sapiens",
    "annotation_source": "Ensembl REST API",
    "lookup_endpoint": ENSEMBL_URL,
    "retrieval_date_utc": datetime.now(timezone.utc).isoformat(),
    "ensembl_release_information": release_data,
    "input_file": str(INPUT_H5AD),
    "total_nuclei": int(adata.n_obs),
    "total_genes": int(adata.n_vars),
    "unique_ensembl_ids_queried": len(unique_ids),
    "mapped_ids": int(result["annotation_status"].eq("Mapped").sum()),
    "unmapped_ids": int(result["annotation_status"].eq("Unmapped").sum()),
    "genes_removed": 0,
    "nuclei_removed": 0
}

with open(OUTPUT_METADATA, "w", encoding="utf-8") as file:
    json.dump(metadata, file, indent=4)

# --------------------------------------------------
# FINAL CHECKS
# --------------------------------------------------

print("\n========== VALIDATION SUMMARY ==========")

print(f"Total genes: {len(result):,}")
print(
    "Mapped genes:",
    result["annotation_status"].eq("Mapped").sum()
)
print(
    "Unmapped genes:",
    result["annotation_status"].eq("Unmapped").sum()
)

print("\nCategory counts:")
print(summary.to_string(index=False))

print("\nOutput files:")
print(OUTPUT_CSV)
print(OUTPUT_SUMMARY)
print(OUTPUT_METADATA)

print("\nNo genes or nuclei were removed.")
print("Baseline AnnData remains unchanged.")