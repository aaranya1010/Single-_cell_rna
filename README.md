# GSE243639 Single-Nucleus RNA-seq Preprocessing and Quality Control Pipeline

A reproducible Python/Scanpy preprocessing pipeline for the **GSE243639** human substantia nigra single-nucleus RNA sequencing (snRNA-seq) dataset, covering raw 10x Genomics matrix assembly, baseline quality control (QC), Ensembl REST API gene annotation validation, manual gene review, sample-wise MAD cell-level QC, mitochondrial and ribosomal gene removal, per-sample Scrublet doublet detection and removal, corrected pre/post-QC comparison, and automated 9-check final validation.

> [!NOTE]
> **Current Pipeline Status:** All 17 preprocessing and validation scripts (`scripts/01_convert_to_anndata.py` through `scripts/17_final_validation.py`) have completed, and the locally generated final preprocessed dataset (`data/processed/06_doublets_removed/GSE243639_doublets_removed.h5ad`, `144,833` nuclei × `33,359` genes) passed **9/9** validation checks. Raw and processed data files are not included in this repository; see [Dataset Information](#4-dataset-information-gse243639) to recreate the inputs. Downstream normalization, HVG selection, PCA, UMAP, clustering, and differential expression analysis have **not** yet been initiated.

---

## Table of Contents

- [1. Project Overview](#1-project-overview)
- [2. Scientific Background and Research Context](#2-scientific-background-and-research-context)
- [3. Project Objectives](#3-project-objectives)
- [4. Dataset Information (GSE243639)](#4-dataset-information-gse243639)
- [5. Repository Structure](#5-repository-structure)
- [6. Software and Dependencies](#6-software-and-dependencies)
- [7. Computational Environment and Setup](#7-computational-environment-and-setup)
- [8. Complete Preprocessing Workflow](#8-complete-preprocessing-workflow)
- [9. Workflow Diagram](#9-workflow-diagram)
- [10. Execution Commands](#10-execution-commands)
- [11. Processing-Stage Dimensions](#11-processing-stage-dimensions)
- [12. Quality-Control Results](#12-quality-control-results)
- [13. Gene Annotation and Filtering Methodology](#13-gene-annotation-and-filtering-methodology)
- [14. Scrublet Methodology](#14-scrublet-methodology)
- [15. Final Validation Results](#15-final-validation-results)
- [16. Reproducibility Practices](#16-reproducibility-practices)
- [17. Current Project Status](#17-current-project-status)
- [18. Future Work](#18-future-work)
- [References](#references)

---

## 1. Project Overview

This repository implements an end-to-end, non-destructive, stage-isolated preprocessing pipeline for **GSE243639**. Each processing stage reads an immutable `.h5ad` snapshot from the preceding stage, applies a single well-defined transformation or audit, exports structured CSV/JSON reports and high-resolution figures, and writes a new `.h5ad` checkpoint without mutating upstream files.

Full scientific documentation—including equations, per-sample tables, and all 39 embedded project figures—is provided in [`docs/COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.pdf`](docs/COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.pdf) (editable source: [`docs/COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.docx`](docs/COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.docx)).

---

## 2. Scientific Background and Research Context

Single-nucleus RNA sequencing (snRNA-seq) enables transcriptomic profiling of frozen post-mortem human brain tissue where intact whole-cell dissociation is impractical. In Parkinson's disease (PD) research, snRNA-seq of the substantia nigra pars compacta (SNpc) captures vulnerable dopaminergic neurons alongside astrocytes, microglia, oligodendrocytes, oligodendrocyte precursor cells, and endothelial cells.

Because nuclear isolation shears away most cytoplasm while exposing nuclei to ambient RNA, empty droplets, damaged/lysed nuclei, and multiplet encapsulation, rigorous quality control is essential before downstream dimensionality reduction and biological inference:
- **Ambient and damaged-nucleus contamination** manifests as elevated mitochondrial (`MT-`) or ribosomal protein transcript fractions.
- **Unannotated or misclassified gene symbols** can cause naive prefix filters (`RPL*`/`RPS*`) to inadvertently remove non-structural genes such as `RPS6K*` kinases or `RPS19BP1`.
- **Multiplets (doublets)** arise when two or more nuclei are co-encapsulated in a single 10x droplet, creating artificial hybrid transcriptomes.

---

## 3. Project Objectives

1. Assemble all **29** raw 10x Genomics sample matrices from GSE243639 into a unified, verified `AnnData` object with raw integer UMI counts preserved.
2. Compute baseline nucleus-level QC metrics (`n_genes_by_counts`, `total_counts`, `pct_counts_mt`, `pct_counts_ribo`).
3. Validate all **33,538** Ensembl gene IDs against the **Ensembl REST API** (Release 116) and perform manual curation to separate true structural ribosomal and mitochondrial genes from kinases, binding proteins, and ambiguous readthrough/fusion loci.
4. Apply sample-wise **5 MAD** cell-level QC filtering using the curated ribosomal and mitochondrial gene sets.
5. Remove verified mitochondrial protein-coding genes (**13** genes) and curated ribosomal protein genes (**166** genes: 89 cytosolic + 77 mitochondrial).
6. Run per-sample **Scrublet** computational doublet scoring and exclude predicted doublets.
7. Quantify pre- versus post-preprocessing QC shifts (including a corrected baseline ribosomal metric) and pass automated final validation.

---

## 4. Dataset Information (GSE243639)

| Attribute | Verified Value |
| :--- | :--- |
| **GEO Accession** | [`GSE243639`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243639) |
| **Associated Publication** | Martirosyan et al. (2024), *Molecular Neurodegeneration* 19:7 ([DOI: 10.1186/s13024-023-00699-0](https://doi.org/10.1186/s13024-023-00699-0)) |
| **Organism** | *Homo sapiens* |
| **Tissue / Assay** | Post-mortem human substantia nigra pars compacta (SNpc) snRNA-seq |
| **Cohort Composition** | 29 samples (`GSM7792123_s_0096` through `GSM7792151_s_0165`; 15 PD, 14 control per GEO/publication) |
| **Platform** | 10x Genomics Chromium; Illumina NovaSeq 6000 (`GPL24676`) |
| **Raw Input Files** | Download `GSE243639_RAW.tar` from GEO and extract its 87 `.gz` files (`29` samples × 3 files: `_barcodes.tsv.gz`, `_features.tsv.gz`, `_matrix.mtx.gz`) into `data/raw/GSE243639/`; data files are not tracked in this repository |
| **Raw Verification** | Locally generated `data/metadata/sample_file_verification.csv` (29/29 samples verified `True` for Matrix, Features, Barcodes); data files are not tracked in this repository |
| **Baseline Dimensions** | `173,197` nuclei × `33,538` genes |
| **Final Preprocessed Dimensions** | `144,833` nuclei × `33,359` genes |

---

## 5. Repository Structure

```text
GSE243639_Fresh_Start/
├── README.md
├── requirements.txt
├── data/                                     # Local-only; excluded from Git
│   ├── raw/GSE243639/                        # Download and extract GEO inputs here
│   ├── metadata/                              # Generated verification reports
│   ├── converted/                             # Generated AnnData files
│   └── processed/                             # Generated pipeline checkpoints
├── docs/
│   ├── COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.pdf
│   └── COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.docx
├── results/
│   ├── figures/
│   │   ├── before/                          # 4 baseline/before-QC violin figures
│   │   ├── after/                           # 2 post-QC/final violin figures
│   │   ├── comparison/                      # 4 baseline vs. final comparison figures
│   │   └── scrublet_*.png                   # 29 per-sample Scrublet score histograms
│   └── reports/                             # 23 CSV and 2 JSON audit/summary reports
└── scripts/
    ├── 01_convert_to_anndata.py
    ├── 02_baseline_qc.py
    ├── 03_gene_classification.py
    ├── 04_validate_ensembl_annotations.py
    ├── 05_correct_gene_classification.py
    ├── 06_inspect_gene_candidates.py
    ├── 07_finalize_gene_review.py
    ├── 08_cell_level_qc.py
    ├── 09_remove_mitochondrial_genes.py
    ├── 10_remove_ribosomal_genes.py
    ├── 11_run_scrublet.py
    ├── 12_inspect_scrublet_scores.py
    ├── 13_remove_predicted_doublets.py
    ├── 14_final_qc_comparison.py
    ├── 15_correct_baseline_ribo_metric.py
    ├── 16_regenerate_final_comparison.py
    └── 17_final_validation.py
```

---

## 6. Software and Dependencies

Core dependencies in `requirements.txt`: `numpy`, `pandas`, `scipy`, `scikit-learn`, `matplotlib`, `seaborn`, `biopython`, `jupyter`, `requests`, `openpyxl`.

Verified runtime versions in the local `.venv` (not included in this repository):

| Package | Version |
| :--- | :--- |
| Python | `3.12.10` (`MSC v.1943 64 bit (AMD64)`, Windows 11) |
| `scanpy` | `1.12.6` |
| `anndata` | `0.13.4` |
| `scrublet` | `0.2.3` |
| `numpy` | `2.5.5` |
| `pandas` | `3.1.2` |
| `scipy` | `1.18.1` |
| `matplotlib` | `3.11.2` |
| `seaborn` | `0.13.2` |
| `requests` | `2.34.2` |

---

## 7. Computational Environment and Setup

```powershell
# Navigate to the repository directory
Set-Location C:\path\to\GSE243639_Fresh_Start

# Create and activate virtual environment (if setting up fresh)
python -m venv .venv
.\.venv\Scripts\Activate.ps1

# Install dependencies
pip install -r requirements.txt
pip install scanpy anndata scrublet
```

---

## 8. Complete Preprocessing Workflow

1. **AnnData Construction (`01_convert_to_anndata.py`):** Loads all 29 10x Genomics matrix trios, transposes `genes × barcodes` to `nuclei × genes`, prefixes barcodes with `{sample_id}_`, and concatenates into `GSE243639_combined.h5ad`.
2. **Baseline QC (`02_baseline_qc.py`):** Verifies identical feature tables across all 29 feature files, restores `gene_symbols` and `feature_type`, computes baseline `n_genes_by_counts`, `total_counts`, `pct_counts_mt` (13 `MT-` genes), and provisional `pct_counts_ribo` (`RPL`/`RPS` prefixes), and generates baseline violin plots and CSV summaries.
3. **Gene Classification & Ensembl Validation (`03`–`07`):** Applies regex heuristics (`03`), queries the Ensembl REST API `lookup/id` endpoint across all 33,538 Ensembl IDs (`04`), excludes `RPS6K*` kinases and `SGK494` (`05`), inspects candidates (`06`), and excludes `RPS19BP1` and `AC092647.5` (`07`) to finalize `13` mitochondrial and `166` ribosomal removal candidates.
4. **Cell-Level QC (`08_cell_level_qc.py`):** Recomputes `pct_counts_ribo` using the 166 curated ribosomal genes, applies sample-wise `total_counts >= 200` and 5 MAD filtering, removing `24,246` nuclei and retaining `148,951` nuclei.
5. **Mitochondrial Gene Removal (`09_remove_mitochondrial_genes.py`):** Removes the 13 verified `MT-` protein-coding genes (`33,538 -> 33,525` genes).
6. **Ribosomal Gene Removal (`10_remove_ribosomal_genes.py`):** Removes the 166 curated ribosomal genes (89 cytosolic + 77 mitochondrial; `33,525 -> 33,359` genes).
7. **Scrublet Doublet Detection & Inspection (`11_run_scrublet.py`, `12_inspect_scrublet_scores.py`):** Runs Scrublet per sample (`expected_doublet_rate=0.06`, `sim_doublet_ratio=2.0`, `min_counts=2`, `min_cells=3`, `min_gene_variability_pctl=85`, `n_prin_comps=30`), scoring all `148,951` nuclei and generating 29 histograms.
8. **Doublet Removal (`13_remove_predicted_doublets.py`):** Removes `4,118` computationally predicted doublets (`2.76%`), retaining `144,833` predicted singlets.
9. **Final QC Comparison & Ribosomal Metric Harmonization (`14`–`16`):** Generates final and baseline-vs-final violin plots, recomputes baseline `pct_counts_ribo_reviewed` over the exact 166 curated ribosomal genes for apples-to-apples comparison (`15`), and regenerates corrected comparison plots (`16`).
10. **Final Validation (`17_final_validation.py`):** Executes 9 automated integrity checks on `GSE243639_doublets_removed.h5ad` and writes `final_validation_report.json`.

---

## 9. Workflow Diagram

```mermaid
flowchart TD
    A["Raw 10x Matrices (29 Samples, 87 .gz files)<br/>data/raw/GSE243639/"] --> B["01. Convert to AnnData<br/>scripts/01_convert_to_anndata.py<br/>173,197 x 33,538"]
    B --> C["02. Baseline QC<br/>scripts/02_baseline_qc.py<br/>173,197 x 33,538"]
    C --> D["03-07. Gene Classification, Ensembl REST API (Rel. 116) & Manual Review<br/>13 MT + 166 Ribo curated"]
    C --> E["08. Sample-wise Cell-Level QC (5 MAD + min 200 counts)<br/>scripts/08_cell_level_qc.py<br/>148,951 x 33,538 (-24,246 nuclei)"]
    D --> E
    E --> F["09. Mitochondrial Gene Removal<br/>scripts/09_remove_mitochondrial_genes.py<br/>148,951 x 33,525 (-13 genes)"]
    F --> G["10. Ribosomal Gene Removal<br/>scripts/10_remove_ribosomal_genes.py<br/>148,951 x 33,359 (-166 genes)"]
    G --> H["11-12. Per-Sample Scrublet Scoring & Inspection<br/>scripts/11_run_scrublet.py, 12_inspect_scrublet_scores.py<br/>4,118 predicted doublets (2.76%)"]
    H --> I["13. Doublet Removal<br/>scripts/13_remove_predicted_doublets.py<br/>144,833 x 33,359 (-4,118 nuclei)"]
    I --> J["14-16. Final QC Comparison & Corrected Ribo Metric<br/>scripts/14_final_qc_comparison.py, 15, 16"]
    J --> K["17. Final Validation (9/9 PASS)<br/>scripts/17_final_validation.py<br/>results/reports/final_validation_report.json"]
```

---

## 10. Execution Commands

Run sequentially from the repository root with `.venv` activated:

```powershell
.\.venv\Scripts\python.exe scripts/01_convert_to_anndata.py
.\.venv\Scripts\python.exe scripts/02_baseline_qc.py
.\.venv\Scripts\python.exe scripts/03_gene_classification.py
.\.venv\Scripts\python.exe scripts/04_validate_ensembl_annotations.py
.\.venv\Scripts\python.exe scripts/05_correct_gene_classification.py
.\.venv\Scripts\python.exe scripts/06_inspect_gene_candidates.py
.\.venv\Scripts\python.exe scripts/07_finalize_gene_review.py
.\.venv\Scripts\python.exe scripts/08_cell_level_qc.py
.\.venv\Scripts\python.exe scripts/09_remove_mitochondrial_genes.py
.\.venv\Scripts\python.exe scripts/10_remove_ribosomal_genes.py
.\.venv\Scripts\python.exe scripts/11_run_scrublet.py
.\.venv\Scripts\python.exe scripts/12_inspect_scrublet_scores.py
.\.venv\Scripts\python.exe scripts/13_remove_predicted_doublets.py
.\.venv\Scripts\python.exe scripts/14_final_qc_comparison.py
.\.venv\Scripts\python.exe scripts/15_correct_baseline_ribo_metric.py
.\.venv\Scripts\python.exe scripts/16_regenerate_final_comparison.py
.\.venv\Scripts\python.exe scripts/17_final_validation.py
```

---

## 11. Processing-Stage Dimensions

| Stage | Script | Output `.h5ad` | Nuclei | Genes | Change |
| :--- | :--- | :--- | ---: | ---: | :--- |
| **Baseline** | `01`, `02` | `01_baseline/GSE243639_baseline.h5ad` | 173,197 | 33,538 | Initial assembled dataset |
| **Cell-level QC** | `08` | `02_cell_QC/GSE243639_cell_QC.h5ad` | 148,951 | 33,538 | −24,246 nuclei (14.00%) |
| **Mitochondrial removal** | `09` | `03_mitochondrial_removed/GSE243639_mitochondrial_removed.h5ad` | 148,951 | 33,525 | −13 genes |
| **Ribosomal removal** | `10` | `04_ribosomal_removed/GSE243639_ribosomal_removed.h5ad` | 148,951 | 33,359 | −166 genes |
| **Scrublet scoring** | `11` | `05_scrublet/GSE243639_scrublet_scored.h5ad` | 148,951 | 33,359 | Added `scrublet_score`, `scrublet_threshold`, `scrublet_predicted_doublet` |
| **Doublet removal** | `13` | `06_doublets_removed/GSE243639_doublets_removed.h5ad` | 144,833 | 33,359 | −4,118 predicted doublets (2.76% of 148,951) |

---

## 12. Quality-Control Results

Comparison of **Baseline** (`N = 173,197`) versus **Final after doublet removal** (`N = 144,833`) using the harmonized 166-gene ribosomal metric (`results/reports/final_QC_comparison_corrected_summary.csv`):

| Metric | Baseline Mean ± SD | Baseline Median (Min–Max) | Final Mean ± SD | Final Median (Min–Max) |
| :--- | ---: | ---: | ---: | ---: |
| `n_genes_by_counts` | 1,977.58 ± 1,555.61 | 1,587.0 (37–15,175) | 2,038.74 ± 1,540.80 | 1,723.0 (97–15,175) |
| `total_counts` | 5,343.69 ± 11,609.86 | 2,844.0 (284–410,010) | 5,503.51 ± 11,743.31 | 3,123.0 (284–410,010) |
| `pct_counts_mt` (%) | 4.04 ± 7.04 | 1.84 (0.00–93.37) | 2.59 ± 2.91 | 1.46 (0.00–21.94) |
| `pct_counts_ribo_reviewed` (%) | 0.97 ± 1.13 | 0.64 (0.00–30.88) | 0.80 ± 0.70 | 0.57 (0.00–6.38) |

---

## 13. Gene Annotation and Filtering Methodology

Relying solely on `RPL`/`RPS` symbol prefixes misclassifies non-ribosomal genes. All 33,538 Ensembl IDs were queried against Ensembl Release 116 (`32,364` mapped, `1,174` unmapped) and manually curated:
- **Mitochondrial protein-coding genes removed (`13`):** `MT-ND1`, `MT-ND2`, `MT-CO1`, `MT-CO2`, `MT-ATP8`, `MT-ATP6`, `MT-CO3`, `MT-ND3`, `MT-ND4L`, `MT-ND4`, `MT-ND5`, `MT-ND6`, `MT-CYB`.
- **Cytosolic ribosomal protein genes removed (`89`):** Structural `RPL*`/`RPS*` subunits (after excluding 11 S6 kinases `RPS6KA1–6`, `RPS6KB1–2`, `RPS6KC1`, `RPS6KL1`, `SGK494`, plus `RPS19BP1`).
- **Mitochondrial ribosomal protein genes removed (`77`):** Structural `MRPL*`/`MRPS*` subunits (after excluding `AC092647.5` / `ENSG00000249773`, an ambiguous `ZNF713`–`MRPS17` locus).
- **Total ribosomal genes removed:** `166` (`89 + 77`).

---

## 14. Scrublet Methodology

Scrublet (`0.2.3`) was executed independently per sample on raw integer counts after cell-level QC and mitochondrial/ribosomal gene removal (`148,951` nuclei across 29 samples):
- **Parameters:** `expected_doublet_rate = 0.06`, `sim_doublet_ratio = 2.0`, `min_counts = 2`, `min_cells = 3`, `min_gene_variability_pctl = 85`, `n_prin_comps = 30`.
- **Results:** `148,951` nuclei scored; `4,118` computationally predicted doublets (`2.76%` overall; sample range `0.01%` in `GSM7792144_s_0147` to `6.10%` in `GSM7792124_s_0098`); `144,833` predicted singlets retained.
- **Note:** Scrublet predictions are *in silico* statistical classifications, not experimentally confirmed multiplets.

---

## 15. Final Validation Results

`scripts/17_final_validation.py` verified **9/9** checks (`overall_status: "PASS"`, `checks_failed: 0`, `results/reports/final_validation_report.json`):
1. Final dimensions: `144,833 nuclei × 33,359 genes` — **PASS**
2. All 29 samples represented (`29/29`) — **PASS**
3. Sample-wise retained counts match `doublet_removal_sample_summary.csv` (`29/29`) — **PASS**
4. No predicted doublets remain (`0`) — **PASS**
5. Mitochondrial gene removal (`13` reviewed, `0` remain) — **PASS**
6. Ribosomal gene removal (`166` reviewed, `0` remain) — **PASS**
7. Raw count matrix (`Nonnegative: True, integer-valued: True`) — **PASS**
8. Required observation metadata (`0` missing columns) — **PASS**
9. Required reports and figures (`17/17` found) — **PASS**

---

## 16. Reproducibility Practices

- **Immutable stage checkpoints:** Each script reads from the previous stage's `.h5ad` and writes to a new directory without overwriting upstream data.
- **Explicit gene ID matching:** Gene deletions use Ensembl `gene_id` (`adata.var_names`) rather than symbol prefixes alone.
- **Audit trails:** Every removed gene, filtered nucleus, threshold, and validation check is logged in `results/reports/`.
- **Pinned software and Ensembl metadata:** Ensembl Release 116 retrieval metadata is archived in `results/reports/ensembl_annotation_metadata.json`.

---

## 17. Current Project Status

**Completed:**
- Raw 10x matrix assembly, baseline QC, Ensembl REST API validation, manual gene curation, sample-wise 5 MAD cell-level QC, mitochondrial and ribosomal gene removal, per-sample Scrublet scoring and doublet removal, corrected pre/post-QC comparison, and 9-check final validation.

**Not Yet Executed:**
- Normalization, highly variable gene (HVG) selection, PCA, batch integration/assessment, neighborhood graph construction, UMAP, clustering, cell-type annotation, and Parkinson's disease vs. control differential expression analysis.

---

## 18. Future Work

1. Apply library-size normalization and `log1p` transformation to `GSE243639_doublets_removed.h5ad` (preserving raw counts in `adata.layers["counts"]`).
2. Select highly variable genes and inspect potential batch effects across the 29 donors.
3. Perform PCA, UMAP, Leiden clustering, and canonical SNpc cell-type annotation.
4. Conduct PD vs. control cell-type-specific differential expression and pathway analyses.

---

## References

- **GEO Dataset:** NCBI Gene Expression Omnibus, Accession [`GSE243639`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243639).
- **Original Study:** Martirosyan A, et al. (2024). *Molecular Neurodegeneration*, 19:7. DOI: [`10.1186/s13024-023-00699-0`](https://doi.org/10.1186/s13024-023-00699-0).
- **Scanpy:** Wolf FA, Angerer P, Theis FJ (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology*, 19:15. DOI: [`10.1186/s13059-017-1382-0`](https://doi.org/10.1186/s13059-017-1382-0).
- **AnnData:** Virshup I, et al. (2024). anndata: Access and store annotated data matrices. *Journal of Open Source Software*, 9(101):4371. DOI: [`10.21105/joss.04371`](https://doi.org/10.21105/joss.04371).
- **Scrublet:** Wolock SL, Lopez R, Klein AM (2019). Scrublet: Computational Identification of Cell Doublets in Single-Cell Transcriptomic Data. *Cell Systems*, 8(4):281–291.e9. DOI: [`10.1016/j.cels.2018.11.005`](https://doi.org/10.1016/j.cels.2018.11.005).
- **Ensembl REST API:** Yates A, et al. (2015). The Ensembl REST API: Ensembl Data for Any Language. *Bioinformatics*, 31(1):143–145. DOI: [`10.1093/bioinformatics/btu613`](https://doi.org/10.1093/bioinformatics/btu613).
- **Single-Cell Best Practices:** Luecken MD, Theis FJ (2019). *Molecular Systems Biology*, 15(6):e8746. DOI: [`10.15252/msb.20188746`](https://doi.org/10.15252/msb.20188746).
