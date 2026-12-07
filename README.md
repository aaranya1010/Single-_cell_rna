# GSE243639 Single-Nucleus RNA-seq Preprocessing and Clustering Pipeline

A reproducible Python/Scanpy workflow for the **GSE243639** human substantia nigra single-nucleus RNA sequencing (snRNA-seq) dataset, covering raw 10x Genomics matrix assembly, baseline quality control (QC), Ensembl REST API gene annotation validation, manual gene review, sample-wise MAD cell-level QC, mitochondrial and ribosomal gene removal, per-sample Scrublet doublet detection and removal, final QC validation, total-count normalisation, log1p transformation, highly variable gene (HVG) selection, scaling, PCA, neighbourhood graph construction, multi-resolution Leiden clustering, and improved Clustree lineage visualisation.

> [!NOTE]
> **Current Pipeline Status:** Scripts `01` through `21` are **complete**, spanning raw data assembly, QC/filtering (`144,833` nuclei × `33,359` genes, `9/9` validation checks passed), normalisation, HVG selection (`3,000` genes), scaling, PCA (`50` PCs), neighbourhood graph construction (`15` neighbours, `20` PCs), Leiden clustering across resolutions `0.1–0.7`, and improved Clustree generation. Raw and processed `.h5ad` data files are local-only and excluded from this repository; see [Dataset Information](#4-dataset-information-gse243639) to recreate the inputs. **UMAP, marker-gene analysis, and biological cell-type annotation have not been started.**

---

## Table of Contents

- [1. Project Overview](#1-project-overview)
- [2. Scientific Background and Research Context](#2-scientific-background-and-research-context)
- [3. Project Objectives](#3-project-objectives)
- [4. Dataset Information (GSE243639)](#4-dataset-information-gse243639)
- [5. Repository Structure](#5-repository-structure)
- [6. Software and Dependencies](#6-software-and-dependencies)
- [7. Computational Environment and Setup](#7-computational-environment-and-setup)
- [8. Complete Workflow](#8-complete-workflow)
- [9. Workflow Diagram](#9-workflow-diagram)
- [10. Execution Commands](#10-execution-commands)
- [11. Processing-Stage Dimensions](#11-processing-stage-dimensions)
- [12. Quality-Control Results](#12-quality-control-results)
- [13. Gene Annotation and Filtering Methodology](#13-gene-annotation-and-filtering-methodology)
- [14. Scrublet Methodology](#14-scrublet-methodology)
- [15. Final Validation Results](#15-final-validation-results)
- [16. Normalisation and Dimensionality Reduction](#16-normalisation-and-dimensionality-reduction)
- [17. Neighbourhood Graph and Leiden Clustering](#17-neighbourhood-graph-and-leiden-clustering)
- [18. Clustree Analysis](#18-clustree-analysis)
- [19. Reproducibility Practices](#19-reproducibility-practices)
- [20. Current Project Status](#20-current-project-status)
- [21. Future Work](#21-future-work)
- [References](#references)

---

## 1. Project Overview

This repository implements an end-to-end, non-destructive, stage-isolated snRNA-seq preprocessing and clustering pipeline for **GSE243639**. Each processing stage reads an immutable `.h5ad` snapshot from the preceding stage, applies a single well-defined transformation or audit, exports structured CSV/JSON reports and high-resolution figures, and writes a new `.h5ad` checkpoint without mutating upstream files.

Detailed preprocessing documentation—including equations, per-sample tables, and all 39 preprocessing figures—is provided in [`docs/COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.pdf`](docs/COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.pdf) (editable source: [`docs/COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.docx`](docs/COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.docx)).

---

## 2. Scientific Background and Research Context

Single-nucleus RNA sequencing (snRNA-seq) enables transcriptomic profiling of frozen post-mortem human brain tissue where intact whole-cell dissociation is impractical. In Parkinson's disease (PD) research, snRNA-seq of the substantia nigra pars compacta (SNpc) captures vulnerable dopaminergic neurons alongside astrocytes, microglia, oligodendrocytes, oligodendrocyte precursor cells, and endothelial cells.

Because nuclear isolation shears away most cytoplasm while exposing nuclei to ambient RNA, empty droplets, damaged/lysed nuclei, and multiplet encapsulation, rigorous quality control is essential before downstream dimensionality reduction and clustering:
- **Ambient and damaged-nucleus contamination** manifests as elevated mitochondrial (`MT-`) or ribosomal protein transcript fractions.
- **Unannotated or misclassified gene symbols** can cause naive prefix filters (`RPL*`/`RPS*`) to inadvertently remove non-structural genes such as `RPS6K*` kinases or `RPS19BP1`.
- **Multiplets (doublets)** arise when two or more nuclei are co-encapsulated in a single 10x droplet, creating artificial hybrid transcriptomes.
- **Multi-resolution graph clustering** allows systematic evaluation of cluster stability and splitting behaviour before selecting parameters for UMAP visualisation and marker-gene annotation.

---

## 3. Project Objectives

1. Assemble all **29** raw 10x Genomics sample matrices from GSE243639 into a unified, verified `AnnData` object with raw integer UMI counts preserved.
2. Compute baseline nucleus-level QC metrics (`n_genes_by_counts`, `total_counts`, `pct_counts_mt`, `pct_counts_ribo`).
3. Validate all **33,538** Ensembl gene IDs against the **Ensembl REST API** (Release 116) and perform manual curation to separate true structural ribosomal and mitochondrial genes from kinases, binding proteins, and ambiguous readthrough/fusion loci.
4. Apply sample-wise **5 MAD** cell-level QC filtering using the curated ribosomal and mitochondrial gene sets.
5. Remove verified mitochondrial protein-coding genes (**13** genes) and curated ribosomal protein genes (**166** genes: 89 cytosolic + 77 mitochondrial).
6. Run per-sample **Scrublet** computational doublet scoring, exclude predicted doublets, and pass automated 9-check final QC validation.
7. Perform total-count normalisation, `log1p` transformation, highly variable gene selection (**3,000** genes), scaling, and **50-component PCA**.
8. Construct a **15-neighbour** graph from the top **20** PCs, run **Leiden clustering** across resolutions **0.1–0.7**, and visualise cross-resolution cluster relationships via an **improved Clustree**.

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
| **Post-QC / Pre-Normalisation Dimensions** | `144,833` nuclei × `33,359` genes |
| **PCA / Clustered Dimensions** | `144,833` nuclei × `3,000` HVGs (`50` PCs; `20` PCs used for `neighbors_20PCs`) |

---

## 5. Repository Structure

```text
GSE243639_Fresh_Start/
├── README.md
├── requirements.txt
├── data/                                          # Local-only; excluded from Git
│   ├── raw/GSE243639/                             # Download and extract GEO inputs here
│   ├── metadata/                                  # Generated verification reports
│   ├── converted/                                 # Generated combined AnnData
│   └── processed/                                 # Generated pipeline checkpoints (01–09)
├── docs/
│   ├── COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.pdf
│   └── COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.docx
├── results/
│   ├── figures/
│   │   ├── before/                                # 4 baseline/before-QC violin figures
│   │   ├── after/                                 # 2 post-QC/final violin figures
│   │   ├── comparison/                            # 4 baseline vs. final comparison figures
│   │   ├── PCA/                                   # 2 PCA elbow & cumulative variance plots
│   │   ├── clustering/                            # 4 resolution, cluster-size & Clustree figures
│   │   └── scrublet_*.png                         # 29 per-sample Scrublet score histograms
│   └── reports/
│       ├── *.csv, *.json                          # 25 QC, Ensembl, Scrublet & validation reports
│       ├── PCA/                                   # PCA_explained_variance.csv
│       └── clustering/                            # 5 clustering & Clustree CSV reports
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
    ├── 17_final_validation.py
    ├── 18_inspect_final_for_pca.py
    ├── 19_normalization_scaling_pca.py
    ├── 20_neighbors_and_clustering.py
    └── 21_generate_clustree.py
```

---

## 6. Software and Dependencies

All package requirements are recorded in `requirements.txt` based on the verified `.venv` environment (Python `3.12.10`, Windows 11 64-bit). In `scripts/20_neighbors_and_clustering.py`, `sc.tl.leiden` is invoked with `flavor="igraph"` (`n_iterations=2`, `directed=False`), which uses `igraph` together with `leidenalg` as the underlying Leiden backend.

| Package | Verified Version (`.venv`) | Role in Pipeline |
| :--- | :--- | :--- |
| `scanpy` | `1.12.6` | QC metrics, normalisation, HVG selection, scaling, PCA, neighbours, Leiden |
| `anndata` | `0.13.4` | Annotated sparse matrix I/O (`.h5ad`) |
| `numpy` | `2.5.5` | Numerical array operations and variance summaries |
| `pandas` | `3.1.2` | Metadata tables, crosstabs, and CSV reports |
| `scipy` | `1.18.1` | Matrix Market loading and sparse CSR operations |
| `matplotlib` | `3.11.2` | QC, Scrublet, PCA, clustering, and Clustree figures |
| `seaborn` | `0.13.2` | Violin plots for baseline and comparison QC |
| `scrublet` | `0.2.3` | Per-sample computational doublet detection |
| `h5py` | `3.16.0` | HDF5 backend for `.h5ad` files |
| `requests` | `2.34.2` | Ensembl REST API batch annotation queries |
| `igraph` | `1.0.0` | Graph representation and `flavor="igraph"` Leiden backend |
| `leidenalg` | `0.12.0` | Leiden community detection algorithm backend |
| `scikit-learn` | `1.9.1` | Nearest-neighbour / ML dependencies |
| `umap-learn` | `0.6.0` | Scanpy / Scrublet neighbourhood embedding dependency |
| `pynndescent` | `0.8.0` | Approximate nearest-neighbour dependency |
| `numba` | `0.68.1` | JIT acceleration for `umap-learn` / `pynndescent` |
| `biopython`, `jupyter`, `openpyxl` | Listed in `requirements.txt` | Retained environment / notebook / Excel utilities |

---

## 7. Computational Environment and Setup

```powershell
# Navigate to the repository directory
Set-Location C:\path\to\GSE243639_Fresh_Start

# Create and activate virtual environment (if setting up fresh)
python -m venv .venv
.\.venv\Scripts\Activate.ps1

# Install all required dependencies
pip install -r requirements.txt
```

---

## 8. Complete Workflow

### A. Completed Preprocessing (`01`–`17`)
1. **GEO Acquisition & AnnData Construction (`01_convert_to_anndata.py`):** Loads all 29 10x Genomics matrix trios, transposes `genes × barcodes` to `nuclei × genes`, prefixes barcodes with `{sample_id}_`, and concatenates into `GSE243639_combined.h5ad`.
2. **Baseline QC (`02_baseline_qc.py`):** Verifies identical feature tables across all 29 feature files, restores `gene_symbols` and `feature_type`, computes baseline `n_genes_by_counts`, `total_counts`, `pct_counts_mt` (13 `MT-` genes), and provisional `pct_counts_ribo` (`RPL`/`RPS` prefixes), and generates baseline violin plots and CSV summaries.
3. **Gene Annotation, Ensembl Validation & Manual Review (`03`–`07`):** Applies regex heuristics (`03`), queries the Ensembl REST API `lookup/id` endpoint across all 33,538 Ensembl IDs (`04`), excludes 11 `RPS6K*`/`SGK494` kinases (`05`), inspects candidates (`06`), and excludes `RPS19BP1` and `AC092647.5` (`07`) to finalize `13` mitochondrial and `166` ribosomal removal candidates.
4. **Cell-Level QC (`08_cell_level_qc.py`):** Recomputes `pct_counts_ribo` using the 166 curated ribosomal genes and applies sample-wise `total_counts >= 200` and 5 MAD filtering, removing `24,246` nuclei and retaining `148,951` nuclei.
5. **Mitochondrial Gene Removal (`09_remove_mitochondrial_genes.py`):** Removes the 13 verified `MT-` protein-coding genes (`33,538 -> 33,525` genes).
6. **Ribosomal Gene Removal (`10_remove_ribosomal_genes.py`):** Removes the 166 curated ribosomal genes (89 cytosolic + 77 mitochondrial; `33,525 -> 33,359` genes).
7. **Scrublet Doublet Detection & Inspection (`11_run_scrublet.py`, `12_inspect_scrublet_scores.py`):** Runs Scrublet per sample on raw integer counts, scoring all `148,951` nuclei and generating 29 histograms.
8. **Predicted Doublet Removal (`13_remove_predicted_doublets.py`):** Removes `4,118` computationally predicted doublets (`2.76%`), retaining `144,833` predicted singlets.
9. **Final QC Comparison & Validation (`14`–`17`):** Generates pre/post-QC comparisons (`14`), harmonises baseline `pct_counts_ribo_reviewed` over the exact 166 curated genes (`15`–`16`), and passes `9/9` automated validation checks (`17`).

### B. Normalisation, Dimensionality Reduction & Clustering (`18`–`21`)
10. **Pre-PCA Inspection (`18_inspect_final_for_pca.py`):** Verifies `GSE243639_doublets_removed.h5ad` (`144,833 × 33,359`, non-negative integer counts, no layers/raw).
11. **Normalisation, HVG Selection, Scaling & PCA (`19_normalization_scaling_pca.py`):** Applies `normalize_total(target_sum=10000)`, `log1p`, selects `3,000` HVGs (`flavor="seurat"`), writes `GSE243639_normalized.h5ad`, subsets to HVGs, scales (`zero_center=True, max_value=10`), computes `50` PCs (`arpack`, `random_state=42`), and saves `GSE243639_scaled_PCA.h5ad` plus elbow/cumulative variance plots.
12. **Neighbourhood Graph & Leiden Clustering (`20_neighbors_and_clustering.py`):** Builds a `15`-neighbour Euclidean graph using the top `20` PCs (`neighbors_20PCs`), runs Leiden clustering (`flavor="igraph"`, `n_iterations=2`, `directed=False`, `random_state=42`) across resolutions `0.1–0.7`, and writes `GSE243639_leiden_clustered.h5ad`.
13. **Improved Clustree Analysis (`21_generate_clustree.py`):** Computes cluster overlap across resolutions `0.1–0.7` (`126` nodes, `478` observed edges, `149` displayed edges at `in_prop >= 0.02`), assigns visual lineage colours, and generates `04_Clustree_improved.png`.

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
    I --> J["14-17. Final QC Comparison & Validation (9/9 PASS)<br/>scripts/14-17<br/>final_validation_report.json"]
    J --> K["18. Pre-PCA Inspection<br/>scripts/18_inspect_final_for_pca.py<br/>Verified integer counts"]
    K --> L["19. Normalisation, Log1p, 3,000 HVGs, Scaling & 50-PC PCA<br/>scripts/19_normalization_scaling_pca.py<br/>07_normalized (33,359) -> 08_PCA (3,000 HVGs, 50 PCs)"]
    L --> M["20. Neighbourhood Graph (k=15, 20 PCs) & Leiden (0.1-0.7)<br/>scripts/20_neighbors_and_clustering.py<br/>09_clustering (10 to 26 clusters)"]
    M --> N["21. Improved Clustree Analysis<br/>scripts/21_generate_clustree.py<br/>126 nodes, 478 observed / 149 displayed edges (>=0.02)"]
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
.\.venv\Scripts\python.exe scripts/18_inspect_final_for_pca.py
.\.venv\Scripts\python.exe scripts/19_normalization_scaling_pca.py
.\.venv\Scripts\python.exe scripts/20_neighbors_and_clustering.py
.\.venv\Scripts\python.exe scripts/21_generate_clustree.py
```

---

## 11. Processing-Stage Dimensions

| Stage | Script | Output `.h5ad` | Nuclei | Genes | Change / Key Additions |
| :--- | :--- | :--- | ---: | ---: | :--- |
| **Baseline** | `01`, `02` | `01_baseline/GSE243639_baseline.h5ad` | 173,197 | 33,538 | Initial assembled dataset |
| **Cell-level QC** | `08` | `02_cell_QC/GSE243639_cell_QC.h5ad` | 148,951 | 33,538 | −24,246 nuclei (14.00%) |
| **Mitochondrial removal** | `09` | `03_mitochondrial_removed/GSE243639_mitochondrial_removed.h5ad` | 148,951 | 33,525 | −13 genes |
| **Ribosomal removal** | `10` | `04_ribosomal_removed/GSE243639_ribosomal_removed.h5ad` | 148,951 | 33,359 | −166 genes |
| **Scrublet scoring** | `11` | `05_scrublet/GSE243639_scrublet_scored.h5ad` | 148,951 | 33,359 | Added `scrublet_score`, `scrublet_threshold`, `scrublet_predicted_doublet` |
| **Doublet removal** | `13` | `06_doublets_removed/GSE243639_doublets_removed.h5ad` | 144,833 | 33,359 | −4,118 predicted doublets (2.76% of 148,951) |
| **Normalisation & HVG** | `19` | `07_normalized/GSE243639_normalized.h5ad` | 144,833 | 33,359 | `normalize_total(10000)`, `log1p`, 3,000 HVGs flagged |
| **Scaling & PCA** | `19` | `08_PCA/GSE243639_scaled_PCA.h5ad` | 144,833 | 3,000 | HVG subset, scaled (`max_value=10`), 50 PCs (`X_pca`) |
| **Leiden clustering** | `20` | `09_clustering/GSE243639_leiden_clustered.h5ad` | 144,833 | 3,000 | Added `neighbors_20PCs` and `leiden_0.1`–`leiden_0.7` |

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

## 16. Normalisation and Dimensionality Reduction

`scripts/18_inspect_final_for_pca.py` and `scripts/19_normalization_scaling_pca.py` transformed the validated raw count matrix into a normalised, HVG-selected, scaled PCA representation:

- **Input dataset:** `data/processed/06_doublets_removed/GSE243639_doublets_removed.h5ad` (`144,833` nuclei × `33,359` genes, non-negative integer counts verified).
- **Total-count normalisation:** `sc.pp.normalize_total(adata, target_sum=10000)`.
- **Log transformation:** `sc.pp.log1p(adata)`.
- **Highly variable gene (HVG) selection:** `sc.pp.highly_variable_genes(adata, flavor="seurat", n_top_genes=3000)` (`3,000` genes selected).
- **Normalised checkpoint:** `data/processed/07_normalized/GSE243639_normalized.h5ad` (`144,833` × `33,359`, gzip-compressed).
- **Scaling:** After subsetting to the `3,000` HVGs, expression values were scaled with `sc.pp.scale(adata, zero_center=True, max_value=10)`.
- **Principal Component Analysis (PCA):** `sc.tl.pca(adata, n_comps=50, svd_solver="arpack", random_state=42)` (`50` PCs explaining `27.19%` cumulative variance; top `20` PCs explain `23.88%` cumulative variance per `results/reports/PCA/PCA_explained_variance.csv`).
- **PCA checkpoint:** `data/processed/08_PCA/GSE243639_scaled_PCA.h5ad` (`144,833` × `3,000`, gzip-compressed).
- **PCA diagnostic figures:**
  - `results/figures/PCA/01_PCA_elbow_plot.png` (per-component explained variance %)
  - `results/figures/PCA/02_PCA_cumulative_variance.png` (cumulative explained variance %)

---

## 17. Neighbourhood Graph and Leiden Clustering

`scripts/20_neighbors_and_clustering.py` constructed the cell–cell neighbourhood graph from `data/processed/08_PCA/GSE243639_scaled_PCA.h5ad` and performed multi-resolution Leiden community detection:

- **Neighbourhood graph construction:** `sc.pp.neighbors(adata, n_neighbors=15, n_pcs=20, use_rep="X_pca", metric="euclidean", random_state=42, key_added="neighbors_20PCs")`.
- **Leiden clustering parameters:** `sc.tl.leiden(..., random_state=42, neighbors_key="neighbors_20PCs", flavor="igraph", n_iterations=2, directed=False)` across 7 resolutions (`0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7`).
- **Clustered checkpoint:** `data/processed/09_clustering/GSE243639_leiden_clustered.h5ad` (`144,833` × `3,000`).
- **Supporting reports & figures:**
  - `results/reports/clustering/clustering_resolution_summary.csv`
  - `results/reports/clustering/cluster_sizes_by_resolution.csv`
  - `results/figures/clustering/01_resolution_vs_cluster_count.png`
  - `results/figures/clustering/02_cluster_size_comparison.png`

### Verified Leiden Cluster Counts Across Resolutions

| Resolution | Clusters | Total Nuclei | Smallest Cluster | Largest Cluster |
| :---: | ---: | ---: | ---: | ---: |
| `0.1` | 10 | 144,833 | 84 | 51,070 |
| `0.2` | 13 | 144,833 | 83 | 42,134 |
| `0.3` | 15 | 144,833 | 83 | 40,696 |
| `0.4` | 18 | 144,833 | 90 | 20,800 |
| `0.5` | 21 | 144,833 | 86 | 21,393 |
| `0.6` | 23 | 144,833 | 84 | 18,898 |
| `0.7` | 26 | 144,833 | 83 | 15,237 |

**Effect of Resolution on Granularity:** Increasing the Leiden resolution parameter increases modularity-based community splitting, monotonically expanding the number of detected clusters from `10` coarse communities at resolution `0.1` (largest cluster `51,070` nuclei) to `26` finer communities at resolution `0.7` (largest cluster `15,237` nuclei). Lower resolutions capture broad major cell classes, whereas higher resolutions subdivide major populations into putative subtypes or states.

> [!NOTE]
> Resolution `0.4` (`18` clusters) is a **provisional candidate only** and has **not** been confirmed as a final biological resolution. Final resolution selection requires downstream UMAP inspection and marker-gene evaluation.

---

## 18. Clustree Analysis

`scripts/21_generate_clustree.py` evaluated cluster transitions across all 7 Leiden resolutions (`0.1–0.7`) using `data/processed/09_clustering/GSE243639_leiden_clustered.h5ad` to produce the improved Clustree visualisation:

- **Primary figure:** [`results/figures/clustering/04_Clustree_improved.png`](results/figures/clustering/04_Clustree_improved.png) (an earlier graph is stored at `results/figures/clustering/03_Clustree_resolution_graph.png`).
- **Supporting reports:**
  - `results/reports/clustering/clustree_node_information.csv`
  - `results/reports/clustering/clustree_edge_information.csv`
  - `results/reports/clustering/clustree_lineage_colours.csv`
- **Verified Clustree metrics:**
  - **Cluster nodes:** `126` (`10 + 13 + 15 + 18 + 21 + 23 + 26`)
  - **Observed connections:** `478`
  - **Displayed connections:** `149` (filtered at edge display threshold `in_prop >= 0.02`)
  - **Visual encoding:** Node size represents cluster size (`35 + sqrt(size) * 5`); edge thickness represents the proportion of the destination cluster originating from the source cluster (`in_prop`); colours represent visual lineage assignments inherited from the strongest parent overlap (`shared_nuclei`, tie-broken by `in_prop`).

> [!IMPORTANT]
> **Lineage Colours Are Not Cell Identities:** The lineage colours in `04_Clustree_improved.png` and `clustree_lineage_colours.csv` reflect computational parent–child cluster overlap across Leiden resolutions only; they do **not** represent confirmed biological cell types or cell identities.

---

## 19. Reproducibility Practices

- **Immutable stage checkpoints:** Each script reads from the previous stage's `.h5ad` and writes to a new directory without overwriting upstream data.
- **Explicit gene ID matching:** Gene deletions use Ensembl `gene_id` (`adata.var_names`) rather than symbol prefixes alone.
- **Deterministic random seeds:** `RANDOM_STATE = 42` is fixed across PCA, neighbourhood graph construction, and Leiden clustering.
- **Audit trails:** Every removed gene, filtered nucleus, threshold, validation check, PCA variance ratio, cluster size, and Clustree node/edge is logged in `results/reports/`.
- **Pinned dependencies & Ensembl metadata:** Exact `.venv` package versions are pinned in `requirements.txt`, and Ensembl Release 116 metadata is archived in `results/reports/ensembl_annotation_metadata.json`.

---

## 20. Current Project Status

**Completed:**
- Raw 10x matrix assembly, baseline QC, Ensembl REST API validation, manual gene curation, sample-wise 5 MAD cell-level QC, mitochondrial and ribosomal gene removal, per-sample Scrublet scoring and doublet removal, corrected pre/post-QC comparison, and 9-check final QC validation.
- Total-count normalisation (`target_sum=10000`).
- `log1p` transformation.
- Highly variable gene selection (`3,000` HVGs).
- Scaling (`zero_center=True, max_value=10`).
- PCA (`50` PCs, elbow and cumulative explained variance plots).
- Neighbourhood graph construction (`15` neighbours, `20` PCs).
- Leiden clustering across resolutions `0.1–0.7` and resolution comparison.
- Improved Clustree generation (`04_Clustree_improved.png` and supporting CSVs).

**Not Started:**
- UMAP dimensionality reduction and visualisation.
- Marker-gene analysis (differential expression across clusters).
- Biological cell-type annotation.

---

## 21. Future Work

1. Compute UMAP embeddings from the `neighbors_20PCs` neighbourhood graph (`GSE243639_leiden_clustered.h5ad`) to inspect cluster separation across candidate resolutions.
2. Perform cluster marker-gene identification (e.g., `sc.tl.rank_genes_groups`) using normalised log-transformed expression (`GSE243639_normalized.h5ad`).
3. Assign biological cell-type identities (SNpc dopaminergic neurons, astrocytes, microglia, oligodendrocytes, OPCs, endothelial cells) and finalise clustering resolution.
4. Conduct Parkinson's disease vs. control cell-type-specific differential expression and pathway analyses.

---

## References

- **GEO Dataset:** NCBI Gene Expression Omnibus, Accession [`GSE243639`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243639).
- **Original Study:** Martirosyan A, et al. (2024). *Molecular Neurodegeneration*, 19:7. DOI: [`10.1186/s13024-023-00699-0`](https://doi.org/10.1186/s13024-023-00699-0).
- **Scanpy:** Wolf FA, Angerer P, Theis FJ (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology*, 19:15. DOI: [`10.1186/s13059-017-1382-0`](https://doi.org/10.1186/s13059-017-1382-0).
- **AnnData:** Virshup I, et al. (2024). anndata: Access and store annotated data matrices. *Journal of Open Source Software*, 9(101):4371. DOI: [`10.21105/joss.04371`](https://doi.org/10.21105/joss.04371).
- **Scrublet:** Wolock SL, Lopez R, Klein AM (2019). Scrublet: Computational Identification of Cell Doublets in Single-Cell Transcriptomic Data. *Cell Systems*, 8(4):281–291.e9. DOI: [`10.1016/j.cels.2018.11.005`](https://doi.org/10.1016/j.cels.2018.11.005).
- **Leiden Algorithm:** Traag VA, Waltman L, van Eck NJ (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports*, 9:5233. DOI: [`10.1038/s41598-019-41695-z`](https://doi.org/10.1038/s41598-019-41695-z).
- **Ensembl REST API:** Yates A, et al. (2015). The Ensembl REST API: Ensembl Data for Any Language. *Bioinformatics*, 31(1):143–145. DOI: [`10.1093/bioinformatics/btu613`](https://doi.org/10.1093/bioinformatics/btu613).
- **Single-Cell Best Practices:** Luecken MD, Theis FJ (2019). *Molecular Systems Biology*, 15(6):e8746. DOI: [`10.15252/msb.20188746`](https://doi.org/10.15252/msb.20188746).
