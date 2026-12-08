# Parkinson's Disease Single-Nucleus RNA Sequencing Analysis (GSE243639)

A reproducible Python and Scanpy workflow for preprocessing, quality control, dimensionality reduction, multi-resolution clustering, cluster abundance profiling, marker-gene discovery, and UMAP visualisation of the **GSE243639** human substantia nigra pars compacta (SNpc) single-nucleus RNA sequencing (snRNA-seq) dataset.

> [!NOTE]
> **Current Project Status:** Scripts `01` through `28` have been executed through UMAP visualisation (`data/processed/10_umap/GSE243639_UMAP.h5ad`) and top-10 marker-gene dot-plot generation (`results/figures/marker_genes/01_top10_markers_dotplot.png`). Raw and processed `.h5ad` data files are local-only (`data/` is excluded via `.gitignore`); see [Data Availability and Citation](#9-data-availability-and-citation) to recreate inputs. **Biological cell-type annotation and Parkinson's disease vs. control differential expression analysis have not yet been performed.**

---

## Table of Contents

- [1. Project Overview](#1-project-overview)
- [2. Dataset Information](#2-dataset-information)
- [3. Preprocessing Methodology](#3-preprocessing-methodology)
- [4. Downstream Analysis](#4-downstream-analysis)
- [5. Results Summary](#5-results-summary)
- [6. Repository Structure](#6-repository-structure)
- [7. Reproducibility and Execution](#7-reproducibility-and-execution)
- [8. Figures and Workflow](#8-figures-and-workflow)
- [9. Data Availability and Citation](#9-data-availability-and-citation)

---

## 1. Project Overview

Single-nucleus RNA sequencing (snRNA-seq) enables transcriptomic profiling of frozen post-mortem human brain tissue where intact whole-cell dissociation is impractical. In Parkinson's disease (PD) research, profiling the human substantia nigra pars compacta (SNpc) requires careful removal of damaged nuclei, ambient mitochondrial/ribosomal transcripts, and droplet multiplets prior to clustering and marker-gene identification.

**Objectives:**
1. Assemble all **29** raw 10x Genomics sample matrices from **GSE243639** into a unified, verified `AnnData` object with raw integer UMI counts.
2. Validate all **33,538** Ensembl gene IDs against the **Ensembl REST API** (Release 116) and perform manual curation to separate true structural ribosomal and mitochondrial genes from kinases (`RPS6K*`, `SGK494`), binding proteins (`RPS19BP1`), and ambiguous loci (`AC092647.5`).
3. Apply sample-wise **5 MAD** cell-level QC filtering, mitochondrial and ribosomal gene removal, and per-sample **Scrublet** doublet removal, verified by a 9-check automated validation suite.
4. Perform total-count normalisation, `log1p` transformation, highly variable gene (HVG) selection, scaling, PCA, 20-PC neighbourhood graph construction, and multi-resolution Leiden clustering (`0.1–0.7`) with Clustree lineage inspection.
5. Characterise Leiden resolution `0.3` (`15` clusters) via cluster-level average gene expression, per-sample relative abundance across all `29` samples, Wilcoxon marker-gene discovery and filtering, marker dot-plot visualisation, and UMAP embedding.

---

## 2. Dataset Information

| Attribute | Verified Value |
| :--- | :--- |
| **GEO Accession** | [`GSE243639`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243639) |
| **Associated Publication** | Martirosyan et al. (2024), *Molecular Neurodegeneration* 19:7 ([DOI: 10.1186/s13024-023-00699-0](https://doi.org/10.1186/s13024-023-00699-0)) |
| **Organism & Tissue** | *Homo sapiens*, post-mortem substantia nigra pars compacta (SNpc) |
| **Samples** | `29` (`GSM7792123_s_0096` through `GSM7792151_s_0165`; `15` sporadic PD, `14` control per GEO/publication) |
| **Platform** | 10x Genomics Chromium; Illumina NovaSeq 6000 (`GPL24676`) |
| **Initial Combined Dimensions** | `173,197` nuclei × `33,538` genes |
| **Final QC Dataset Dimensions** | `144,833` nuclei × `33,359` genes |
| **Normalised Dataset Dimensions** | `144,833` nuclei × `33,359` genes (`data/processed/07_normalized/GSE243639_normalized.h5ad`) |
| **PCA Dataset Dimensions** | `144,833` nuclei × `3,000` HVGs, `50` PCs (`data/processed/08_PCA/GSE243639_scaled_PCA.h5ad`) |
| **Clustered Dataset Dimensions** | `144,833` nuclei × `3,000` HVGs (`data/processed/09_clustering/GSE243639_leiden_clustered.h5ad`) |
| **UMAP Dataset Dimensions** | `144,833` nuclei × `3,000` HVGs (`data/processed/10_umap/GSE243639_UMAP.h5ad`) |

---

## 3. Preprocessing Methodology

Each preprocessing stage reads an immutable `.h5ad` checkpoint from the previous stage and writes a new checkpoint plus CSV/JSON audit reports:

1. **Dataset Acquisition and Conversion (`01_convert_to_anndata.py`):** Loads all `29` per-sample 10x Genomics v3 trios (`*_matrix.mtx.gz`, `*_features.tsv.gz`, `*_barcodes.tsv.gz`), transposes `genes × barcodes` to `nuclei × genes`, prefixes barcodes with `{sample_id}_`, and concatenates into `data/converted/GSE243639_combined.h5ad` (`173,197 × 33,538`).
2. **Gene Symbol Restoration and Baseline QC (`02_baseline_qc.py`):** Verifies identical feature tables across all `29` samples, restores `gene_symbols` and `feature_type`, flags `13` `MT-` mitochondrial genes and provisional `RPL`/`RPS` candidates, and computes `n_genes_by_counts`, `total_counts`, `pct_counts_mt`, and `pct_counts_ribo` (`GSE243639_baseline.h5ad`).
3. **Ensembl Validation and Manual Gene Classification (`03`–`07`):** Applies regex heuristics (`03`), queries all `33,538` Ensembl IDs against the Ensembl REST API `lookup/id` endpoint (`04`, Release 116: `32,364` mapped, `1,174` unmapped), excludes `11` S6 kinases (`RPS6KA1–6`, `RPS6KB1–2`, `RPS6KC1`, `RPS6KL1`, `SGK494`) (`05`), inspects RNA biotypes (`06`), and excludes `RPS19BP1` and `AC092647.5` (`07`) to finalise `13` mitochondrial protein-coding and `166` structural ribosomal genes (`89` cytosolic + `77` mitochondrial).
4. **Sample-Wise MAD Cell-Level QC (`08_cell_level_qc.py`):** Recomputes `pct_counts_ribo` over the `166` curated ribosomal genes, then applies sample-wise `5 MAD` filtering alongside a fixed minimum `total_counts >= 200`, removing `24,246` nuclei (`14.00%`) and retaining `148,951` nuclei (`GSE243639_cell_QC.h5ad`).
5. **Mitochondrial and Ribosomal Gene Removal (`09`–`10`):** Removes the `13` verified `MT-` protein-coding genes (`33,538 -> 33,525`) and the `166` curated ribosomal genes (`33,525 -> 33,359`), preserving all `148,951` nuclei.
6. **Doublet Detection and Removal Using Scrublet (`11`–`13`):** Runs `scrublet` (`0.2.3`) independently per sample (`expected_doublet_rate=0.06`, `sim_doublet_ratio=2.0`, `min_counts=2`, `min_cells=3`, `min_gene_variability_pctl=85`, `n_prin_comps=30`), identifying `4,118` computationally predicted doublets (`2.76%`) and retaining `144,833` predicted singlets (`GSE243639_doublets_removed.h5ad`).
7. **Harmonised QC Comparison and Final Validation (`14`–`17`):** Recomputes baseline `pct_counts_ribo_reviewed` over the exact `166` curated genes for apples-to-apples comparison (`15`–`16`) and passes **9/9** automated integrity checks (`17_final_validation.py`, `results/reports/final_validation_report.json`).

---

## 4. Downstream Analysis

1. **Pre-PCA Inspection (`18_inspect_final_for_pca.py`):** Confirms `GSE243639_doublets_removed.h5ad` (`144,833 × 33,359`) contains non-negative integer counts with no pre-existing layers.
2. **Normalisation, HVG Selection, Scaling, and PCA (`19_normalization_scaling_pca.py`):**
   - Total-count normalisation (`sc.pp.normalize_total(target_sum=10000)`) and `sc.pp.log1p()`.
   - Highly variable gene selection (`sc.pp.highly_variable_genes(flavor="seurat", n_top_genes=3000)`), saved to `data/processed/07_normalized/GSE243639_normalized.h5ad` (`144,833 × 33,359`).
   - Subset to `3,000` HVGs, scaled with `sc.pp.scale(zero_center=True, max_value=10)`, and reduced via `sc.tl.pca(n_comps=50, svd_solver="arpack", random_state=42)` (`27.19%` cumulative variance across 50 PCs; `23.88%` across the top 20 PCs), saved to `data/processed/08_PCA/GSE243639_scaled_PCA.h5ad` (`144,833 × 3,000`).
3. **Neighbourhood Graph and Leiden Clustering (`20_neighbors_and_clustering.py`):**
   - Constructs `neighbors_20PCs` using `sc.pp.neighbors(n_neighbors=15, n_pcs=20, use_rep="X_pca", metric="euclidean", random_state=42)`.
   - Runs Leiden clustering (`flavor="igraph"`, `n_iterations=2`, `directed=False`, `random_state=42`) at resolutions `0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7`, saved to `data/processed/09_clustering/GSE243639_leiden_clustered.h5ad` (`144,833 × 3,000`).
4. **Clustree Resolution Lineage Analysis (`21_generate_clustree.py`):** Evaluates parent–child cluster overlaps across resolutions `0.1–0.7` (`126` nodes, `478` observed connections, `149` displayed connections at `in_prop >= 0.02`).
5. **Average Gene Expression by Cluster (`22_average_gene_expression.py`, `23_average_expression_heatmap.py`):** Computes mean log-normalised expression (`GSE243639_normalized.h5ad`) for all `33,359` genes across the `15` Leiden `0.3` clusters (`500,385` long-format rows; `33,359 × 16` wide matrix) and plots a row-wise Z-scored (`[-3, 3]`) heatmap.
6. **Relative Abundance Across 29 Samples (`24_relative_abundance.py`):** Tabulates nucleus counts and per-sample percentages across all `29` samples and `15` Leiden `0.3` clusters, validating that all `29` sample percentages sum to `100.0%`.
7. **Marker-Gene Discovery, Filtering, and Dot Plot (`25_cluster_marker_genes.py`, `26_filter_marker_genes.py`, `28_check_marker_table.py`, `28_marker_gene_dotplot.py`):**
   - Runs `sc.tl.rank_genes_groups(..., groupby="cluster", reference="rest", method="wilcoxon", corr_method="benjamini-hochberg", use_raw=False, pts=True, tie_correct=True)` on `leiden_0.3` (`15` clusters × `33,359` genes = `500,385` tests).
   - Identifies `99,286` significant positive markers (`pvals_adj < 0.05` and `logfoldchanges > 0.25`).
   - Applies detection-percentage filtering (`pct_expressed_cluster >= 10%`), retaining `49,139` filtered markers and exporting the top `20` per cluster (`300` rows).
   - Plots the top `10` filtered markers per cluster (`150` rows, `139` unique genes) in `results/figures/marker_genes/01_top10_markers_dotplot.png`.
8. **UMAP Visualisation (`27_check_umap_inputs.py`, `27_umap_visualization.py`):** Computes 2D UMAP coordinates (`sc.tl.umap(..., neighbors_key="neighbors_20PCs", random_state=42, min_dist=0.5, spread=1.0)`) on `GSE243639_leiden_clustered.h5ad`, saving `data/processed/10_umap/GSE243639_UMAP.h5ad`, `GSE243639_UMAP_coordinates.csv`, and UMAP plots coloured by `leiden_0.3` and `sample_id`.

---

## 5. Results Summary

### Key Dataset and Analysis Metrics

| Metric | Verified Result | Source |
| :--- | ---: | :--- |
| **Samples** | `29` | `data/metadata/sample_file_verification.csv` |
| **Initial Nuclei × Genes** | `173,197 × 33,538` | `baseline_QC_summary.csv` |
| **Post-Cell-QC Nuclei** | `148,951` (`−24,246`, `14.00%`) | `cell_QC_sample_summary.csv` |
| **Removed Mitochondrial / Ribosomal Genes** | `13` MT + `166` Ribo (`89` cyto + `77` mito) | `mitochondrial_gene_removal_audit.csv`, `ribosomal_gene_removal_audit.csv` |
| **Scrublet Predicted Doublets / Retained Singlets** | `4,118` (`2.76%`) / `144,833` | `scrublet_sample_summary.csv`, `doublet_removal_sample_summary.csv` |
| **Final QC Dataset (`06_doublets_removed`)** | `144,833 × 33,359` (`9/9` checks PASS) | `final_validation_report.json` |
| **Leiden Clusters at Resolution `0.3`** | `15` clusters (`0`–`14`) | `clustering_resolution_summary.csv` |
| **Relative Abundance Validation** | `29` samples × `15` clusters, `144,833` nuclei, all sample sums `100.0%` | `relative_abundance_by_sample_and_cluster.csv` |
| **Total Ranked Marker Tests (`leiden_0.3`)** | `500,385` (`15 × 33,359`) | `filtered_marker_summary.csv` |
| **Significant Positive Markers (`adj p < 0.05`, `logFC > 0.25`)** | `99,286` | `marker_gene_summary_by_cluster.csv` |
| **Filtered Markers (`+ >= 10%` cluster expression)** | `49,139` (`300` top-20 exported) | `filtered_marker_summary.csv` |

### Leiden Cluster Counts Across Resolutions (`0.1`–`0.7`)

| Resolution | `0.1` | `0.2` | `0.3` | `0.4` | `0.5` | `0.6` | `0.7` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Clusters** | 10 | 13 | 15 | 18 | 21 | 23 | 26 |

---

## 6. Repository Structure

```text
GSE243639_Fresh_Start/
├── .gitignore                                     # Excludes .venv/, data/, logs/, __pycache__/
├── README.md                                      # Project documentation
├── requirements.txt                               # Direct Python runtime dependencies
├── data/                                          # Local-only; excluded from Git
│   ├── raw/GSE243639/                             # 87 raw 10x .gz files (29 samples x 3)
│   ├── metadata/sample_file_verification.csv      # Raw 10x file completeness check
│   ├── converted/GSE243639_combined.h5ad          # Stage 01: 173,197 x 33,538
│   └── processed/
│       ├── 01_baseline/GSE243639_baseline.h5ad                    # 173,197 x 33,538
│       ├── 02_cell_QC/GSE243639_cell_QC.h5ad                      # 148,951 x 33,538
│       ├── 03_mitochondrial_removed/GSE243639_mitochondrial_removed.h5ad  # 148,951 x 33,525
│       ├── 04_ribosomal_removed/GSE243639_ribosomal_removed.h5ad          # 148,951 x 33,359
│       ├── 05_scrublet/GSE243639_scrublet_scored.h5ad             # 148,951 x 33,359
│       ├── 06_doublets_removed/GSE243639_doublets_removed.h5ad    # 144,833 x 33,359
│       ├── 07_normalized/GSE243639_normalized.h5ad                # 144,833 x 33,359
│       ├── 08_PCA/GSE243639_scaled_PCA.h5ad                       # 144,833 x 3,000
│       ├── 09_clustering/GSE243639_leiden_clustered.h5ad          # 144,833 x 3,000
│       └── 10_umap/                                               # GSE243639_UMAP.h5ad & coordinates CSV
├── docs/
│   ├── COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.pdf
│   └── COMPLETE_PREPROCESSING_AND_METHODOLOGY_REPORT.docx
├── results/
│   ├── figures/
│   │   ├── before/                                # Raw & pre-QC violin plots
│   │   ├── after/                                 # Post-QC & final violin plots
│   │   ├── comparison/                            # Baseline vs. final QC comparisons
│   │   ├── PCA/                                   # PCA elbow & cumulative variance plots
│   │   ├── clustering/                            # Resolution, cluster-size & Clustree plots
│   │   ├── average_expression/                    # All-gene cluster expression heatmap
│   │   ├── relative_abundance/                    # Sample x cluster abundance heatmap
│   │   ├── marker_genes/                          # Top-10 marker dot plot & selected CSV
│   │   ├── UMAP/                                  # UMAP plots by Leiden 0.3 & sample_id
│   │   └── scrublet_*.png                         # 29 per-sample Scrublet histograms
│   └── reports/
│       ├── *.csv, *.json                          # QC, Ensembl, Scrublet & validation audits
│       ├── PCA/                                   # PCA_explained_variance.csv
│       ├── clustering/                            # Resolution & Clustree node/edge/colour CSVs
│       ├── average_expression/                    # Long/wide cluster mean expression & counts
│       ├── relative_abundance/                    # Sample x cluster counts & percentages
│       └── marker_genes/                          # Ranked, significant, filtered & per-cluster CSVs
└── scripts/                                       # 30 numbered analysis scripts (01–28)
```

---

## 7. Reproducibility and Execution

- **Python Version:** `3.12.10` (`MSC v.1943 64 bit (AMD64)`, Windows 11).
- **Environment Setup:**

```powershell
Set-Location C:\path\to\GSE243639_Fresh_Start
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

- **Execution Order:** Run all scripts sequentially from the repository root (`scripts/01_convert_to_anndata.py` through `scripts/28_marker_gene_dotplot.py`):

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
.\.venv\Scripts\python.exe scripts/22_average_gene_expression.py
.\.venv\Scripts\python.exe scripts/23_average_expression_heatmap.py
.\.venv\Scripts\python.exe scripts/24_relative_abundance.py
.\.venv\Scripts\python.exe scripts/25_cluster_marker_genes.py
.\.venv\Scripts\python.exe scripts/26_filter_marker_genes.py
.\.venv\Scripts\python.exe scripts/27_check_umap_inputs.py
.\.venv\Scripts\python.exe scripts/27_umap_visualization.py
.\.venv\Scripts\python.exe scripts/28_check_marker_table.py
.\.venv\Scripts\python.exe scripts/28_marker_gene_dotplot.py
```

---

## 8. Figures and Workflow

### Key Output Figures
- **PCA:** [`01_PCA_elbow_plot.png`](results/figures/PCA/01_PCA_elbow_plot.png) | [`02_PCA_cumulative_variance.png`](results/figures/PCA/02_PCA_cumulative_variance.png)
- **Clustering & Clustree:** [`01_resolution_vs_cluster_count.png`](results/figures/clustering/01_resolution_vs_cluster_count.png) | [`02_cluster_size_comparison.png`](results/figures/clustering/02_cluster_size_comparison.png) | [`04_Clustree_improved.png`](results/figures/clustering/04_Clustree_improved.png)
- **Average Expression:** [`all_genes_average_expression_heatmap.png`](results/figures/average_expression/all_genes_average_expression_heatmap.png)
- **Relative Abundance:** [`relative_abundance_heatmap.png`](results/figures/relative_abundance/relative_abundance_heatmap.png)
- **Marker Genes:** [`01_top10_markers_dotplot.png`](results/figures/marker_genes/01_top10_markers_dotplot.png)
- **UMAP:** [`01_UMAP_Leiden_0.3.png`](results/figures/UMAP/01_UMAP_Leiden_0.3.png) | [`02_UMAP_by_sample.png`](results/figures/UMAP/02_UMAP_by_sample.png)

### Workflow Diagram

```mermaid
flowchart TD
    A["Raw 10x Matrices (29 Samples, 87 .gz files)<br/>data/raw/GSE243639/"] --> B["01-02. AnnData Conversion & Baseline QC<br/>173,197 x 33,538"]
    B --> C["03-07. Ensembl REST API (Rel. 116) & Manual Gene Review<br/>13 MT + 166 Ribo curated"]
    B --> D["08. Sample-Wise 5 MAD Cell QC (min 200 counts)<br/>148,951 x 33,538 (-24,246 nuclei)"]
    C --> D
    D --> E["09-10. Remove 13 MT + 166 Ribo Genes<br/>148,951 x 33,359"]
    E --> F["11-13. Scrublet Doublet Scoring & Removal<br/>144,833 x 33,359 (-4,118 predicted doublets)"]
    F --> G["14-17. Harmonised QC Comparison & Validation<br/>9/9 Checks PASS"]
    G --> H["18-19. Normalisation, Log1p, 3,000 HVGs, Scaling & 50-PC PCA<br/>07_normalized & 08_PCA"]
    H --> I["20-21. 20-PC Neighbour Graph (k=15), Leiden (0.1-0.7) & Clustree<br/>09_clustering (15 clusters at res 0.3)"]
    I --> J["22-23. Cluster Average Expression & Heatmap<br/>33,359 genes x 15 clusters"]
    I --> K["24. Sample-Wise Relative Abundance<br/>29 samples x 15 clusters (100% sum)"]
    I --> L["25-26, 28. Wilcoxon Marker Discovery, Filtering & Dot Plot<br/>99,286 sig -> 49,139 filtered -> 150 top-10 plotted"]
    I --> M["27. UMAP Visualisation (20-PC Graph)<br/>10_umap (Leiden 0.3 & Sample ID)"]
```

---

## 9. Data Availability and Citation

- **GEO Dataset:** Download `GSE243639_RAW.tar` from [NCBI GEO Accession GSE243639](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243639) and extract into `data/raw/GSE243639/`.
- **Git Exclusions:** Per `.gitignore`, `.venv/`, `data/` (raw 10x archives and all `.h5ad` intermediates), `logs/`, and `__pycache__/` are excluded from version control.
- **Primary Study Citation:** Martirosyan A, et al. (2024). Unravelling cell type-specific responses to Parkinson's Disease at single cell resolution. *Molecular Neurodegeneration*, 19(1):7. DOI: [`10.1186/s13024-023-00699-0`](https://doi.org/10.1186/s13024-023-00699-0).
- **Core Method Citations:**
  - Wolf FA, Angerer P, Theis FJ (2018). SCANPY: large-scale single-cell gene expression data analysis. *Genome Biology*, 19:15. DOI: [`10.1186/s13059-017-1382-0`](https://doi.org/10.1186/s13059-017-1382-0).
  - Virshup I, et al. (2024). anndata: Access and store annotated data matrices. *Journal of Open Source Software*, 9(101):4371. DOI: [`10.21105/joss.04371`](https://doi.org/10.21105/joss.04371).
  - Wolock SL, Lopez R, Klein AM (2019). Scrublet: Computational Identification of Cell Doublets in Single-Cell Transcriptomic Data. *Cell Systems*, 8(4):281–291.e9. DOI: [`10.1016/j.cels.2018.11.005`](https://doi.org/10.1016/j.cels.2018.11.005).
  - Traag VA, Waltman L, van Eck NJ (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Scientific Reports*, 9:5233. DOI: [`10.1038/s41598-019-41695-z`](https://doi.org/10.1038/s41598-019-41695-z).
  - Yates A, et al. (2015). The Ensembl REST API: Ensembl Data for Any Language. *Bioinformatics*, 31(1):143–145. DOI: [`10.1093/bioinformatics/btu613`](https://doi.org/10.1093/bioinformatics/btu613).
