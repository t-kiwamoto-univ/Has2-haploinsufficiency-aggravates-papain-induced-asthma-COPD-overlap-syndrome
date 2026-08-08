# Comprehensive Spatial Transcriptomics Analysis Pipeline (RNA-seqFISH)
**Investigating the *Has2* Profibrotic Hub and Niche-Specific Signals**

This repository contains the official, integrated analytical pipeline used for the processing, quality control, annotation, and spatial colocalization analysis of RNA-seqFISH spatial transcriptomics data. This code is provided to ensure full computational reproducibility of the methods described in our manuscript.

## Biological & Statistical Rationale

To maintain stringent statistical integrity given a limited sample size ($n=2$ anatomical sections per experimental group), this entire analytical pipeline operates strictly on **descriptive statistics** and **replicate consistency**. 

Confidence intervals and inferential error bars (e.g., P-values) are intentionally disabled across all scripts to completely eliminate the risk of **statistical pseudoreplication**. Instead, individual data points (replicates) are overlaid directly onto the bar plots using strip plots. Candidate screening utilizes robust non-parametric checks (e.g., `HP_Min > WP_Max`), ensuring that only biologically consistent, highly reproducible signals are nominated and presented transparently to the readers.

## Prerequisites

Ensure you have Python 3.8+ installed. The following libraries are required to run all modules within this pipeline:

```bash
pip install numpy pandas scipy anndata scanpy harmonypy squidpy matplotlib seaborn
```

## Global Directory Structure

The scripts leverage relative pathing (`./data/`) for maximum cross-platform reproducibility (Windows/macOS/Linux). Ensure your working directory matches the structure below before execution:

```text
.
├── 1_analyze_rnaseqfish_spatial.py
├── 2_annotate_rnaseqfish_spatial.py
├── 3_High-Throughput_Cell_Type_Composition_Analysis.py
├── 4_Fig3_Spatial_Colocalization_Proof.py
├── 5_HeatMap.py
├── 6_Spatial_LISA_Co-localization_Analysis.py
├── 7_Spatial_Niche_Composition_Analysis.py
├── 8_Fig4A_fibroblast_Unbiased_LR_Screening_within_LISA_Has2_High-High_Niche.py
├── 9_Fig4B_Unbiased_LR_Screening_within_LISA_Has2_High-High_Niche.py
└── data/
    ├── 038-1_1_rna_cnt_ith_dl10.h5ad (to 038-1_6_rna_cnt_ith_dl10.h5ad)
    └── (Output directories will be generated automatically here)
```

## Configured Constants (Magic Number Mitigation)

To prevent "black-box" implementations, critical mathematical thresholds and parameters are explicitly centralized and defined across the scripts:
*   **`N_NEIGHBORS = 6`**: Standard physical distancing definition on localized generic hexagonal coordinate grids (e.g., Visium).
*   **`EPSILON` / `EPSILON_Z = 1e-9`**: Mathematical constant integrated into spatial Z-score calculations to ensure computational stability and prevent zero-division failures.
*   **`EPSILON_LOG2FC = 1e-3`**: Pseudo-count added during Log2 Fold Change calculations to avoid mathematical singularities.
*   **`MIN_EXPR_THRESHOLD = 0.05`**: Filtering threshold to exclude technical noise and focus only on robustly expressed genes.

## Pipeline Modules

Execute the scripts sequentially from your terminal:

### 1. Preprocessing & Quality Control (`1_analyze_rnaseqfish_spatial.py`)
Performs rigorous QC, Harmony batch integration, and multi-resolution Leiden clustering. Employs explicit garbage collection (`gc.collect()`) and thread-locking to prevent silent deadlocks during OpenMP/BLAS multithreaded computations.

### 2. High-Throughput Cell Type Composition (`3_High-Throughput_Cell_Type_Composition_Analysis.py`)
Calculates cell proportions at the individual sample level and generates publication-grade 100% stacked bar charts for all 6 samples, ensuring full data transparency.

### 3. Spatial Colocalization Proof (`4_Fig3_Spatial_Colocalization_Proof.py` & `6_Spatial_LISA_Co-localization_Analysis.py`)
Evaluates the spatial overlap between the *Has2* profibrotic hub and downstream target genes utilizing Local Indicators of Spatial Association (LISA). Enforces strict anatomical sorting (`WC -> WP -> HP`) for objective visual representation.

### 4. Spatial Niche Composition (`7_Spatial_Niche_Composition_Analysis.py`)
Evaluates the cellular composition of specific spatial niches where two critical markers (e.g., *Has2* and *Macf1*/*Il2rb*) are robustly co-expressed (Double Positive Niches).

### 5. Data-Driven LR Screening (`8_Fig4A_fibroblast_Unbiased_LR_Screening_within_LISA_Has2_High-High_Niche.py` & `9_Fig4B_Unbiased_LR_Screening_within_LISA_Has2_High-High_Niche.py`)
Unbiased Ligand-Receptor (LR) screening pipeline designed to uncover intercellular communication signals localized strictly within the *Has2* High-High spatial niche. Dynamically fetches the latest OmniPath API data, with a built-in fallback to local datasets to guarantee execution stability.

## Outputs

All outputs are automatically generated within the `./data/` directory, including:
1.  **Raw CSV Matrices:** Complete data tables documenting exact cell proportions and co-localization ratios for absolute transparency.
2.  **Publication-Ready Graphics:** High-resolution PNGs (300 DPI) and vectorized PDFs optimized for peer review and manuscript submission.
3.  **Processed AnnData Objects:** Saved sequentially (e.g., `processed_adata_final.h5ad`, `038-1_annotated_final.h5ad`) for seamless downstream analysis.