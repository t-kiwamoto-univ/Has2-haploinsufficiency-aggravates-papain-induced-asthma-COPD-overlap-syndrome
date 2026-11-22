[README.md](https://github.com/user-attachments/files/35226398/README.md)
[gemini-code-1793562671975.md](https://github.com/user-attachments/files/34246817/gemini-code-1793562671975.md)
# Comprehensive Analytical Pipeline for HAS2-Associated Systemic Phenotypes

This repository contains the official, integrated computational pipeline used in our manuscript:

**"Has2 haploinsufficiency aggravates papain-induced asthma-COPD overlap syndrome without upregulating canonical Type 2 cytokines in mice"**  
*Authors:* Zhenting Wei$^{1,2}$, Takumi Kiwamoto$^{1*}$, Masashi Matsuyama$^{1}$, Kengo Nishino$^{1}$, Kai Kawashima$^{1}$, Kodai Ueda$^{1}$, Yuki Yabuuchi$^{1}$, Kai Yazaki$^{1}$, Kazufuni Yoshida$^{1}$, Yuko Morishima$^{1}$, Yuma Ito$^{3}$, Kosuke Tomimatsu$^{4}$, Yasuyuki Ohkawa$^{5}$, Nobuyuki Hizawa$^{1}$  

*Affiliations:*
1. *Department of Pulmonary Medicine, Institute of Medicine, University of Tsukuba, Tsukuba, Japan*
2. *Department of Pulmonary Medicine, Doctoral Program in Medical Sciences, Graduate School of Comprehensive Human Sciences, University of Tsukuba, Tsukuba, Ibaraki, Japan*
3. *High-Depth Omics Initiatives for Innovation, Joint Research Department, Medical Institute of Bioregulation, Kyushu University, Fukuoka, Japan*
4. *Division of Pathological Genomics, Medical Institute of Bioregulation, Kyushu University, Fukuoka, Japan*
5. *Division of Transcriptomics, Medical Institute of Bioregulation, Kyushu University, Fukuoka, Japan*

*Journal: Submitted to Cells (MDPI)*  
*Status: Under review*  

> **Note:** The permanent GEO DOIs and published paper URL will be fully integrated upon official acceptance of the manuscript.

---

## Overview

This repository provides all code and analytical workflows required for full computational reproducibility of our study investigating the *HAS2*-associated spatial microenvironment and its systemic functional impact. The analysis is structured into two main arms:

1. **Spatial Transcriptomics (RNA-seqFISH):** Quality control, Harmony integration, cell type annotation, local indicators of spatial association (LISA), spatial co-detection network composition, and dynamic Ligand-Receptor (LR) screening.
2. **Genetic Epidemiology & Functional Genomics:** Bayesian genetic colocalization, single-instrument and phenome-wide Mendelian Randomization (MR), and Phenome-Wide Association Screening (PheWAS) across OpenGWAS traits.

---

## Biological & Statistical Philosophy

To ensure rigorous scientific integrity and adhere to the rigorous peer-review standards expected by *Cells*, this pipeline implements strict analytical safeguards:

* **Pseudoreplication Elimination:** For spatial transcriptomics with limited sample size ($n=2$ anatomical sections per group), inferential P-values are intentionally disabled to avoid statistical pseudoreplication. Candidate screening relies on robust descriptive statistics (`HP_Min > WP_Max`) and explicit replicate overlays.
* **Microenvironment & Co-detection Terminology:** To maintain objectivity given the 55µm spatial resolution (spot-mixing), the analysis strictly employs "spatial clusters", "microenvironments", and "co-detection" rather than deterministic functional niches or true single-cell co-localization.
* **Data-Driven Discovery & Transparency:** Candidate ligand-receptor (LR) signals are automatically extracted via a fully unbiased Python pipeline querying the OmniPath database, eliminating manual target selection (cherry-picking) and hardcoding.
* **Symmetric MR Visualization:** Odds Ratios (OR) in MR forest plots are displayed on a base-10 logarithmic scale (`scale_x_log10()`), ensuring visually symmetric representation of protective and risk-increasing effects around the null line.
* **Directional Allele Alignment:** All PheWAS summary statistics are programmatically standardized to the ***HAS2*-downregulating allele** (`rs34048318-A` and `rs10505411-G`) to maintain 100% directional transparency across human traits.
* **Transparent Single-Instrument MR Logging:** For single-SNP instruments ($nsnp=1$), heterogeneity (`mr_heterogeneity()`) and pleiotropy (`mr_pleiotropy_test()`) evaluations are explicitly executed and logged (as `N/A`) to prove analytical completeness to reviewers.
* **STROBE-MR Compliance:** Instrument strength is validated via variance explained and F-statistics ($F > 10$) to safeguard against weak instrument bias.

---

## Global Directory & Repository Structure

The project utilizes universal relative pathing (`./data/`) for seamless cross-platform execution across Windows, macOS, and Linux.

```text
.
├── README.md                                                                  # Top-level master documentation
├── 1_analyze_rnaseqfish_spatial.py                                            # Spatial QC, Harmony integration & clustering
├── 2_annotate_rnaseqfish_spatial.py                                           # Spatial cell annotation
├── 3_High-Throughput_Cell_Type_Composition_Analysis.py                        # Stacked bar charts of cell proportions
├── 4_Fig3_Spatial_Codetection_Proof.py                                        # Spatial LISA co-detection proofs
├── 5_HeatMap.py                                                               # Expression heatmaps
├── 6_Spatial_LISA_Co-detection_Analysis.py                                    # Local indicators of spatial association
├── 7_Spatial_Composition_Analysis.py                                          # Spatial microenvironment composition
├── 8_discover_microenvironment_signals_and_plot_Fig4.py                       # Ligand-Receptor dynamic screening & compact plotting
├── FigS8-9_generate_high_mag_overlays_other_targets.py                        # Automated generation of anatomical overlays for S8/S9
├── Fig5_S13_HPA.r                                                             # HPA Single-cell transcriptomics dot plots
├── Fig6ABC_coloc.r                                                            # Run revised Figure 6A–C
├── figure6abc/                                                                # Regional inputs and submitted analysis/plot scripts
├── Fig6DE_MR.R                                                                # MR Forest plot generator (Log10 scale)
├── Table2_MR.R                                                                # Single-instrument MR execution & reporting
├── TableS7_MR.R                                                               # Robust PheWAS-MR screening across 23 traits
├── Fig7_1_PheWAS_Extraction.R                                                 # OpenGWAS PheWAS extraction (with checkpoints)
├── Fig7_2_PheWAS_Alignment_Export.R                                           # Downregulating allele alignment & export
└── data/                                                                      # Shared input/output data directory
```

---

## Pipeline Modules & Manuscript Mapping

| Manuscript Target | Analytical Description | Primary Script(s) | Platform |
| :--- | :--- | :--- | :--- |
| **Figure 3** | RNA-seqFISH Spatial QC, Cell Composition & LISA Co-detection | `1_*` to `7_*` | Python |
| **Figure 4 & Table S3** | Dynamic OmniPath LR Screening & Compact Plotting | `8_discover_microenvironment_signals_and_plot_Fig4.py` | Python |
| **Figure S8 & S9** | High-Mag Anatomical Merged Overlays (Mmp9 & Clec10a) | `FigS8-9_generate_high_mag_overlays_other_targets.py` | Python |
| **Figure 5 & S13** | Systemic Cell-Type Specificity (HPA Data) | `Fig5_S13_HPA.r` | R |
| **Figure 6A–C and Table S8** | Cultured fibroblast HAS2 expression and FEV1/FVC (GCST007431) | [Instructions](Fig6ABC_coloc.md), `Fig6ABC_coloc.r` | R + Python |
| **Figure 6D–E** | MR Forest Plots (Respiratory & Cardiovascular Phenotypes) | `Fig6DE_MR.R` | R |
| **Table 2** | HAS2 -> FEV1/FVC Primary MR Results & Diagnostics | `Table2_MR.R` | R |
| **Table S7** | Systemic PheWAS-MR Matrix and F-statistics | `TableS7_MR.R` | R |
| **Tables S8–S9** | Harmonized PheWAS Summary Tables (rs34048318 & rs10505411) | `Fig7_1_PheWAS_*`, `Fig7_2_PheWAS_*` | R |

---

## Critical Configured Constants

Core mathematical thresholds are standardized and explicitly declared across scripts:
* **`N_NEIGHBORS = 6`**: Standard physical neighbor definition for hexagonal Visium coordinate grids.
* **`EPSILON` / `EPSILON_Z = 1e-9`**: Numerical stability constant integrated into Z-score standardizations.
* **`EPSILON_LOG2FC = 1e-3`**: Pseudo-count preventing zero-division singularities during Log2FC calculations.
* **`MIN_EXPR_THRESHOLD = 0.05`**: Filtering threshold to exclude technical noise.

---

## System Requirements & Prerequisites

### Python Dependencies (v3.8+)
```bash
pip install numpy pandas scipy anndata scanpy harmonypy squidpy matplotlib seaborn scikit-learn
```

### R Dependencies
```R
install.packages(c("ggplot2", "dplyr", "patchwork", "viridis", "ggrepel", "tidyr", "readr", "stringr", "forcats"))

# External packages required from API/GitHub:
# remotes::install_github("MRCIEU/TwoSampleMR")
# remotes::install_github("MRCIEU/ieugwasr")
```

---

## ⚠️ Security Notice (OpenGWAS API Token)

Scripts accessing the OpenGWAS database (PheWAS and PheWAS-MR modules) require a personal JSON Web Token (JWT).
* **DO NOT** commit your active JWT token to this or any public repository.
* Populate `[YOUR_API_TOKEN_HERE]` locally in your R environment prior to script execution.

---

## License & Data Availability

* **License:** This project is open-source and its software components are licensed under the [MIT License](LICENSE).
* **Data Availability:** 
  * **Processed Spatial Data:** The processed spatial transcriptomics datasets generated in this study have been deposited in the NCBI Gene Expression Omnibus (GEO) database under accession number **GSE343246**. The dataset will be fully accessible to the public upon publication.
  * **Raw Imaging Data:** Due to their exceptionally large file size (approximately 2.5 TB), the raw multiplexed RNA-seqFISH image data are not hosted in a public online repository. However, they are securely archived and are available from the corresponding author upon reasonable request (e.g., via physical hard drive transfer).
  * **Genetic Summary Statistics:** The human genetic summary statistics used in the Mendelian Randomization and PheWAS analyses are publicly available through the MRC IEU OpenGWAS data infrastructure (https://gwas.mrcieu.ac.uk/).
  * **Execution:** Input dataset matrices should be downloaded and placed within the `./data/` directory to run the pipeline. All analytical outputs (processed AnnData objects, CSV summary tables, and vectorized graphics) are generated directly into the appropriate output folders upon execution.
