# Comprehensive Analytical Pipeline for HAS2-Associated Systemic Phenotypes

This repository contains the analysis scripts, archived summary statistics and figure-specific reproduction instructions for the manuscript

**"Has2 haploinsufficiency aggravates alveolar airspace enlargement and airway eosinophilia in a papain-induced mouse model of asthma–COPD overlap"**

*Authors:* Zhenting Wei$^{1,2}$, Takumi Kiwamoto$^{1*}$, Masashi Matsuyama$^{1}$, Kengo Nishino$^{1}$, Kai Kawashima$^{1}$, Kodai Ueda$^{1}$, Yuki Yabuuchi$^{1}$, Kai Yazaki$^{1}$, Kazufuni Yoshida$^{1}$, Yuko Morishima$^{1}$, Yuma Ito$^{3}$, Kosuke Tomimatsu$^{4}$, Yasuyuki Ohkawa$^{5}$, Nobuyuki Hizawa$^{1}$  

*Affiliations:*
1. *Department of Pulmonary Medicine, Institute of Medicine, University of Tsukuba, Tsukuba, Japan*
2. *Department of Pulmonary Medicine, Doctoral Program in Medical Sciences, Graduate School of Comprehensive Human Sciences, University of Tsukuba, Tsukuba, Ibaraki, Japan*
3. *High-Depth Omics Initiatives for Innovation, Joint Research Department, Medical Institute of Bioregulation, Kyushu University, Fukuoka, Japan*
4. *Division of Pathological Genomics, Medical Institute of Bioregulation, Kyushu University, Fukuoka, Japan*
5. *Division of Transcriptomics, Medical Institute of Bioregulation, Kyushu University, Fukuoka, Japan*

Accepted for publication in *Cells* on 27 November 2026 (manuscript cells-4703774).

The repository root contains the current analysis scripts and instructions. A versioned Zenodo archive is planned.

---

## Overview

This repository provides code and analytical workflows for our study of the *HAS2*-associated spatial microenvironment and its systemic functional impact. The analysis is structured into two main arms:

1. **Spatial Transcriptomics (RNA-seqFISH):** Quality control, Harmony integration, cell type annotation, local indicators of spatial association (LISA), spatial co-detection network composition, and candidate-gene screening using a fixed input list.
2. **Genetic Epidemiology & Functional Genomics:** Bayesian genetic colocalization, single-instrument and phenome-wide Mendelian Randomization (MR), and Phenome-Wide Association Screening (PheWAS) across OpenGWAS traits.

---

## Biological & Statistical Philosophy

To ensure rigorous scientific integrity and adhere to the rigorous peer-review standards expected by *Cells*, this pipeline implements strict analytical safeguards:

* **Spatial study design.** The spatial dataset includes one mouse in each of three groups (WT–PBS, WT–papain and *Has2* heterozygote–papain). Left and right lung sections are anatomical observations from that mouse. Figure 4 ranks candidates descriptively. Section consistency is a ranking priority.
* **Spatial interpretation.** Coordinates and neighboring observations describe regional RNA co-detection. Protein localization and cell–cell signaling were not tested here.
* **Spatial QC and Figure S10.** The [spatial methods](RNA-seqFISH_README.md#quality-control-and-figure-s10-eligibility) specify the observation filters and the expression threshold for each cell-type/gene comparison.
* **Figure 4 inputs and ranking.** Two [dated reconstructions of the candidate list](figure4_omnipath_check/README.md) recover the published top ten in each region. The full original candidate list is unavailable. The [spatial workflow](RNA-seqFISH_README.md) gives section counts and ranking rules.
* **MR visualization:** Figure 6D(a) and D(c) show coefficients and 95% confidence intervals on their source scales. Panels D(b) and E show odds ratios on a logarithmic axis.
* **Directional Allele Alignment:** All PheWAS summary statistics are programmatically standardized to the ***HAS2*-downregulating allele** (`rs34048318-A` and `rs10505411-G`) after checking the reported target alleles and, for proxy rows, their reported phase mappings.
* **Single-instrument MR:** Table 2 reports a Wald ratio for each tissue. Each estimate uses one SNP, so between-instrument heterogeneity and MR-Egger diagnostic tests are inapplicable.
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
├── 6_Spatial LISA Co-detection Analysis.py                                    # Local indicators of spatial association
├── 7_Spatial_Composition_Analysis.py                                          # Spatial microenvironment composition
├── 8_discover_microenvironment_signals_and_plot_Fig4.py                       # Figure 4 section counts, fixed candidate universe and ranking
├── FigS8-9_generate_high_mag_overlays_other_targets.py                        # Automated generation of anatomical overlays for S8/S9
├── Fig5_S13_HPA.r                                                             # HPA Single-cell transcriptomics dot plots
├── Fig6ABC_coloc.r                                                            # Run revised Figure 6A–C
├── figure6abc/                                                                # Regional inputs and submitted analysis/plot scripts
├── figure6de/                                                                 # Reproduce the revised Figure 6D–E forest plots
├── table2/                                                                    # Recalculate the two FEV1/FVC Wald ratios
├── TableS7_MR.r                                                               # Targeted MR across 23 outcomes (Table S9)
├── Fig7_1_PheWAS_Extraction.r                                                 # OpenGWAS PheWAS extraction (with checkpoints)
├── Fig7_2_PheWAS_Alignment_Export.r                                           # Downregulating allele alignment & export
└── data/                                                                      # Shared input/output data directory
```

---

## Pipeline Modules & Manuscript Mapping

| Manuscript Target | Analytical Description | Primary Script(s) | Platform |
| :--- | :--- | :--- | :--- |
| **Figure 3** | RNA-seqFISH Spatial QC, Cell Composition & LISA Co-detection | `1_*` to `7_*` | Python |
| **Figure 4 & Table S6** | Fixed candidate screening and section-level ranking | `8_discover_microenvironment_signals_and_plot_Fig4.py` | Python |
| **Figure S8 & S9** | High-Mag Anatomical Merged Overlays (Mmp9 & Clec10a) | `FigS8-9_generate_high_mag_overlays_other_targets.py` | Python |
| **Figure 5 & S13** | Systemic Cell-Type Specificity (HPA Data) | `Fig5_S13_HPA.r` | R |
| **Figure 6A–C and Table S8** | Cultured fibroblast HAS2 expression and FEV1/FVC (GCST007431) | [Instructions](Fig6ABC_coloc.md), `Fig6ABC_coloc.r` | R + Python |
| **Figure 6D–E** | Reproduce the forest plots from the archived MR estimates | [Figure 6D–E instructions](figure6de/README.md) | Python |
| **Table 2** | Recalculate FEV1/FVC Wald ratios from harmonized SNP coefficients | [Table 2 instructions](table2/README.md) | Base R |
| **Table S7** | HPA cell-type expression data used for Figure 5 | `Fig5_S13_HPA.r` | R |
| **Table S9** | Archived MR results for the main and additional outcomes | [MR results export](figure6de/HAS2_All_Outcomes_with_F_stat_final.csv) | CSV |

For optional new OpenGWAS analyses, follow the [23-outcome MR workflow](TableS7_MR.md) or the [additional 11-outcome MR workflow](table_s9_11/README.md).
| **Figure 7 and Tables S3–S4** | Target-oriented PheWAS, variant-specific correction, and volcano plots | [Figure 7 instructions](figure7/README.md) | Python 3 + R |

---

## Critical Configured Constants

* **Spatial neighbors.** For Figure 4, six nearest neighbors per observation are computed within each section using micrometer coordinates. See the [section map](data/spatial_section_manifest.csv) and [spatial methods](RNA-seqFISH_README.md).
* **Figure 4 and Table S6.** The log₂ fold-change pseudocount is 0.001. Candidates require a mean expression above 0.05 in the *Has2* heterozygote–papain group.
* **Supplementary Figure S10.** The heatmap uses a pseudocount of 0.01 on linear normalized group means. A cell type needs at least 10 observations in each group and the gene must be detected in at least 10% of observations in either group.
* **Spatial Z scores.** A constant of 1e−9 stabilizes the standardization.

---

## System Requirements & Prerequisites

### Python dependencies
```bash
python -m pip install numpy pandas scipy anndata "scanpy[leiden]" harmonypy squidpy matplotlib seaborn scikit-learn Pillow
```

### R dependencies

The offline [Figure 6A–C workflow](Fig6ABC_coloc.md) was verified with R 4.5.0 and `coloc` 5.2.3. Use the versions listed there for pixel-level comparisons.

```R
install.packages(c("ggplot2", "dplyr", "patchwork", "viridis", "ggrepel", "tidyr", "readr", "stringr", "forcats", "httr", "jsonlite"))

install.packages("remotes")
remotes::install_version("coloc", version = "5.2.3", upgrade = "never")

# Optional live MR workflows also use TwoSampleMR and ieugwasr:
# remotes::install_github("MRCIEU/TwoSampleMR")
# remotes::install_github("MRCIEU/ieugwasr")
```

---

## ⚠️ Security Notice (OpenGWAS API Token)

Scripts accessing the OpenGWAS database (PheWAS and PheWAS-MR modules) require a personal JSON Web Token (JWT).
* **DO NOT** commit your active JWT token to this or any public repository.
* For new Figure 7 requests, set the environment variable `OPENGWAS_JWT` locally. The archived Figure 7 analysis and plotting steps run offline.

---

## License & Data Availability

* **License:** Author-written analysis code is available under the [MIT License](LICENSE). Third-party software and source datasets are subject to their respective providers’ terms.
* **Data Availability:** 
  * **Processed Spatial Data:** The processed spatial transcriptomics datasets generated in this study have been deposited in the NCBI Gene Expression Omnibus (GEO) database under accession number **GSE343246**. The dataset will be fully accessible to the public upon publication.
  * **Animal-level BAL data:** Individual-animal BAL measurements for Figure 1B(b) and the plotting code for that panel are excluded from this release.
  * **Raw Imaging Data:** Due to their exceptionally large file size (approximately 2.5 TB), the raw multiplexed RNA-seqFISH image data are not hosted in a public online repository. However, they are securely archived and are available from the corresponding author upon reasonable request (e.g., via physical hard drive transfer).
  * **Genetic Summary Statistics:** The human genetic summary statistics used in the Mendelian Randomization and PheWAS analyses are publicly available through the MRC IEU OpenGWAS data infrastructure (https://gwas.mrcieu.ac.uk/).
  * **Execution:** Input dataset matrices should be downloaded and placed within the `./data/` directory to run the pipeline. Each workflow specifies its inputs, outputs and which steps can be repeated from the archived data.
