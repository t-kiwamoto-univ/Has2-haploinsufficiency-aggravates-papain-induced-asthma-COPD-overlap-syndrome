# Table 2 instructions

[Open the current Table 2 instructions](table2/README.md)

Recalculate the two FEV1/FVC Wald ratios from the included harmonized SNP coefficients using base R.

<details>
<summary>Archived instructions for Table2_MR.r</summary>

# Mendelian Randomization (MR) Analysis Export Pipeline
**(HAS2 Expression -> FEV1/FVC)**

This repository contains the R script utilized to formally execute the Mendelian Randomization (MR) analysis, evaluate instrumental validity, and systematically export the causal estimates for the manuscript. 

## Biological & Statistical Rationale

This script is designed with absolute transparency in mind to meet the rigorous peer-review standards of *Frontiers in Immunology*. 

When utilizing a single valid genetic instrument ($nsnp = 1$)—such as highly specific, tissue-restricted *HAS2* eQTLs—standard pleiotropy and heterogeneity tests are mathematically incomputable. Rather than silently skipping these steps, this script explicitly executes the `mr_heterogeneity()` and `mr_pleiotropy_test()` functions and logs the inevitable `N/A` output. This proactive logging provides definitive proof to reviewers that the absence of these metrics in the manuscript is a mathematical constraint of single-instrument MR, not an analytical omission.

## Prerequisites

Ensure you have R installed along with the following packages:

```R
install.packages("dplyr")
# TwoSampleMR should be pre-installed and loaded in your workspace prior to running this script
```

## Directory Structure

The script employs universal relative pathing (`./data/`). Please assure your working directory matches the structure below. The script requires the pre-processed `final_dat` object to be active in your R environment.

```text
.
├── script_name.R
└── data/
    └── (Outputs will be generated automatically here)
```

## Outputs

To ensure computational reproducibility, the script simultaneously prints to the console and writes to a time-stamped log file using `sink(split = TRUE)`. All outputs are saved to the `./data/` directory:

1. **`HAS2_FEV1FVC_MR_Final_Report.log`**: A complete, time-stamped text record of the console output, documenting the exact effect sizes, standard errors, and the attempted heterogeneity/pleiotropy evaluations.
2. **`HAS2_FEV1FVC_MR_Results.csv`**: The primary summary table containing exposure, outcome, MR method, SNP count, Beta, standard error, P-value, and 95% Confidence Intervals (formatted for direct manuscript inclusion).
3. **`HAS2_FEV1FVC_SingleSNP_Data.csv`**: Extracted causal estimates for individual SNPs, structured specifically for downstream data visualization (e.g., Forest Plots in GraphPad Prism or ggplot2).

</details>
