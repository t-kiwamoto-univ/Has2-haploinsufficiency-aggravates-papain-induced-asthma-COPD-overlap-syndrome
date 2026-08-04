# Robust Mendelian Randomization (MR) Pipeline 
**(HAS2 eQTL to Systemic Phenomes)**

This repository contains the advanced R script used to execute a Phenome-Wide Mendelian Randomization (PheWAS-MR) screening, evaluating the causal associations of tissue-specific *HAS2* expressions across 23 distinct human systemic outcomes. 

## Biological & Statistical Rationale

This pipeline strictly complies with the STROBE-MR guidelines expected by rigorous peer-reviewed journals such as *Frontiers in Immunology*. 

1. **Instrument Strength Validation:** The script automatically calculates both the variance explained ($R^{2}$) and the F-statistic for every genetic instrument. These metrics are deeply integrated into the final output table, providing transparent, objective proof against Weak Instrument Bias ($F > 10$).
2. **Robust Data Acquisition:** To process numerous outcomes consecutively against the MRC IEU OpenGWAS infrastructure, the script incorporates an automated `tryCatch` loop coupled with regulated system timeouts (`Sys.sleep()`). This completely prevents the pipeline from crashing due to transient network failures or automated API rate-limiting (HTTP 429 Bans), ensuring seamless cross-platform reproducibility.

## Prerequisites

R environment with the following packages installed:
```R
install.packages(c("dplyr", "tidyr", "readr"))
# Please ensure the 'TwoSampleMR' package is properly installed via remotes/devtools.
```

## Security Warning (API Token)

For the script to access specific restricted datasets via the OpenGWAS API, you must provide your personal JSON Web Token (JWT).
**Crucial:** Open the script and replace `[YOUR_API_TOKEN_HERE]` with your actual token. **Never commit your active JWT to a public repository (e.g., GitHub).**

## Directory Structure

The script employs universal relative pathing for straightforward execution across any operating system (Windows/macOS/Linux). Ensure the target exposure dataset exists in the designated path:

```text
.
├── script_name.R
└── data/
    ├── HAS2_eQTL_GTEx_Portal.csv
    └── (Outputs will be automatically generated here)
```

## Outputs

All processed summaries are saved to the `./data/` directory:

*   **`HAS2_All_Outcomes_with_F_stat.csv`**: The comprehensive analytical output matrix. It contains harmonized causal estimates (Beta, standard error, P-value), calculated Odds Ratios (OR) with 95% Confidence Intervals, and critically, the $R^{2}$ and F-statistics to transparently confirm the validity of the *HAS2* eQTL instruments for each specific tissue/phenotype pairing.