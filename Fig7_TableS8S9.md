# Phenome-Wide Association Screening (PheWAS) Pipeline
**(HAS2 Tissue-Specific eQTL Variants)**

This repository contains the two-stage R pipeline designed to perform a Phenome-Wide Association Screening (PheWAS) across thousands of human traits from the OpenGWAS database, evaluating the systemic consequences of tissue-specific *HAS2* downregulation.

## Biological & Statistical Rationale

To explore the tissue-specific paradox of *HAS2* expression across the human phenome, this pipeline evaluates two key functional variants:
* **`rs34048318`**: Cultured fibroblast-specific *HAS2* cis-eQTL.
* **`rs10505411`**: Skeletal/smooth muscle-specific *HAS2* cis-eQTL.

### Mathematical Alignment Standard
Raw GWAS summary statistics often report effect sizes ($\beta$) with respect to arbitrary reference alleles. To guarantee 100% directional transparency, Script 2 mathematically standardizes all extracted statistics to the ***HAS2*-downregulating allele** (`rs34048318-A` and `rs10505411-G`). If a dataset reports an effect relative to the alternative allele, the beta sign is programmatically inverted ($\beta_{aligned} = -\beta_{raw}$). Consequently, a positive aligned Beta directly indicates an increased risk/value under genetically predicted *HAS2* suppression.

## Prerequisites

R environment equipped with the following packages:
```R
install.packages(c("dplyr", "tidyr", "readr", "stringr"))
# ieugwasr must be installed via API (remotes::install_github("MRCIEU/ieugwasr"))
```

## Directory Structure

Universal relative paths (`./data/screening/`) are used to ensure cross-platform compatibility:

```text
.
├── 1_PheWAS_Extraction.R
├── 2_PheWAS_Alignment_Export.R
└── data/
    └── screening/ (Generated automatically)
```

## Execution

To ensure computational reproducibility, the pipeline is designed to be executed directly from the command line. Ensure your OpenGWAS API token is properly configured in the script before running.

Navigate to the project directory and execute the extraction script:

```bash
Rscript 1_PheWAS_Extraction.R
```

*Note: The script includes automated checkpointing. If the execution is interrupted due to server timeouts or network loss, simply re-run the `Rscript 1_PheWAS_Extraction.R` command. The pipeline will automatically detect the `GWAS_Done_IDs.txt` log file and resume extraction precisely from where it stopped, preventing duplicate API requests.*

After the extraction is fully completed, run the alignment script to generate the final formatted tables:

```bash
Rscript 2_PheWAS_Alignment_Export.R
```

## Outputs

All outputs are written directly to `./data/screening/`:

1. **`rs34048318_rs10505411_GWAS_Checkpoint.csv`**: Raw extracted summary statistics checkpoint file.
2. **`Supplemental_Table_rs34048318_HAS2down.csv`**: Harmonized PheWAS summary table for Fibroblast *HAS2* eQTL, sorted by significance.
3. **`Supplemental_Table_rs10505411_HAS2down.csv`**: Harmonized PheWAS summary table for Muscle *HAS2* eQTL, sorted by significance.