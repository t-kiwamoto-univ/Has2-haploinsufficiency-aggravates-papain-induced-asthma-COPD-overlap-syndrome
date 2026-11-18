# ==============================================================================
# HAS2 PheWAS Data Alignment and Table Export Pipeline (Publication Ready)
# Description: Aligns GWAS effect estimates to HAS2-downregulating alleles 
#              and applies strict Bonferroni multiple testing correction.
# ==============================================================================
library(dplyr)
library(readr)

# 1. Path Setup (Universal Relative Path)
dir_path <- "./data/screening"
if (!dir.exists(dir_path)) {
  stop("Directory not found. Please run the extraction script first.")
}
setwd(dir_path)

# 2. Data Loading
data_file <- "rs34048318_rs10505411_GWAS_Checkpoint.csv"
if (!file.exists(data_file)) {
  stop(paste("Data file not found:", data_file))
}
all_data <- read_csv(data_file, show_col_types = FALSE)

# ==============================================================================
# 3. Force Directional Alignment & Strict Multiple Testing Correction
# CRITICAL FIX: Bonferroni correction must be calculated on the FULL dataset 
# before applying any P-value filters to ensure statistical validity (Resolves M8).
# ==============================================================================
aligned_data <- all_data %>%
  mutate(
    beta = as.numeric(beta),
    p = as.numeric(p),
    
    # Define reference HAS2-downregulating allele per variant
    target_ea = case_when(
      rsid == "rs34048318" ~ "A",
      rsid == "rs10505411" ~ "G",
      TRUE ~ ea
    ),
    
    # Alignment: Invert beta sign if reported effect allele differs from target (Resolves M2)
    aligned_beta = ifelse(toupper(ea) == target_ea, beta, -beta),
    aligned_ea   = target_ea,
    aligned_nea  = ifelse(toupper(ea) == target_ea, nea, ea)
  ) %>%
  # Apply Bonferroni correction independently per SNP based on total traits tested
  group_by(rsid) %>%
  mutate(
    p_bonferroni = p.adjust(p, method = "bonferroni"),
    bonferroni_sig = ifelse(p_bonferroni < 0.05, "Yes", "No"),
    
    # Format metrics for clean table export: Beta in standard decimal (+/-)
    Beta_formatted   = sprintf("%+.3f", aligned_beta),
    P_formatted      = sprintf("%.2e", p),
    P_bonf_formatted = sprintf("%.2e", p_bonferroni)
  ) %>%
  ungroup()

# 4. Filter for Export 
# We filter HERE, strictly after the multiple testing penalty has been accurately applied.
# Exporting nominally significant traits (p < 0.05) to keep supplementary tables concise,
# while clearly indicating which ones survived Bonferroni correction.
export_data <- aligned_data %>%
  filter(p < 0.05) %>%
  arrange(as.numeric(p))

# ==============================================================================
# 5. Supplementary Table Output for rs34048318 (Fibroblast eQTL)
# ==============================================================================
data_rs34 <- export_data %>% 
  filter(rsid == "rs34048318") %>%
  select(
    `SNP ID` = rsid,
    `Trait` = trait,
    `Effect Allele (HAS2 Down)` = aligned_ea,
    `Non-Effect Allele` = aligned_nea,
    `Beta (HAS2 Down Effect)` = Beta_formatted,
    `Nominal P-value` = P_formatted,
    `Bonferroni P-value` = P_bonf_formatted,
    `Bonferroni Significant` = bonferroni_sig,
    `Dataset ID` = id
  )

write_csv(data_rs34, "Supplemental_Table_rs34048318_HAS2down_corrected.csv")

# ==============================================================================
# 6. Supplementary Table Output for rs10505411 (Muscle eQTL)
# ==============================================================================
data_rs10 <- export_data %>% 
  filter(rsid == "rs10505411") %>%
  select(
    `SNP ID` = rsid,
    `Trait` = trait,
    `Effect Allele (HAS2 Down)` = aligned_ea,
    `Non-Effect Allele` = aligned_nea,
    `Beta (HAS2 Down Effect)` = Beta_formatted,
    `Nominal P-value` = P_formatted,
    `Bonferroni P-value` = P_bonf_formatted,
    `Bonferroni Significant` = bonferroni_sig,
    `Dataset ID` = id
  )

write_csv(data_rs10, "Supplemental_Table_rs10505411_HAS2down_corrected.csv")

message(">> Success! Directionally aligned and Bonferroni-corrected PheWAS tables generated successfully.")
