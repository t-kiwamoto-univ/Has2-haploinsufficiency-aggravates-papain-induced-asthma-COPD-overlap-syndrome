# ==============================================================================
# HAS2 PheWAS Data Alignment and Table Export Pipeline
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
all_data <- read_csv(data_file, show_col_types = FALSE)

# 3. Force Directional Alignment to HAS2-Downregulating Allele
aligned_data <- all_data %>%
  filter(as.numeric(p) < 0.05) %>%
  mutate(
    beta = as.numeric(beta),
    p = as.numeric(p),
    
    # Define reference HAS2-downregulating allele per variant
    target_ea = case_when(
      rsid == "rs34048318" ~ "A",
      rsid == "rs10505411" ~ "G",
      TRUE ~ ea
    ),
    
    # Alignment: Invert beta sign if reported effect allele differs from HAS2-down allele
    aligned_beta = ifelse(toupper(ea) == target_ea, beta, -beta),
    aligned_ea   = target_ea,
    aligned_nea  = ifelse(toupper(ea) == target_ea, nea, ea),
    
    # Format metrics for clean table export
    Beta_formatted = sprintf("%.2e", aligned_beta),
    P_formatted    = sprintf("%.2e", p)
  )

# ==============================================================================
# 4. Supplementary Table Output for rs34048318 (Fibroblast eQTL)
# ==============================================================================
data_rs34 <- aligned_data %>% 
  filter(rsid == "rs34048318") %>%
  select(
    `SNP ID` = rsid,
    `Trait` = trait,
    `Effect Allele (HAS2 Down)` = aligned_ea,
    `Non-Effect Allele` = aligned_nea,
    `Beta (HAS2 Down Effect)` = Beta_formatted,
    `P-value` = P_formatted,
    `Dataset ID` = id
  ) %>%
  arrange(as.numeric(`P-value`))

write_csv(data_rs34, "Supplemental_Table_rs34048318_HAS2down.csv")

# ==============================================================================
# 5. Supplementary Table Output for rs10505411 (Muscle eQTL)
# ==============================================================================
data_rs10 <- aligned_data %>% 
  filter(rsid == "rs10505411") %>%
  select(
    `SNP ID` = rsid,
    `Trait` = trait,
    `Effect Allele (HAS2 Down)` = aligned_ea,
    `Non-Effect Allele` = aligned_nea,
    `Beta (HAS2 Down Effect)` = Beta_formatted,
    `P-value` = P_formatted,
    `Dataset ID` = id
  ) %>%
  arrange(as.numeric(`P-value`))

write_csv(data_rs10, "Supplemental_Table_rs10505411_HAS2down.csv")

message(">> Success! Directionally aligned PheWAS tables generated successfully.")