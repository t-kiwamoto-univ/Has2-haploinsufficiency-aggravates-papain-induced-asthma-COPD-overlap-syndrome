# ==============================================================================
# HAS2 eQTL -> All Outcomes MR Analysis Pipeline (Robust API Request Version)
# ==============================================================================

# 1. Environment Setup & Authentication
# OpenGWAS reads the token from the caller's environment.
if (trimws(Sys.getenv("OPENGWAS_JWT")) %in% c("", "[YOUR_API_TOKEN_HERE]")) {
  stop("Set OPENGWAS_JWT in your local environment before running the 23-outcome analysis.", call. = FALSE)
}

library(dplyr)
library(tidyr)
library(readr)
library(TwoSampleMR)

# 2. Path Setup and Target ID Definition
# Universal relative path for cross-platform reproducibility
dir_path   <- "./data/"
if (!dir.exists(dir_path)) {
  dir.create(dir_path, recursive = TRUE)
}

input_file <- paste0(dir_path, "HAS2_eQTL_GTEx_Portal.csv")
res_csv    <- paste0(dir_path, "HAS2_All_Outcomes_with_F_stat.csv")

# Clean list of 23 target outcomes corresponding to validated IEU OpenGWAS IDs
outcome_ids <- c(
  "ukb-b-19657",                 # Forced expiratory volume in 1 second (FEV1)
  "ebi-a-GCST90018120",          # IPF
  "finn-b-J10_ASTHMA_MAIN",      # Asthma
  "finn-b-J10_BRONCHIECTASIS",   # Bronchiectasis
  "finn-b-J10_COPD",             # COPD
  "ebi-a-GCST006414",            # Atrial fibrillation
  "ebi-a-GCST90013868",          # Coronary Artery Disease (CAD)
  "ukb-b-14057",                 # Hypertension (self-reported)
  "ebi-a-GCST009541",            # Heart Failure (HF)
  "ebi-a-GCST006908",            # Ischemic Stroke
  "ebi-a-GCST006906",            # Stroke disorder
  "ebi-a-GCST006907",            # Ischemic Stroke (large artery atherosclerosis)
  "ebi-a-GCST006909",            # Ischemic stroke (small-vessel)
  "ebi-a-GCST006910",            # Ischemic stroke (cardioembolic)
  "finn-b-M13_OSTEOPOROSIS",     # Osteoporosis
  "ebi-a-GCST90091033",          # NAFLD / NASH
  "finn-b-E4_DM2_STRICT",        # Type 2 Diabetes
  "ieu-b-2",                     # Alzheimer's disease
  "finn-b-F5_DEMENTIA",          # Dementia
  "finn-b-F5_VASCDEM",           # Vascular Dementia
  "ebi-a-GCST006701",            # Parental longevity (father's attained age)
  "ebi-a-GCST006696",            # Parental longevity (mother's attained age)
  "ebi-a-GCST006697"             # Parental longevity (combined parental attained age)
)

# ------------------------------------------------------------------------------
# STEP 1: Exposure Data Preprocessing & Instrument Strength (F-statistic) Calculation
# ------------------------------------------------------------------------------
raw_data <- read_csv(input_file, show_col_types = FALSE)

processed_data <- raw_data %>%
  separate(`Variant Id`, into = c("chr", "pos", "ref", "alt", "build"), sep = "_", remove = FALSE) %>%
  mutate(
    `SNP Id` = tolower(gsub("[[:space:]]", "", `SNP Id`)),
    initial_effect_allele = alt,
    initial_other_allele = ref,
    is_significant = `P-Value` < 5e-8
  )

# Relax threshold to standard eQTL significance if no genome-wide significant variants exist
if(sum(processed_data$is_significant) == 0) {
  processed_data$is_significant <- processed_data$`P-Value` < 1e-5
}

processed_data <- processed_data %>%
  filter(is_significant) %>%
  mutate(
    N = case_when(
      Tissue == "Cells - Cultured fibroblasts" ~ 483,
      Tissue == "Artery - Tibial" ~ 584,
      Tissue == "Muscle - Skeletal" ~ 706,
      TRUE ~ 500
    ),
    beta_harmonized = ifelse(NES > 0, -NES, NES),
    effect_allele = ifelse(NES > 0, initial_other_allele, initial_effect_allele),
    other_allele = ifelse(NES > 0, initial_effect_allele, initial_other_allele),
    se = abs(NES / qnorm(`P-Value` / 2)),
    t_stat = beta_harmonized / se,
    R2 = (t_stat^2) / (t_stat^2 + (N - 2)),
    F_statistic = (R2 * (N - 2)) / (1 - R2)
  )

exposure_dat <- format_data(
  processed_data,
  type = "exposure",
  snp_col = "SNP Id",
  beta_col = "beta_harmonized",
  se_col = "se",
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  pval_col = "P-Value",
  phenotype_col = "Tissue"
)

# Collapse exact repeats only. Conflicting values must not duplicate an MR estimate.
f_stats_lookup <- processed_data %>%
  transmute(exposure = Tissue, SNP = `SNP Id`, R2, F_statistic) %>%
  distinct()
if (anyDuplicated(f_stats_lookup[c("exposure", "SNP")]) > 0L) {
  stop("Conflicting instrument strengths for the same tissue and SNP.", call. = FALSE)
}

# Perform linkage disequilibrium (LD) clumping.
exposure_clumped <- clump_data(exposure_dat, clump_r2 = 0.01, clump_kb = 10000)

# ------------------------------------------------------------------------------
# STEP 2: Robust Outcome Data Extraction (API Rate-Limit Protection)
# ------------------------------------------------------------------------------
cat("\n[Robust API Mode] Initiating sequential extraction of outcome data (with 3s cooldowns)...\n")

outcome_data_list <- list()

for (i in 1:length(outcome_ids)) {
  target_id <- outcome_ids[i]
  cat(sprintf(" -> [%d / %d] Extracting: %s ... ", i, length(outcome_ids), target_id))
  
  # tryCatch prevents the entire loop from crashing due to single network/API failures
  single_outcome <- tryCatch({
    extract_outcome_data(snps = exposure_clumped$SNP, outcomes = target_id)
  }, error = function(e) {
    cat("[Failed - Skipped due to API error] ")
    return(NULL)
  })
  
  if (!is.null(single_outcome) && nrow(single_outcome) > 0) {
    outcome_data_list[[length(outcome_data_list) + 1]] <- single_outcome
    cat("Success\n")
  } else {
    cat("No data found or skipped\n")
  }
  
  # 3-second sleep interval to prevent API bans (HTTP 429 Too Many Requests)
  Sys.sleep(3)
}

# Bind extracted list into a single dataframe
if (length(outcome_data_list) == 0) {
  stop("Critical Error: No valid outcome data could be retrieved. Please verify your internet connection and API token (JWT).")
}
outcome_dat_combined <- bind_rows(outcome_data_list)

# ------------------------------------------------------------------------------
# STEP 3: Harmonization, MR Execution, and Data Compilation
# ------------------------------------------------------------------------------
cat("\n[STEP 3] Harmonizing exposure and outcome datasets (action = 2)...\n")
harmonized_dat <- harmonise_data(exposure_dat = exposure_clumped, outcome_dat = outcome_dat_combined, action = 2)
final_dat <- harmonized_dat %>% filter(mr_keep == TRUE)
if (nrow(final_dat) == 0L) stop("No instruments remained after harmonisation.", call. = FALSE)
if (anyDuplicated(final_dat[c("id.exposure", "id.outcome", "SNP")]) > 0L) {
  stop("Duplicate harmonised SNP for an exposure and outcome.", call. = FALSE)
}

cat("[STEP 4] Executing Mendelian Randomization analyses...\n")
mr_results <- mr(final_dat)
res_single <- generate_odds_ratios(mr_results)

# Identify the actual instrument after outcome-specific harmonisation.
# SNP-specific strength is defined here only for single-instrument estimates.
single_instruments <- final_dat %>%
  select(id.exposure, id.outcome, exposure, SNP) %>%
  group_by(id.exposure, id.outcome) %>%
  filter(n() == 1L) %>%
  ungroup() %>%
  mutate(nsnp = 1L)

final_summary <- res_single %>%
  left_join(single_instruments, by = c("id.exposure", "id.outcome", "exposure", "nsnp")) %>%
  left_join(f_stats_lookup, by = c("exposure", "SNP"), na_matches = "never") %>%
  select(exposure, outcome, method, nsnp, b, se, pval, or, or_lci95, or_uci95, R2, F_statistic,
         id.exposure, id.outcome, SNP) %>%
  arrange(outcome, exposure)
if (nrow(final_summary) != nrow(mr_results)) {
  stop("Instrument-strength join changed the number of MR estimates.", call. = FALSE)
}
unresolved <- with(final_summary, nsnp == 1L &
                     (is.na(SNP) | !nzchar(SNP) | !is.finite(R2) | !is.finite(F_statistic)))
if (any(unresolved)) {
  stop("A single-SNP estimate has no unique harmonised SNP or finite instrument strength.", call. = FALSE)
}

# Print and export final results
print(as.data.frame(final_summary))
write.csv(final_summary, res_csv, row.names = FALSE)
cat("\n[Process Complete] Integrated MR results with F-statistics successfully saved to:\n", res_csv, "\n")