# Table S9: two-sample MR of HAS2 expression and 11 additional outcomes.
# Run from the repository root. Set OPENGWAS_JWT in your local R environment.
library(dplyr)
library(tidyr)
library(readr)
library(TwoSampleMR)

if (!nzchar(trimws(Sys.getenv("OPENGWAS_JWT")))) {
  stop("Set OPENGWAS_JWT locally before running this script.", call. = FALSE)
}

data_dir <- "data"
input_file <- file.path(data_dir, "HAS2_eQTL_GTEx_Portal.csv")
if (!file.exists(input_file)) {
  # Older GTEx exports used a space before 'Portal'.
  input_file <- file.path(data_dir, "HAS2_eQTL_GTEx Portal.csv")
}
if (!file.exists(input_file)) {
  stop("Place HAS2_eQTL_GTEx_Portal.csv in data/.", call. = FALSE)
}
output_file <- file.path(data_dir, "HAS2_Additional_Outcomes.csv")

target_ids <- c(
  "ebi-a-GCST90025949", # Height
  "ukb-b-10215",        # Hand grip strength (right)
  "ebi-a-GCST90025998", # Forced vital capacity (FVC)
  "ebi-a-GCST90020053", # Frailty index
  "ebi-a-GCST90000027", # Appendicular lean mass
  "ukb-b-8909",         # Body fat percentage
  "ukb-b-19393",        # Whole body fat mass
  "ebi-a-GCST90025994", # Body mass index
  "ebi-a-GCST90025982", # Heel bone mineral density T-score
  "ukb-b-16446",        # Basal metabolic rate
  "ukb-b-4711"          # Usual walking pace
)

# The fallback threshold applies to the full input, as in the original analysis.
eqtl <- read_csv(input_file, show_col_types = FALSE)
p_cutoff <- if (any(eqtl$`P-Value` < 5e-8, na.rm = TRUE)) 5e-8 else 1e-5
instruments <- eqtl %>%
  filter(`P-Value` < p_cutoff) %>%
  separate(`Variant Id`, into = c("chr", "pos", "ref", "alt", "build"),
           sep = "_", remove = FALSE) %>%
  mutate(
    N = case_when(
      Tissue == "Cells - Cultured fibroblasts" ~ 483,
      Tissue == "Artery - Tibial" ~ 584,
      Tissue == "Muscle - Skeletal" ~ 706,
      TRUE ~ 500
    ),
    # GTEx NES is per ALT allele. Orient the eQTL to the lowering allele.
    beta_harmonized = if_else(NES > 0, -NES, NES),
    effect_allele = if_else(NES > 0, ref, alt),
    other_allele = if_else(NES > 0, alt, ref),
    se = abs(NES / qnorm(`P-Value` / 2)),
    z2 = (beta_harmonized / se)^2,
    R2 = z2 / (z2 + N - 2),
    F_statistic = R2 * (N - 2) / (1 - R2)
  )

exposure_dat <- format_data(
  as.data.frame(instruments), type = "exposure", snp_col = "SNP Id",
  beta_col = "beta_harmonized", se_col = "se",
  effect_allele_col = "effect_allele", other_allele_col = "other_allele",
  pval_col = "P-Value", phenotype_col = "Tissue"
)
exposure_clumped <- clump_data(exposure_dat, clump_r2 = 0.01, clump_kb = 10000)

outcomes <- vector("list", length(target_ids))
for (i in seq_along(target_ids)) {
  id <- target_ids[i]
  message(sprintf("[%d/%d] %s", i, length(target_ids), id))
  result <- extract_outcome_data(snps = unique(exposure_clumped$SNP), outcomes = id)
  if (NROW(result) > 0L) {
    outcomes[[i]] <- result
  } else {
    message("No association returned for ", id)
  }
  Sys.sleep(3)
}
outcome_dat <- bind_rows(outcomes)
if (nrow(outcome_dat) == 0L) stop("No outcome associations were returned.")

final_dat <- harmonise_data(exposure_clumped, outcome_dat, action = 2) %>%
  filter(mr_keep)
if (nrow(final_dat) == 0L) stop("No variants remained after harmonisation.")

# Attach instrument strength only where the estimate used a single SNP.
strength <- instruments %>%
  transmute(exposure = Tissue, SNP = tolower(`SNP Id`), R2, F_statistic) %>%
  distinct(exposure, SNP, .keep_all = TRUE)
single_snp <- final_dat %>%
  distinct(id.exposure, id.outcome, exposure, SNP) %>%
  group_by(id.exposure, id.outcome) %>%
  filter(n() == 1L) %>%
  ungroup() %>%
  left_join(strength, by = c("exposure", "SNP")) %>%
  select(id.exposure, id.outcome, R2, F_statistic)

# For these 11 outcomes, report b on the GWAS scale. The legacy or* columns
# retain exponentiated coefficients for file compatibility, not odds ratios.
mr_results <- mr(final_dat)
summary_table <- generate_odds_ratios(mr_results) %>%
  left_join(single_snp, by = c("id.exposure", "id.outcome")) %>%
  select(exposure, outcome, method, nsnp, b, se, pval,
         or, or_lci95, or_uci95, R2, F_statistic)
write.csv(summary_table, output_file, row.names = FALSE)
message("Saved ", nrow(summary_table), " estimates to ", output_file)
