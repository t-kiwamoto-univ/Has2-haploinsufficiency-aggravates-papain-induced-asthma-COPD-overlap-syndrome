# HAS2 23-outcome MR (the filename predates the revised Table S9 numbering).
# Start from the repository root: Rscript TableS7_MR.r
library(dplyr)
library(tidyr)
library(readr)
library(TwoSampleMR)
source("mr_association_probe.R")

input_file <- file.path("data", "HAS2_eQTL_GTEx_Portal.csv")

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

prepare_exposures <- function(destination) {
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
  if (!nrow(exposure_clumped)) stop("No instruments remained after clumping.")
  saveRDS(list(exposure = exposure_clumped, strengths = f_stats_lookup),
          file.path(destination, "prepared.rds"))
  writeLines(outcome_ids, file.path(destination, "ids.txt"))
}

fetch_outcome <- function(prepared, id, destination) {
  if (!id %in% outcome_ids) stop("Unexpected GWAS ID.")
  snps <- unique(readRDS(prepared)$exposure$SNP)
  outcome <- extract_outcome_data(snps = snps, outcomes = id)
  if (!is.null(outcome) && !is.data.frame(outcome)) stop("Unexpected outcome response.")
  n <- NROW(outcome)
  returned <- character()
  if (n > 0L) {
    required <- c("id.outcome", "SNP", "beta.outcome", "se.outcome",
                  "effect_allele.outcome", "other_allele.outcome")
    if (!all(required %in% names(outcome)) || !all(outcome$id.outcome %in% id) ||
        !all(outcome$SNP %in% snps) || anyDuplicated(outcome$SNP)) {
      stop("Unexpected outcome response.")
    }
    returned <- as.character(outcome$SNP)
  }
  missing <- setdiff(snps, returned)
  if (length(probe_missing_targets(missing, id))) {
    # Never turn a conflicting or unformatted association into a cached absence.
    stop("Follow-up association returned for a missing target; retry this study.")
  }
  status <- ifelse(snps %in% returned, "returned", "absent_after_direct_and_proxy_queries")
  write.csv(data.frame(id = id, SNP = snps, status = status),
            file.path(destination, "target_status.csv"), row.names = FALSE)
  if (n > 0L) saveRDS(outcome, file.path(destination, "outcome.rds"))
  writeLines(as.character(n), file.path(destination, "count.txt"))
}

empty_summary <- function() {
  data.frame(exposure = character(), outcome = character(), method = character(), nsnp = integer(),
             b = numeric(), se = numeric(), pval = numeric(), or = numeric(),
             or_lci95 = numeric(), or_uci95 = numeric(), R2 = numeric(), F_statistic = numeric(),
             id.exposure = character(), id.outcome = character(), SNP = character())
}

estimate <- function(prepared, receipt_paths) {
  if (!length(receipt_paths)) return(empty_summary())
  inputs <- readRDS(prepared)
  exposure_clumped <- inputs$exposure
  f_stats_lookup <- inputs$strengths
  outcome_dat_combined <- bind_rows(lapply(receipt_paths, readRDS))
  cat("\n[STEP 3] Harmonizing exposure and outcome datasets (action = 2)...\n")
  harmonized_dat <- harmonise_data(exposure_dat = exposure_clumped, outcome_dat = outcome_dat_combined, action = 2)
  final_dat <- harmonized_dat %>% filter(mr_keep == TRUE)
  if (nrow(final_dat) == 0L) return(empty_summary())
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
  final_summary
}

main <- function(args) {
  # Current ieugwasr raises errors for non-success HTTP responses.
  if (utils::packageVersion("ieugwasr") < "1.1.0") stop("Install ieugwasr >= 1.1.0.")
  if (!length(args)) {
    candidates <- if (.Platform$OS.type == "windows") c("python", "python3") else c("python3", "python")
    python <- Sys.getenv("MR23_PYTHON")
    if (!nzchar(python)) {
      paths <- unname(Sys.which(candidates))
      if (!any(nzchar(paths))) stop("Python 3.8+ is required. Set MR23_PYTHON to its full path.")
      python <- paths[nzchar(paths)][1L]
    }
    versions <- vapply(c("TwoSampleMR", "ieugwasr", "dplyr", "tidyr", "readr", "httr", "jsonlite"),
                       function(p) as.character(utils::packageVersion(p)), character(1))
    rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
    status <- system2(python, shQuote(c("mr23_run.py", rscript,
                                        paste(c(as.character(getRversion()), versions), collapse = "/"))))
    if (status != 0L) stop("MR run did not complete. See the preceding message.", call. = FALSE)
    return(invisible(NULL))
  }
  if (args[1L] %in% c("--prepare", "--fetch") &&
      trimws(Sys.getenv("OPENGWAS_JWT")) %in% c("", "[YOUR_API_TOKEN_HERE]")) {
    stop("Set OPENGWAS_JWT in your local environment.")
  }
  if (identical(args[1L], "--prepare") && length(args) == 2L) {
    prepare_exposures(args[2L])
  } else if (identical(args[1L], "--fetch") && length(args) == 4L) {
    fetch_outcome(args[2L], args[3L], args[4L])
  } else if (identical(args[1L], "--estimate") && length(args) == 4L) {
    result <- estimate(args[2L], readLines(args[3L], warn = FALSE, encoding = "UTF-8"))
    write.csv(result, args[4L], row.names = FALSE)
  } else {
    stop("Run Rscript TableS7_MR.r from the repository root.")
  }
}

main(commandArgs(trailingOnly = TRUE))
