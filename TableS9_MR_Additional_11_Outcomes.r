# Run from the repository root: Rscript TableS9_MR_Additional_11_Outcomes.r
# The public archive and the optional live workflow are described in table_s9_11/README.md.
tissues <- c("Cells - Cultured fibroblasts", "Muscle - Skeletal")
entry <- "TableS9_MR_Additional_11_Outcomes.r"
input_file <- file.path("data", "HAS2_eQTL_GTEx_Portal.csv")
if (!file.exists(input_file)) input_file <- file.path("data", "HAS2_eQTL_GTEx Portal.csv")
prepare <- function(destination) {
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

  instruments <- instruments %>% mutate(`SNP Id` = tolower(trimws(`SNP Id`)))
  strength <- instruments %>%
    transmute(exposure = Tissue, SNP = tolower(trimws(`SNP Id`)), R2, F_statistic) %>% distinct()
  if (anyDuplicated(strength[c("exposure", "SNP")]) ||
      any(!is.finite(strength$R2) | !is.finite(strength$F_statistic))) {
    stop("Conflicting or nonfinite instrument strengths for a tissue and SNP.")
  }
  unique_effects <- instruments %>% distinct(Tissue, `SNP Id`, effect_allele, other_allele, beta_harmonized, se)
  if (anyDuplicated(unique_effects[c("Tissue", "SNP Id")])) stop("Conflicting eQTL effects for a tissue and SNP.")
  exposure_dat <- format_data(
    as.data.frame(instruments), type = "exposure", snp_col = "SNP Id",
    beta_col = "beta_harmonized", se_col = "se",
    effect_allele_col = "effect_allele", other_allele_col = "other_allele",
    pval_col = "P-Value", phenotype_col = "Tissue"
  )
  exposure_clumped <- clump_data(exposure_dat, clump_r2 = 0.01, clump_kb = 10000)

  if (!is.data.frame(exposure_clumped) || !nrow(exposure_clumped)) stop("No clumped instruments returned.")
  if (!all(exposure_clumped$exposure %in% tissues) ||
      anyDuplicated(exposure_clumped[c("exposure", "SNP")])) {
    stop("Unexpected tissues or duplicated clumped instruments.")
  }
  saveRDS(list(clumped = exposure_clumped, strength = strength,
               eligible = instruments$Tissue), destination)
}
# When a formatted record is absent, distinguish verified absence from a failed
# request. Preserve these diagnostic responses along with the formatted response.
probe_missing <- function(snps, id, proxies) {
  reply <- ieugwasr::api_query("associations", query = list(variant = unname(as.list(snps)),
    id = list(id), proxies = proxies, r2 = 0.8, align_alleles = 1,
    palindromes = 1, maf_threshold = 0.3))
  httr::stop_for_status(reply)
  body <- httr::content(reply, as = "text", encoding = "UTF-8")
  if (!startsWith(trimws(body), "[")) stop("Unexpected association response.")
  rows <- jsonlite::fromJSON(body, simplifyVector = FALSE)
  for (row in rows) {
    if (!is.list(row) || !identical(row$id, id) || !isTRUE(row$rsid %in% snps) ||
        !all(c("beta", "se", "ea", "nea", "p") %in% names(row))) {
      stop("Invalid association for requested ID/SNP.")
    }
  }
  rows
}

fetch <- function(inputs, id, destination) {
  snps <- unique(inputs$clumped$SNP)
  records <- NULL
  probes <- list()
  if (length(snps)) {
    records <- extract_outcome_data(snps = snps, outcomes = id)
    if (!is.null(records) && !is.data.frame(records)) stop("Unexpected extractor response.")
    if (NROW(records) && (!all(c("id.outcome", "SNP", "beta.outcome", "se.outcome",
                                 "effect_allele.outcome", "other_allele.outcome") %in% names(records)) ||
                          !all(records$id.outcome %in% id) ||
                          !all(records$SNP %in% snps) || anyDuplicated(records$SNP))) {
      stop("Mismatched or duplicate outcome associations.")
    }
    missing <- setdiff(snps, records$SNP)
    if (length(missing)) {
      meta <- ieugwasr::gwasinfo(id = id)
      if (!is.data.frame(meta) || !id %in% meta$id) stop("Study ID could not be confirmed.")
      probes <- c(probe_missing(missing, id, 0L), probe_missing(missing, id, 1L))
      # A later probe with usable data contradicts the extractor. Retry the acquisition.
      has_number <- function(x) length(x) == 1L && is.finite(suppressWarnings(as.numeric(x)))
      if (any(vapply(probes, function(row) has_number(row$beta) || has_number(row$p), logical(1)))) {
        stop("Association probe disagrees with extractor; retry this study.")
      }
    }
  }
  saveRDS(list(records = records, probes = probes), destination)
}

snplist <- function(snps) paste(sort(unique(snps)), collapse = "|")

analyse_pair <- function(inputs, response, id, tissue) {
  exp <- inputs$clumped[inputs$clumped$exposure %in% tissue, , drop = FALSE]
  status <- data.frame(gwas_id = id, tissue = tissue, clumped_target_snps = snplist(exp$SNP),
    returned_snps = "", retained_snps = "", retained_proxy_pairs = "", decision = "excluded", stage = "instrument_selection",
    reason = "", stringsAsFactors = FALSE)
  estimate <- NULL
  harmonised <- NULL
  done <- function() list(status = status, estimate = estimate, harmonised = harmonised)
  if (!nrow(exp)) {
    status$reason <- if (tissue %in% inputs$eligible) "no_instrument_after_clumping" else "no_eQTL_passed_threshold"
    return(done())
  }
  data <- response$records
  if (NROW(data)) data <- data[data$SNP %in% exp$SNP, , drop = FALSE]
  status$returned_snps <- snplist(data$SNP)
  if (!NROW(data)) {
    probe_snps <- vapply(response$probes, function(row) row$rsid, character(1))
    status$stage <- "acquisition"
    status$reason <- if (any(exp$SNP %in% probe_snps)) "record_in_followup_probe_but_absent_from_extractor" else "no_record_in_direct_or_proxy_query"
    return(done())
  }

  status$stage <- "harmonisation"
  tryCatch({
    harmonised <- harmonise_data(exp, data, action = 2)
    kept <- harmonised[harmonised$mr_keep %in% TRUE, , drop = FALSE]
    if (anyDuplicated(kept$SNP)) stop("Duplicate retained SNP.")
    status$retained_snps <- snplist(kept$SNP)
    if ("proxy_snp.outcome" %in% names(kept)) {
      proxies <- kept$proxy_snp.outcome
      known <- !is.na(proxies) & nzchar(proxies) & proxies != kept$SNP
      if (any(known)) status$retained_proxy_pairs <- snplist(paste(kept$SNP[known], proxies[known], sep = ">"))
    }
    if (!nrow(kept)) {
      reasons <- c(if (any(harmonised$remove %in% TRUE)) "incompatible_alleles",
                   if (any(harmonised$ambiguous %in% TRUE)) "ambiguous_alleles",
                   if (nrow(harmonised) && any(!complete.cases(harmonised[c("beta.exposure","se.exposure","beta.outcome","se.outcome")]))) "missing_effect_or_se")
      status$reason <- if (length(reasons)) paste(reasons, collapse = "|") else "no_record_retained_by_harmonisation"
      return(done())
    }

    status$stage <- "estimation"
    fitted <- mr(kept)
    if (!is.null(fitted) && !is.data.frame(fitted)) stop("Unexpected MR return type.")
    if (!NROW(fitted)) {
      status$reason <- "no_estimate_returned_by_mr"
      return(done())
    }
    valid <- with(fitted, is.finite(b) & is.finite(se) & se > 0 & is.finite(pval) & pval >= 0 & pval <= 1)
    if (!any(valid)) {
      status$reason <- "no_finite_estimate"
      return(done())
    }
    results <- generate_odds_ratios(fitted[valid, , drop = FALSE])
    results$SNP <- NA_character_
    results$R2 <- results$F_statistic <- NA_real_
    if (nrow(kept) == 1L) {
      strength <- subset(inputs$strength, exposure == tissue & SNP == kept$SNP[1])
      if (nrow(strength) != 1L || any(results$nsnp != 1L)) stop("Unresolved single-instrument strength.")
      results$SNP <- kept$SNP[1]
      results$R2 <- strength$R2
      results$F_statistic <- strength$F_statistic
    }
    estimate <- results
    status$decision <- "included"
    status$reason <- "estimate_returned"
    done()
  }, error = function(e) {
    # Keep the stage, never cache a computation error as an exclusion.
    status$decision <- "failed"
    status$reason <- paste0(status$stage, "_error")
    message(tissue, " / ", id, " / ", status$stage, ": ", conditionMessage(e))
    list(status = status, estimate = NULL, harmonised = harmonised)
  })
}

analyse <- function(inputs, response, id, outdir) {
  pairs <- lapply(tissues, function(t) analyse_pair(inputs, response, id, t))
  audit <- bind_rows(lapply(pairs, "[[", "status"))
  write.csv(audit, file.path(outdir, "audit.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
  estimates <- bind_rows(lapply(pairs, "[[", "estimate"))
  if (nrow(estimates)) write.csv(estimates, file.path(outdir, "estimates.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
  # Preserve coefficients, SEs, both allele pairs, keep flags, and proxy fields
  # when supplied by the source. The unharmonised input is cached independently.
  harmonised <- bind_rows(lapply(pairs, "[[", "harmonised"))
  if (nrow(harmonised)) write.csv(harmonised, file.path(outdir, "harmonised.csv"), row.names = FALSE, na = "", fileEncoding = "UTF-8")
}

main <- function(args) {
  packages <- c("TwoSampleMR", "ieugwasr", "dplyr", "readr", "tidyr", "httr", "jsonlite")
  for (p in packages) if (!requireNamespace(p, quietly = TRUE)) stop("Install the R package ", p)
  if (utils::packageVersion("ieugwasr") < "1.1.0") stop("Use ieugwasr >= 1.1.0 for HTTP error handling.")
  if (!length(args)) {
    py <- Sys.getenv("MR11_PYTHON")
    if (!nzchar(py)) {
      names <- if (.Platform$OS.type == "windows") c("python", "python3") else c("python3", "python")
      paths <- unname(Sys.which(names))
      if (!any(nzchar(paths))) stop("Install Python 3.8+ or set MR11_PYTHON.")
      py <- paths[nzchar(paths)][1]
    }
    rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
    v <- vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1))
    code <- system2(py, shQuote(c("table_s9_11/run.py", "--live", rscript,
                                 paste(c(as.character(getRversion()), v), collapse = "/"))))
    if (code != 0L) stop("Incomplete run. Inspect the partial audit and rerun this command.", call. = FALSE)
    return(invisible(NULL))
  }
  if (args[1] %in% c("--prepare", "--fetch") && !nzchar(trimws(Sys.getenv("OPENGWAS_JWT")))) {
    stop("Set OPENGWAS_JWT locally.")
  }
  library(dplyr)
  library(tidyr)
  library(readr)
  library(TwoSampleMR)
  if (identical(args[1], "--prepare") && length(args) == 2L) {
    prepare(args[2])
  } else if (identical(args[1], "--fetch") && length(args) == 4L) {
    fetch(readRDS(args[2]), args[3], args[4])
  } else if (identical(args[1], "--analyse") && length(args) == 5L) {
    analyse(readRDS(args[2]), readRDS(args[3]), args[4], args[5])
  } else stop("Run Rscript TableS9_MR_Additional_11_Outcomes.r from the repository root.")
}
if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
