# Single-instrument estimates for the two tissues in the submitted Table 2.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript table2/recalculate_table2.R HARMONIZED.csv OUTPUT.csv")
}
if (normalizePath(args[1]) == normalizePath(args[2], mustWork = FALSE)) {
  stop("Input and output must use different paths.")
}
dat <- read.csv(args[1], fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
required <- c("SNP", "id.outcome", "exposure", "effect_allele.exposure",
              "other_allele.exposure", "effect_allele.outcome", "other_allele.outcome",
              "beta.exposure", "se.exposure", "beta.outcome", "se.outcome", "mr_keep")
if (!all(required %in% names(dat))) {
  stop("Missing columns: ", paste(setdiff(required, names(dat)), collapse = ", "))
}
keep <- dat$mr_keep %in% TRUE & dat$id.outcome %in% "ebi-a-GCST007431"
dat <- dat[keep, , drop = FALSE]
tissues <- c("Cells - Cultured fibroblasts", "Muscle - Skeletal")
if (nrow(dat) != length(tissues) || !setequal(dat$exposure, tissues)) {
  stop("Expected one retained SNP per Table 2 tissue for FEV1/FVC.")
}
dat <- dat[match(tissues, dat$exposure), , drop = FALSE]
alleles <- c("effect_allele.exposure", "other_allele.exposure",
             "effect_allele.outcome", "other_allele.outcome")
if (anyNA(dat[alleles]) || !all(unlist(dat[alleles]) %in% c("A", "C", "G", "T")) ||
    any(dat$effect_allele.exposure == dat$other_allele.exposure) ||
    any(dat$effect_allele.exposure != dat$effect_allele.outcome) ||
    any(dat$other_allele.exposure != dat$other_allele.outcome)) {
  stop("Aligned exposure and outcome allele pairs are required.")
}
effect_cols <- c("beta.exposure", "beta.outcome", "se.exposure", "se.outcome")
if (!all(is.finite(as.matrix(dat[effect_cols]))) || any(dat$beta.exposure == 0) ||
    any(dat$se.exposure <= 0) || any(dat$se.outcome <= 0)) {
  stop("Expected finite effects, nonzero exposure effects, and positive SEs.")
}
b <- dat$beta.outcome / dat$beta.exposure
se <- dat$se.outcome / abs(dat$beta.exposure)
result <- data.frame(tissue = dat$exposure, gwas_id = dat$id.outcome, SNP = dat$SNP,
                     effect_allele = dat$effect_allele.exposure, other_allele = dat$other_allele.exposure,
                     beta_exposure = dat$beta.exposure, se_exposure = dat$se.exposure,
                     beta_outcome = dat$beta.outcome, se_outcome = dat$se.outcome,
                     method = "Wald ratio", nsnp = 1L, beta_mr = b, se_mr = se,
                     ci_low = b - 1.96 * se, ci_high = b + 1.96 * se,
                     p_mr = 2 * pnorm(abs(b / se), lower.tail = FALSE),
                     F_statistic = (dat$beta.exposure / dat$se.exposure)^2)
dir.create(dirname(args[2]), recursive = TRUE, showWarnings = FALSE)
write.csv(result, args[2], row.names = FALSE)
print(result[, c("tissue", "SNP", "beta_mr", "se_mr", "ci_low", "ci_high", "p_mr")],
      row.names = FALSE, digits = 9)
