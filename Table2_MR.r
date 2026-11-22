# Legacy script. For the revised Table 2, follow table2/README.md.
# https://github.com/t-kiwamoto-univ/HAS2_analysis_2026/blob/main/table2/README.md

message("Legacy script. For the revised Table 2, follow table2/README.md")

# ==============================================================================
# HAS2 -> FEV1/FVC (ebi-a-GCST007431) MR Analysis and Result Export
# ==============================================================================
library(dplyr)

# Set output directory using a universal relative path for reproducibility
dir_path <- "./data/"
if (!dir.exists(dir_path)) {
  dir.create(dir_path, recursive = TRUE)
}

log_file <- paste0(dir_path, "HAS2_FEV1FVC_MR_Final_Report.log")
res_csv  <- paste0(dir_path, "HAS2_FEV1FVC_MR_Results.csv")
snp_csv  <- paste0(dir_path, "HAS2_FEV1FVC_SingleSNP_Data.csv")

# Start logging (output to both console and file simultaneously)
sink(log_file, append = FALSE, split = TRUE)

cat("====================================================\n")
cat(" FINAL MR ANALYSIS REPORT (HAS2 -> FEV1/FVC)\n")
cat(" Date: ", as.character(Sys.time()), "\n")
cat("====================================================\n\n")

# 1. Execute MR analysis
cat("[1] Executing MR analysis methods and generating results...\n")
mr_results <- mr(final_dat)
res_single <- generate_odds_ratios(mr_results)

# Extract and display required columns
summary_table <- res_single %>% 
  select(exposure, outcome, method, nsnp, b, se, pval, lo_ci, up_ci)
print(summary_table)

# 2. Heterogeneity and Pleiotropy tests
# Note: If nsnp=1 (single instrument), these tests cannot be calculated and will return empty or N/A. 
# However, executing and logging them is critical to explicitly demonstrate to reviewers 
# that the limitation is due to instrument count, not an omission in the methodology.
cat("\n[2] Heterogeneity test...\n")
het_res <- mr_heterogeneity(final_dat)
print(het_res)

cat("\n[3] Horizontal pleiotropy test...\n")
pleio_res <- mr_pleiotropy_test(final_dat)
print(pleio_res)

# 3. Extract data for single SNP analysis (useful for forest plots)
cat("\n[4] Extracting causal effects of individual SNPs (for plotting)...\n")
res_single_snp <- mr_singlesnp(final_dat)
print(res_single_snp %>% select(exposure, SNP, b, se, pval))

cat("\n====================================================\n")
cat(" REPORT COMPLETE.\n")
cat("====================================================\n")

# End logging
sink()

# 4. Save results as CSV files for manuscript tables and visualization
write.csv(summary_table, res_csv, row.names = FALSE)
write.csv(res_single_snp, snp_csv, row.names = FALSE)

cat("\nOutput complete: The following files have been saved successfully.\n")
cat(" - Log file      : ", log_file, "\n")
cat(" - Summary CSV   : ", res_csv, "\n")
cat(" - Single SNP CSV: ", snp_csv, "\n")