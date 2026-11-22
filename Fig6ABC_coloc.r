# Run from the repository root with Rscript --vanilla Fig6ABC_coloc.r [output_dir].
# An optional PYTHON environment variable selects the Python interpreter.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript --vanilla Fig6ABC_coloc.r [output_dir]")
workflow <- "figure6abc"
if (!file.exists(file.path(workflow, "recalculate.R"))) {
  stop("Run this script from the HAS2_analysis_2026 repository root.")
}

out <- if (length(args)) args[[1L]] else file.path("results", "figure6abc")
if (file.exists(out) && (!dir.exists(out) || length(list.files(out, all.files = TRUE, no.. = TRUE)) > 0L)) {
  stop("Choose a new or empty output directory: ", out)
}

python <- Sys.getenv("PYTHON", unset = "")
if (!nzchar(python)) {
  candidates <- unname(Sys.which(c("python3", "python")))
  candidates <- candidates[nzchar(candidates)]
  if (!length(candidates)) stop("Set PYTHON to the interpreter with the plotting dependencies.")
  python <- candidates[[1L]]
}

source(file.path(workflow, "recalculate.R"), local = TRUE)
inputs <- file.path(workflow, "inputs")
run_analysis(file.path(inputs, "checkpoint_Fibroblasts_HAS2.rds"),
             file.path(inputs, "checkpoint_FEV1FVC_HAS2.rds"),
             file.path(inputs, "hg38_hg19.tsv.gz"), out)
plot_args <- c(file.path(workflow, "plot_manuscript_panels.py"),
               file.path(out, "corrected_variant_statistics.csv"),
               file.path(out, "Figure_6ABC_manuscript.png"))
if (system2(python, shQuote(plot_args)) != 0L) stop("Figure 6A-C rendering failed.")
verify_args <- c(file.path(workflow, "verify.py"), out)
if (system2(python, shQuote(verify_args)) != 0L) stop("Figure 6A-C verification failed.")
