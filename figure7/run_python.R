# Run from the repository root. The optional argument is the screening directory.
screening_dir <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1L) stop("Usage: Rscript Fig7_*.r [screening_directory]")
  if (length(args)) args[[1L]] else file.path("data", "screening")
}

run_figure7 <- function(script, directory) {
  python <- Sys.getenv("FIG7_PYTHON")
  if (!nzchar(python)) {
    executable <- if (.Platform$OS.type == "windows") c("python", "python3") else c("python3", "python")
    found <- unname(Sys.which(executable))
    if (!any(nzchar(found))) stop("Python 3 is required. Set FIG7_PYTHON to the interpreter path.")
    python <- found[nzchar(found)][1L]
  }
  status <- system2(python, shQuote(c(file.path("figure7", script), directory)))
  if (status != 0L) stop("Figure 7 processing failed; consult the error above.", call. = FALSE)
}
