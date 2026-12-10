# Sourced automatically by testthat before the test files.
# Locates the repository and provides a small synthetic data generator.

repo_root <- Sys.getenv("PREPAIRED_ROOT", unset = "")
if (!nzchar(repo_root)) {
  # testthat runs with tests/R as working directory
  repo_root <- normalizePath(file.path(getwd(), "..", ".."))
}
modules_r <- file.path(repo_root, "modules_R")

#' Source a module into its own environment (main() is not run, see sys.nframe() guard)
load_module <- function(name) {
  env <- new.env()
  suppressPackageStartupMessages(source(file.path(modules_r, name), local = env))
  env
}

#' Synthetic log2 data: precursors x samples with known sample offsets and some NA
make_data <- function(n_prec = 200, n_samp = 12, missing = 0.05, seed = 1) {
  set.seed(seed)
  level <- rnorm(n_prec, 14, 2)
  offsets <- rep(c(0, 0.5, -0.4, 0.3), length.out = n_samp)
  m <- outer(level, offsets, "+") + matrix(rnorm(n_prec * n_samp, 0, 0.3), n_prec)
  if (missing > 0) m[sample(length(m), round(missing * length(m)))] <- NA
  df <- as.data.frame(m)
  rownames(df) <- sprintf("PEPTIDE%03dK2", seq_len(n_prec))
  colnames(df) <- sprintf("S%02d", seq_len(n_samp))
  df
}

#' Spread of the sample medians (what normalisation should reduce)
median_spread <- function(df) {
  med <- apply(as.matrix(df), 2, median, na.rm = TRUE)
  max(med) - min(med)
}
