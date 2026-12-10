# Coverage of modules_R/ by the testthat tests in tests/R (used by: bash tests/run_tests.sh --coverage).
#
# The test files load the modules themselves with load_module() (helper-setup.R). For covr, the
# modules are loaded once here, instrumented by covr, and load_module() hands these instrumented
# environments to the test files. The R modules started as separate processes by the contract
# tests (tests/contract) are not measured.
#
# Writes coverage/coverage_R.xml (Cobertura, for Codecov) and prints the coverage per file.

repo_root <- Sys.getenv("PREPAIRED_ROOT", unset = normalizePath("."))
tests_r <- file.path(repo_root, "tests", "R")
out_dir <- file.path(repo_root, "coverage")
dir.create(out_dir, showWarnings = FALSE)
options(keep.source = TRUE)

# R files of modules_R/ that the tests load (other files are not loaded by the tests)
covered_files <- c("helper_functions_R.R", "module_correction.R", "module_imputation.R",
                   "module_normalisation.R", "module_summarisation.R")

# environment covr instruments: helper-setup.R, the shared helper functions and all module environments
cov_env <- new.env(parent = globalenv())
sys.source(file.path(tests_r, "helper-setup.R"), envir = cov_env, keep.source = TRUE)
# the modules source helper_functions_R.R into the global environment; this copy in cov_env is
# found first by the module functions (module environment -> cov_env -> global environment)
suppressPackageStartupMessages(
  sys.source(file.path(cov_env$modules_r, "helper_functions_R.R"), envir = cov_env, keep.source = TRUE))

cov_env$module_envs <- list()
for (name in covered_files) {
  env <- new.env(parent = cov_env)
  suppressPackageStartupMessages(
    source(file.path(cov_env$modules_r, name), local = env, keep.source = TRUE))
  cov_env$module_envs[[name]] <- env
}
# the test files get the instrumented environments
cov_env$load_module <- function(name) {
  if (!name %in% names(module_envs)) stop("coverage_R.R: ", name, " is not in covered_files")
  module_envs[[name]]
}
environment(cov_env$load_module) <- cov_env

# run all test files (as tests/run_tests.sh does) inside the instrumented environment
runner <- tempfile(fileext = ".R")
writeLines(c(
  sprintf('res <- testthat::test_dir("%s", env = environment(), load_helpers = FALSE,', tests_r),
  '                            reporter = "summary", stop_on_failure = FALSE)',
  'df <- as.data.frame(res)',
  'assign("tests_failed", sum(df$failed) > 0 || any(df$error), envir = globalenv())'
), runner)
tests_failed <- TRUE

options(covr.full_traversal = TRUE)
cov <- covr::environment_coverage(cov_env, test_files = runner)

# keep modules_R/ only (not helper-setup.R) and use paths relative to the repository
files <- vapply(cov, function(x) normalizePath(getSrcFilename(x$srcref, full.names = TRUE), mustWork = FALSE), "")
keep <- startsWith(files, normalizePath(file.path(repo_root, "modules_R")))
cov_attributes <- attributes(cov)
cov <- cov[keep]
cov_attributes$names <- names(cov)
attributes(cov) <- cov_attributes
for (i in seq_along(cov)) {
  attr(cov[[i]]$srcref, "srcfile")$filename <- file.path("modules_R", basename(files[keep][i]))
}

covr::to_cobertura(cov, filename = file.path(out_dir, "coverage_R.xml"))
print(cov, group = "filename")
quit(status = as.integer(tests_failed))
