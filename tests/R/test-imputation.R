# Unit tests for modules_R/module_imputation.R (functions only, no main()).
# Methods: missforest, bpca_R, ppca (impute_pca), ppm (impute_ppm), lcg (impute_MNAR).

mod <- load_module("module_imputation.R")

#' Same precursors/samples, measured values unchanged, no NA left
expect_imputed <- function(result, data) {
  expect_s3_class(result, "data.frame")
  expect_equal(dim(result), dim(data))
  expect_equal(rownames(result), rownames(data))
  expect_equal(colnames(result), colnames(data))
  measured <- !is.na(as.matrix(data))
  expect_equal(as.matrix(result)[measured], as.matrix(data)[measured])
  expect_false(anyNA(result))
  expect_true(all(is.finite(as.matrix(result))))
}

#' Rank-1 data (precursor level + sample offset) with little noise and some NA
rank1_data <- function(n_prec = 40, n_samp = 10, missing = 0.1, seed = 2) {
  set.seed(seed)
  truth <- outer(rnorm(n_prec, 14, 2), rnorm(n_samp, 0, 1), "+") +
    matrix(rnorm(n_prec * n_samp, 0, 0.05), n_prec)
  dimnames(truth) <- list(sprintf("PEPTIDE%03dK2", seq_len(n_prec)), sprintf("S%02d", seq_len(n_samp)))
  data <- truth
  data[sample(length(data), round(missing * length(data)))] <- NA
  list(truth = as.data.frame(truth), data = as.data.frame(data))
}

quiet <- function(expr) {
  out <- NULL
  capture.output(suppressMessages(suppressWarnings(out <- expr)))
  out
}

# --------------------------------------------------------------------------- #
# missForest                                                                  #
# --------------------------------------------------------------------------- #
test_that("missforest fills all missing values and keeps measured values", {
  data <- make_data(n_prec = 40, n_samp = 8, missing = 0.1)
  result <- quiet(mod$impute_missForest(data, list(maxiter = 2, ntree = 10, export_output_missForest = FALSE),
                                        tempdir()))
  expect_imputed(result, data)
})

test_that("missforest exports its full output on request", {
  out <- withr::local_tempdir()
  data <- make_data(n_prec = 30, n_samp = 6, missing = 0.1)
  quiet(mod$impute_missForest(data, list(maxiter = 1, ntree = 5, export_output_missForest = TRUE), out))
  saved <- readRDS(file.path(out, "output_missForest_list.RData"))
  expect_true("ximp" %in% names(saved))
})

# --------------------------------------------------------------------------- #
# PCA based (pcaMethods)                                                      #
# --------------------------------------------------------------------------- #
for (method in c("bpca_R", "ppca")) {
  test_that(paste(method, "recovers low-rank data much better than row means"), {
    d <- rank1_data()
    result <- quiet(mod$impute_pca(d$data, list(imputation_method = method, nPCs_imputeR = 2), tempdir()))
    expect_imputed(result, d$data)
    missing <- is.na(as.matrix(d$data))
    err <- mean(abs(as.matrix(result) - as.matrix(d$truth))[missing])
    row_means <- matrix(rowMeans(d$data, na.rm = TRUE), nrow(d$data), ncol(d$data))
    err_mean <- mean(abs(row_means - as.matrix(d$truth))[missing])
    expect_lt(err, 0.2 * err_mean)
  })
}

test_that("bpca_R without nPCs_imputeR uses default number of components", {
  data <- make_data(n_prec = 30, n_samp = 8, missing = 0.1)
  result <- quiet(mod$impute_pca(data, list(imputation_method = "bpca_R", nPCs_imputeR = NULL), tempdir()))
  expect_imputed(result, data)
})

test_that("PCA model is exported with export_output_pcaMethods = 1", {
  out <- withr::local_tempdir()
  data <- make_data(n_prec = 30, n_samp = 8, missing = 0.1)
  quiet(mod$impute_pca(data, list(imputation_method = "ppca", nPCs_imputeR = 2,
                                  export_output_pcaMethods = 1), out))
  expect_true(file.exists(file.path(out, "output_ppca_list.RData")))
  quiet(mod$impute_pca(data, list(imputation_method = "bpca_R", nPCs_imputeR = 2), out))
  expect_false(file.exists(file.path(out, "output_bpca_R_list.RData")))
})

pca_npcs <- function(data, params) {
  # number of components written to the log by impute_pca ("... with <n> principal components")
  log <- capture.output(suppressWarnings(mod$impute_pca(data, params, tempdir())))
  as.numeric(sub(".* with +([0-9]+) +principal components.*", "\\1", grep("principal components", log, value = TRUE)))
}

for (method in c("bpca_R", "ppca")) {
  test_that(paste(method, "excludes precursors and samples without any measured value"), {
    data <- make_data(n_prec = 30, n_samp = 8, missing = 0.1)
    data[1, ] <- NA
    data[, 2] <- NA
    expect_warning(capture.output(result <- mod$impute_pca(data, list(imputation_method = method), tempdir())),
                   "1 of 30 precursors without any measured value")
    expect_equal(dim(result), dim(data))
    expect_equal(rownames(result), rownames(data))
    expect_equal(colnames(result), colnames(data))
    # excluded precursor and sample stay missing, everything else is imputed, measured values unchanged
    expect_true(all(is.na(result[1, ])))
    expect_true(all(is.na(result[, 2])))
    expect_false(anyNA(result[-1, -2]))
    measured <- !is.na(as.matrix(data))
    expect_equal(as.matrix(result)[measured], as.matrix(data)[measured])
  })
}

test_that("sample without measured value gives a warning", {
  data <- make_data(n_prec = 30, n_samp = 8, missing = 0.1)
  data[, 2] <- NA
  expect_warning(capture.output(mod$impute_pca(data, list(imputation_method = "bpca_R"), tempdir())),
                 "1 of 8 samples without any measured value")
})

test_that("number of principal components: defaults and cap", {
  data <- make_data(n_prec = 30, n_samp = 8, missing = 0.1)
  # bpca: 15, at most samples - 2
  expect_equal(pca_npcs(data, list(imputation_method = "bpca_R")), 6)
  # ppca: 15, at most samples - 2 and half of the samples
  expect_equal(pca_npcs(data, list(imputation_method = "ppca")), 4)
  big <- make_data(n_prec = 60, n_samp = 40, missing = 0.1)
  expect_equal(pca_npcs(big, list(imputation_method = "ppca")), 15)
  expect_equal(pca_npcs(big, list(imputation_method = "bpca_R")), 15)
  # a larger user value is used (up to samples - 2)
  expect_equal(pca_npcs(big, list(imputation_method = "bpca_R", nPCs_imputeR = 30)), 30)
  # user value is used, but at most samples - 2
  expect_equal(pca_npcs(data, list(imputation_method = "ppca", nPCs_imputeR = 3)), 3)
  expect_warning(capture.output(mod$impute_pca(data, list(imputation_method = "bpca_R", nPCs_imputeR = 10), tempdir())),
                 "nPCs_imputeR = 10 reduced to 6")
})

test_that("bpca_R with few samples is better than mean imputation", {
  # before: nPcs = number of samples, bpca returned exactly mean imputation for <= 15 samples
  set.seed(1)
  truth <- 20 + matrix(rnorm(300 * 3), 300) %*% matrix(rnorm(3 * 10), 3) + matrix(rnorm(3000, 0, 0.2), 300)
  dimnames(truth) <- list(paste0("p", 1:300), paste0("S", 1:10))
  data <- as.data.frame(truth)
  missing <- matrix(runif(3000) < 0.1, 300)
  data[missing] <- NA
  result <- quiet(mod$impute_pca(data, list(imputation_method = "bpca_R"), tempdir()))
  err <- mean(abs(as.matrix(result)[missing] - truth[missing]))
  mean_err <- mean(abs((matrix(rowMeans(data, na.rm = TRUE), 300, 10) - truth)[missing]))
  expect_lt(err, 0.5 * mean_err)
})

# --------------------------------------------------------------------------- #
# ppm (mice)                                                                  #
# --------------------------------------------------------------------------- #
test_that("ppm fills all missing values with observed donor values", {
  data <- make_data(n_prec = 40, n_samp = 6, missing = 0.1)
  result <- quiet(mod$impute_ppm(data, list(n_multi_impute = 2, export_output_ppm = 0), tempdir()))
  expect_imputed(result, data)
  # predictive mean matching: every imputed value is an observed value of the same sample
  for (j in seq_along(data)) {
    imputed <- result[is.na(data[[j]]), j]
    expect_true(all(imputed %in% data[[j]][!is.na(data[[j]])]))
  }
})

test_that("ppm is reproducible with the same seed", {
  data <- make_data(n_prec = 40, n_samp = 6, missing = 0.1)
  set.seed(5)
  a <- quiet(mod$impute_ppm(data, list(n_multi_impute = 2, export_output_ppm = 0), tempdir()))
  set.seed(5)
  b <- quiet(mod$impute_ppm(data, list(n_multi_impute = 2, export_output_ppm = 0), tempdir()))
  expect_identical(a, b)
})

# --------------------------------------------------------------------------- #
# lcg (left-censored Gaussian)                                                #
# --------------------------------------------------------------------------- #
lcg_data <- function() {
  data <- make_data(n_prec = 60, n_samp = 10, missing = 0, seed = 3)
  data[1:5, 1:7] <- NA   # 30 % complete -> below cutoff 0.5, imputed
  data[6:8, 1:2] <- NA   # 80 % complete -> above cutoff, stays NA
  data
}

test_that("lcg imputes only precursors below cutoff_feat_complete", {
  data <- lcg_data()
  set.seed(1)
  result <- quiet(mod$impute_MNAR(data, list(cutoff_feat_complete = 0.5)))
  expect_equal(dimnames(result), dimnames(data))
  expect_false(anyNA(result[1:5, ]))
  expect_equal(is.na(as.matrix(result[6:8, ])), is.na(as.matrix(data[6:8, ])))
  measured <- !is.na(as.matrix(data))
  expect_equal(as.matrix(result)[measured], as.matrix(data)[measured])
})

test_that("lcg draws around the 1 % quantile with the median sd of complete precursors", {
  data <- lcg_data()
  center <- median(apply(data, 2, quantile, prob = 0.01, na.rm = TRUE))
  sigma <- median(apply(data[rowMeans(!is.na(data)) > 0.5, ], 1, sd), na.rm = TRUE)
  output <- capture.output(mod$impute_MNAR(data, list(cutoff_feat_complete = 0.5)))
  expect_true(any(grepl(paste("sigma = ", format(sigma)), output, fixed = TRUE)))
  set.seed(1)
  result <- quiet(mod$impute_MNAR(data, list(cutoff_feat_complete = 0.5)))
  imputed <- as.matrix(result)[1:5, 1:7]
  expect_true(all(imputed >= 0))
  expect_lt(abs(mean(imputed) - center), 4 * sigma / sqrt(length(imputed)) + 0.05)
  expect_lt(max(abs(imputed - center)), 5 * sigma)
})

test_that("lcg is reproducible with the same seed", {
  data <- lcg_data()
  set.seed(9); a <- quiet(mod$impute_MNAR(data, list(cutoff_feat_complete = 0.5)))
  set.seed(9); b <- quiet(mod$impute_MNAR(data, list(cutoff_feat_complete = 0.5)))
  expect_identical(a, b)
})

test_that("lcg uses given center and sigma", {
  data <- lcg_data()
  result <- quiet(mod$impute_MNAR(data, list(center = 5, sigma = 0.1, cutoff_feat_complete = 0.5)))
  expect_lt(abs(mean(as.matrix(result)[1:5, 1:7]) - 5), 0.2)
})

test_that("lcg with exactly one precursor below the cutoff", {
  data <- make_data(n_prec = 10, n_samp = 8, missing = 0, seed = 3)
  data[1, 1:6] <- NA
  result <- quiet(mod$impute_MNAR(data, list(cutoff_feat_complete = 0.5)))
  expect_imputed(result, data)
  expect_identical(rownames(result), rownames(data))
  expect_identical(colnames(result), colnames(data))
})

test_that("lcg sigma falls back to partially observed precursors (no precursor fully observed) with a warning", {
  data <- make_data(n_prec = 10, n_samp = 8, missing = 0, seed = 3)
  data[1:3, 1:6] <- NA
  data[4:10, 8] <- NA   # every precursor has a missing value
  data[1:3, 8] <- 12
  expect_warning(capture.output(result <- mod$impute_MNAR(data, list(cutoff_feat_complete = 0.5))),
                 "no complete precursor")
  expect_false(anyNA(result[1:3, ]))
  expect_true(all(is.finite(as.matrix(result[1:3, ]))))
})

test_that("lcg center ignores a fully missing sample", {
  data <- make_data(n_prec = 10, n_samp = 8, missing = 0, seed = 3)
  data[1:3, 1:6] <- NA
  data[, 8] <- NA
  result <- quiet(mod$impute_MNAR(data, list(cutoff_feat_complete = 0.5)))
  expect_false(anyNA(result[1:3, 1:7]))
  expect_true(all(is.finite(as.matrix(result[1:3, 1:7]))))
})

test_that("lcg without precursor > 50 % observed falls back to all precursors with a warning", {
  data <- make_data(n_prec = 10, n_samp = 8, missing = 0, seed = 3)
  data[, 1:5] <- NA
  expect_warning(capture.output(result <- mod$impute_MNAR(data, list(cutoff_feat_complete = 0.5))),
                 "more than 50 %")
  expect_imputed(result[, 6:8], data[, 6:8])
  expect_false(anyNA(result))
})

test_that("lcg without any estimable sigma fails with a clear error", {
  data <- make_data(n_prec = 10, n_samp = 8, missing = 0, seed = 3)
  data[, 2:8] <- NA     # at most one value per precursor -> no sd
  expect_error(quiet(mod$impute_MNAR(data, list(cutoff_feat_complete = 0.5))), "sigma")
})

test_that("lcg without precursor below the cutoff returns the data unchanged", {
  data <- make_data(n_prec = 20, n_samp = 8, missing = 0.05)
  result <- quiet(mod$impute_MNAR(data, list(cutoff_feat_complete = 0.5)))
  expect_equal(as.matrix(result), as.matrix(data))
})

# --------------------------------------------------------------------------- #
# impute(): files, mask, seed                                                 #
# --------------------------------------------------------------------------- #
write_step <- function(out, data, params) {
  mask <- as.data.frame(ifelse(is.na(data), 0, 1))
  description <- data.frame(value = c(0, 0.99, 1),
                            row.names = c("not measured", "Imputed", "measured and kept"))
  write_tsv_pd(data, file.path(out, "data_01.tsv"), index_name = "Precursor.Id")
  write_tsv_pd(mask, file.path(out, "data_01_mask.tsv"), index_name = "Precursor.Id")
  write_tsv_pd(description, file.path(out, "data_01_mask_description.tsv"), index_name = "filter")
  jsonlite::write_json(params, file.path(out, "params.json"), auto_unbox = TRUE, null = "null")
  log_file <- file.path(out, "step_log.txt")
  file.create(log_file)
  list(data = file.path(out, "data_01.tsv"), params = file.path(out, "params.json"), log = log_file,
       mask = mask, description = description)
}

test_that("impute() writes data, mask (+0.99 at imputed values) and description", {
  out <- withr::local_tempdir()
  data <- make_data(n_prec = 40, n_samp = 8, missing = 0.1)
  step <- write_step(out, data, list(imputation_method = "ppca", nPCs_imputeR = 2, seed = 42))

  mod$impute(step$data, step$params, out, step$log, "02")

  header <- function(f) strsplit(readLines(file.path(out, f), n = 1), "\t")[[1]][1]
  expect_equal(header("data_02.tsv"), "Precursor.Id")
  expect_equal(header("data_02_mask.tsv"), "Precursor.Id")
  expect_equal(header("data_02_mask_description.tsv"), "filter")

  result <- read_tsv_pd(file.path(out, "data_02.tsv"))
  expect_imputed(result, data)
  mask <- read_tsv_pd(file.path(out, "data_02_mask.tsv"))
  expected_mask <- as.matrix(step$mask) + 0.99 * is.na(as.matrix(data))
  expect_equal(as.matrix(mask), expected_mask, ignore_attr = TRUE)
  description <- read_tsv_pd(file.path(out, "data_02_mask_description.tsv"))
  expect_equal(description$value, step$description$value)
  expect_equal(rownames(description), rownames(step$description))

  log <- paste(readLines(step$log), collapse = "\n")
  expect_match(log, "Module in R -- START")
  expect_match(log, "Finished\\s+ppca\\s+imputation")
})

test_that("impute() is reproducible: seed + counter", {
  run <- function(seed) {
    out <- withr::local_tempdir(.local_envir = parent.frame(2))
    data <- lcg_data()
    step <- write_step(out, data, list(imputation_method = "lcg", cutoff_feat_complete = 0.5, seed = seed))
    mod$impute(step$data, step$params, out, step$log, "03")
    read_tsv_pd(file.path(out, "data_03.tsv"))
  }
  a <- run(42)
  b <- run(42)
  c <- run(1)
  expect_equal(a, b)
  expect_false(isTRUE(all.equal(a, c)))
})

test_that("impute() logs the error and stops for a failing method", {
  out <- withr::local_tempdir()
  data <- make_data(n_prec = 20, n_samp = 6, missing = 0.1)
  data[, ] <- NA   # no measured value at all: everything excluded, pcaMethods gets an empty matrix
  step <- write_step(out, data, list(imputation_method = "bpca_R", seed = 42))
  # (###ERROR### in step_log.txt is checked in the contract tests: testthat intercepts messages)
  expect_error(suppressWarnings(mod$impute(step$data, step$params, out, step$log, "02")))
  expect_false(file.exists(file.path(out, "data_02.tsv")))
})

test_that("impute() marks only values that were actually imputed", {
  out <- withr::local_tempdir()
  data <- lcg_data()
  step <- write_step(out, data, list(imputation_method = "lcg", cutoff_feat_complete = 0.5, seed = 42))
  mod$impute(step$data, step$params, out, step$log, "02")
  result <- read_tsv_pd(file.path(out, "data_02.tsv"))
  mask <- read_tsv_pd(file.path(out, "data_02_mask.tsv"))
  expect_true(all(as.matrix(mask)[is.na(as.matrix(result))] == 0))
})
