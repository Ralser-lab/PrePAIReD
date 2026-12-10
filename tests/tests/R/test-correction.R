# Unit tests for modules_R/module_correction.R (functions only, no main()).
# Orientation as in the module: quant_df precursors x samples, meta_df samples x annotations.

mod <- load_module("module_correction.R")

#' Data with a known batch effect: 3 batches of `per_batch` samples, batch shifts -1.5/0/1.5
#' plus a precursor-specific batch effect; metadata with MS.Batch and Group (A/B alternating).
make_batch_data <- function(n_prec = 60, per_batch = 8, missing = 0.05, seed = 1) {
  set.seed(seed)
  n_batch <- 3
  n_samp <- n_batch * per_batch
  batch <- rep(seq_len(n_batch), each = per_batch)
  level <- rnorm(n_prec, 14, 2)
  batch_feature <- matrix(rnorm(n_prec * n_batch, 0, 0.3), n_prec)[, batch]
  m <- level + matrix(1.5 * (batch - 2), n_prec, n_samp, byrow = TRUE) + batch_feature +
    matrix(rnorm(n_prec * n_samp, 0, 0.3), n_prec)
  if (missing > 0) m[sample(length(m), round(missing * length(m)))] <- NA
  samples <- sprintf("S%d_%02d", batch, rep(seq_len(per_batch), n_batch))
  quant <- as.data.frame(m)
  rownames(quant) <- sprintf("PEPTIDE%03dK2", seq_len(n_prec))
  colnames(quant) <- samples
  meta <- data.frame(Sample.Name = samples, MS.Batch = batch,
                     Group = rep(c("A", "B"), length.out = n_samp),
                     row.names = samples, stringsAsFactors = FALSE)
  list(quant = quant, meta = meta)
}

#' Spread of the per-batch means, averaged over precursors
batch_spread <- function(quant, batch) {
  means <- sapply(split(seq_along(batch), batch),
                  function(i) rowMeans(as.matrix(quant)[, i, drop = FALSE], na.rm = TRUE))
  mean(apply(means, 1, function(x) max(x) - min(x)))
}

expect_same_layout <- function(result, data) {
  expect_equal(dim(result), dim(data))
  expect_equal(rownames(result), rownames(data))
  expect_equal(colnames(result), colnames(data))
  expect_equal(is.na(as.matrix(result)), is.na(as.matrix(data)), ignore_attr = TRUE)
}

quiet <- function(expr) {
  out <- NULL
  capture.output(suppressMessages(out <- expr))
  out
}

# --------------------------------------------------------------------------- #
# mask_removed_samples                                                        #
# --------------------------------------------------------------------------- #
mask_fixture <- function() {
  mask <- data.frame(S1 = c(1, 0, 1.99), S2 = c(1, 1, 0), S3 = c(0, 1, 5),
                     row.names = c("P1", "P2", "P3"))
  description <- data.frame(value = c(0, 0.99, 1, 5, 21),
                            row.names = c("not measured", "Imputed", "measured and kept",
                                          "sample missingness", "Correction Missingness"))
  list(mask = mask, description = description)
}

test_that("removed samples stay in the mask, only measured cells are marked", {
  f <- mask_fixture()
  res <- mod$mask_removed_samples(f$mask, f$description, c("S1", "S2", "S3"), c("S2"))
  expect_equal(res$removed, c("S1", "S3"))
  expect_equal(colnames(res$mask), colnames(f$mask))
  expect_equal(res$mask$S1, c(21, 0, 1.99))
  expect_equal(res$mask$S2, f$mask$S2)
  expect_equal(res$mask$S3, c(0, 21, 5))
  expect_equal(res$mask_description, f$description)
})

test_that("nothing removed leaves mask and description unchanged", {
  f <- mask_fixture()
  res <- mod$mask_removed_samples(f$mask, f$description, c("S1", "S2", "S3"), c("S1", "S2", "S3"))
  expect_length(res$removed, 0)
  expect_equal(res$mask, f$mask)
})

test_that("missing filter is added to the mask description", {
  f <- mask_fixture()
  description <- f$description[rownames(f$description) != "Correction Missingness", , drop = FALSE]
  res <- mod$mask_removed_samples(f$mask, description, c("S1", "S2", "S3"), c("S1", "S3"))
  expect_equal(res$mask_description["Correction Missingness", "value"], 6)
  expect_equal(res$mask$S2, c(6, 6, 0))
})

test_that("samples removed by earlier modules (not in the input) are not touched", {
  f <- mask_fixture()
  res <- mod$mask_removed_samples(f$mask, f$description, c("S2", "S3"), c("S2", "S3"))
  expect_equal(res$mask, f$mask)
})

# --------------------------------------------------------------------------- #
# check_feature_presence_batch                                                #
# --------------------------------------------------------------------------- #
test_that("presence check passes when every precursor reaches the threshold", {
  d <- make_batch_data(missing = 0)
  present <- !is.na(as.matrix(d$quant))
  expect_true(mod$check_feature_presence_batch(present, d$meta, "MS.Batch", 0.5))
  expect_invisible(mod$check_feature_presence_batch(present, d$meta, "MS.Batch", 0.5))
})

test_that("presence check stops with the affected batch levels and counts", {
  d <- make_batch_data(missing = 0)
  b2 <- colnames(d$quant)[d$meta$MS.Batch == 2]
  b3 <- colnames(d$quant)[d$meta$MS.Batch == 3]
  d$quant["PEPTIDE001K2", b2[1:6]] <- NA   # 25% present in batch 2
  d$quant["PEPTIDE002K2", b2[1:6]] <- NA
  d$quant["PEPTIDE002K2", b3[1:6]] <- NA   # also in batch 3
  d$quant["PEPTIDE003K2", b3[1:3]] <- NA   # 62.5% present: above 50%
  present <- !is.na(as.matrix(d$quant))
  err <- expect_error(mod$check_feature_presence_batch(present, d$meta, "MS.Batch", 0.5),
                      "not every precursor reaches >= 50% presence")
  expect_match(conditionMessage(err), "MS.Batch = 2 : 2 precursor(s) below 50% presence", fixed = TRUE)
  expect_match(conditionMessage(err), "MS.Batch = 3 : 1 precursor(s) below 50% presence", fixed = TRUE)
  expect_no_match(conditionMessage(err), "MS.Batch = 1 :", fixed = TRUE)
  expect_match(conditionMessage(err), "2 precursor(s) affected in total", fixed = TRUE)
  # lower threshold: passes
  expect_true(mod$check_feature_presence_batch(present, d$meta, "MS.Batch", 0.25))
})

# --------------------------------------------------------------------------- #
# limma                                                                       #
# --------------------------------------------------------------------------- #
test_that("limma removes batch differences and keeps the layout", {
  d <- make_batch_data()
  result <- quiet(mod$batchcorrect_limma(d$quant, d$meta, list(batch = "MS.Batch")))
  expect_s3_class(result, "data.frame")
  expect_same_layout(result, d$quant)
  expect_true(all(is.finite(as.matrix(result)[!is.na(as.matrix(d$quant))])))
  expect_lt(batch_spread(result, d$meta$MS.Batch), 0.1 * batch_spread(d$quant, d$meta$MS.Batch))
})

test_that("limma with Class keeps the group effect", {
  d <- make_batch_data(missing = 0)
  is_a <- d$meta$Group == "A"
  d$quant[, is_a] <- d$quant[, is_a] + 2
  result <- quiet(mod$batchcorrect_limma(d$quant, d$meta, list(batch = "MS.Batch", Class = "Group")))
  diff <- mean(rowMeans(as.matrix(result)[, is_a]) - rowMeans(as.matrix(result)[, !is_a]))
  expect_equal(diff, 2, tolerance = 0.15)
  expect_lt(batch_spread(result, d$meta$MS.Batch), 0.2 * batch_spread(d$quant, d$meta$MS.Batch))
  # without Class, the (balanced) group effect is kept as well, the batch effect removed
  plain <- quiet(mod$batchcorrect_limma(d$quant, d$meta, list(batch = "MS.Batch")))
  expect_equal(mean(rowMeans(as.matrix(plain)[, is_a]) - rowMeans(as.matrix(plain)[, !is_a])),
               2, tolerance = 0.15)
})

test_that("limma removes a second batch factor and covariates", {
  d <- make_batch_data(missing = 0)
  d$meta$Plate <- rep(1:2, length.out = nrow(d$meta))
  d$meta$Age <- seq(20, 80, length.out = nrow(d$meta))
  shifted <- d$quant
  shifted[, d$meta$Plate == 2] <- shifted[, d$meta$Plate == 2] + 1
  shifted <- shifted + matrix(0.05 * (d$meta$Age - 50), nrow(d$quant), ncol(d$quant), byrow = TRUE)
  result <- quiet(mod$batchcorrect_limma(
    shifted, d$meta, list(batch = "MS.Batch", batch2 = "Plate", covariates = "Age")))
  expect_lt(batch_spread(result, d$meta$Plate), 0.05)
  slope <- mean(apply(as.matrix(result), 1, function(y) coef(lm(y ~ d$meta$Age))[2]))
  expect_lt(abs(slope), 1e-8)
})

# --------------------------------------------------------------------------- #
# ComBat (sva)                                                                #
# --------------------------------------------------------------------------- #
test_that("combat_r removes batch differences and keeps the layout", {
  d <- make_batch_data(missing = 0)
  result <- quiet(mod$batchcorrect_combat(d$quant, d$meta, list(batch = "MS.Batch")))
  expect_s3_class(result, "data.frame")
  expect_same_layout(result, d$quant)
  expect_true(all(is.finite(as.matrix(result))))
  expect_lt(batch_spread(result, d$meta$MS.Batch), 0.2 * batch_spread(d$quant, d$meta$MS.Batch))
})

test_that("combat_r with missing values keeps them missing and is not all NA", {
  d <- make_batch_data(missing = 0.05)
  result <- quiet(mod$batchcorrect_combat(d$quant, d$meta, list(batch = "MS.Batch", par.prior = 1)))
  expect_same_layout(result, d$quant)
  expect_false(all(is.na(as.matrix(result))))
})

test_that("combat_r preserves covariates in combat_cols_preserve_meta", {
  d <- make_batch_data(missing = 0)
  is_a <- d$meta$Group == "A"
  d$quant[, is_a] <- d$quant[, is_a] + 2
  result <- quiet(mod$batchcorrect_combat(
    d$quant, d$meta, list(batch = "MS.Batch", combat_cols_preserve_meta = "Group")))
  diff <- mean(rowMeans(as.matrix(result)[, is_a]) - rowMeans(as.matrix(result)[, !is_a]))
  expect_equal(diff, 2, tolerance = 0.15)
})

# --------------------------------------------------------------------------- #
# batch_correct() wrapper                                                     #
# --------------------------------------------------------------------------- #
write_step <- function(out, d, params) {
  mask <- as.data.frame(ifelse(is.na(d$quant), 0, 1))
  description <- data.frame(value = c(0, 1), row.names = c("not measured", "measured and kept"))
  write_tsv_pd(d$quant, file.path(out, "data_01.tsv"), index_name = "Precursor.Id")
  write_tsv_pd(mask, file.path(out, "data_01_mask.tsv"), index_name = "Precursor.Id")
  write_tsv_pd(description, file.path(out, "data_01_mask_description.tsv"), index_name = "filter")
  meta <- d$meta
  meta$File.Name <- paste0("/raw/", meta$Sample.Name, ".raw")
  meta <- meta[, c("File.Name", setdiff(colnames(meta), "File.Name"))]  # sample column not first
  utils::write.table(meta, file.path(out, "Metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  jsonlite::write_json(params, file.path(out, "params.json"), auto_unbox = TRUE, null = "null")
  log_file <- file.path(out, "step_log.txt")
  file.create(log_file)
  log_file
}

run_batch_correct <- function(out, log_file, counter = "02") {
  mod$batch_correct(file.path(out, "data_01.tsv"), file.path(out, "params.json"), out,
                    file.path(out, "Metadata.tsv"), log_file, counter)
}

for (method in c("limma", "combat_r")) {
  test_that(paste("batch_correct() writes data, mask and description with index names:", method), {
    out <- withr::local_tempdir()
    d <- make_batch_data()
    # no seed in the parameters and a string counter: both must work outside main()
    log_file <- write_step(out, d, list(correct_method = method, batch_cols_meta = list("MS.Batch"),
                                        metadata_sample_column = "Sample.Name"))
    run_batch_correct(out, log_file, "02")

    header <- function(f) strsplit(readLines(file.path(out, f), n = 1), "\t")[[1]][1]
    expect_equal(header("data_02.tsv"), "Precursor.Id")
    expect_equal(header("data_02_mask.tsv"), "Precursor.Id")
    expect_equal(header("data_02_mask_description.tsv"), "filter")

    result <- read_tsv_pd(file.path(out, "data_02.tsv"))
    expect_same_layout(result, d$quant)
    expect_false(all(is.na(as.matrix(result))))
    expect_lt(batch_spread(result, d$meta$MS.Batch), 0.2 * batch_spread(d$quant, d$meta$MS.Batch))
    # mask and description passed through unchanged
    expect_equal(read_tsv_pd(file.path(out, "data_02_mask.tsv")),
                 read_tsv_pd(file.path(out, "data_01_mask.tsv")))
    expect_equal(read_tsv_pd(file.path(out, "data_02_mask_description.tsv"), id_label = "filter"),
                 read_tsv_pd(file.path(out, "data_01_mask_description.tsv"), id_label = "filter"))
    log <- paste(readLines(log_file), collapse = "\n")
    expect_match(log, "--- Module in R -- END")
    expect_no_match(log, "###ERROR###", fixed = TRUE)
  })
}

test_that("batch_correct() aligns metadata on metadata_sample_column and data columns", {
  out <- withr::local_tempdir()
  d <- make_batch_data(missing = 0)
  shuffled <- d
  shuffled$meta <- d$meta[rev(seq_len(nrow(d$meta))), ]
  log_file <- write_step(out, shuffled, list(correct_method = "limma", batch_cols_meta = list("MS.Batch"),
                                             metadata_sample_column = "Sample.Name"))
  run_batch_correct(out, log_file)
  result <- read_tsv_pd(file.path(out, "data_02.tsv"))
  expected <- quiet(mod$batchcorrect_limma(d$quant, d$meta, list(batch = "MS.Batch")))
  expect_equal(as.matrix(result), as.matrix(expected), ignore_attr = TRUE, tolerance = 1e-10)
})

test_that("batch_correct() passes the data on with a warning for an unknown method", {
  out <- withr::local_tempdir()
  d <- make_batch_data()
  log_file <- write_step(out, d, list(correct_method = "foo",
                                      batch_cols_meta = list("MS.Batch"),
                                      metadata_sample_column = "Sample.Name"))
  run_batch_correct(out, log_file)
  result <- read_tsv_pd(file.path(out, "data_02.tsv"))
  expect_equal(as.matrix(result), as.matrix(d$quant), ignore_attr = TRUE)
  expect_match(paste(readLines(log_file), collapse = "\n"),
               "###WARNING###: Unknown correction method 'foo', no correction applied. Allowed: limma, combat_r (",
               fixed = TRUE)
})

test_that("batch_correct() stops if data and metadata share no samples", {
  out <- withr::local_tempdir()
  d <- make_batch_data()
  log_file <- write_step(out, d, list(correct_method = "limma", batch_cols_meta = list("MS.Batch"),
                                      metadata_sample_column = "File.Name"))
  expect_error(run_batch_correct(out, log_file), "No overlap between data columns and metadata")
})

test_that("batch_correct() runs the presence check only when enabled", {
  out <- withr::local_tempdir()
  d <- make_batch_data(missing = 0)
  d$quant["PEPTIDE001K2", d$meta$MS.Batch == 2] <- c(rep(NA, 6), 13, 13.5)
  params <- list(correct_method = "limma", batch_cols_meta = list("MS.Batch"),
                 metadata_sample_column = "Sample.Name",
                 check_feature_presence_batch = 1, presence_batch_threshold = 0.5)
  log_file <- write_step(out, d, params)
  expect_error(run_batch_correct(out, log_file), "1 precursor(s) affected in total", fixed = TRUE)
  expect_false(file.exists(file.path(out, "data_02.tsv")))

  log_file <- write_step(out, d, modifyList(params, list(check_feature_presence_batch = 0)))
  run_batch_correct(out, log_file)
  expect_true(file.exists(file.path(out, "data_02.tsv")))
})

test_that("batch_correct() stops and writes no output if the correction fails", {
  # (###ERROR### in step_log.txt is checked in the contract test: testthat
  #  intercepts the message() that run_with_logging writes to the log)
  out <- withr::local_tempdir()
  d <- make_batch_data(missing = 0)
  log_file <- write_step(out, d, list(correct_method = "combat_r", batch_cols_meta = list("Missing.Column"),
                                      metadata_sample_column = "Sample.Name"))
  expect_error(run_batch_correct(out, log_file))
  expect_false(file.exists(file.path(out, "data_02.tsv")))
})
