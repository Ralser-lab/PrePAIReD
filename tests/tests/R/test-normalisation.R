# Unit tests for modules_R/module_normalisation.R (functions only, no main()).

mod <- load_module("module_normalisation.R")

expect_same_layout <- function(result, data) {
  expect_equal(dim(result), dim(data))
  expect_equal(rownames(result), rownames(data))
  expect_equal(colnames(result), colnames(data))
  expect_equal(is.na(as.matrix(result)), is.na(as.matrix(data)), ignore_attr = TRUE)
}

test_that("cyclic loess keeps precursors, samples and missing values", {
  data <- make_data()
  capture.output(result <- mod$normalize(data, "cyclic_loess", list(method_cyclic_loess = "fast")))
  expect_s3_class(result, "data.frame")
  expect_same_layout(result, data)
})

test_that("cyclic loess removes sample offsets", {
  data <- make_data()
  capture.output(result <- mod$normalize(data, "cyclic_loess", list(method_cyclic_loess = "fast")))
  expect_lt(median_spread(result), 0.3 * median_spread(data))
})

test_that("cyclic loess fills in default parameters", {
  data <- make_data(missing = 0)
  expect_silent(capture.output(result <- mod$normalize(data, "cyclic_loess", list())))
  expect_same_layout(result, data)
})

test_that("vsn keeps precursors, samples and missing values", {
  data <- make_data()
  expect_warning(capture.output(result <- mod$normalize(data, "vsn")), "missing values")
  expect_same_layout(result, data)
  expect_true(all(is.finite(as.matrix(result)[!is.na(as.matrix(data))])))
})

test_that("method names are case-insensitive", {
  data <- make_data(missing = 0)
  capture.output(a <- mod$normalize(data, "CYCLIC_LOESS", list()))
  capture.output(b <- mod$normalize(data, "cyclic_loess", list()))
  expect_equal(a, b)
})

test_that("unknown method stops with a clear message", {
  expect_error(mod$normalize(make_data(), "foo"), "Unknown normalization method: foo")
})

test_that("normalise() writes data, mask and description with index names", {
  out <- withr::local_tempdir()
  data <- make_data()
  mask <- as.data.frame(ifelse(is.na(data), 0, 1))
  description <- data.frame(value = c(0, 1), row.names = c("not measured", "measured and kept"))
  write_tsv_pd(data, file.path(out, "data_01.tsv"), index_name = "Precursor.Id")
  write_tsv_pd(mask, file.path(out, "data_01_mask.tsv"), index_name = "Precursor.Id")
  write_tsv_pd(description, file.path(out, "data_01_mask_description.tsv"), index_name = "filter")
  # no seed in the parameters and a string counter: both must work outside main()
  jsonlite::write_json(list(normalization_method = "cyclic_loess"),
                       file.path(out, "params.json"), auto_unbox = TRUE)
  log_file <- file.path(out, "step_log.txt")
  file.create(log_file)

  capture.output(mod$normalise(file.path(out, "data_01.tsv"), file.path(out, "params.json"), out, log_file, "02"))

  header <- function(f) strsplit(readLines(file.path(out, f), n = 1), "\t")[[1]][1]
  expect_equal(header("data_02.tsv"), "Precursor.Id")
  expect_equal(header("data_02_mask.tsv"), "Precursor.Id")
  expect_equal(header("data_02_mask_description.tsv"), "filter")

  result <- read_tsv_pd(file.path(out, "data_02.tsv"))
  expect_same_layout(result, data)
  capture.output(expected <- mod$normalize(data, "cyclic_loess", list()))
  expect_equal(as.matrix(result), as.matrix(expected), ignore_attr = TRUE, tolerance = 1e-10)
  # mask passed through unchanged
  expect_equal(read_tsv_pd(file.path(out, "data_02_mask.tsv")),
               read_tsv_pd(file.path(out, "data_01_mask.tsv")))
  expect_match(paste(readLines(log_file), collapse = "\n"), "Finished cyclic LOESS normalization")
})
