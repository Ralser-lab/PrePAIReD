# Unit tests for modules_R/helper_functions_R.R (shared I/O and utilities of the R modules).

suppressPackageStartupMessages(library(optparse))
h <- new.env()
suppressPackageStartupMessages(source(file.path(modules_r, "helper_functions_R.R"), local = h))

first_header <- function(path) strsplit(readLines(path, n = 1), "\t", fixed = TRUE)[[1]][1]

# read_tsv_pd() keeps the index name as attribute; drop it to compare values only
drop_index_name <- function(df) {
  attr(df, "index_name") <- NULL
  df
}

# ids with characters that read.table gets wrong (quote, tab, comment char, apostrophe)
tricky_df <- function() {
  df <- data.frame(`S"1` = c(1.5, NA, 3, 4, 5),
                   S2 = c(NA, 2.25, -1e-12, 1e6, 0),
                   txt = c("a\tb", 'q"x', "#c", "it's", NA),
                   check.names = FALSE, stringsAsFactors = FALSE)
  rownames(df) <- c('PEP"A"K2', "PEP\tB2", "PEP#C2", "PEP'D2", "007")
  df
}

# --------------------------------------------------------------------------- #
# read_tsv_pd / write_tsv_pd                                                  #
# --------------------------------------------------------------------------- #
test_that("write_tsv_pd / read_tsv_pd round trip keeps tricky ids, names and NA", {
  f <- withr::local_tempfile(fileext = ".tsv")
  df <- tricky_df()
  h$write_tsv_pd(df, f, index_name = "Precursor.Id")
  r <- h$read_tsv_pd(f)
  expect_identical(rownames(r), rownames(df))
  expect_identical(names(r), names(df))
  expect_equal(r[["S\"1"]], df[["S\"1"]])
  expect_equal(r$S2, df$S2)
  expect_identical(r$txt, df$txt)
  expect_identical(attr(r, "index_name"), "Precursor.Id")
})

test_that("write_tsv_pd quotes like pandas (QUOTE_MINIMAL) and writes NA as empty field", {
  f <- withr::local_tempfile(fileext = ".tsv")
  h$write_tsv_pd(tricky_df(), f, index_name = "Precursor.Id")
  lines <- readLines(f)
  expect_identical(lines[1], "Precursor.Id\t\"S\"\"1\"\tS2\ttxt")
  # quote doubled inside a quoted field; NA in S2 -> empty field
  expect_identical(lines[2], "\"PEP\"\"A\"\"K2\"\t1.5\t\t\"a\tb\"")
  # tab inside a field -> quoted; NA in S"1 -> empty field
  expect_match(lines[3], "^\"PEP\tB2\"\t\t2.25\t\"q\"\"x\"$")
  # '#' and "'" are not quoted
  expect_match(lines[4], "^PEP#C2\t3\t", fixed = FALSE)
  expect_match(lines[5], "^PEP'D2\t4\t")
  # NA in a character column -> empty field, leading zeros kept
  expect_identical(lines[6], "007\t5\t0\t")
})

test_that("index_name attribute set by read_tsv_pd is written again", {
  f1 <- withr::local_tempfile(fileext = ".tsv")
  f2 <- withr::local_tempfile(fileext = ".tsv")
  h$write_tsv_pd(tricky_df(), f1, index_name = "Protein.Group")
  r <- h$read_tsv_pd(f1)
  h$write_tsv_pd(r, f2)  # default index_name = attr(r, "index_name")
  expect_identical(first_header(f2), "Protein.Group")
  expect_identical(readLines(f2), readLines(f1))
})

test_that("explicit index_name overrides the attribute; no index name -> empty header", {
  f <- withr::local_tempfile(fileext = ".tsv")
  df <- tricky_df()
  attr(df, "index_name") <- "Precursor.Id"
  h$write_tsv_pd(df, f, index_name = "filter")
  expect_identical(first_header(f), "filter")

  h$write_tsv_pd(tricky_df(), f)  # no attribute, no argument
  # fwrite writes the empty header quoted (""); pandas reads it as "no index name" too
  # (checked in tests/contract/test_tsv_roundtrip_cli.py)
  expect_true(first_header(f) %in% c("", "\"\""))
  r <- h$read_tsv_pd(f)
  expect_null(attr(r, "index_name"))
  expect_identical(rownames(r), rownames(tricky_df()))
})

test_that("a matrix is written with its row names", {
  f <- withr::local_tempfile(fileext = ".tsv")
  m <- matrix(c(1, NA, 3, 4), 2, dimnames = list(c("p1", "p2"), c("a", "b")))
  h$write_tsv_pd(m, f, index_name = "Precursor.Id")
  expect_identical(readLines(f), c("Precursor.Id\ta\tb", "p1\t1\t3", "p2\t\t4"))
})

test_that("read_tsv_pd: empty or 'V1' header gives no index_name attribute", {
  f <- withr::local_tempfile(fileext = ".tsv")
  writeLines(c("\tS1\tS2", "p1\t1\t2", "p2\t3\t"), f)
  r <- h$read_tsv_pd(f)
  expect_null(attr(r, "index_name"))
  expect_identical(rownames(r), c("p1", "p2"))
  expect_true(is.na(r["p2", "S2"]))

  writeLines(c("V1\tS1", "p1\t1"), f)
  expect_null(attr(h$read_tsv_pd(f), "index_name"))
})

test_that("read_tsv_pd: NA, NaN and empty fields are missing; row_names = FALSE keeps the id column", {
  f <- withr::local_tempfile(fileext = ".tsv")
  writeLines(c("Precursor.Id\tS1\tS2\tS3", "p1\tNA\tNaN\t", "p2\t1\t2\t3"), f)
  r <- h$read_tsv_pd(f)
  expect_true(all(is.na(unlist(r["p1", ]))))
  expect_true(is.numeric(r$S1))

  r2 <- h$read_tsv_pd(f, row_names = FALSE)
  expect_identical(names(r2), c("Precursor.Id", "S1", "S2", "S3"))
  expect_null(attr(r2, "index_name"))
})

test_that("read_tsv_pd: duplicated ids stop with file name and ids", {
  f <- withr::local_tempfile(fileext = ".tsv")
  writeLines(c("Precursor.Id\tS1", "a\t1", "b\t2", "a\t3", "b\t4", "c\t5"), f)
  expect_error(h$read_tsv_pd(f, id_label = "precursor"),
               "Duplicate precursor ids found in '.*' \\(2 duplicated value\\(s\\)\\): a, b")
})

# --------------------------------------------------------------------------- #
# check_unique_ids                                                            #
# --------------------------------------------------------------------------- #
test_that("check_unique_ids passes unique ids and names file, label and ids otherwise", {
  expect_invisible(h$check_unique_ids(c("a", "b"), "x.tsv", "Run"))
  expect_true(h$check_unique_ids(c("a", "b"), "x.tsv", "Run"))
  expect_error(h$check_unique_ids(c("r1", "r1", "r2"), "data/MS_setup.tsv", "Run"),
               "Duplicate Run ids found in 'data/MS_setup.tsv' (1 duplicated value(s)): r1",
               fixed = TRUE)
})

test_that("check_unique_ids shows at most 10 duplicated ids", {
  ids <- rep(sprintf("id%02d", 1:12), 2)
  err <- tryCatch(h$check_unique_ids(ids, "f.tsv", "feature"), error = conditionMessage)
  expect_match(err, "(12 duplicated value(s)): id01, id02", fixed = TRUE)
  expect_match(err, "id10, ...", fixed = TRUE)
  expect_false(grepl("id11", err, fixed = TRUE))
})

# --------------------------------------------------------------------------- #
# set_module_seed                                                             #
# --------------------------------------------------------------------------- #
test_that("set_module_seed uses seed + counter, also for a string counter", {
  expect_equal(h$set_module_seed(list(seed = 42), "04"), 46)
  a <- runif(3)
  set.seed(46)
  expect_identical(a, runif(3))
  expect_equal(h$set_module_seed(list(seed = 42), 3), 45)
})

test_that("set_module_seed without a seed sets nothing", {
  set.seed(1)
  state <- .Random.seed
  expect_null(h$set_module_seed(list(), "04"))
  expect_null(h$set_module_seed(list(seed = NULL), 4))
  expect_identical(.Random.seed, state)
})

# --------------------------------------------------------------------------- #
# read_mask_files / write_module_outputs                                      #
# --------------------------------------------------------------------------- #
make_mask <- function() {
  data.frame(S1 = c(1, 0), S2 = c(1, 1), row.names = c("p1", "p2"))
}
make_description <- function() {
  data.frame(value = c(0, 1), row.names = c("not measured", "measured and kept"))
}

test_that("read_mask_files reads the files next to data_XX.tsv", {
  out <- withr::local_tempdir()
  h$write_tsv_pd(make_mask(), file.path(out, "data_03_mask.tsv"), index_name = "Precursor.Id")
  h$write_tsv_pd(make_description(), file.path(out, "data_03_mask_description.tsv"), index_name = "filter")
  res <- h$read_mask_files(file.path(out, "data_03.tsv"))
  expect_equal(drop_index_name(res$mask), make_mask())
  expect_identical(attr(res$mask, "index_name"), "Precursor.Id")
  expect_equal(res$mask_description$value, c(0, 1))
  expect_identical(rownames(res$mask_description), c("not measured", "measured and kept"))
  expect_null(h$read_mask_files(file.path(out, "data_03.tsv"), description = FALSE)$mask_description)
})

test_that("write_module_outputs writes all files with the expected names and index names", {
  out <- withr::local_tempdir()
  data <- data.frame(S1 = c(10, 11), S2 = c(12, NA), row.names = c("P1", "P2"))
  unlog <- 2^data
  ids <- data.frame(n = c(3, 4), row.names = c("P1", "P2"))
  attr(ids, "index_name") <- "Protein.Ids"
  h$write_module_outputs(out, "6", data, make_mask(), make_description(),
                         extra = list(unlog = unlog, ids = ids),
                         index_name = "Precursor.Id", data_index_name = "Protein.Group")
  expect_setequal(list.files(out), c("data_06.tsv", "data_06_mask.tsv", "data_06_mask_description.tsv",
                                     "data_06_unlog.tsv", "data_06_ids.tsv"))
  expect_identical(first_header(file.path(out, "data_06.tsv")), "Protein.Group")
  expect_identical(first_header(file.path(out, "data_06_unlog.tsv")), "Protein.Group")
  expect_identical(first_header(file.path(out, "data_06_ids.tsv")), "Protein.Ids")
  expect_identical(first_header(file.path(out, "data_06_mask.tsv")), "Precursor.Id")
  expect_identical(first_header(file.path(out, "data_06_mask_description.tsv")), "filter")
  expect_equal(drop_index_name(h$read_tsv_pd(file.path(out, "data_06.tsv"))), data)
  expect_equal(drop_index_name(h$read_tsv_pd(file.path(out, "data_06_unlog.tsv"))), unlog)
})

test_that("write_module_outputs: data_index_name defaults to index_name, no description -> no file", {
  out <- withr::local_tempdir()
  data <- data.frame(S1 = c(10, 11), S2 = c(12, 13), row.names = c("p1", "p2"))
  h$write_module_outputs(out, "04", data, make_mask(), index_name = "Precursor.Id")
  expect_setequal(list.files(out), c("data_04.tsv", "data_04_mask.tsv"))
  expect_identical(first_header(file.path(out, "data_04.tsv")), "Precursor.Id")
  expect_identical(first_header(file.path(out, "data_04_mask.tsv")), "Precursor.Id")
})

# --------------------------------------------------------------------------- #
# read_JSON                                                                   #
# --------------------------------------------------------------------------- #
test_that("read_JSON reads values and turns empty lists into NULL", {
  f <- withr::local_tempfile(fileext = ".json")
  writeLines('{"seed": 42, "method": "vsn", "cols": ["MS.Batch", "Plate"], "empty": [],
               "nested": {"inner": [], "x": 1}, "none": null, "flag": 1}', f)
  p <- h$read_JSON(f)
  expect_equal(p$seed, 42)
  expect_identical(p$method, "vsn")
  expect_identical(p$cols, c("MS.Batch", "Plate"))
  expect_null(p$empty)
  expect_null(p$nested$inner)
  expect_equal(p$nested$x, 1)
  expect_null(p$none)
  expect_equal(p$flag, 1)
})

# --------------------------------------------------------------------------- #
# run_with_logging                                                            #
# --------------------------------------------------------------------------- #
# testthat intercepts messages and warnings with its own handlers, so the
# function is run in a separate Rscript process, as in a module.
run_logged <- function(body, log) {
  script <- withr::local_tempfile(fileext = ".R", .local_envir = parent.frame())
  writeLines(c(
    sprintf('source("%s")', file.path(modules_r, "helper_functions_R.R")),
    sprintf('res <- run_with_logging(function() {%s}, "%s")', body, log),
    'cat("RESULT=", res, "\\n", sep = "")',
    'cat("SINKS=", sink.number(), "\\n", sep = "")'
  ), script)
  out <- suppressWarnings(system2("Rscript", c("--vanilla", script), stdout = TRUE, stderr = TRUE))
  list(out = out, status = attr(out, "status"), log = readLines(log))
}

test_that("run_with_logging appends output, messages and warnings and returns the result", {
  log <- withr::local_tempfile(fileext = ".txt")
  writeLines("previous content", log)
  res <- run_logged('cat("printed line\\n"); message("a message"); warning("careful"); 41 + 1', log)
  expect_null(res$status)
  expect_true("RESULT=42" %in% res$out)
  expect_true("SINKS=0" %in% res$out)
  expect_identical(res$log[1], "previous content")
  expect_true("printed line" %in% res$log)
  expect_true("MESSAGE: a message" %in% res$log)
  # the warning is its own line starting with the marker (no "MESSAGE: " prefix,
  # which the report would show as "MESSAGE: : careful")
  expect_true("###WARNING###: careful" %in% res$log)
  expect_false(any(grepl("MESSAGE: ###WARNING###", res$log, fixed = TRUE)))
  expect_true(any(grepl("--- Module in R -- START", res$log, fixed = TRUE)))
  expect_true(any(grepl("--- Module in R -- END", res$log, fixed = TRUE)))
})

test_that("run_with_logging logs the error and re-raises it (script fails)", {
  log <- withr::local_tempfile(fileext = ".txt")
  file.create(log)
  res <- run_logged('stop("boom")', log)
  expect_false(is.null(res$status))
  expect_true(res$status != 0)
  # the top-level error message is printed while the sink is still active
  expect_true(any(grepl("Error in expr() : boom", res$log, fixed = TRUE)))
  expect_false("RESULT=" %in% substr(res$out, 1, 7))
  expect_true("###ERROR###: boom" %in% res$log)
})

test_that("run_with_logging restores the sinks after an error", {
  log <- withr::local_tempfile(fileext = ".txt")
  file.create(log)
  n_out <- sink.number()
  expect_error(h$run_with_logging(function() stop("boom"), log), "boom")
  expect_equal(sink.number(), n_out)
  expect_equal(sink.number(type = "message"), 2)  # stderr again
})

# --------------------------------------------------------------------------- #
# make_parser / validate_opts                                                 #
# --------------------------------------------------------------------------- #
valid_args <- function(dir) {
  data <- file.path(dir, "data_01.tsv")
  params <- file.path(dir, "p.json")
  file.create(data, params)
  c("-d", data, "-p", params, "-o", file.path(dir, "out"), "-l", file.path(dir, "step_log.txt"), "-c", "02")
}

test_that("make_parser parses the nextflow call, counter stays a string", {
  dir <- withr::local_tempdir()
  args <- c(valid_args(dir), "-m", file.path(dir, "MS_setup.tsv"), "-i", file.path(dir, "id_mapping.tsv"))
  opt <- parse_args(h$make_parser(), args = args)
  expect_identical(opt$counter, "02")
  expect_identical(opt$md, file.path(dir, "MS_setup.tsv"))
  expect_identical(opt$ids, file.path(dir, "id_mapping.tsv"))
  expect_identical(opt$log, file.path(dir, "step_log.txt"))
})

test_that("validate_opts accepts valid options and creates the output folder", {
  dir <- withr::local_tempdir()
  opt <- parse_args(h$make_parser(), args = valid_args(dir))
  expect_null(h$validate_opts(opt))
  expect_true(dir.exists(file.path(dir, "out")))
})

test_that("validate_opts stops on missing or invalid options", {
  dir <- withr::local_tempdir()
  opt <- parse_args(h$make_parser(), args = valid_args(dir))
  expect_error(h$validate_opts(modifyList(opt, list(data = NULL))), "Missing required argument: --data")
  expect_error(h$validate_opts(modifyList(opt, list(counter = NULL))), "Missing required argument: --counter")
  expect_error(h$validate_opts(modifyList(opt, list(data = file.path(dir, "nope.tsv")))), "Data file not found")
  expect_error(h$validate_opts(modifyList(opt, list(params = file.path(dir, "nope.json")))),
               "Parameter file not found")
  expect_error(h$validate_opts(modifyList(opt, list(counter = "abc"))), "--counter must be numeric")
  expect_error(h$validate_opts(modifyList(opt, list(log = file.path(dir, "no_dir", "log.txt")))),
               "Log directory not found")
  expect_error(h$validate_opts(modifyList(opt, list(ids = file.path(dir, "nope.tsv")))), "IDs file not found")
})

test_that("validate_opts stops on a missing metadata file", {
  dir <- withr::local_tempdir()
  opt <- parse_args(h$make_parser(), args = c(valid_args(dir), "-m", file.path(dir, "nope.tsv")))
  expect_error(h$validate_opts(opt), "Metadata file not found")
  # an existing metadata file is accepted
  file.create(file.path(dir, "MS_setup.tsv"))
  opt <- parse_args(h$make_parser(), args = c(valid_args(dir), "-m", file.path(dir, "MS_setup.tsv")))
  expect_null(h$validate_opts(opt))
})
