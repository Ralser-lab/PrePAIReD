# Unit tests for modules_R/module_summarisation.R (functions only, no main()).
#
# Most tests use "parallel" precursors: log2 value = precursor level a + sample
# profile b (a rank-1 / additive matrix), for which the protein values are known:
#   median polish  median(a) + b
#   fastMaxLFQ     mean(a) + b   (complete data)
#   PLM            mean(a) + b

mod <- load_module("module_summarisation.R")

PARAMS <- list(feature_col = "Precursor.Id", protein_col = "Protein.Group",
               min_feat_per_prot = 1)
PROFILE <- c(0, 1, -0.5, 2, 0.3, -1.2)

#' Parallel precursors of one protein: rows <prefix>1.., value = level + profile
parallel_protein <- function(levels, protein = "P1", prefix = "A", profile = PROFILE) {
  m <- outer(levels, profile, "+")
  ids <- paste0(prefix, seq_along(levels))
  dimnames(m) <- list(ids, sprintf("S%d", seq_along(profile)))
  list(data = as.data.frame(m),
       mapping = data.frame(Precursor.Id = ids, Protein.Group = protein))
}

#' Two proteins (3 and 2 precursors) plus a single-precursor protein
three_proteins <- function() {
  p1 <- parallel_protein(c(20, 17, 14.5), "P1", "A")
  p2 <- parallel_protein(c(16, 13), "P2", "B", rev(PROFILE))
  p3 <- parallel_protein(15.3, "P3", "C", PROFILE * 2)
  list(data = rbind(p1$data, p2$data, p3$data),
       mapping = rbind(p1$mapping, p2$mapping, p3$mapping))
}

expected_profiles <- function(level_fun) {
  rbind(P1 = level_fun(c(20, 17, 14.5)) + PROFILE,
        P2 = level_fun(c(16, 13)) + rev(PROFILE),
        P3 = 15.3 + PROFILE * 2)
}

quiet <- function(expr) {
  out <- NULL
  capture.output(out <- suppressMessages(expr))
  out
}

check_result <- function(result, expected) {
  result <- as.matrix(result)
  expect_setequal(rownames(result), rownames(expected))
  expect_equal(colnames(result), sprintf("S%d", seq_along(PROFILE)))
  expect_equal(unname(result[rownames(expected), ]), unname(expected), tolerance = 1e-8)
}

# --------------------------------------------------------------------------- #
# exact results on parallel precursors                                        #
# --------------------------------------------------------------------------- #
test_that("median polish on a rank-1 matrix gives median level + profile", {
  d <- three_proteins()
  result <- quiet(mod$summarize_median_polish(d$data, PARAMS, d$mapping))
  check_result(result, expected_profiles(median))
})

test_that("fastMaxLFQ on complete parallel precursors gives mean level + profile", {
  d <- three_proteins()
  result <- quiet(mod$summarize_fast_maxlfq(d$data, PARAMS, d$mapping))
  check_result(result, expected_profiles(mean))
})

test_that("PLM on parallel precursors gives mean level + profile", {
  d <- three_proteins()
  result <- quiet(mod$summarize_plm(d$data, PARAMS, d$mapping))
  check_result(result, expected_profiles(mean))
})

test_that("a protein with a single precursor equals that precursor", {
  p <- parallel_protein(15.3, "SOLO")
  for (fun in list(mod$summarize_median_polish, mod$summarize_fast_maxlfq, mod$summarize_plm)) {
    result <- quiet(fun(p$data, PARAMS, p$mapping))
    expect_equal(unname(as.matrix(result)["SOLO", ]), unname(unlist(p$data[1, ])))
  }
})

test_that("missing values: median polish stays exact, fastMaxLFQ keeps fold changes", {
  p <- parallel_protein(c(20, 17, 14.5))
  p$data[1, 2] <- NA
  p$data[3, c(2, 5)] <- NA
  mp <- quiet(mod$summarize_median_polish(p$data, PARAMS, p$mapping))
  expect_equal(unname(as.matrix(mp)["P1", ]), 17 + PROFILE)
  lfq <- unname(as.matrix(quiet(mod$summarize_fast_maxlfq(p$data, PARAMS, p$mapping)))["P1", ])
  expect_equal(lfq - lfq[1], PROFILE - PROFILE[1], tolerance = 1e-8)
})

test_that("precursors missing from the id mapping are ignored", {
  d <- three_proteins()
  d$data["ORPHAN", ] <- 30
  result <- quiet(mod$summarize_median_polish(d$data, PARAMS, d$mapping))
  check_result(result, expected_profiles(median))
})

test_that("protein_col selects the grouping column", {
  d <- three_proteins()
  # P1 and P2 belong to the same gene
  d$mapping$Genes <- c(rep("GENE_A", 5), "GENE_B")
  params <- modifyList(PARAMS, list(protein_col = "Genes"))
  result <- as.matrix(quiet(mod$summarize_plm(d$data[1:5, ], params, d$mapping[1:5, ])))
  expect_equal(rownames(result), "GENE_A")
  result <- as.matrix(quiet(mod$summarize_median_polish(d$data, params, d$mapping)))
  expect_setequal(rownames(result), c("GENE_A", "GENE_B"))
  expect_equal(unname(result["GENE_B", ]), 15.3 + PROFILE * 2)
})

# --------------------------------------------------------------------------- #
# min_feat_per_prot                                                           #
# --------------------------------------------------------------------------- #
test_that("min_feat_per_prot sets proteins with too few features to NA", {
  d <- three_proteins()
  params <- modifyList(PARAMS, list(min_feat_per_prot = 3))
  for (fun in list(mod$summarize_median_polish, mod$summarize_fast_maxlfq, mod$summarize_plm)) {
    result <- as.matrix(quiet(fun(d$data, params, d$mapping)))
    expect_true(all(is.na(result[c("P2", "P3"), ])))
    expect_true(all(!is.na(result["P1", ])))
  }
})

test_that("min_feat_per_prot counts features per sample for median polish and fastMaxLFQ", {
  p <- parallel_protein(c(20, 17, 14.5))
  p$data[1, 2] <- NA  # only 2 features in S2
  params <- modifyList(PARAMS, list(min_feat_per_prot = 3))
  for (fun in list(mod$summarize_median_polish, mod$summarize_fast_maxlfq)) {
    result <- as.matrix(quiet(fun(p$data, params, p$mapping)))
    expect_equal(unname(which(is.na(result["P1", ]))), 2L)
  }
})

test_that("PLM stops on missing values", {
  p <- parallel_protein(c(20, 17))
  p$data[1, 1] <- NA
  expect_error(quiet(mod$summarize_plm(p$data, PARAMS, p$mapping)), "PLM does not tolerate NAs")
})

# --------------------------------------------------------------------------- #
# summarize(): files, index names, errors                                     #
# --------------------------------------------------------------------------- #
write_inputs <- function(dir, d) {
  write_tsv_pd(d$data, file.path(dir, "data_01.tsv"), index_name = "Precursor.Id")
  mask <- as.data.frame(ifelse(is.na(as.matrix(d$data)), 0, 1))
  write_tsv_pd(mask, file.path(dir, "data_01_mask.tsv"), index_name = "Precursor.Id")
  description <- data.frame(value = c(0, 1), row.names = c("not measured", "measured and kept"))
  write_tsv_pd(description, file.path(dir, "data_01_mask_description.tsv"), index_name = "filter")
  fwrite(d$mapping, file.path(dir, "id_mapping.tsv"), sep = "\t")
  file.create(file.path(dir, "step_log.txt"))
}

run_summarize <- function(dir, params) {
  jsonlite::write_json(params, file.path(dir, "params.json"), auto_unbox = TRUE)
  mod$summarize(file.path(dir, "data_01.tsv"), file.path(dir, "params.json"), dir,
                file.path(dir, "id_mapping.tsv"), file.path(dir, "step_log.txt"), "02")
}

header <- function(dir, f) strsplit(readLines(file.path(dir, f), n = 1), "\t")[[1]][1]

test_that("summarize() writes protein and precursor tables with their index names", {
  out <- withr::local_tempdir()
  d <- three_proteins()
  d$mapping$Genes <- paste0("G", d$mapping$Protein.Group)
  write_inputs(out, d)
  run_summarize(out, modifyList(PARAMS, list(summarization_method = "MedianPolish",
                                             protein_col = "Genes")))

  expect_equal(header(out, "data_02.tsv"), "Genes")
  expect_equal(header(out, "data_02_unlog.tsv"), "Genes")
  expect_equal(header(out, "data_02_precursors_unlog.tsv"), "Precursor.Id")
  expect_equal(header(out, "data_02_mask.tsv"), "Precursor.Id")
  expect_equal(header(out, "data_02_mask_description.tsv"), "filter")

  expected <- expected_profiles(median)
  rownames(expected) <- paste0("G", rownames(expected))
  result <- read_tsv_pd(file.path(out, "data_02.tsv"))
  check_result(result, expected)
  unlog <- read_tsv_pd(file.path(out, "data_02_unlog.tsv"))
  expect_equal(as.matrix(unlog), 2^as.matrix(result), ignore_attr = TRUE, tolerance = 1e-10)
  prec_unlog <- read_tsv_pd(file.path(out, "data_02_precursors_unlog.tsv"))
  expect_equal(as.matrix(prec_unlog), 2^as.matrix(d$data), ignore_attr = TRUE, tolerance = 1e-10)
  # mask and description passed through unchanged
  expect_equal(read_tsv_pd(file.path(out, "data_02_mask.tsv")),
               read_tsv_pd(file.path(out, "data_01_mask.tsv")))
  expect_equal(read_tsv_pd(file.path(out, "data_02_mask_description.tsv")),
               read_tsv_pd(file.path(out, "data_01_mask_description.tsv")))
  expect_match(paste(readLines(file.path(out, "step_log.txt")), collapse = "\n"),
               "Finished median polish summarization")
})

test_that("summarize() writes NA (not NaN/Inf) below min_feat_per_prot and removes proteins without any value", {
  out <- withr::local_tempdir()
  d <- three_proteins()
  d$data["A1", "S2"] <- NA  # P1: only 2 features in S2
  write_inputs(out, d)
  run_summarize(out, modifyList(PARAMS, list(summarization_method = "fastmaxlfq",
                                             min_feat_per_prot = 3)))
  result <- read_tsv_pd(file.path(out, "data_02.tsv"))
  expect_equal(attr(result, "index_name"), "Protein.Group")
  # P2 (2 features) and P3 (1 feature) have no value in any sample: removed
  expect_equal(rownames(result), "P1")
  expect_equal(unname(which(is.na(as.matrix(result)["P1", ]))), 2L)
  lines <- readLines(file.path(out, "data_02.tsv"))
  expect_false(any(grepl("NaN|Inf", lines)))
  expect_match(paste(readLines(file.path(out, "step_log.txt")), collapse = "\n"),
               "2 protein(s) without any value removed (min_feat_per_prot = 3): P2, P3", fixed = TRUE)
})

test_that("summarize() stops if feature or protein column is missing in the id mapping", {
  out <- withr::local_tempdir()
  write_inputs(out, three_proteins())
  for (col in c("feature_col", "protein_col")) {
    params <- modifyList(PARAMS, setNames(list("NotAColumn"), col))
    params$summarization_method <- "medianpolish"
    expect_error(run_summarize(out, params), "do not exist in id mapping file")
  }
  expect_false(file.exists(file.path(out, "data_02.tsv")))
})

test_that("summarize() stops without overlap between data and id mapping", {
  out <- withr::local_tempdir()
  d <- three_proteins()
  d$mapping$Precursor.Id <- paste0("OTHER_", d$mapping$Precursor.Id)
  write_inputs(out, d)
  expect_error(run_summarize(out, modifyList(PARAMS, list(summarization_method = "plm"))),
               "No overlap between row names of data and feature ids")
})
