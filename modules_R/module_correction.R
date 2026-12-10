###############################################################################
# Batch correction module in R
# Provides the following options for batch correction:
# limma, combat_r
# Author: Roza Mizrak @rozsurmiz (pipeline style refactor by LCN)
###############################################################################

suppressPackageStartupMessages({
    library(optparse)
    library(data.table)
})

# Pipeline-safe helper sourcing
script_path <- (function() {
    # 1) loaded via source(): take the innermost source() frame, i.e. this file
    #    (also works when source() is called from another script or a function)
    for (i in rev(seq_len(sys.nframe()))) {
        ofile <- sys.frame(i)$ofile
        if (!is.null(ofile)) {
            # source(..., chdir = TRUE) has already changed into the file's dir
            if (!file.exists(ofile)) ofile <- file.path(getwd(), basename(ofile))
            return(normalizePath(ofile))
        }
    }
    # 2) run via: Rscript path/to/script.R
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)
    if (length(file_arg)) return(normalizePath(sub("^--file=", "", file_arg[1])))
    stop("Can't determine script path. Run via: Rscript --vanilla path/to/script.R or source() the file.")
})()

script_dir <- dirname(script_path)
source(file.path(script_dir, "helper_functions_R.R"))

CORRECTION_METHODS <- c("limma", "combat_r")


#' @title Check feature (precursor) presence per batch
#' @description
#' Mirrors the behaviour of the Python correction module
#' (module_correction.py, check_feature_presence_batch).
#'
#' Batch correction estimates a separate mean/variance shift for every feature
#' WITHIN each batch. If a precursor is measured in too few samples of a given
#' batch, that estimate is unreliable and ComBat/limma either fail cryptically
#' or overcorrect. To prevent this, the function checks -- for every batch
#' column and every batch level -- what fraction of samples actually measured
#' each precursor. If any precursor is below the required fraction in any batch
#' level, it stops the module with a clear, informative error (like the Python
#' version does) instead of letting the correction crash later.
#'
#' Controlled by two JSON parameters:
#'   check_feature_presence_batch : set to 1 to run this check (0 / absent = off)
#'   presence_batch_threshold     : required presence fraction per batch level,
#'                                  e.g. 0.5 = "measured in >= 50% of that
#'                                  batch's samples" (default 0.5).
#'
#' Presence is read from the data matrix itself (non-missing values), exactly as
#' the Python module does with data_df.notna() -- NOT from the mask file.
#'
#' @param present_matrix logical features x samples matrix; TRUE where the
#'   feature was measured (non-NA) in that sample.
#' @param meta_df samples x annotations; rownames = sample ids matching columns.
#' @param batch_cols character vector of batch column names in meta_df.
#' @param threshold required presence fraction per batch level (0-1).
#' @return Invisibly TRUE if every precursor passes; otherwise stops with an
#'   error naming the affected batch levels and precursor counts.
check_feature_presence_batch <- function(present_matrix, meta_df,
                                         batch_cols, threshold = 0.5) {

    offending <- character(0)   # every precursor that fails anywhere
    report    <- ""             # human-readable per-batch-level summary

    for (bcol in batch_cols) {

        batch_values <- as.character(meta_df[[bcol]])

        for (lvl in unique(batch_values)) {

            samples_in_level <- rownames(meta_df)[batch_values == lvl]

            frac_present <- rowMeans(
                present_matrix[, samples_in_level, drop = FALSE]
            )

            below <- names(frac_present)[frac_present < threshold]

            if (length(below) > 0) {
                report <- paste0(
                    report,
                    sprintf("    %s = %s : %d precursor(s) below %.0f%% presence\n",
                            bcol, lvl, length(below), threshold * 100))
                offending <- union(offending, below)
            }
        }
    }

    if (length(offending) > 0) {
        stop(sprintf(paste0(
            "check_feature_presence_batch: not every precursor reaches >= %.0f%% ",
            "presence in every batch level.\n%s",
            "  %d precursor(s) affected in total.\n",
            "  Filter these precursors out (or merge/define coarser batches) ",
            "before running correction."),
            threshold * 100, report, length(offending)),
            call. = FALSE)
    }

    invisible(TRUE)
}


#' @title Mark samples removed during correction in the mask
#' @description
#' Removed samples stay in the mask; their cells "measured and kept" get the
#' value of \code{filter_name}. \code{filter_name} is added to the mask
#' description (max value + 1) if not present.
#'
#' @param mask Mask, precursors x samples.
#' @param mask_description Mask description, rownames = filter, column \code{value}.
#' @param input_samples Samples of the data given to the module.
#' @param kept_samples Samples of the corrected data.
#' @param filter_name Filter used for the removed samples.
#'
#' @return list(mask, mask_description, removed)
mask_removed_samples <- function(mask, mask_description, input_samples, kept_samples,
                                 filter_name = "Correction Missingness") {
    removed <- setdiff(input_samples, kept_samples)
    removed <- removed[removed %in% colnames(mask)]
    if (length(removed) > 0) {
        if (!(filter_name %in% rownames(mask_description))) {
            mask_description[filter_name, "value"] <- floor(max(mask_description$value)) + 1
            mask_description <- mask_description[order(mask_description$value), , drop = FALSE]
        }
        code <- mask_description[filter_name, "value"]
        measured_value <- mask_description["measured and kept", "value"]
        for (s in removed) {
            measured <- !is.na(mask[[s]]) & mask[[s]] == measured_value
            mask[measured, s] <- code
        }
    }
    list(mask = mask, mask_description = mask_description, removed = removed)
}


#' @title Function for batch correction in R
#' @description
#' Reads a quantitative data table and metadata, then performs batch correction
#' using one of the supported methods.
#'
#' The batch correction step is wrapped in a logging function to capture console
#' output and messages to a log file.
#'
#' The mask is passed through; samples not in the metadata are removed from the
#' data, stay in the mask and are marked as "Correction Missingness".
#'
#' @param datapath Path to quantitative input data (.tsv).
#' @param parampath Path to a JSON parameter file.
#' @param outpath Output directory where results are written.
#' @param metadata Path to metadata file.
#' @param log_file Path to log file.
#' @param counter Step of the preprocessing pipeline currently run.
#'
#' @return NULL (writes corrected data and mask file to disk).
batch_correct <- function(datapath, parampath, outpath,
                          metadata, log_file, counter){

    parameter_list <- read_JSON(parampath)

    ## read data (read_tsv_pd checks the feature column for duplicates)
    quant_df <- read_tsv_pd(datapath)
    index_name <- attr(quant_df, "index_name")
    ## samples given to the module (removed samples are marked in the mask before saving)
    input_samples <- colnames(quant_df)

    ## read metadata
    ## --- The original code used read.table(row.names = 1), which keys the
    ## --- metadata on its FIRST column (e.g. "Run", the .raw filenames). But the
    ## --- data matrix columns are SAMPLE ids (metadata_sample_column, e.g.
    ## --- "CTT_SID"). Keying on the wrong column makes
    ## ---   intersect(colnames(quant_df), rownames(meta_df))
    ## --- empty, so meta_df collapses to 0 rows, the batch factor has 0 levels,
    ## --- and limma dies with "not enough degrees of freedom to define
    ## --- contrasts". We key the metadata on the configured sample column so it
    ## --- aligns with the data columns (fallback to column 1 if absent).
    meta_df <- read_tsv_pd(metadata, row_names = FALSE)

    sample_col <- parameter_list[["metadata_sample_column"]]
    if (is.null(sample_col) || !(sample_col %in% colnames(meta_df))) {
        sample_col <- colnames(meta_df)[1]   # fallback = original behaviour
    }

    check_unique_ids(as.character(meta_df[[sample_col]]), metadata, sample_col)
    rownames(meta_df) <- as.character(meta_df[[sample_col]])

    ## batch handling from schema
    if (!is.null(parameter_list[["batch_cols_meta"]])) {

        batch_cols <- parameter_list[["batch_cols_meta"]]

        if (length(batch_cols) >= 1) {
            parameter_list[["batch"]] <- batch_cols[[1]]
        }

        if (length(batch_cols) >= 2) {
            parameter_list[["batch2"]] <- batch_cols[[2]]
        }
    }

    ## set seed
    set_module_seed(parameter_list, counter)

    ## align samples
    common <- intersect(colnames(quant_df), rownames(meta_df))

    ## fail early with a clear message if data and metadata share no samples.
    ## Without this, an empty overlap silently produces a 0-column matrix /
    ## 0-level batch factor and surfaces later as the cryptic limma
    ## "not enough degrees of freedom to define contrasts".
    if (length(common) == 0) {
        stop(sprintf(
            paste0("No overlap between data columns and metadata sample ids ",
                   "(keyed on '%s').\n  Example data column:  '%s'\n  Example ",
                   "metadata id:    '%s'\n  Check that metadata_sample_column ",
                   "matches the sample names used as data columns."),
            sample_col,
            if (ncol(quant_df)) colnames(quant_df)[1] else "<none>",
            if (nrow(meta_df))  rownames(meta_df)[1] else "<none>"),
            call. = FALSE)
    }

    quant_df <- quant_df[, common, drop = FALSE]
    meta_df <- meta_df[common, , drop = FALSE]

    ## optional per-batch feature-presence check (mirrors the Python module).
    ## Enabled by check_feature_presence_batch = 1. If any precursor is too
    ## sparse within a batch, this stops here with a clear message instead of
    ## letting ComBat/limma fail cryptically further down.
    flag_raw <- parameter_list[["check_feature_presence_batch"]]
    ## robust truthy test: FALSE when the flag is absent/NULL/empty/non-numeric,
    ## TRUE only when it is a single value equal to 1 (handles 1, "1", TRUE).
    run_presence_check <- isTRUE(
        length(flag_raw) == 1 &&
        !is.na(suppressWarnings(as.numeric(flag_raw))) &&
        as.numeric(flag_raw) == 1)

    if (run_presence_check &&
        !is.null(parameter_list[["batch_cols_meta"]])) {

        threshold <- parameter_list[["presence_batch_threshold"]]
        if (is.null(threshold)) threshold <- 0.5

        ## TRUE where a value was actually measured. Mirrors Python's
        ## data_df.notna(): presence is defined by non-missing values in the
        ## data matrix itself, not by the mask file.
        present_matrix <- !is.na(as.matrix(quant_df))

        check_feature_presence_batch(
            present_matrix = present_matrix,
            meta_df        = meta_df,
            batch_cols     = unlist(parameter_list[["batch_cols_meta"]]),
            threshold      = threshold)
    }

    ## method selection
    method <- get_method(parameter_list, "correct_method")

    ## call batch correction. Unknown or missing method (switch default): data
    ## passed on unchanged with a ###WARNING### in the log
    main_batch <- switch(
        tolower(method),
        "limma"    = function() batchcorrect_limma(quant_df, meta_df, parameter_list),
        "combat_r" = function() batchcorrect_combat(quant_df, meta_df, parameter_list),
        #"harmony_r"= function() batchcorrect_harmony(quant_df, meta_df, parameter_list) # harmony excluded from the wrapper
        function() {
            warning("Unknown correction method '", method, "', no correction applied. Allowed: ",
                    paste(CORRECTION_METHODS, collapse = ", "),
                    " (harmony, combat, adjust_confounders and adjust_confounders_batchwise run in Python).")
            quant_df
        }
    )

    corrected_df <- run_with_logging(main_batch, log_file)

    ## write corrected data, mask and mask description; samples removed in this
    ## module stay in the mask, marked as "Correction Missingness"
    masks <- read_mask_files(datapath, description = TRUE)
    marked <- mask_removed_samples(masks$mask, masks$mask_description,
                                   input_samples = input_samples,
                                   kept_samples = colnames(corrected_df))
    if (length(marked$removed) > 0) {
        cat("###WARNING###: ", length(marked$removed),
            " sample(s) removed during correction, marked as 'Correction Missingness' in the mask:\n\t\t\t\t",
            paste(marked$removed, collapse = ", "), "\n",
            sep = "", file = log_file, append = TRUE)
    }
    write_module_outputs(outpath, counter, corrected_df,
                         mask = marked$mask,
                         mask_description = marked$mask_description,
                         index_name = index_name)

    return(NULL)
}


#' @title Batch correction using limma
#' @description
#' Performs batch correction using \code{limma::removeBatchEffect}.
#'
#' Supports one or two batch factors, optional covariates,
#' and optional design matrix via the \code{Class} parameter.
#'
#' @param quant_df Quantitative data.frame (features × samples).
#' @param meta_df Metadata data.frame (samples × annotations).
#' @param parameter_list Parameter list from JSON file.
#'
#' @return Corrected data.frame.
batchcorrect_limma <- function(quant_df, meta_df, parameter_list){

    library(limma)

    cat("\n\nStarting limma batch correction. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n")

    batchF1 <- if (!is.null(parameter_list[["batch"]]))
        factor(meta_df[[parameter_list[["batch"]]]]) else NULL

    batchF2 <- if (!is.null(parameter_list[["batch2"]]))
        factor(meta_df[[parameter_list[["batch2"]]]]) else NULL

    covs <- if (!is.null(parameter_list[["covariates"]]))
        as.matrix(meta_df[, parameter_list[["covariates"]], drop = FALSE]) else NULL

    if (is.null(parameter_list[["Class"]])) {

        corrected <- limma::removeBatchEffect(
            as.matrix(quant_df),
            batch = batchF1,
            batch2 = batchF2,
            covariates = covs
        )

    } else {

        Class <- factor(meta_df[[parameter_list[["Class"]]]])
        designM <- model.matrix(~0 + Class)

        corrected <- limma::removeBatchEffect(
            as.matrix(quant_df),
            batch = batchF1,
            batch2 = batchF2,
            covariates = covs,
            design = designM
        )
    }

    cat("\nFinished limma batch correction. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n\n")

    as.data.frame(corrected)
}


#' @title Batch correction using ComBat
#' @description
#' Performs batch correction using \code{sva::ComBat}.
#'
#' Optional covariates can be preserved via a design matrix.
#'
#' @param quant_df Quantitative data.frame (features × samples).
#' @param meta_df Metadata data.frame (samples × annotations).
#' @param parameter_list Parameter list from JSON file.
#'
#' @return Corrected data.frame.
batchcorrect_combat <- function(quant_df, meta_df, parameter_list){

    library(sva)

    cat("\n\nStarting ComBat batch correction. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n")

    mod <- NULL
    if (!is.null(parameter_list[["combat_cols_preserve_meta"]])) {
        mod <- stats::model.matrix(
            ~ .,
            data = meta_df[, parameter_list[["combat_cols_preserve_meta"]], drop = FALSE]
        )
    }

    par_prior <- parameter_list[["par.prior"]]
    if (is.null(par_prior)) par_prior <- TRUE

    corrected <- sva::ComBat(
        dat = as.matrix(quant_df),
        batch = factor(meta_df[[parameter_list[["batch"]]]]),
        mod = mod,
        par.prior = par_prior,
        prior.plots = FALSE
    )

    cat("\nFinished ComBat batch correction. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n\n")

    as.data.frame(corrected)
}


#' @title Batch correction using Harmony
#' @description
#' Performs batch correction using PCA followed by
#' \code{harmony::HarmonyMatrix}, and reconstructs the corrected
#' data in expression space while preserving PCA centering.
#'
#' @param quant_df Quantitative data.frame (features × samples).
#' @param meta_df Metadata data.frame (samples × annotations).
#' @param parameter_list Parameter list from JSON file.
#'
#' @return Corrected data.frame.
#batchcorrect_harmony <- function(quant_df, meta_df, parameter_list){
#
#    library(harmony)
#
#    cat("\n\nStarting Harmony batch correction. ",
#        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n")
#
#    n_pcs <- parameter_list[["n_pcs"]]
#    if (is.null(n_pcs)) n_pcs <- 20
#
#    pca <- prcomp(t(quant_df), center = TRUE, scale. = FALSE)
#    pcs <- pca$x[, seq_len(min(n_pcs, ncol(pca$x))), drop = FALSE]
#
#    vars_use <- unique(na.omit(c(
#        parameter_list[["batch"]],
#        parameter_list[["covariates"]]
#    )))
#
#    harmony_pcs <- harmony::HarmonyMatrix(
#        data_mat = pcs,
#        meta_data = meta_df,
#        vars_use = vars_use,
#        do_pca = FALSE
#    )
#
#    loadings <- pca$rotation[, seq_len(ncol(harmony_pcs)), drop = FALSE]
#
#    centered <- t(quant_df) -
#        matrix(pca$center,
#               nrow = ncol(quant_df),
#               ncol = nrow(quant_df),
#               byrow = TRUE)
#
#    corrected_centered <- harmony_pcs %*% t(loadings)
#
#    corrected <- t(
#        corrected_centered +
#            matrix(pca$center,
#                   nrow = ncol(quant_df),
#                   ncol = nrow(quant_df),
#                   byrow = TRUE)
#    )
#
#    cat("\nFinished Harmony batch correction. ",
#        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n\n")
#
#    as.data.frame(corrected)
#}


# CLI entrypoint
main <- function() {
    parser <- make_parser()
    args <- parse_args(parser, args = commandArgs(trailingOnly = TRUE))
    # every error (also input checks outside run_with_logging) is logged as ###ERROR###
    run_module_logged(function() {
        validate_opts(args)
        batch_correct(datapath = args$data,
                      parampath = args$params,
                      outpath = args$out,
                      metadata = args$md,
                      log_file = args$log,
                      counter = as.numeric(args$counter))
    }, args$log)
}

if (sys.nframe() == 0) main()
