###############################################################################
# Imputation module in R
# Provides the following options for imputation: missforest, bpca, ppca, ppm, lcg
# Author: LCN (including functions from VF)
# Tested on R version 4.5.2 (2025-10-31) -- "[Not] Part in a Rumble"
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

IMPUTATION_METHODS <- c("missforest", "bpca_R", "ppca", "ppm", "lcg")


#' @title Function for imputing data in R
#' @description
#' This function reads a quantitative data table and a parameter JSON file,
#' then performs missing value imputation using one of several supported methods.
#' The imputation process is wrapped in a logging function to capture console output
#' and messages to a log file.
#'
#' Additionally, it passes through the corresponding mask and mask_description
#' files unchanged so the pipeline continues to work consistently.
#'
#' @param datapath Path to a directory containing the quantitative data files.
#' @param parampath Path to a JSON parameter file.
#' @param outpath Output directory where results will be written.
#' @param log_file Path to a file where logs will be written.
#' @param counter Step of the preprocessing pipeline currently run.
impute <- function(datapath, parampath, outpath, log_file, counter){
    
    ## read in data
    quant_df <- read_tsv_pd(datapath)
    index_name <- attr(quant_df, "index_name")

    parameter_list <- read_JSON(parampath)

    ## setting seed
    set_module_seed(parameter_list, counter)
    
    ## call imputation function
    imputation_method <- get_method(parameter_list, "imputation_method")
    main_impute <- switch(
        imputation_method, # to lower dropped because bpca_R was not working
        "missforest" = function() impute_missForest(quant_df, parameter_list, outpath),
        "bpca_R" = function() impute_pca(quant_df, parameter_list, outpath),
        "ppca" = function() impute_pca(quant_df, parameter_list, outpath),
        "ppm" = function() impute_ppm(quant_df, parameter_list, outpath),
        "lcg" = function() impute_MNAR(quant_df, parameter_list)
    )
    ## unknown or missing method: data passed on unchanged (nothing imputed, mask
    ## unchanged) with a ###WARNING### in the log
    if (is.null(main_impute)) {
        main_impute <- function() {
            warning("Unknown imputation method '", imputation_method,
                    "' for the R imputation module, not imputed. Allowed: ",
                    paste(IMPUTATION_METHODS, collapse = ", "),
                    " (knn, knn-ML, minval, minval-noise, meanval, meanval-noise, medianval, medianval-noise,",
                    " bpca and graphbased run in Python).")
            quant_df
        }
    }

    imputed_df <- run_with_logging(main_impute, log_file)
    
    ## load mask + mask_description
    masks <- read_mask_files(datapath)
    mask <- masks$mask
    
    ## add 0.99 to the mask for every cell that was imputed
    ### positions that were imputed: missing in the input and filled in the output
    ### (methods such as lcg leave some missing values untouched)
    imputed_mat <- as.matrix(imputed_df)
    ri <- match(rownames(quant_df), rownames(imputed_mat))
    ci <- match(colnames(quant_df), colnames(imputed_mat))
    filled <- matrix(FALSE, nrow(quant_df), ncol(quant_df))
    filled[!is.na(ri), !is.na(ci)] <- !is.na(imputed_mat[ri[!is.na(ri)], ci[!is.na(ci)], drop = FALSE])
    imp <- is.na(quant_df) & filled

    ### overlapping rows/cols (keeps mask order)
    r <- match(rownames(mask), rownames(imp))
    c <- match(colnames(mask), colnames(imp))
    
    ### valid overlaps
    r_ok <- !is.na(r)
    c_ok <- !is.na(c)
    
    ### add 0.99 for imputed positions
    mask[r_ok, c_ok] <- mask[r_ok, c_ok] +
        0.99 * imp[r[r_ok], c[c_ok], drop = FALSE]
    
    ## write imputed data, updated mask and unchanged mask_description
    write_module_outputs(outpath, counter, imputed_df,
                         mask = mask,
                         mask_description = masks$mask_description,
                         index_name = index_name)
    
    return(NULL)
}


#' @description
#' Imputation function using the \code{missForest} package.
#'
#' @param quant_df A \code{data.frame} or numeric matrix with missing values.
#' Columns correspond to variables and rows to observations.
#' @param parameter_list A list of arguments to pass to \code{missForest}, such as:
#' \itemize{
#' \item \code{maxiter}: Maximum number of iterations before stopping.
#' \item \code{ntree}: Number of trees to grow in each forest.
#' \item \code{export_output_missForest}: Logical, whether to save the full output object.
#' \item \code{outpath}: Output directory for saving results.
#' }
#'
#' @return A data frame with imputed values.
impute_missForest <- function(quant_df, parameter_list, outpath){
    
    ## load package, throws error if package is not installed
    library(missForest)
    
    ## perform random forest based imputation
    cat("\n\nStarting missforest imputation. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n")
    
    ## optional: add parallelization, on my WS not faster
    #library(doParallel)
    #cl <- makeCluster(4)
    #registerDoParallel(cl)
    
    imputed_list <- missForest::missForest(
        xmis = quant_df,
        maxiter = parameter_list[["maxiter"]],
        ntree = parameter_list[["ntree"]],
        #parallelize = "forests",
        #maxnodes = 4,
        verbose = TRUE,
        variablewise = parameter_list[["export_output_missForest"]]
    )
    
    #stopCluster(cl)
    
    cat("\nFinished missforest imputation. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n\n")
    
    if(parameter_list[["export_output_missForest"]]){
        cat("\n Writing complete output of missForest to output directory.\n")
        saveRDS(imputed_list,
                file.path(outpath,
                       "output_missForest_list.RData"))
    }
    
    imputed_df <- as.data.frame(imputed_list$ximp) # ensures output is a data.frame
    
    return(imputed_df)
}


#' @description
#' Imputation function using the \code{bpca} or \code{ppca} function from the
#' \code{pcaMethods} package.
#'
#' @param quant_df A \code{data.frame} or numeric matrix with missing values.
#' Columns correspond to variables and rows to observations.
#' @param parameter_list A list of arguments to pass to \code{pcaMethods::pca}
#' including:
#' @param parameter_list A list of arguments to pass to \code{pcaMethods::pca}, such as:
#' \itemize{
#' \item \code{imputation_method}: PCA method to use (e.g. \code{"bpca"}, \code{"ppca"}).
#' \item \code{nPCs_imputeR}: Number of principal components for imputation.
#' \item \code{export_output_pca}: Logical indicating whether to save the PCA model object.
#' \item \code{outpath}: Output directory for saving results.
#' }
#'
#' @return A data frame with imputed values.
impute_pca <- function(quant_df, parameter_list, outpath){
    
    ## load package, throws error if package is not installed
    library(pcaMethods)
    method <- sub("_R$", "", parameter_list[["imputation_method"]]) # this is to ensure the pcaMethods::pca() recieves bpca instead of bpca_R

    ## precursors (rows) and samples (columns) without any measured value are rejected by pcaMethods::pca
    ## ("Invalid data format"): excluded from the PCA and returned unimputed (missing values stay NA)
    keep_prec <- rowSums(!is.na(quant_df)) > 0
    keep_samp <- colSums(!is.na(quant_df)) > 0
    if (any(!keep_prec)) {
        warning(sum(!keep_prec), " of ", nrow(quant_df), " precursors without any measured value excluded from ",
                parameter_list[["imputation_method"]], " imputation (values stay missing).")
    }
    if (any(!keep_samp)) {
        warning(sum(!keep_samp), " of ", ncol(quant_df), " samples without any measured value excluded from ",
                parameter_list[["imputation_method"]], " imputation (values stay missing).")
    }
    pca_df <- quant_df[keep_prec, keep_samp, drop = FALSE]
    nSamp <- ncol(pca_df)
    nPrec <- nrow(pca_df)

    ## number of PCs, at most nSamples - 2 (with nSamples - 1 or more components bpca explains all variance,
    ## its noise estimate degenerates and the result equals mean imputation)
    ## - bpca: 15 (run time grows strongly with the number of components); components not needed are
    ##   switched off by the model
    ## - ppca: 15, at most half of the samples (no automatic selection, too many components overfit)
    max_PCs <- max(1, min(nPrec - 1, nSamp - 2))
    if(is.null(parameter_list[["nPCs_imputeR"]])){
        nPCs <- if (method == "bpca") {
            max(1, min(15, max_PCs))
        } else {
            max(1, min(15, max_PCs, floor(nSamp / 2)))
        }
    } else{
        nPCs <- as.numeric(parameter_list[["nPCs_imputeR"]])
        if (nPCs > max_PCs) {
            warning("nPCs_imputeR = ", nPCs, " reduced to ", max_PCs,
                    " (at most number of samples - 2 and number of precursors - 1).")
            nPCs <- max_PCs
        }
    }

    ## perform Bayesian PCA
    cat("\n\nStarting ", parameter_list[["imputation_method"]], " imputation with ", nPCs, " principal components. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n")

    imputed_list <- pcaMethods::pca(
        object = t(pca_df),
        method = method,
        nPcs = nPCs
    )
    
    cat("\nFinished ", parameter_list[["imputation_method"]], " imputation. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n\n")
    
    
    if (isTRUE(as.logical(as.numeric(parameter_list[["export_output_pcaMethods"]])))) { # to match the parameter name and treat a missing value as FALSE
      saveRDS(imputed_list, file.path(outpath,
                                      paste0("output_", parameter_list[["imputation_method"]],"_list.RData")))
    }
    
    ## get the estimated complete observations, excluded precursors and samples stay as in the input
    imputed_df <- quant_df
    imputed_df[keep_prec, keep_samp] <- t(pcaMethods::completeObs(imputed_list))

    return(imputed_df)
}


#' @description
#' Imputation function using \code{ppm} from the \code{mice} package.
#'
#' @param quant_df A \code{data.frame} or numeric matrix with missing values.
#' Columns correspond to variables and rows to observations.
#' @param parameter_list A list of arguments to pass to \code{mice::mice} including:
#' \itemize{
#' \item \code{n_multi_impute}: numeric, number of multiple imputations.
#' }
#'
#' @return A data frame with imputed values.
impute_ppm <- function(quant_df, parameter_list, outpath){
    
    ## load package, throws error if package is not installed
    library(mice)
    #library(parallel)
    
    ## ppm imputation run in the mice package -- slow
    cat("\n\nStarting ppm imputation. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n")
    
    invisible(capture.output({
        imputed_list <- mice::mice(
            quant_df,
            method = "pmm",
            m = parameter_list[["n_multi_impute"]]
        )
    }))
    
    cat("\nFinished ppm imputation. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n\n")
    
    if(parameter_list[["export_output_ppm"]]){
        saveRDS(imputed_list,
                file.path(outpath, "output_ppm_list.RData"))
    }
    
    imputed_df <- as.data.frame(complete(imputed_list))
    
    return(imputed_df)
}


#' @description
#' Imputation function for imputing left-censored missing data by random draws
#' from a Gaussian distribution centered in a minimal value.
#'
#' @param quant_df A \code{data.frame} or numeric matrix with missing values.
#' Columns correspond to variables and rows to observations.
#' @param parameter_list A list of arguments to pass including:
#' \itemize{
#' \item \code{center}: numeric, center of missing values distribution. Default is NULL.
#' \item \code{sigma}: numeric, width on missing values distribution. Default is NULL.
#' \item \code{cutoff_feat_complete}: numeric, detection cutoff. Default is 0.5.
#' }
#'
#' @return A data frame with imputed values.
#'
#' @note center ignores fully missing samples. sigma is the median sd of the complete
#' precursors among those > 50 % observed; if there is none, the sd (na.rm = TRUE) of
#' all precursors with >= 2 values is used (warning).
#' Stops with an error if center or sigma cannot be estimated.
impute_MNAR <- function(quant_df, parameter_list){

    cat("\n\nStarting lcg imputation. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n")

    nSamp <- ncol(quant_df)
    probObserved <- rowSums(!is.na(quant_df))/nSamp

    ## get center of missing values distribution
    if (is.null(parameter_list[["center"]])){
        center <- median(apply(quant_df, 2, quantile, prob = 0.01, na.rm = TRUE), na.rm = TRUE)
    } else {
        center <- as.numeric(parameter_list[["center"]])
    }

    ## get the width on missing values distribution
    if (is.null(parameter_list[["sigma"]])){
        featureSD <- apply(quant_df[probObserved > 0.5, , drop = FALSE], 1, sd)
        sigma <- median(featureSD, na.rm = TRUE)
        if (is.na(sigma)) {
            warning("lcg: no complete precursor with more than 50 % observed values, sigma estimated from all precursors with at least 2 values.")
            featureSD <- apply(quant_df, 1, sd, na.rm = TRUE)
            sigma <- median(featureSD, na.rm = TRUE)
        }
    } else {
        sigma <- as.numeric(parameter_list[["sigma"]])
    }

    if (length(center) != 1 || is.na(center) || length(sigma) != 1 || is.na(sigma)) {
        stop("lcg: center (", center, ") or sigma (", sigma, ") of the missing value distribution could not be estimated ",
             "(too few measured values). Set center and sigma in the parameters.")
    }

    cat("\nCentre of lcg distribution = ", center, "and sigma = ", sigma, ".\n")
    
    ## defining features to be imputed
    impute_subset_df <- quant_df[probObserved < parameter_list[["cutoff_feat_complete"]], , drop = FALSE]
    nonimpute_subset_df <- quant_df[probObserved >= parameter_list[["cutoff_feat_complete"]], , drop = FALSE]


    ## imputation of NAs in subset df
    nFeat_subset <- nrow(impute_subset_df)
    impute_mat <- as.matrix(impute_subset_df)
    for (j in seq_len(ncol(impute_mat))) {
        imputed_vec <- abs(rnorm(nFeat_subset, mean = center, sd = sigma))
        missing_j <- is.na(impute_mat[, j])
        impute_mat[missing_j, j] <- imputed_vec[missing_j]
    }
    impute_subset_df <- as.data.frame(impute_mat, check.names = FALSE)
    
    ## join subsets of data together, sort in original order
    imputed_df <- rbind(impute_subset_df,
                        nonimpute_subset_df)[row.names(quant_df),]
    
    cat("\nFinished lcg imputation. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n\n")
    
    return(imputed_df)
}


# CLI entrypoint (pipeline integration)
main <- function() {
    parser <- make_parser()
    args <- parse_args(parser, args = commandArgs(trailingOnly = TRUE))
    # every error (also input checks outside run_with_logging) is logged as ###ERROR###
    run_module_logged(function() {
        validate_opts(args)
        impute(datapath = args$data,
               parampath = args$params,
               outpath = args$out,
               log_file = args$log,
               counter = as.numeric(args$counter))
    }, args$log)
}

if (sys.nframe() == 0) main()
