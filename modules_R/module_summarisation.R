###############################################################################
# Summarization module in R
# Provides the following options for summarization: medianpolish, plm, fastmaxLFQ
# Author: LCN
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

SUMMARISATION_METHODS <- c("medianpolish", "fastmaxlfq", "plm")


#' @title Function for peptide-to-protein summarization in R
#' @description
#' Reads a quantitative peptide-level table and a parameter JSON file, then
#' summarizes peptides to protein abundances using one of the supported methods.
#' Wrapped in a logging function to capture console output and messages.
#'
#' @param datapath Path to quantitative input file.
#' @param parampath Path to a JSON parameter file.
#' @param idmappath Path to mapping dataframe.
#' @param outpath Directory where output will be written.
#' @param log_file File path where logs will be written.
#' @param counter Step of the preprocessing pipeline currently run.
summarize <- function(datapath, parampath, outpath, idmappath, log_file, counter){
    
    ## read in data
    quant_df <- read_tsv_pd(datapath)
    index_name <- attr(quant_df, "index_name")

    parameter_list <- read_JSON(parampath)

    mapping_df <- read_tsv_pd(idmappath, row_names = FALSE)
    
    ## setting seed
    set_module_seed(parameter_list, counter)
    
    ## check if feature and protein columns are in mapping df
    if(!(parameter_list[["feature_col"]] %in% colnames(mapping_df) &
         parameter_list[["protein_col"]] %in% colnames(mapping_df))){
        stop("'feature_col' and/or 'protein_col' provided in parameter list do not exist in id mapping file.")
    }
    
    ## check overlap between row names and mapping
    if(length(intersect(row.names(quant_df),
                        mapping_df[, parameter_list[["feature_col"]]])) == 0){
        stop("No overlap between row names of data and feature ids in id_mapping file.")
    }
    
    ## call summarization function; unknown or missing method (switch default):
    ## ###ERROR### in the log and the script stops (no protein output)
    method <- get_method(parameter_list, "summarization_method")
    main_summarize <- switch(
        tolower(method),
        "medianpolish" = function() summarize_median_polish(quant_df,
                                                            parameter_list,
                                                            mapping_df),
        "fastmaxlfq" = function() summarize_fast_maxlfq(quant_df,
                                                        parameter_list,
                                                        mapping_df),
        "plm" = function() summarize_plm(quant_df,
                                         parameter_list,
                                         mapping_df),
        function() stop("Unknown summarization method '", method,
                        "' for the R summarisation module. Allowed: ",
                        paste(SUMMARISATION_METHODS, collapse = ", "),
                        " (aligned, mean, hmean, gmean and sum run in Python).", call. = FALSE))
    
    protein_df <- run_with_logging(main_summarize, log_file)
    
    ## replace generated NaNs by NAs
    protein_df[is.nan(as.matrix(protein_df))] <- NA
    protein_df[!is.finite(as.matrix(protein_df))] <- NA

    ## remove proteins without any value (e.g. fewer than min_feat_per_prot
    ## features in every sample), list them in the log
    empty <- rowSums(!is.na(as.matrix(protein_df))) == 0
    if (all(empty)) {
        stop("No protein with any value left after summarisation (min_feat_per_prot = ",
             parameter_list[["min_feat_per_prot"]], ").")
    }
    if (any(empty)) {
        removed <- rownames(protein_df)[empty]
        cat(format(Sys.time(), "%Y-%m-%d\t%H:%M:%S"), "\t", length(removed),
            " protein(s) without any value removed (min_feat_per_prot = ",
            parameter_list[["min_feat_per_prot"]], "): ",
            paste(head(removed, 20), collapse = ", "),
            if (length(removed) > 20) ", ..." else "", "\n",
            sep = "", file = log_file, append = TRUE)
        protein_df <- protein_df[!empty, , drop = FALSE]
    }
    
    ## load mask + mask_description to save unchanged
    masks <- read_mask_files(datapath)

    ## write outputs (plus unlogged precursor and protein data); protein
    ## tables get the protein column as index name, the mask and the
    ## precursor table keep the index name of the input
    write_module_outputs(outpath, counter, protein_df,
                         mask = masks$mask,
                         mask_description = masks$mask_description,
                         extra = list(precursors_unlog = structure(2^quant_df,
                                                                   index_name = index_name),
                                      unlog = 2^protein_df),
                         index_name = index_name,
                         data_index_name = parameter_list[["protein_col"]])
    
    return(NULL)
}


#' Summarize precursors/peptides to proteins using median polish
summarize_median_polish <- function(quant_df, parameter_list, mapping_df){
    
    library(iq)
    
    feat_col <- parameter_list[["feature_col"]]
    prot_col <- parameter_list[["protein_col"]]
    
    cat("\n\nStarting median polish summarization. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n")
    
    quant_list <- split(
        as.data.frame(quant_df),
        mapping_df[match(row.names(quant_df),
                         mapping_df[, feat_col]), prot_col]
    )
    quant_list <- lapply(quant_list, as.matrix)

    ## unname before do.call: passing a named list turns protein-group names
    ## into rbind argument tags, which R installs as symbols (capped at 10000
    ## bytes) and errors on large razor groups; set row names afterwards instead
    quant_df_Nfeat <- do.call(rbind, unname(lapply(quant_list, \(x){
        colSums(!is.na(x))
    })))
    rownames(quant_df_Nfeat) <- names(quant_list)

    quant_prot_df <- iq::create_protein_table(quant_list,
                                              method = "median_polish")$estimate

    ## remove protein/sample estimates supported by too few features
    ## (align by name so masking does not rely on row/column order)
    quant_df_Nfeat <- quant_df_Nfeat[rownames(quant_prot_df),
                                     colnames(quant_prot_df), drop = FALSE]
    quant_prot_df[quant_df_Nfeat < parameter_list[["min_feat_per_prot"]]] <- NA

    cat("\n\nFinished median polish summarization. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n")
    
    return(quant_prot_df)
}

#' Summarize precursors/peptides to proteins using fastMaxLFQ
summarize_fast_maxlfq <- function(quant_df, parameter_list, mapping_df){
    
    library(iq)
    
    feat_col <- parameter_list[["feature_col"]]
    prot_col <- parameter_list[["protein_col"]]
    
    cat("\n\nStarting fast MaxLFQ summarization. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n")
    
    prot_ids <- mapping_df[match(row.names(quant_df), mapping_df[, feat_col]), prot_col]

    quant_list <- split(as.data.frame(quant_df), prot_ids)

    ## per-protein, per-sample count of non-missing features (for post-hoc filtering)
    ## unname before do.call: named-list names become rbind argument tags that R
    ## installs as symbols (capped at 10000 bytes) and errors on large razor groups
    quant_df_Nfeat <- do.call(rbind, unname(lapply(quant_list, \(x){
        colSums(!is.na(as.matrix(x)))
    })))
    rownames(quant_df_Nfeat) <- names(quant_list)

    res <- lapply(names(quant_list), \(p){
        
        x <- as.matrix(quant_list[[p]])
        idx <- which(!is.na(x), arr.ind = TRUE)
        
        if(nrow(idx) == 0) return(NULL)
        
        list(protein = rep(p, nrow(idx)),
             sample = colnames(x)[idx[,2]],
             id = rownames(x)[idx[,1]],
             quant = x[idx])
    })
    
    res <- res[!sapply(res, is.null)]
    
    norm_data <- list(protein_list = unlist(lapply(res, `[[`, "protein"), use.names = FALSE),
                      sample_list = unlist(lapply(res, `[[`, "sample"), use.names = FALSE),
                      id = unlist(lapply(res, `[[`, "id"), use.names = FALSE),
                      quant = unlist(lapply(res, `[[`, "quant"), use.names = FALSE))
    
    quant_prot_df <- iq::fast_MaxLFQ(norm_data)$estimate

    ## remove protein/sample estimates supported by too few features
    ## (align by name, as fast_MaxLFQ does not preserve input order)
    quant_df_Nfeat <- quant_df_Nfeat[rownames(quant_prot_df),
                                     colnames(quant_prot_df), drop = FALSE]
    quant_prot_df[quant_df_Nfeat < parameter_list[["min_feat_per_prot"]]] <- NA

    cat("\n\nFinished fast MaxLFQ summarization. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n")
    
    return(quant_prot_df)
}


#' Summarize precursors/peptides to proteins using PLM
summarize_plm <- function(quant_df, parameter_list, mapping_df){
    
    library(preprocessCore)
    
    feat_col <- parameter_list[["feature_col"]]
    prot_col <- parameter_list[["protein_col"]]
    
    cat("\n\nStarting PLM summarization. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n")

    if (anyNA(quant_df)) {
        stop("NAs present in the precursor matrix, PLM does not tolerate NAs. ",
             "Please choose a different summarization method or impute.")
    }

    quant_list <- split(
        as.data.frame(quant_df),
        mapping_df[match(row.names(quant_df),
                         mapping_df[, feat_col]), prot_col]
    )
    quant_list <- lapply(quant_list, as.matrix)

    sample_names <- colnames(quant_df)
    n_samples <- ncol(quant_df)

    ## unname before do.call: named-list names become rbind argument tags that R
    ## installs as symbols (capped at 10000 bytes) and errors on large razor groups
    quant_prot_df <- do.call(rbind, unname(lapply(quant_list, \(df){
        out <- preprocessCore::rcModelPLM(y = df)
        out$Estimates[seq_len(n_samples)]
    })))
    rownames(quant_prot_df) <- names(quant_list)

    colnames(quant_prot_df) <- sample_names

    ## remove proteins supported by too few features (input is NA-free, so the
    ## feature count is the same in every sample)
    n_feat <- vapply(quant_list, nrow, integer(1))
    quant_prot_df[n_feat < parameter_list[["min_feat_per_prot"]], ] <- NA

    cat("\n\nFinished PLM summarization. ",
        format(Sys.time(), "[%Y-%m-%d %H:%M:%S]"), "\n")
    
    return(quant_prot_df)
}


# CLI entrypoint (pipeline integration)
main <- function() {
    parser <- make_parser()
    args <- parse_args(parser, args = commandArgs(trailingOnly = TRUE))
    # every error (also input checks outside run_with_logging) is logged as ###ERROR###
    run_module_logged(function() {
        validate_opts(args)
        summarize(datapath = args$data,
                  parampath = args$params,
                  outpath = args$out,
                  idmappath = args$ids,
                  log_file = args$log,
                  counter = as.numeric(args$counter))
    }, args$log)
}

if (sys.nframe() == 0) main()