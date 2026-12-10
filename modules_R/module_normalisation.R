###############################################################################
# Normalization module in R
# Provides the following options for normalization: VSN, CyclicLOESS
# Author: Álvaro Gómez Pérez (based on Vadim Farztdinov´s)
# Tested on R version 4.5.1 (2025-06-13) -- "Great Square Root"
###############################################################################



# Packages
#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(limma)
  library(vsn)
  library(data.table)
})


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

NORMALISATION_METHODS <- c("vsn", "cyclic_loess")

# For internal testing - comment out before pushing
#source("/home/alvaro/Research/Projects/preprocessing/finished_pipeline/modules_R/helper_functions_R.R")




#' @description
#' Function to apply variance stabilizing normalization (VSN).   
#' 
#' @param DM_df A \code{data.frame} or numeric matrix, containing log2
#' transformed data. Columns correspond to variables and rows to observations. 
#' @return A \code{data.frame} with the normalized, glog2-transformed data.
#' 
normalize_vsn <- function(DM_df){
  # Basic checks
  if (!is.matrix(DM_df) && !is.data.frame(DM_df)) {
    stop("normalize_vsn(): input must be a matrix or data.frame.", call. = FALSE)
  }
  DM_mat <- as.matrix(DM_df)
  if (!is.numeric(DM_mat)) {
    stop("normalize_vsn(): all values must be numeric.", call. = FALSE)
  }
  
  # Missingness warning (as percentage)
  prop_na <- mean(is.na(DM_mat))
  warning(sprintf(
    "The provided dataset contains %.1f%% missing values. Any value over 20%% will make this normalization method less reliable—consider imputation beforehand or a different normalization method.",
    prop_na * 100
  ))
  
  # Print message informing the user that normalization is starting, with time stamp
  cat(sprintf("\n\n Starting VSN normalization. [%s] \n",
              format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  
  # The data needs to be in raw intensities, non-log2-transformed - let's check 
  # how it was provided and leave it as raw intensities
  if (diff(range(DM_mat, na.rm = T)) > 1000 || mean(DM_mat, na.rm = T) > 100) {
    # Do nothing, this means it's not log2-transformed
  } else {
    DM_mat <- as.matrix(2^DM_mat)         # It's log2-transformed, transform back
  }
  
  # Perform the normalization
  library(limma)
  DM_mat <- limma::normalizeVSN(DM_mat)
  
  # Print message informing the user that normalization has ended, with time stamp
  cat(sprintf("\n\n Finished VSN normalization. [%s] \n",
              format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  
  # Return output
  return(as.data.frame(DM_mat, stringsAsFactors = FALSE))
  
  ### Do we want to keep this verbose possibility?
  # if (normalize$verbose) {
  #   print("Properties of data matrix vsn normalized mean distribution. Summary: ")
  #   print(summary(apply(DM,1,mean, na.rm=TRUE)))
  # }
}



#' @description
#' Apply cyclic LOESS normalization: normalize the columns of a matrix, 
#' cyclically applying LOESS normalization to normalize each pair of columns to 
#' each other.
#' The input DM should contain log2-transformed data.
#' 
#' @param DM_df A \code{data.frame} or numeric matrix, containing log2
#' transformed data. Columns correspond to variables and rows to observations. 
#' @param parameters A list of arguments to pass to \code{limma::normalizeCyclicLoess}:
#' \itemize{
#'    \item \code{span}: The span of LOESS smoothing window, float between 0 and 1. 
#'    Default is \code{NULL}.
#'    \item \code{method_str}: A character string specifying the type of cyclic 
#'    LOESS method to be used. Options are "fast" (default), "affy" and "pairs".
#'    \item \code{iter_int}: An integer, the number of times to cycle through all 
#'    pairs of columns. Default is 3.
#' }
#' 
#' @return A \code{data.frame} with the normalized, log2-transformed data.
normalize_cyclic_loess <- function(DM_df,
                                   parameters) {
  # Basic checks
  if (!is.matrix(DM_df) && !is.data.frame(DM_df)) {
    stop("normalize_cyclic_loess(): input must be a matrix or data.frame.", call. = FALSE)
  }
  DM_mat <- as.matrix(DM_df)
  if (!is.numeric(DM_mat)) {
    stop("normalize_cyclic_loess(): all values must be numeric.", call. = FALSE)
  }
  
  # Missingness warning (as percentage)
  prop_na <- mean(is.na(DM_mat))
  if (prop_na > 0.2) {
    warning(sprintf(
      "The provided dataset contains %.1f%% missing values. Any value over 20%% will make this normalization method less reliable—consider imputation beforehand or a different normalization method.",
      prop_na * 100
    ))
  }
  
  # Print message informing the user that normalization is starting, with time stamp
  cat(sprintf(
    "\n\n Starting cyclic LOESS normalization (with %s method). [%s] \n",
    parameters[["method_cyclic_loess"]],
    format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  ))
  
  # The data needs to be log2-transformed - let's check how it was provided and 
  # make sure it's in this format 
  if (diff(range(DM_mat, na.rm = T)) > 1000 || mean(DM_mat, na.rm = T) > 100) {
    DM_mat <- log2(DM_mat)
  } else {
    # Do nothing, this means it's already log2-transformed
  }
  
  # Check that parameters for cyclic loess are provided, otherwise fill in with the default ones
  ## Check for method_cyclic_loess
  if ("method_cyclic_loess" %in% names(parameters)) {
    # If so, make sure the method chosen is a valid option
    method_str <- match.arg(parameters[["method_cyclic_loess"]],
                            choices = c("fast", "affy", "pairs"))
  } else {
    # Fill in with the default
    parameters[["method_cyclic_loess"]] <- "fast"
  }
  
  ## Check for span
  if (!("span_cyclic_loess" %in% names(parameters))) {
    parameters[["span_cyclic_loess"]] <- 0.7
  }
  
  ## Check for iterations
  if (!("iter_cyclic_loess" %in% names(parameters))) {
    parameters[["iter_cyclic_loess"]] <- 3
  }
  
  
  
  # Perform the normalization
  library(limma)
  DM_df <- limma::normalizeCyclicLoess(DM_mat, 
                                       span = parameters[["span_cyclic_loess"]], 
                                       method = parameters[["method_cyclic_loess"]],
                                       iterations = parameters[["iter_cyclic_loess"]])
  
  # Print message informing the user that normalization has ended, with time stamp
  cat(sprintf("\n\n Finished cyclic LOESS normalization. [%s] \n",
              format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  
  # Return output
  return(as.data.frame(DM_df, stringsAsFactors = FALSE))
}




#' @description
#' Normalize a numeric data matrix or data frame.
#'
#' @param data A numeric data.frame or matrix, log2-transformed.
#'             Columns = samples, rows = precursors.
#' @param method A string: "vsn" or "cyclic_loess".
#' @param params A named list of extra parameters to pass to the method.
#'
#' @return A normalized data.frame with the same dimensions and rownames as `data`.
normalize <- function(data, 
                      method, 
                      params = list()) {
  stopifnot(is.matrix(data) || is.data.frame(data))
  
  # Convert to data.frame for consistent output
  data <- as.data.frame(data)
  
  # Choose method
  main_normalize <- switch(
    tolower(method),
    "vsn"          = function() normalize_vsn(data),
    "cyclic_loess" = function() normalize_cyclic_loess(data, params),
    stop(sprintf("Unknown normalization method: %s", method), call. = FALSE)
  )
  
  # Run normalization (no logging, no file I/O here)
  normalized_df <- main_normalize()
  
  return(normalized_df)
}






#' @title Function for normalising data files in R
#'
#' @description
#' Reads a quantitative data table and a parameter JSON file, normalises the data
#' with \code{normalize()} (wrapped in logging) and writes data, mask and
#' mask_description (passed through unchanged) to \code{outpath}.
#' Can be called directly after \code{source()}-ing this file.
#'
#' @param datapath Path to the input data file (data_XX.tsv); mask and
#'   mask_description are expected next to it (data_XX_mask.tsv,
#'   data_XX_mask_description.tsv).
#' @param parampath Path to a JSON parameter file.
#' @param outpath Output directory where results will be written.
#' @param log_file Path to a file where logs will be written.
#' @param counter Step of the preprocessing pipeline currently run.
normalise <- function(datapath, parampath, outpath, log_file, counter) {

  # Read parameters
  parameter_list <- read_JSON(parampath)

  # Set seed
  set_module_seed(parameter_list, counter)

  # Load data
  DM_df <- read_tsv_pd(datapath)

  # Load mask and mask description
  masks <- read_mask_files(datapath)

  # Call normalize() with logging; unknown or missing method: data passed on
  # unchanged with a ###WARNING### in the log
  method <- get_method(parameter_list, "normalization_method")
  if (tolower(method) %in% NORMALISATION_METHODS) {
    main_normalise <- function() normalize(data = DM_df, method = method, params = parameter_list)
  } else {
    main_normalise <- function() {
      warning("Unknown normalization method '", method, "', no normalisation applied. Allowed: ",
              paste(NORMALISATION_METHODS, collapse = ", "),
              " (quantile, quantile_ranked, median_scaling, median and mean run in Python).")
      DM_df
    }
  }
  normalized_df <- run_with_logging(main_normalise, log_file)

  # Write output - mask and mask description are passed through unchanged
  normalized_df <- as.data.frame(normalized_df)
  write_module_outputs(outpath, counter, normalized_df,
                       mask = masks$mask,
                       mask_description = masks$mask_description,
                       index_name = attr(DM_df, "index_name"))

  return(NULL)
}


#' @title Main function
#'
#' @description
#' Parses input from the wrapper and calls normalise()
#'
#'
main <- function() {
  # Parse input with functions defined in helper_functions_R.R
  parser <- make_parser()
  args   <- parse_args(parser, args = commandArgs(trailingOnly = TRUE))
  # every error (also input checks outside run_with_logging) is logged as ###ERROR###
  run_module_logged(function() {
    validate_opts(args)
    normalise(datapath  = args$data,
              parampath = args$params,
              outpath   = args$out,
              log_file  = args$log,
              counter   = args$counter)
  }, args$log)
}

if (sys.nframe() == 0) main()
