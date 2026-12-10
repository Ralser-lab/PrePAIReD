library(jsonlite)
library(data.table)

#' @title Stop with a clear message if IDs (row names) are duplicated
#' @description
#' read.table(row.names = 1) aborts with the cryptic
#' "duplicate 'row.names' are not allowed" and does not tell you WHICH file or
#' WHICH ids are the problem. This helper is called on the intended row-name
#' vector BEFORE it is used, so we can raise a message that actually names the
#' source file, the column, and the offending ids.
#' @param ids Character vector of intended row names (e.g. feature or sample ids).
#' @param source_file Path of the file the ids came from (for the message).
#' @param id_label Human-readable name of the id column (e.g. "Run" or "feature").
#' @return Invisibly TRUE if all ids are unique; otherwise stops execution.
check_unique_ids <- function(ids, source_file, id_label) {
  dup <- unique(ids[duplicated(ids)])
  if (length(dup) > 0) {
    preview <- paste(utils::head(dup, 10), collapse = ", ")
    if (length(dup) > 10) preview <- paste0(preview, ", ...")
    stop(sprintf(
      paste0("Duplicate %s ids found in '%s' (%d duplicated value(s)): %s\n",
             "  Row/sample ids must be unique. For DIA-NN precursors this",
             " usually means the channel was not added to the label at",
             " every level (precursor/peptide/protein). Add the channel to",
             " the name, apply a filter (e.g. Channel == L), or de-duplicate",
             " before this step."),
      id_label, source_file, length(dup), preview),
      call. = FALSE)
  }
  invisible(TRUE)
}

#' @title Read a TSV file the same way pandas does in the Python modules
#' @description
#' Reads a tab-separated file with the quoting rules used by
#' \code{pandas.read_csv(sep = "\t")}: only \code{"} is a quote character
#' (\code{""} inside a quoted field is a literal \code{"}), there is no comment
#' character, so \code{'} and \code{#} are read as plain text. Unlike
#' \code{read.table}, ids containing these characters are not truncated or
#' merged across rows. Leading/trailing spaces of ids, values and headers are
#' kept (numbers with surrounding spaces are still read as numbers).
#' @param path Path to the file.
#' @param row_names If TRUE, the first column is used as row names
#'   (like \code{index_col = 0} in pandas) after checking it for duplicates.
#' @param id_label Name of the id column used in the duplicate error message.
#' @param sep Field separator, "\t" by default ("auto" lets fread detect it).
#' @return data.frame; with row_names = TRUE the first column becomes row names
#'   and its header is kept as attribute "index_name" (like the index name in
#'   pandas; not set if the header is empty).
read_tsv_pd <- function(path, row_names = TRUE, id_label = "feature", sep = "\t") {
  df <- fread(path,
              sep = sep,
              quote = "\"",
              header = TRUE,
              skip = 0,
              na.strings = c("", "NA", "NaN"),
              integer64 = "double",
              keepLeadingZeros = TRUE,
              strip.white = FALSE,
              check.names = FALSE,
              data.table = FALSE)
  # fread strips the outer quotes of a quoted field but keeps the escaped ""
  # inside it, so turn them back into " (as pandas does)
  unescape <- function(x) gsub("\"\"", "\"", x, fixed = TRUE)
  names(df) <- unescape(names(df))
  chr_cols <- vapply(df, is.character, logical(1))
  df[chr_cols] <- lapply(df[chr_cols], unescape)
  if (row_names) {
    ids <- as.character(df[[1]])
    check_unique_ids(ids, path, id_label)
    # fread names an empty header "V1"; only keep a real index name
    index_name <- names(df)[1]
    df[[1]] <- NULL
    rownames(df) <- ids
    if (!is.na(index_name) && nzchar(index_name) && index_name != "V1") {
      attr(df, "index_name") <- index_name
    }
  }
  df
}

#' @title Write a TSV file the same way pandas does in the Python modules
#' @description
#' Writes row names as the first column (like \code{DataFrame.to_csv(sep = "\t")})
#' and quotes only fields containing a tab, \code{"} or a newline, doubling
#' inner \code{"} (pandas' \code{QUOTE_MINIMAL}). Missing values are written as
#' empty fields. The header of the row-name column is \code{index_name}
#' (like the index name in pandas); without one it is left empty.
#' @param df data.frame or matrix to write.
#' @param path Output file path.
#' @param index_name Header of the row-name column, e.g. "Precursor.Id".
#'   Defaults to the "index_name" attribute set by \code{read_tsv_pd()}.
#' @return Invisibly NULL.
write_tsv_pd <- function(df, path, index_name = attr(df, "index_name")) {
  force(index_name)  # take the attribute before as.data.frame() can drop it
  df <- as.data.frame(df)
  if (is.null(index_name) || is.na(index_name) || !nzchar(index_name)) {
    fwrite(df, path, sep = "\t", quote = "auto", qmethod = "double",
           row.names = TRUE, na = "")
  } else {
    out <- data.frame(rownames(df), df, check.names = FALSE,
                      stringsAsFactors = FALSE)
    names(out)[1] <- index_name
    fwrite(out, path, sep = "\t", quote = "auto", qmethod = "double",
           row.names = FALSE, na = "")
  }
  invisible(NULL)
}

#' @title Set the seed of a module step
#' @description
#' Sets \code{seed + counter} as in the Python modules, so every step gets its
#' own reproducible seed. If no seed is given in the parameters, no seed is set.
#' @param parameter_list Parameter list as returned by \code{read_JSON()}.
#' @param counter Step counter (numeric or a string such as "04").
#' @return Invisibly the seed used (NULL if none was set).
set_module_seed <- function(parameter_list, counter) {
  seed <- parameter_list[["seed"]]
  if (is.null(seed) || length(seed) == 0) return(invisible(NULL))
  seed <- as.numeric(seed) + as.numeric(counter)
  set.seed(seed)
  invisible(seed)
}

#' @title Read the mask files belonging to a data file
#' @description
#' The mask files sit next to the data file: data_XX.tsv ->
#' data_XX_mask.tsv and data_XX_mask_description.tsv.
#' @param datapath Path to the data file (data_XX.tsv).
#' @param description If TRUE, also reads the mask description.
#' @return list(mask = data.frame, mask_description = data.frame or NULL).
read_mask_files <- function(datapath, description = TRUE) {
  mask <- read_tsv_pd(sub("\\.tsv$", "_mask.tsv", datapath))
  mask_description <- NULL
  if (description) {
    mask_description <- read_tsv_pd(sub("\\.tsv$", "_mask_description.tsv", datapath),
                                    id_label = "filter")
  }
  list(mask = mask, mask_description = mask_description)
}

#' @title Write the outputs of a module step
#' @description
#' Writes data_XX.tsv and data_XX_mask.tsv to \code{outpath}, plus
#' data_XX_mask_description.tsv if a mask description is given and one
#' data_XX_<suffix>.tsv per entry of \code{extra}.
#' @param outpath Output directory.
#' @param counter Step counter (numeric or a string such as "04").
#' @param data_df Processed data.
#' @param mask Mask to write.
#' @param mask_description Mask description to write, or NULL to skip it.
#' @param extra Named list of additional data frames, names are file suffixes
#'   (e.g. list(unlog = df) -> data_XX_unlog.tsv). An entry with an
#'   "index_name" attribute is written with that index name, otherwise with
#'   \code{data_index_name}.
#' @param index_name Index name of the input data (e.g. "Precursor.Id"), used
#'   for the mask. The mask description always gets "filter" (as in Python).
#' @param data_index_name Index name of the output data; differs from
#'   \code{index_name} only if the module changes the feature level
#'   (summarisation).
#' @return Invisibly NULL.
write_module_outputs <- function(outpath, counter, data_df, mask,
                                 mask_description = NULL, extra = list(),
                                 index_name = NULL,
                                 data_index_name = index_name) {
  out_file <- function(suffix = "") {
    file.path(outpath, sprintf("data_%02d%s.tsv", as.numeric(counter), suffix))
  }
  write_tsv_pd(data_df, out_file(), index_name = data_index_name)
  for (suffix in names(extra)) {
    extra_index_name <- attr(extra[[suffix]], "index_name")
    if (is.null(extra_index_name)) extra_index_name <- data_index_name
    write_tsv_pd(extra[[suffix]], out_file(paste0("_", suffix)),
                 index_name = extra_index_name)
  }
  write_tsv_pd(mask, out_file("_mask"), index_name = index_name)
  if (!is.null(mask_description)) {
    write_tsv_pd(mask_description, out_file("_mask_description"),
                 index_name = "filter")
  }
  invisible(NULL)
}

#' @title Method parameter as a single string
#' @description Returns \code{parameter_list[[key]]} as one string; "" if the
#' parameter is missing, null or not a single value.
#' @param parameter_list Parameter list read by \code{read_JSON()}.
#' @param key Name of the method parameter, e.g. "normalization_method".
#' @return Character string.
get_method <- function(parameter_list, key) {
  method <- parameter_list[[key]]
  if (is.null(method) || length(method) != 1 || is.na(method)) return("")
  as.character(method)
}

#' @title Run R Code with Logging (Append to Existing Log)
#' @description
#' Appends all console output, messages, and warnings from an R expression to an existing log file.
#' Errors are not caught — they stop the script, ensuring pipeline failure detection.
#'
#' @param expr The R expression to evaluate (e.g. your main processing call).
#' @param log_file Path to an existing log file where new output should be appended.
#'
#' @return The result of evaluating \code{expr}, or stops if an error occurs.
run_with_logging <- function(expr, log_path) {
  
  con <- file(log_path, open = "at")  # append mode
  on.exit({
    sink(type = "message")
    sink(type = "output")
    close(con)
  }, add = TRUE)
  
  ## Add a time-stamped header 
  cat(sprintf("\n\n--- Module in R -- START [%s] ---\n", 
              format(Sys.time(), "%Y-%m-%d %H:%M:%S")), 
      file = con)
  
  # Redirect both standard output and messages to log file
  sink(con, type = "output")
  sink(con, type = "message")
  
  result <- tryCatch(
    withCallingHandlers(
      expr(),
      warning = function(w) {
        ## written to the log directly: message() would pass the message
        ## handler below and get a "MESSAGE: " prefix
        cat("###WARNING###: ", conditionMessage(w), "\n", sep = "", file = con)
        invokeRestart("muffleWarning")
      },
      message = function(m) {
        message("MESSAGE: ", conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    ),
    error = function(e) {
      ## log the real error, then re-raise so the module halts with it
      ## (returning NULL here masks the cause: downstream code crashes on the
      ##  NULL result with an unrelated message instead of this one)
      message("###ERROR###: ", conditionMessage(e))
      ## mark as logged, so run_module_logged() does not log it again
      class(e) <- c("logged_error", class(e))
      stop(e)
    }
  )
  
  ## Mark end of block
  cat(sprintf("\n--- Module in R -- END [%s] ---\n", 
              format(Sys.time(), "%Y-%m-%d %H:%M:%S")), 
      file = con)
  
  return(result)
}

#' @title Run a module and log every error
#' @description
#' Runs the module (input checks, reading, method, writing). Any error that was
#' not already logged by \code{run_with_logging()} (e.g. input checks before the
#' method runs, unreadable files) is appended to the log as
#' \code{###ERROR###: <message>}; then the script stops with a non-zero exit code.
#' @param expr Function without arguments running the module.
#' @param log_path Path to the log file.
#' @return The result of \code{expr()}.
run_module_logged <- function(expr, log_path) {
  tryCatch(
    expr(),
    error = function(e) {
      if (!inherits(e, "logged_error") && !is.null(log_path) && dir.exists(dirname(log_path))) {
        cat("###ERROR###: ", conditionMessage(e), "\n", sep = "", file = log_path, append = TRUE)
      }
      stop(e)
    }
  )
}

#' @title Read JSON file and convert empty lists to NULL recursively
#'
#' @description This function reads a JSON file into an R list using 
#' \code{jsonlite::fromJSON}.It then recursively converts any empty list 
#' elements (i.e., \code{list()}) into \code{NULL}, which helps with consistent
#' handling of missing or empty values.
#'
#' @param parameter_file Character string. Path to the JSON parameter file.
#' 
#' @return The parameter file where empty lists are replaced with \code{NULL}.
read_JSON <- function(parameter_file){
  
  ## read in parameter file
  parameter_list <- jsonlite::fromJSON(parameter_file)
  
  # convert empty list elements to null
  emptyListToNull <- function(x) {
    if (is.list(x) && length(x) == 0) {
      return(NULL)
    } else if (is.list(x)) {
      return(lapply(x, emptyListToNull))
    } else {
      return(x)
    }
  }
  parameter_list <- emptyListToNull(parameter_list)
  
  return(parameter_list)
} 

#' @title 
#' Create a command-line argument parser for the R modules
#'
#' @desciption
#' Constructs an \code{optparse::OptionParser} object that defines the
#' command-line interface for the R scripts. The parser specifies required and 
#' optional arguments such as the input data directory, parameter file, output 
#' directory, metadata file, IDs file, step counter, and log file.
#'
#' @return An \code{OptionParser} object, ready to be passed to
#'   \code{optparse::parse_args()}.
#'
#' @details
#' The following options are supported:
#' \itemize{
#'   \item \code{-d, --data}: Path to the input data file, a .tsv file (required).
#'   \item \code{-p, --params}: Path to a JSON file with normalization parameters (required).
#'   \item \code{-o, --out}: Path to the output directory (required).
#'   \item \code{-m, --md}: Path to a metadata file (optional).
#'   \item \code{-i, --ids}: Path to an IDs file (optional).
#'   \item \code{-c, --counter}: Pipeline step counter as an integer (required).
#'   \item \code{-l, --log}: Path to a log file (required).
#' }
make_parser <- function() {
  option_list <- list(
    make_option(c("-d","--data"),     type="character", help="Path to data file"),
    make_option(c("-p","--params"),   type="character", help="Path to params JSON"),
    make_option(c("-o","--out"),      type="character", help="Output directory"),
    make_option(c("-m", "--md"), type="character", default = NULL, help="Path to metadata file (optional)"),
    make_option(c("-i","--ids"),      type="character", default = NULL, help="Path to IDs file (optional)"),
    make_option(c("-c","--counter"),  type="character",   help="Pipeline step counter"),
    make_option(c("-l","--log"),      type="character", help="Log file path")
  )
  OptionParser(option_list = option_list,
               description = "Normalize DIA-NN output in R")
}

#' @title
#' Validate parsed command-line options for the R modules 
#'
#' @description
#' Performs validation checks on the options returned by
#' \code{optparse::parse_args()}. Ensures that required arguments are present,
#' required files or directories exist, and that output/log directories are
#' valid. Stops execution with an error message if validation fails.
#'
#' @param opt A list of options returned by \code{optparse::parse_args()}.
#'
#' @return Invisibly returns \code{NULL}. Its point is that it validates the 
#' input arguments and stops with errors when any of them is invalid.
#'
#' @details
#' Validation rules:
#' \itemize{
#'   \item \code{--data}: Must be provided and must be an existing file. 
#'   \item \code{--params}: Must be provided and must be an existing file.
#'   \item \code{--out}: Must be provided; will be created if it does not exist.
#'   \item \code{--log}: Must be provided; parent directory must exist.
#'   \item \code{--counter}: Must be provided and numeric.
#'   \item \code{--md}: Optional; if provided, must exist as a file.
#'   \item \code{--ids}: Optional; if provided, must exist as a file.
#' }
validate_opts <- function(opt) {
  # Check required arguments
  if (is.null(opt$data))
    stop("Missing required argument: --data", call. = FALSE)
  if (is.null(opt$params))
    stop("Missing required argument: --params", call. = FALSE)
  if (is.null(opt$out))
    stop("Missing required argument: --out", call. = FALSE)
  if (is.null(opt$log))
    stop("Missing required argument: --log", call. = FALSE)
  if (is.null(opt$counter))
    stop("Missing required argument: --counter", call. = FALSE)
  
  # Validate data file
  if (!file.exists(opt$data))
    stop(sprintf("Data file not found: %s", opt$data), call. = FALSE)
  
  # Validate params JSON file
  if (!file.exists(opt$params))
    stop(sprintf("Parameter file not found: %s", opt$params), call. = FALSE)
  
  # Validate output directory (create if missing)
  if (!dir.exists(opt$out)) {
    dir.create(opt$out, recursive = TRUE, showWarnings = FALSE)
  }
  
  # Validate log file parent directory
  log_dir <- dirname(opt$log)
  if (!dir.exists(log_dir))
    stop(sprintf("Log directory not found: %s", log_dir), call. = FALSE)
  
  # Validate counter
  if (suppressWarnings(is.na(as.numeric(opt$counter))))
    stop("--counter must be numeric", call. = FALSE)
  
  # Optional metadata file (parser option -m/--md)
  if (!is.null(opt$md) && !file.exists(opt$md))
    stop(sprintf("Metadata file not found: %s", opt$md), call. = FALSE)
  
  # Optional IDs file
  if (!is.null(opt$ids) && !file.exists(opt$ids))
    stop(sprintf("IDs file not found: %s", opt$ids), call. = FALSE)
  
  invisible(NULL)
}