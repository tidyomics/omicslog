# Helper functions for logging
.base_class <- function(x) {
  if (is(x, "SingleCellExperiment")) "SingleCellExperiment" else "SummarizedExperiment"
}

.tidy_package <- function(x) {
  if (is(x, "SingleCellExperiment")) "tidySingleCellExperiment" else "tidySummarizedExperiment"
}

.unlog <- function(x) as(x, .base_class(x), strict = TRUE)

.relog <- function(obj, original) {
  new(class(original), obj, log_history = original@log_history)
}

.get_timestamp <- function() {
  format(Sys.time(), "%Y-%m-%d %H:%M:%S")
}

.format_log_message <- function(operation, message, package = NA_character_) {
  ts <- .get_timestamp()
  list(
    Time = ts,
    Operation = operation,
    Package = package,
    Message = message
  )
}

.update_log_history <- function(result, original, messages) {
  custom_citations <- attr(original@log_history, "custom_citations")
  if (length(messages) > 0) {
    result@log_history <- dplyr::bind_rows(original@log_history, dplyr::bind_rows(messages))
  } else {
    result@log_history <- original@log_history
  }
  if (!is.null(custom_citations)) {
    attr(result@log_history, "custom_citations") <- custom_citations
  }
  return(result)
}

.log_dimension_changes <- function(pre_dim, post_dim, operation, package = NA_character_) {
  msgs <- list()

  if (pre_dim[1] != post_dim[1]) {
    genes_removed <- pre_dim[1] - post_dim[1]
    percent_removed <- round(genes_removed / pre_dim[1] * 100)
    msgs <- c(msgs, list(.format_log_message(
      operation,
      paste0("removed ", genes_removed, " feature(s) (", percent_removed, "%), ",
             post_dim[1], " feature(s) remaining"),
      package = package
    )))
  }

  if (pre_dim[2] != post_dim[2]) {
    samples_removed <- pre_dim[2] - post_dim[2]
    percent_removed <- round(samples_removed / pre_dim[2] * 100)
    msgs <- c(msgs, list(.format_log_message(
      operation,
      paste0("removed ", samples_removed, " observation(s) (", percent_removed, "%), ",
             post_dim[2], " observation(s) remaining"),
      package = package
    )))
  }

  return(msgs)
}

#' Create a logging-enabled SummarizedExperiment object
#'
#' This function wraps a SummarizedExperiment object with logging capabilities.
#' Operations performed on the resulting object will be tracked and displayed
#' when the object is printed.
#'
#' @param se A SummarizedExperiment or derived object
#' @return `log_start()` returns an ExperimentLogged object
#'   (SummarizedExperimentLogged or SingleCellExperimentLogged) with an empty
#'   log. `show()` prints the object followed by its operation log and
#'   returns `NULL` invisibly.
#' @importFrom tibble tibble
#' @export
#' @examples
#' if (requireNamespace("tidySummarizedExperiment", quietly = TRUE)) {
#' se <- tidySummarizedExperiment::pasilla
#'   se_logged <- log_start(se)
#'   result <- se_logged |>
#'     filter(condition == "treated")
#'   result
#' }
log_start <- function(se) {
  empty <- tibble(
    Time = character(),
    Operation = character(),
    Package = character(),
    Message = character()
  )
  cls <- if (is(se, "SingleCellExperiment")) "SingleCellExperimentLogged"
         else if (is(se, "SummarizedExperiment")) "SummarizedExperimentLogged"
         else stop("Input must be a SummarizedExperiment or SingleCellExperiment.")
  new(cls, se, log_history = empty)
}


.logged_show <- function(object) {
  # Call the parent show method first
  callNextMethod()

  # Then display the log history
  if (length(object@log_history) > 0) {
    # Create a formatted string for the log
    n_logs <- object@log_history |> utils::head()
    log_lines <- paste0(
      "[", n_logs$Time, "] ",
      n_logs$Operation, ": ",
      n_logs$Message, collapse = "\n")
    log_output <- paste0("\nOperation log:\n", log_lines)
    
    # Use base R print for reliable output in both console and R Markdown
    cat(log_output, "\n")
  }
}

# show uses callNextMethod(), which has no parent to call from a class union,
# so it is registered once per concrete class.
#' @rdname log_start
#' @param object An ExperimentLogged object
#' @export
setMethod("show", "SummarizedExperimentLogged", .logged_show)

#' @rdname log_start
#' @export
setMethod("show", "SingleCellExperimentLogged", .logged_show)

#' Filter rows and columns of An ExperimentLogged object
#'
#' `filter()` is re-exported from \pkg{dplyr}, so it is available after
#' `library(omicslog)`. These methods log the operation on
#' ExperimentLogged objects; see [dplyr::filter()] for the generic.
#'
#' @rdname filter
#' @aliases filter
#' @param .data An ExperimentLogged object
#' @param ... Logical expressions used for filtering
#' @return An ExperimentLogged object with the features and observations
#'   that match the conditions, with the number removed added to its log.
#' @importFrom dplyr filter
#' @export
#' @examples
#' if (requireNamespace("tidySummarizedExperiment", quietly = TRUE)) {
#' se <- tidySummarizedExperiment::pasilla
#'   se_logged <- log_start(se)
#'   result <- se_logged |>
#'     filter(condition == "treated")
#'   result
#' }
filter.SummarizedExperimentLogged <- function(.data, ...) {
          
            # Get dimensions before filtering
            pre_dim <- dim(.data)

            # Drop down to plain SE so dispatch goes to tidySummarizedExperiment's
            # filter.SummarizedExperiment method, not back to this one.
            se_plain  <- .unlog(.data)
            filtered  <- dplyr::filter(se_plain, ...)

            # Re-wrap as ExperimentLogged, preserving log_history explicitly.
            result <- .relog(filtered, .data)

            # Get dimensions after filtering
            post_dim <- dim(result)

            # Generate log messages for dimension changes
            msgs <- .log_dimension_changes(pre_dim, post_dim, "filter", package = .tidy_package(.data))

            # Update log history
            return(.update_log_history(result, .data, msgs))
}

#' @rdname filter
#' @export
filter.SingleCellExperimentLogged <- filter.SummarizedExperimentLogged

#' Modify columns of An ExperimentLogged object
#'
#' `mutate()` is re-exported from \pkg{dplyr}, so it is available after
#' `library(omicslog)`. These methods log the operation on
#' ExperimentLogged objects; see [dplyr::mutate()] for the generic.
#'
#' @rdname mutate
#' @aliases mutate
#' @param .data An ExperimentLogged object
#' @param ... Name-value pairs of expressions used to modify columns
#' @return An ExperimentLogged object with the new or modified columns, with
#'   the change added to its log.
#' @importFrom dplyr mutate
#' @importFrom rlang enquos
#' @export
#' @examples
#' if (requireNamespace("tidySummarizedExperiment", quietly = TRUE)) {
#'   se <- tidySummarizedExperiment::pasilla
#'   se_logged <- log_start(se)
#'   result <- se_logged |>
#'     mutate(type = sub("_end","",colData(se)$type))
#'   result
#' }
mutate.SummarizedExperimentLogged <- function(.data, ...) {
            # Capture the pre-mutation state
            pre_cols_data <- colnames(colData(.data))
            pre_assay_names <- names(assays(.data))
            
            # Capture all the expressions being used in mutate
            dots <- rlang::enquos(...)
            mut_names <- names(dots)
            
            # Drop down to plain SE so dispatch goes to tidySummarizedExperiment's
            # filter.SummarizedExperiment method, not back to this one.
            se_plain  <- .unlog(.data)
            mutated  <- dplyr::mutate(se_plain, ...)

            # Re-wrap as ExperimentLogged, preserving log_history explicitly.
            result <- .relog(mutated, .data)
            
            # Capture the post-mutation state
            post_cols_data <- colnames(colData(result))
            post_assay_names <- names(assays(result))
            
            # Identify new columns
            new_cols_data <- setdiff(post_cols_data, pre_cols_data)
            new_assays <- setdiff(post_assay_names, pre_assay_names)
            
            # Combine all new columns
            new_cols <- c(new_cols_data, new_assays)
            
            # Identify modified columns (in mut_names but not in new_cols)
            modified_cols <- setdiff(mut_names, new_cols)
            
            # Generate log message
            if (length(new_cols) > 0) {
              msg <- .format_log_message(
                operation = "mutate",
                message = paste0("added ", length(new_cols), " new column(s): ",
                                 paste(new_cols, collapse = ", ")),
                package = .tidy_package(.data)
              )
            } else if (length(modified_cols) > 0) {
              msg <- .format_log_message(
                operation = "mutate",
                message = paste0("modified column(s): ", paste(modified_cols, collapse = ", ")),
                package = .tidy_package(.data)
              )
            } else {
              # No changes detected, preserve log history
              return(.update_log_history(result, .data, character(0)))
            }
            
            # Update log history
            return(.update_log_history(result, .data, msg))
}

#' @rdname mutate
#' @export
mutate.SingleCellExperimentLogged <- mutate.SummarizedExperimentLogged

#' Filter columns of An ExperimentLogged object
#'
#' `select()` is re-exported from \pkg{dplyr}, so it is available after
#' `library(omicslog)`. These methods log the operation on
#' ExperimentLogged objects; see [dplyr::select()] for the generic.
#'
#' @rdname select
#' @aliases select
#' @param .data An ExperimentLogged object
#' @param ... Name of columns to select or deselect
#' @return An ExperimentLogged object with the selected `colData` columns,
#'   with the number of removed columns added to its log. If the selection
#'   drops the key columns (`.feature`, `.sample`), tidySummarizedExperiment
#'   returns a tibble, which is returned unchanged and without a log.
#' @importFrom dplyr select
#' @export
#' @examples
#' if (requireNamespace("tidySummarizedExperiment", quietly = TRUE)) {
#'   se <- tidySummarizedExperiment::pasilla
#'   se_logged <- log_start(se)
#'
#'   # Drop a colData column: still a logged object
#'   result <- se_logged |>
#'     select(!type)
#'   result
#' }
select.SummarizedExperimentLogged <- function(.data, ...) {
            # Get dimensions before filtering
            pre_cols_data <- colnames(colData(.data))
            
            # Apply the filter
            se_plain  <- .unlog(.data)
            selected  <- dplyr::select(se_plain, ...)

            # If the selection drops the key columns (.feature/.sample),
            # tidySummarizedExperiment returns a tibble instead of an
            # experiment object; there is nothing to log, so return it as is.
            if (!is(selected, "SummarizedExperiment")) {
              return(selected)
            }

            # Re-wrap as ExperimentLogged, preserving log_history explicitly.
            result <- .relog(selected, .data)
            
            # Get dimensions after filtering
            post_cols_data <- colnames(colData(result))
            
            diff <- length(pre_cols_data) - length(post_cols_data)
            
            # Generate log message
            if (diff > 0) {
              msgs <- .format_log_message(
                operation = "select",
                message = paste0("removed ", diff, " (", round((diff / length(pre_cols_data)) * 100), "%), ",
                                 length(post_cols_data), " column(s) remaining"),
                package = .tidy_package(.data)
              )
            } else {
              # No changes detected, preserve log history
              return(.update_log_history(result, .data, character(0)))
            }
            
            # Update log history
            return(.update_log_history(result, .data, msgs))
}

#' @rdname select
#' @export
select.SingleCellExperimentLogged <- select.SummarizedExperimentLogged

#' Extract values from a column into multiple columns in An ExperimentLogged object
#'
#' `extract()` is re-exported from \pkg{tidyr}, so it is available after
#' `library(omicslog)`. These methods log the operation on
#' ExperimentLogged objects; see [tidyr::extract()] for the generic.
#'
#' @rdname extract
#' @aliases extract
#' @param data An ExperimentLogged object
#' @param col Column to extract from
#' @param into Names of new variables to create
#' @param regex A regular expression to extract values
#' @param remove If TRUE, remove input column from output
#' @param convert If TRUE, runs type.convert() on each new column
#' @param ... Additional arguments passed to tidyr::extract
#' @return An ExperimentLogged object with the extracted `colData` columns,
#'   with the extraction added to its log.
#' @importFrom tidyr extract
#' @importFrom rlang enquo as_name
#' @export
#' @examples
#' if (requireNamespace("tidySummarizedExperiment", quietly = TRUE)) {
#'   se <- tidySummarizedExperiment::pasilla
#'   se_logged <- log_start(se)
#'   result <- se_logged |>
#'     mutate(type = sub("_end","",colData(se)$type)) |>
#'     extract(type, into = "exp")
#'   result
#' }
extract.SummarizedExperimentLogged <- function(data, col, into, regex = "([[:alnum:]]+)",
                   remove = TRUE, convert = FALSE, ...) {
            
            # Capture pre-state
            pre_cols <- colnames(colData(data))
            col_name <- rlang::as_name(rlang::enquo(col))
            
            # Perform extraction using tidyr's method
            se_plain  <- .unlog(data)
            colData(se_plain) <- colData(se_plain) |> as.data.frame() |>
              tidyr::extract({{ col }}, into, regex,
                                     remove = remove, convert = convert, ...) |>
              S4Vectors::DataFrame()

            result <- .relog(se_plain, data)
            
            # Capture post-state
            post_cols <- colnames(colData(result))
            new_cols <- setdiff(post_cols, pre_cols)
            
            # Generate log message
            if (length(new_cols) > 0) {
              msg <- .format_log_message(
                operation = "extract",
                message = sprintf("extracted '%s' into %s: %s%s",
                                  col_name,
                                  ifelse(length(new_cols) > 1, "columns", "column"),
                                  paste(new_cols, collapse = ", "),
                                  if (remove && col_name %in% post_cols) ""
                                  else if (remove) " (original removed)"
                                  else " (original kept)"),
                package = "tidyr"
              )
              return(.update_log_history(result, data, msg))
            }
            
            return(.update_log_history(result, data, character(0)))
}

#' @rdname extract
#' @export
extract.SingleCellExperimentLogged <- extract.SummarizedExperimentLogged


#' Slice rows from An ExperimentLogged object
#'
#' `slice()` is re-exported from \pkg{dplyr}, so it is available after
#' `library(omicslog)`. These methods log the operation on
#' ExperimentLogged objects; see [dplyr::slice()] for the generic.
#'
#' @rdname slice
#' @aliases slice
#' @param .data An ExperimentLogged object
#' @param ... Row selection expressions
#' @param .preserve If TRUE, preserves the grouping structure of the data
#' @return An ExperimentLogged object with the selected rows, with the number
#'   of kept and removed rows added to its log.
#' @importFrom dplyr slice
#' @importFrom rlang enquos
#' @importFrom tibble as_tibble
#' @export
#' @examples
#' if (requireNamespace("tidySummarizedExperiment", quietly = TRUE)) {
#'   se <- tidySummarizedExperiment::pasilla
#'   se_logged <- log_start(se)
#'   result <- se_logged |>
#'     slice(1)
#'   result
#' }
slice.SummarizedExperimentLogged <- function(.data, ..., .preserve = FALSE) {
            
            # Capture pre-state
            pre_nrow <- as_tibble(.data) |> nrow()
            pre_rownames <- rownames(.data)
            
            se_plain  <- .unlog(.data)
            sliced  <- dplyr::slice(se_plain, ..., .preserve = .preserve)

            # Re-wrap as ExperimentLogged, preserving log_history explicitly.
            result <- .relog(sliced, .data)
            
            # Capture post-state
            post_nrow <- as_tibble(result) |> nrow()
            post_rownames <- rownames(result)
            
            # Generate log message if rows were removed
            if (pre_nrow != post_nrow) {
              #removed <- setdiff(pre_rownames, post_rownames)
              n_removed <- pre_nrow - post_nrow
              msg <- .format_log_message(
                operation = "slice",
                message = sprintf("kept %d/%d rows (%.1f%%)%s",
                                  post_nrow, pre_nrow,
                                  100 * post_nrow / pre_nrow,
                                  paste("; removed", n_removed, "rows")),
                package = .tidy_package(.data)
              )
            } else {
              msg <- character(0)
            }
            
            # Update log history
            .update_log_history(result, .data, msg)
}

#' @rdname slice
#' @export
slice.SingleCellExperimentLogged <- slice.SummarizedExperimentLogged
