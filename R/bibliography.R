# Internal helper to resolve a package citation safely (works for both
# installed packages and packages loaded in development via pkgload).
.resolve_package_citation <- function(pkg) {
  cit <- tryCatch(
    suppressWarnings(utils::citation(package = pkg)),
    error = function(e) NULL
  )

  if (is.null(cit) && isNamespaceLoaded(pkg)) {
    desc <- tryCatch(utils::packageDescription(pkg), error = function(e) NULL)
    if (inherits(desc, "packageDescription")) {
      cit <- tryCatch(
        suppressWarnings(utils::citation(auto = desc)),
        error = function(e) NULL
      )
    }
  }

  if (is.null(cit)) {
    warning(
      sprintf("Could not retrieve citation for package '%s'.", pkg),
      call. = FALSE
    )
  }

  cit
}

# Normalize an optional package argument into a single string for log_history.
.normalize_package_arg <- function(package, caller_env) {
  if (is.null(package)) {
    caller_pkg <- utils::packageName(topenv(caller_env))
    if (is.null(caller_pkg) || !nzchar(caller_pkg) || caller_pkg == "base") {
      return(NA_character_)
    }
    return(caller_pkg)
  }

  if (!is.character(package)) {
    stop("`package` must be a character vector or NULL.", call. = FALSE)
  }

  pkgs <- trimws(package[!is.na(package)])
  pkgs <- unique(pkgs[nzchar(pkgs)])
  if (length(pkgs) == 0L) {
    return(NA_character_)
  }

  paste(pkgs, collapse = ", ")
}

#' Append a custom operation entry to an ExperimentLogged object
#'
#' Public API for downstream omics packages or users to append an operation
#' entry to an `ExperimentLogged` object along with package and citation
#' provenance. Recorded entries are picked up automatically by
#' [get_bibliography()].
#'
#' @param object An `ExperimentLogged` object created with [log_start()].
#' @param operation A non-empty character scalar naming the operation or method
#'   (for example, `"test_differential_abundance"`).
#' @param message A character scalar describing what the operation did.
#' @param package Optional character vector of package name(s) associated with
#'   the operation. When `NULL` (the default), `add_log()` attempts to detect
#'   the calling package automatically and stores `NA` for interactive calls.
#' @param citation Optional `bibentry` object (see [utils::bibentry()]) for
#'   methods whose citation should be recorded explicitly rather than resolved
#'   from an installed package's `CITATION` metadata.
#' @return The updated `ExperimentLogged` object with the new entry appended
#'   to `@log_history`.
#' @importFrom rlang caller_env
#' @importFrom utils packageName
#' @export
#' @examples
#' counts <- matrix(rpois(20, 10), nrow = 5,
#'                  dimnames = list(paste0("gene", 1:5), paste0("s", 1:4)))
#' se_logged <- log_start(SummarizedExperiment(assays = list(counts = counts)))
#' se_logged <- add_log(
#'   se_logged,
#'   operation = "normalize",
#'   message = "log-normalized counts",
#'   package = "SummarizedExperiment"
#' )
#' se_logged
add_log <- function(object, operation, message, package = NULL, citation = NULL) {
  if (!inherits(object, "ExperimentLogged")) {
    stop("`object` must be an ExperimentLogged object created with `log_start()`.",
         call. = FALSE)
  }

  if (!is.character(operation) || length(operation) != 1L ||
      is.na(operation) || !nzchar(operation)) {
    stop("`operation` must be a non-empty character scalar.", call. = FALSE)
  }

  if (!is.character(message) || length(message) != 1L || is.na(message)) {
    stop("`message` must be a non-NA character scalar.", call. = FALSE)
  }

  if (!is.null(citation) && !inherits(citation, "bibentry")) {
    stop("`citation` must be a `bibentry` object (see `?utils::bibentry`).",
         call. = FALSE)
  }

  pkg_str <- .normalize_package_arg(package, rlang::caller_env())
  msg <- .format_log_message(
    operation = operation,
    message = message,
    package = pkg_str
  )
  result <- .update_log_history(object, object, msg)

  if (!is.null(citation)) {
    custom <- attr(result@log_history, "custom_citations")
    if (is.null(custom)) {
      custom <- list()
    }
    custom <- c(custom, list(list(
      operation = operation,
      package = pkg_str,
      citation = citation
    )))
    attr(result@log_history, "custom_citations") <- custom
  }

  result
}

#' Extract a method-mapped bibliography from an ExperimentLogged object
#'
#' Inspects `@log_history` on an `ExperimentLogged` object and maps each
#' recorded package or custom citation to the specific operation(s) that used
#' it. This allows users to see which reference corresponds to which step in
#' their analysis pipeline.
#'
#' @param object An `ExperimentLogged` object created with [log_start()].
#' @param format Output format:
#'   * `"tibble"` (default): a tibble with columns `Package`, `Operations`,
#'     `Citation`, and `BibTeX`.
#'   * `"bibtex"`: a formatted BibTeX character string (`omicslog_bibtex`) with
#'     `% Operations:` comments above each entry, ready to write to a `.bib`
#'     file.
#'   * `"bibentry"`: a named list of `bibentry` objects, each with an
#'     `"operations"` attribute listing the associated operation names.
#' @param include_omicslog Logical scalar; if `TRUE` (default), includes the
#'   citation for `omicslog` itself.
#' @return A `tibble`, an `omicslog_bibtex` character scalar, or a named list
#'   of `bibentry` objects depending on `format`.
#' @importFrom tibble tibble
#' @importFrom utils citation packageDescription toBibtex
#' @export
#' @examples
#' counts <- matrix(rpois(20, 10), nrow = 5,
#'                  dimnames = list(paste0("gene", 1:5), paste0("s", 1:4)))
#' se_logged <- log_start(SummarizedExperiment(assays = list(counts = counts)))
#' se_logged <- se_logged[1:3, ]
#' get_bibliography(se_logged)
#' get_bibliography(se_logged, format = "bibtex")
get_bibliography <- function(object,
                             format = c("tibble", "bibtex", "bibentry"),
                             include_omicslog = TRUE) {
  if (!inherits(object, "ExperimentLogged")) {
    stop("`object` must be an ExperimentLogged object created with `log_start()`.",
         call. = FALSE)
  }

  if (!is.logical(include_omicslog) || length(include_omicslog) != 1L ||
      is.na(include_omicslog)) {
    stop("`include_omicslog` must be TRUE or FALSE.", call. = FALSE)
  }

  format <- match.arg(format)
  hist <- object@log_history
  custom <- attr(hist, "custom_citations")

  # Track (package, operation) pairs already covered by custom citations so we
  # do not also trigger utils::citation() warnings for synthetic package names.
  custom_pairs <- character(0)
  if (length(custom) > 0L) {
    custom_pairs <- vapply(custom, function(entry) {
      paste0(if (is.na(entry$package)) "" else entry$package, "\r", entry$operation)
    }, character(1))
  }

  # Collect operations per package in order of appearance in log_history.
  pkg_ops <- list()
  if (isTRUE(include_omicslog)) {
    pkg_ops[["omicslog"]] <- "log_start"
  }

  if (nrow(hist) > 0L && "Package" %in% colnames(hist)) {
    for (i in seq_len(nrow(hist))) {
      pkg_val <- hist$Package[[i]]
      op_val <- hist$Operation[[i]]
      if (is.na(pkg_val) || !nzchar(pkg_val)) {
        next
      }
      pair_key <- paste0(pkg_val, "\r", op_val)
      if (pair_key %in% custom_pairs) {
        next
      }
      pkgs <- trimws(strsplit(pkg_val, ",", fixed = TRUE)[[1L]])
      pkgs <- pkgs[nzchar(pkgs)]
      for (p in pkgs) {
        pkg_ops[[p]] <- unique(c(pkg_ops[[p]], op_val))
      }
    }
  }

  entries <- list()

  # Resolve package citations.
  for (pkg in names(pkg_ops)) {
    cit <- .resolve_package_citation(pkg)
    if (is.null(cit)) {
      next
    }
    ops <- pkg_ops[[pkg]]
    entries[[length(entries) + 1L]] <- list(
      package = pkg,
      operations = ops,
      citation_text = paste(format(cit, style = "text"), collapse = "\n\n"),
      bibtex_text = paste(as.character(utils::toBibtex(cit)), collapse = "\n"),
      bibentry = cit
    )
  }

  # Append custom citations, deduplicating identical BibTeX entries while
  # merging their associated operations.
  if (length(custom) > 0L) {
    custom_entries <- list()
    seen_bibtex <- character(0)
    for (item in custom) {
      cit <- item$citation
      bib_txt <- paste(as.character(utils::toBibtex(cit)), collapse = "\n")
      match_idx <- match(bib_txt, seen_bibtex)
      if (!is.na(match_idx)) {
        custom_entries[[match_idx]]$operations <- unique(c(
          custom_entries[[match_idx]]$operations,
          item$operation
        ))
        if (is.na(custom_entries[[match_idx]]$package) && !is.na(item$package)) {
          custom_entries[[match_idx]]$package <- item$package
        }
      } else {
        seen_bibtex <- c(seen_bibtex, bib_txt)
        custom_entries[[length(custom_entries) + 1L]] <- list(
          package = item$package,
          operations = item$operation,
          citation_text = paste(format(cit, style = "text"), collapse = "\n\n"),
          bibtex_text = bib_txt,
          bibentry = cit
        )
      }
    }
    entries <- c(entries, custom_entries)
  }

  if (format == "bibentry") {
    res <- lapply(entries, function(entry) {
      bib <- entry$bibentry
      attr(bib, "operations") <- entry$operations
      bib
    })
    if (length(entries) > 0L) {
      names(res) <- make.unique(vapply(entries, function(entry) {
        if (!is.na(entry$package)) entry$package else paste(entry$operations, collapse = ", ")
      }, character(1)))
    }
    return(res)
  }

  if (format == "bibtex") {
    if (length(entries) == 0L) {
      out <- ""
    } else {
      blocks <- vapply(entries, function(entry) {
        header <- paste0("% Operations: ", paste(entry$operations, collapse = ", "))
        paste0(header, "\n", entry$bibtex_text)
      }, character(1))
      out <- paste(blocks, collapse = "\n\n")
    }
    class(out) <- c("omicslog_bibtex", "character")
    return(out)
  }

  if (length(entries) == 0L) {
    return(tibble::tibble(
      Package = character(),
      Operations = character(),
      Citation = character(),
      BibTeX = character()
    ))
  }

  tibble::tibble(
    Package = vapply(entries, function(entry) entry$package, character(1)),
    Operations = vapply(entries, function(entry) {
      paste(entry$operations, collapse = ", ")
    }, character(1)),
    Citation = vapply(entries, function(entry) entry$citation_text, character(1)),
    BibTeX = vapply(entries, function(entry) entry$bibtex_text, character(1))
  )
}

#' Print method for omicslog_bibtex objects
#'
#' @param x An `omicslog_bibtex` object returned by
#'   `get_bibliography(..., format = "bibtex")`.
#' @param ... Unused.
#' @return Invisibly returns `x`.
#' @export
print.omicslog_bibtex <- function(x, ...) {
  if (length(x) > 0L && nzchar(x)) {
    cat(x, "\n")
  }
  invisible(x)
}
