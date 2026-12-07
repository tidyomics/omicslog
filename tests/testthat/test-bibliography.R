test_that("built-in tidy and base operations record Package provenance", {
  se_logged <- logged_pasilla() |>
    filter(condition == "treated") |>
    mutate(log_counts = log2(counts + 1)) |>
    extract(
      col = type, into = c("fragment", "end"),
      regex = "([[:alnum:]]+)_([[:alnum:]]+)"
    )

  se_logged <- se_logged[1:10, ]

  expect_equal(
    se_logged@log_history$Package,
    c("tidySummarizedExperiment", "tidySummarizedExperiment", "tidyr", "SummarizedExperiment")
  )
})

test_that("SingleCellExperiment operations record SingleCellExperiment packages", {
  sce_logged <- logged_pbmc() |>
    filter(groups == "g1")

  reducedDim(sce_logged, "PCA2") <- reducedDim(sce_logged, "PCA")[, 1:2]

  expect_equal(
    sce_logged@log_history$Package,
    c("tidySingleCellExperiment", "SingleCellExperiment")
  )
})

test_that("add_log validates inputs and appends entries with package provenance", {
  se_logged <- logged_pasilla()

  expect_error(add_log(data.frame(a = 1), "op", "msg"), "ExperimentLogged")
  expect_error(add_log(se_logged, "", "msg"), "non-empty character scalar")
  expect_error(add_log(se_logged, "op", NA_character_), "non-NA character scalar")
  expect_error(add_log(se_logged, "op", "msg", package = 123), "character vector")
  expect_error(add_log(se_logged, "op", "msg", citation = "not a bibentry"), "bibentry")

  res <- add_log(
    se_logged,
    operation = "test_differential_abundance",
    message = "tested genes with edgeR",
    package = c("dplyr", "tibble")
  )

  expect_s4_class(res, "SummarizedExperimentLogged")
  expect_equal(nrow(res@log_history), 1)
  expect_equal(res@log_history$Operation, "test_differential_abundance")
  expect_equal(res@log_history$Package, "dplyr, tibble")
  expect_equal(res@log_history$Message, "tested genes with edgeR")

  # Calling from inside a package namespace auto-detects the calling package
  res2 <- add_log(res, operation = "pkg_step", message = "called from package")
  expect_equal(res2@log_history$Package[2], "omicslog")

  # Calling from an interactive/global environment records NA_character_
  global_env <- new.env(parent = globalenv())
  global_env$obj <- res2
  global_env$fn <- add_log
  res3 <- evalq(fn(obj, operation = "manual_step", message = "checked QC"), envir = global_env)
  expect_true(is.na(res3@log_history$Package[3]))
})

test_that("get_bibliography maps operations to package citations in all formats", {
  se_logged <- logged_pasilla() |>
    filter(condition == "treated") |>
    mutate(log_counts = log2(counts + 1)) |>
    extract(
      col = type, into = c("fragment", "end"),
      regex = "([[:alnum:]]+)_([[:alnum:]]+)"
    )

  se_logged <- se_logged[1:10, ]

  bib_tbl <- get_bibliography(se_logged, format = "tibble")
  expect_s3_class(bib_tbl, "tbl_df")
  expect_named(bib_tbl, c("Package", "Operations", "Citation", "BibTeX"))
  expect_equal(
    bib_tbl$Package,
    c("omicslog", "tidySummarizedExperiment", "tidyr", "SummarizedExperiment")
  )
  expect_equal(
    bib_tbl$Operations[bib_tbl$Package == "tidySummarizedExperiment"],
    "filter, mutate"
  )
  expect_equal(bib_tbl$Operations[bib_tbl$Package == "tidyr"], "extract")
  expect_equal(bib_tbl$Operations[bib_tbl$Package == "SummarizedExperiment"], "subset")
  expect_true(all(nzchar(bib_tbl$Citation)))
  expect_true(all(grepl("@", bib_tbl$BibTeX)))

  # bibtex format includes % Operations: comments and prints cleanly
  bib_txt <- get_bibliography(se_logged, format = "bibtex")
  expect_s3_class(bib_txt, "omicslog_bibtex")
  expect_match(bib_txt, "% Operations: filter, mutate")
  expect_match(bib_txt, "% Operations: extract")
  expect_match(bib_txt, "@")
  printed <- capture.output(print(bib_txt))
  expect_true(any(grepl("% Operations: filter, mutate", printed)))

  # bibentry format preserves operations attribute
  bib_list <- get_bibliography(se_logged, format = "bibentry")
  expect_type(bib_list, "list")
  expect_true("tidySummarizedExperiment" %in% names(bib_list))
  expect_s3_class(bib_list$tidySummarizedExperiment, "bibentry")
  expect_equal(
    attr(bib_list$tidySummarizedExperiment, "operations"),
    c("filter", "mutate")
  )
})

test_that("get_bibliography handles multi-package add_log entries and custom citations", {
  se_logged <- logged_pasilla()
  custom_bib <- utils::bibentry(
    bibtype = "Article",
    title = "Example Method Paper",
    author = utils::person("Ada", "Lovelace"),
    journal = "Bioinformatics",
    year = "2026"
  )

  res <- se_logged |>
    add_log(
      operation = "custom_norm",
      message = "applied custom normalization",
      package = "customTool",
      citation = custom_bib
    ) |>
    add_log(
      operation = "custom_scale",
      message = "scaled values",
      package = "customTool",
      citation = custom_bib
    ) |>
    add_log(
      operation = "multi_pkg_step",
      message = "used dplyr and tidyr",
      package = c("dplyr", "tidyr")
    ) |>
    filter(condition == "treated")

  # Custom citations survive subsequent logged tidy/base operations
  res <- res[1:5, ]

  bib_tbl <- get_bibliography(res, include_omicslog = FALSE)
  expect_true(all(c("dplyr", "tidyr", "tidySummarizedExperiment", "SummarizedExperiment", "customTool") %in% bib_tbl$Package))
  expect_equal(bib_tbl$Operations[bib_tbl$Package == "dplyr"], "multi_pkg_step")
  expect_equal(bib_tbl$Operations[bib_tbl$Package == "tidyr"], "multi_pkg_step")
  # Identical custom citations are deduplicated with merged operations
  expect_equal(sum(bib_tbl$Package == "customTool"), 1)
  expect_equal(
    bib_tbl$Operations[bib_tbl$Package == "customTool"],
    "custom_norm, custom_scale"
  )
  expect_match(bib_tbl$Citation[bib_tbl$Package == "customTool"], "Example Method Paper")
})

test_that("get_bibliography handles empty logs, missing packages, and invalid inputs", {
  se_logged <- logged_pasilla()

  expect_error(get_bibliography(data.frame(a = 1)), "ExperimentLogged")
  expect_error(get_bibliography(se_logged, include_omicslog = NA), "TRUE or FALSE")

  empty_tbl <- get_bibliography(se_logged, include_omicslog = FALSE)
  expect_equal(nrow(empty_tbl), 0)
  expect_named(empty_tbl, c("Package", "Operations", "Citation", "BibTeX"))

  empty_bib <- get_bibliography(se_logged, format = "bibtex", include_omicslog = FALSE)
  expect_equal(as.character(empty_bib), "")

  with_missing <- add_log(
    se_logged,
    operation = "mystery_step",
    message = "ran external tool",
    package = "nonexistentPackageXYZ123"
  )
  expect_warning(
    bib_warn <- get_bibliography(with_missing, include_omicslog = FALSE),
    "Could not retrieve citation"
  )
  expect_equal(nrow(bib_warn), 0)
})
