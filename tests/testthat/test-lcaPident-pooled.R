test_that("direct search files match wrapper pooling in both assignment modes", {
  database <- workflow_database()
  mega <- workflow_hits(ids = c("shared", "mega_only", "filtered"),
    taxids = "9", subject = c("mega", "only_m", "rejected"), coverage = c(100, 100, 20))
  blast <- workflow_hits(ids = c("shared", "blast_only"), taxids = c("11", "9"),
    subject = c("blast", "only_b"), bitscore = 190)
  files <- c(megablast = workflow_write_hits(mega), blastn = workflow_write_hits(blast))
  hashes <- tools::md5sum(files)
  testthat::local_mocked_bindings(.biohelper_run_assignment_search = function(...) stop("Do not run BLAST"))
  for (mode in c("conservative", "sensitive")) {
    directory <- tempfile()
    dir.create(directory)
    output <- file.path(directory, "both.csv")
    direct <- lcaPident(megablast_file = files[["megablast"]], blastn_file = files[["blastn"]],
      output_file = output, taxonomy_db = database, assignment_mode = mode, pident = "before")
    tables <- lapply(files, function(file) lcaPident(file, tempfile(), taxonomy_db = database,
      assignment_mode = mode, pident = "before"))
    expected <- biohelper:::.biohelper_finalize_blast_modes(tables, files, mode,
      list(assignment_mode = mode, pident = "before"),
      biohelper:::.biohelper_prepare_lca_db(FALSE, database), tempdir(), pool = TRUE)
    expected <- biohelper:::.biohelper_format_blastn_taxo_assignment_output(expected)
    provenance <- attr(direct, "provenance")
    attr(direct, "provenance") <- NULL
    expect_identical(direct, expected)
    expect_equal(ncol(direct), 33L)
    expect_identical(direct$asv, c("blast_only", "filtered", "mega_only", "shared"))
    expect_identical(direct$assignment_method, c("blastn", NA_character_, "megablast", "megablast"))
    expect_equal(direct$retained_hits, c(1, 0, 1, 2))
    expect_identical(list.files(directory), "both.csv")
    expect_equal(biohelper:::.biohelper_read_assignment_csv(output), direct)
    expect_true(provenance$pooled)
    expect_identical(provenance$output_format, "ranks")
    expect_identical(names(provenance$input_files), c("megablast", "blastn"))
    expect_equal(provenance$hit_count, 5L)
    expect_equal(provenance$qualifying_hit_count, 4L)
    expect_equal(provenance$feature_count, 4L)
    expect_identical(vapply(provenance$input_files, `[[`, character(1), "md5"),
      stats::setNames(unname(hashes), names(files)))
    expect_identical(tools::md5sum(files), hashes)
  }
})

test_that("single named searches work and legacy calls retain their schema", {
  database <- workflow_database()
  file <- workflow_write_hits(workflow_hits())
  legacy <- lcaPident(file, tempfile(), taxonomy_db = database)
  expect_equal(ncol(legacy), 34L)
  expect_true(all(c("ASVs", "taxonomy", "Percent_Identity") %in% names(legacy)))
  expect_false("assignment_method" %in% names(legacy))
  for (method in c("megablast", "blastn")) {
    arguments <- list(output_file = tempfile(), taxonomy_db = database)
    arguments[[paste0(method, "_file")]] <- file
    named <- do.call(lcaPident, arguments)
    expect_false(attr(named, "provenance")$pooled)
    attr(named, "provenance") <- NULL
    expected <- legacy
    expected$assignment_method <- method
    expected <- biohelper:::.biohelper_format_blastn_taxo_assignment_output(expected)
    expect_identical(named, expected)
  }
})

test_that("empty searches and filtered queries retain the complete typed rank output", {
  database <- workflow_database()
  empty_a <- workflow_write_hits(workflow_hits()[FALSE, ])
  empty_b <- workflow_write_hits(workflow_hits()[FALSE, ])
  hits <- workflow_write_hits(workflow_hits(ids = c("kept", "rejected"), coverage = c(100, 10)))
  result <- lcaPident(megablast_file = empty_a, blastn_file = hits, output_file = tempfile(), taxonomy_db = database)
  expect_identical(result$asv, c("kept", "rejected"))
  expect_identical(result$assignment_method, c("blastn", NA_character_))
  expect_identical(result$assignment_rule, c("lca_agreement", "no_hits"))
  expect_equal(result$retained_hits, c(1, 0))
  empty <- lcaPident(megablast_file = empty_a, blastn_file = empty_b, output_file = tempfile(), taxonomy_db = database)
  expect_equal(nrow(empty), 0L)
  expect_equal(ncol(empty), 33L)
  expect_type(empty$assignment_method, "character")
  expect_type(empty$pident, "double")
  for (field in names(biohelper:::.biohelper_compact_assignment_diagnostic_types())) {
    expect_type(empty[[field]], biohelper:::.biohelper_compact_assignment_diagnostic_types()[[field]])
  }
})

test_that("identical hits prefer megablast without collapsing retained evidence", {
  database <- workflow_database()
  file_a <- workflow_write_hits(workflow_hits())
  file_b <- workflow_write_hits(workflow_hits())
  direct <- lcaPident(blastn_file = file_b, megablast_file = file_a,
    output_file = tempfile(), taxonomy_db = database, pident = "before")
  expect_equal(direct$assignment_method, "megablast")
  expect_equal(direct$retained_hits, 2)
  expect_equal(direct$candidate_taxa, 1)
  expect_equal(direct$species, "Homo sapiens")
})

test_that("invalid search inputs fail before taxonomy access and preserve files", {
  file <- workflow_write_hits(workflow_hits())
  output <- tempfile()
  writeLines("previous results", output)
  hash <- tools::md5sum(c(file, output))
  testthat::local_mocked_bindings(.biohelper_prepare_lca_db = function(...) stop("Unexpected taxonomy access"))
  expect_error(lcaPident(file, output, megablast_file = file), "Use either blast_file")
  expect_error(lcaPident(output_file = output), "blast_file must be a single file path")
  expect_error(lcaPident(megablast_file = c(file, file), output_file = output), "single file path")
  expect_error(lcaPident(blastn_file = NA_character_, output_file = output), "single file path")
  expect_error(lcaPident(blastn_file = 1, output_file = output), "single file path")
  expect_error(lcaPident(megablast_file = file, blastn_file = file, output_file = output), "different files")
  expect_error(lcaPident(megablast_file = file, output_file = file), "output_file must differ")
  expect_error(lcaPident(file, file), "output_file must differ")
  expect_error(lcaPident(megablast_file = tempfile(), output_file = output), "BLAST output is missing")
  malformed <- tempfile()
  writeLines("malformed\tBLAST", malformed)
  expect_error(lcaPident(megablast_file = file, blastn_file = malformed, output_file = output))
  expect_identical(tools::md5sum(c(file, output)), hash)
})


test_that("standalone output filename is stable across input types and assignment modes", {
  database <- workflow_database()
  mega <- workflow_write_hits(workflow_hits(subject="mega"))
  blast <- workflow_write_hits(workflow_hits(subject="blast", bitscore=190))
  inputs <- list(legacy=list(blast_file=mega), megablast=list(megablast_file=mega),
    blastn=list(blastn_file=blast), both=list(megablast_file=mega, blastn_file=blast))
  run_in <- function(directory, arguments) {
    previous <- setwd(directory)
    on.exit(setwd(previous))
    do.call(lcaPident, arguments)
  }
  for (input in inputs) {
    for (mode in c("conservative", "sensitive")) {
      directory <- tempfile()
      dir.create(directory)
      result <- run_in(directory, c(input, list(taxonomy_db=database,
        assignment_mode=mode, pident="before")))
      expect_identical(list.files(directory), "blastn_taxo_assignment.csv")
      expect_equal(nrow(result), 1L)
      saved <- readr::read_csv(file.path(directory, "blastn_taxo_assignment.csv"),
        show_col_types=FALSE)
      column <- if ("species" %in% names(saved)) "species" else "taxonomy"
      expect_equal(saved[[column]], result[[column]])
    }
  }
  directory <- tempfile()
  dir.create(directory)
  custom <- file.path(directory, "custom.csv")
  run_in(directory, list(megablast_file=mega, blastn_file=blast,
    output_file=custom, taxonomy_db=database, assignment_mode="sensitive", pident="before"))
  expect_identical(list.files(directory), "custom.csv")
})
