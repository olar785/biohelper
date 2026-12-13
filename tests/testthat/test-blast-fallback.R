test_that("fallback is the default and only zero raw hits trigger blastn", {
  ids <- c("good", "lowcov", "lowid", "unknown", "excluded", "ambiguous", "missing1", "missing2")
  setup <- workflow_setup(ids)
  setup$method <- NULL
  setup$addExtra <- FALSE
  expect_identical(formals(blastn_taxo_assignment)$method, "fallback")
  searches <- list()
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      scope <- biohelper:::.biohelper_query_ids(queries)
      searches[[length(searches) + 1L]] <<- list(task = task, ids = scope)
      if (task == "megablast") {
        expect_identical(scope, sort(ids))
        hits <- rbind(workflow_hits(ids = c("good", "lowcov", "lowid", "unknown", "excluded"),
          taxids = c("9", "9", "9", "99999999", "9"), identity = c(99, 99, 70, 99, 99),
          coverage = c(100, 20, 100, 100, 100)),
          workflow_hits(ids = c("ambiguous", "ambiguous"), taxids = c("9", "11"), bitscore = c(200, 190)))
        hits$sscinames[hits$qseqid == "excluded"] <- "uncultured organism"
      } else {
        expect_identical(scope, c("missing1", "missing2"))
        hits <- workflow_hits(ids = "missing1")
      }
      workflow_write_hits(hits, output)
    }
  )
  checksum <- tools::md5sum(setup$queries)
  for (mode in c("conservative", "sensitive")) {
    setup$assignment_mode <- mode
    result <- do.call(blastn_taxo_assignment, setup)
    row <- function(id) result[result$asv == id, , drop = FALSE]
    expect_equal(row("good")$species, "Homo sapiens")
    expect_equal(row("good")$assignment_method, "megablast")
    expect_equal(row("missing1")$species, "Homo sapiens")
    expect_equal(row("missing1")$assignment_method, "blastn")
    expect_true(is.na(row("missing2")$species))
    expect_true(is.na(row("lowcov")$pident))
    expect_true(is.na(row("excluded")$pident))
    expect_true(is.na(row("lowid")$species))
    expect_true(is.na(row("unknown")$species))
    expect_true(is.na(row("unknown")$pident))
    expect_true(is.na(row("ambiguous")$species))
    expect_identical(result$asv, sort(ids))
    expect_identical(do.call(blastn_taxo_assignment, setup), result)
  }
  expect_length(searches, 2L)
  expect_identical(tools::md5sum(setup$queries), checksum)
  provenance <- readRDS(file.path(setup$output_path, "blastn_taxo_assignment_provenance.rds"))
  expect_identical(provenance$search_strategy$method, "fallback")
  expect_identical(provenance$search_strategy$fallback_trigger, "zero_raw_megablast_hits")
  expect_identical(provenance$search_strategy$fallback_query_ids, c("missing1", "missing2"))
  expect_equal(provenance$search_strategy$searched_query_counts, list(megablast = 8L, blastn = 2L))
  expect_equal(provenance$hit_counts, list(megablast = 7L, blastn = 1L))
})

test_that("no fallback queries produces a reusable empty stage without invoking blastn", {
  setup <- workflow_setup()
  setup$method <- "fallback"
  calls <- character()
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      if (task == "blastn") stop("blastn must not be invoked for an empty fallback scope")
      calls <<- c(calls, task)
      # Both raw hits fail subsequent coverage filtering, but neither retries.
      workflow_write_hits(workflow_hits(ids = c("asv1", "asv2"), coverage = 20), output)
    }
  )
  result <- do.call(blastn_taxo_assignment, setup)
  expect_true(all(is.na(result$pident)))
  expect_true(all(is.na(result$species)))
  expect_identical(do.call(blastn_taxo_assignment, setup), result)
  expect_identical(calls, "megablast")
  expect_equal(file.info(file.path(setup$output_path, "blastn_output.csv"))$size, 0)
  expect_equal(file.info(file.path(setup$output_path, ".biohelper/fallback_queries.fasta"))$size, 0)
  record <- readRDS(file.path(setup$output_path, ".biohelper/stages/blastn_search.rds"))
  expect_identical(record$status, "complete")
  expect_identical(record$analysis$execution, "skipped_empty_query_set")
})

test_that("zero megablast hits route every query and match a standalone blastn search", {
  for (mode in c("conservative", "sensitive")) {
    setup <- workflow_setup()
    setup$method <- "fallback"
    setup$assignment_mode <- mode
    setup$addExtra <- FALSE
    calls <- character()
    testthat::local_mocked_bindings(
      .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
      .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
        calls <<- c(calls, task)
        if (task == "megablast") file.create(output) else {
          expect_identical(biohelper:::.biohelper_query_ids(queries), c("asv1", "asv2"))
          workflow_write_hits(workflow_hits(ids = "asv1"), output)
        }
      }
    )
    fallback <- do.call(blastn_taxo_assignment, setup)
    setup$method <- "blastn"
    setup$output_path <- tempfile()
    direct <- do.call(blastn_taxo_assignment, setup)
    expect_identical(fallback, direct)
    expect_identical(calls, c("megablast", "blastn", "blastn"))
  }
})

test_that("fallback FASTA preserves complete records across chunk boundaries", {
  lines <- c(">a full description", rep("AC", 50003), ">b omit this", "GG", "CC", ">c keep this", "NN", "TT")
  source <- tempfile(fileext = ".fasta")
  destination <- tempfile(fileext = ".fasta")
  writeLines(lines, source)
  checksum <- tools::md5sum(source)
  biohelper:::.biohelper_write_fallback_queries(source, c("a", "c"), destination)
  expect_identical(readLines(destination), c(lines[seq_len(50004)], tail(lines, 3)))
  expect_identical(biohelper:::.biohelper_query_ids(destination), c("a", "c"))
  expect_identical(tools::md5sum(source), checksum)
  Sys.setFileTime(destination, as.POSIXct("2020-01-01", tz = "UTC"))
  stamp <- file.info(destination)$mtime
  biohelper:::.biohelper_write_fallback_queries(source, c("c", "a"), destination)
  expect_identical(file.info(destination)$mtime, stamp)
  preserved <- tools::md5sum(destination)
  expect_error(biohelper:::.biohelper_write_fallback_queries(source, "absent", destination), "Cannot find every fallback query")
  expect_identical(tools::md5sum(destination), preserved)
  biohelper:::.biohelper_write_fallback_queries(source, character(), destination)
  expect_equal(file.info(destination)$size, 0)
})

test_that("fallback and both reuse megablast but respect the blastn query scope", {
  setup <- workflow_setup(ids = c("a", "b"))
  setup$addExtra <- FALSE
  searches <- list()
  mega_query <- "a"
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      scope <- biohelper:::.biohelper_query_ids(queries)
      searches[[length(searches) + 1L]] <<- list(task = task, ids = scope)
      workflow_write_hits(workflow_hits(ids = if (task == "megablast") mega_query else scope), output)
    }
  )
  setup$method <- "both"
  do.call(blastn_taxo_assignment, setup)
  expect_equal(searches, list(list(task = "megablast", ids = c("a", "b")), list(task = "blastn", ids = c("a", "b"))))
  setup$method <- "fallback"
  do.call(blastn_taxo_assignment, setup)
  expect_equal(searches[[3]], list(task = "blastn", ids = "b"))
  expect_length(searches, 3L)
  setup$assignment_mode <- "sensitive"
  setup$minCov <- 90
  setup$minSim <- 98
  do.call(blastn_taxo_assignment, setup)
  expect_length(searches, 3L)
  # A changed megablast output changes which queries are retried.
  mega_query <- "b"
  setup$megablast_opts <- "-evalue 1e-10"
  do.call(blastn_taxo_assignment, setup)
  expect_equal(searches[[4]], list(task = "megablast", ids = c("a", "b")))
  expect_equal(searches[[5]], list(task = "blastn", ids = "a"))
  # Only a non-fallback sequence changes: blastn can retain its cached subset.
  writeLines(c(">a", "ACGTACGT", ">b", "CCCCCCCC"), setup$queries)
  do.call(blastn_taxo_assignment, setup)
  expect_length(searches, 6L)
  expect_equal(searches[[6]], list(task = "megablast", ids = c("a", "b")))
  setup$method <- "both"
  do.call(blastn_taxo_assignment, setup)
  expect_length(searches, 7L)
  expect_equal(searches[[7]], list(task = "blastn", ids = c("a", "b")))
})

test_that("fallback interruption and failed blastn searches retain completed megablast", {
  setup <- workflow_setup()
  setup$method <- "fallback"
  calls <- character()
  fail <- TRUE
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      calls <<- c(calls, task)
      if (task == "blastn" && fail) { writeLines("partial", output); stop("Fallback search interrupted") }
      workflow_write_hits(workflow_hits(ids = if (task == "megablast") "asv1" else "asv2"), output)
    }
  )
  expect_error(do.call(blastn_taxo_assignment, setup), "Fallback search interrupted")
  expect_true(file.exists(file.path(setup$output_path, "megablast_output.csv")))
  expect_false(file.exists(file.path(setup$output_path, "blastn_output.csv")))
  fail <- FALSE
  result <- do.call(blastn_taxo_assignment, setup)
  expect_identical(calls, c("megablast", "blastn", "blastn"))
  expect_equal(result$assignment_method, c("megablast", "blastn"))
  expect_equal(result$species, rep("Homo sapiens", 2))
})

test_that("fallback rejects hits outside the selected query scope", {
  setup <- workflow_setup()
  setup$method <- "fallback"
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      workflow_write_hits(workflow_hits(ids = "asv1"), output)
    }
  )
  expect_error(do.call(blastn_taxo_assignment, setup), "outside the requested search scope")
  expect_false(file.exists(file.path(setup$output_path, "blastn_output.csv")))
})

test_that("both pools original raw evidence for conservative and sensitive assignments", {
  setup <- workflow_setup(ids = "asv1")
  setup$method <- "both"
  setup$addExtra <- FALSE
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      hits <- if (task == "megablast") workflow_hits(bitscore = 1000, identity = 99.5) else
        workflow_hits(ids = c("asv1", "asv1"), taxids = c("9", "11"), bitscore = c(995, 990), identity = c(99, 98))
      workflow_write_hits(hits, output)
    }
  )
  conservative <- do.call(blastn_taxo_assignment, setup)
  expect_equal(conservative$family, "Hominidae")
  expect_true(is.na(conservative$genus))
  expect_true(is.na(conservative$species))
  expect_equal(conservative$assignment_method, "megablast")
  expect_equal(conservative$retained_hits, 3)
  setup$assignment_mode <- "sensitive"
  sensitive <- do.call(blastn_taxo_assignment, setup)
  expect_equal(sensitive$genus, "Homo")
  expect_true(is.na(sensitive$species))
  expect_match(readRDS(file.path(setup$output_path, "blastn_taxo_assignment_provenance.rds"))$stages$consensus$analysis$conservative_taxonomy[[1]], "Hominidae;NA;NA$")
  expect_equal(sensitive$assessed_rank, "genus")
  # Conservative after/no semantics also apply once to the combined raw evidence.
  setup$assignment_mode <- "conservative"
  for (masking in c("after", "no")) {
    setup$pident <- masking
    result <- do.call(blastn_taxo_assignment, setup)
    expect_true(is.na(result$genus))
    expect_equal(result$family, "Hominidae")
  }
})

test_that("unverified legacy final-only results cannot stand in for fallback routing", {
  setup <- workflow_setup(ids = "asv1")
  setup$method <- "fallback"
  dir.create(setup$output_path)
  readr::write_csv(data.frame(asv = "asv1", species = "Homo sapiens"), file.path(setup$output_path, "blastn_taxo_assignment.csv"))
  calls <- character()
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      calls <<- c(calls, task)
      workflow_write_hits(workflow_hits(), output)
    }
  )
  result <- do.call(blastn_taxo_assignment, setup)
  expect_identical(calls, "megablast")
  expect_equal(result$assignment_method, "megablast")
  expect_false("assignment_mode" %in% names(result))
})


test_that("pooled representative provenance includes the selected TaxID", {
  setup <- workflow_setup(ids = "asv1")
  setup$method <- "both"
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      # Identical accession/statistics but different TaxIDs still identify
      # different hit records, so support provenance must check the TaxID too.
      workflow_write_hits(workflow_hits(taxids = if (task == "megablast") "9" else "11"), output)
    }
  )
  result <- do.call(blastn_taxo_assignment, setup)
  expect_equal(result$staxid, "11")
  expect_equal(result$assignment_method, "blastn")
  expect_equal(result$family, "Hominidae")
  expect_true(is.na(result$genus))
})
