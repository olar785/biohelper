test_that("standalone lcaPident writes the renamed diagnostic fields and rules", {
  database <- workflow_database()
  hits <- rbind(
    workflow_hits(ids = "agreement"),
    workflow_hits(ids = "below_species", identity = 96.5),
    workflow_hits(ids = c("conflict", "conflict"), taxids = c("9", "11"),
      identity = c(99, 98), bitscore = c(200, 190)),
    workflow_hits(ids = "rejected", coverage = 20),
    workflow_hits(ids = "unknown", taxids = "9999999")
  )
  path <- tempfile(fileext = ".csv")
  result <- lcaPident(workflow_write_hits(hits), path, taxonomy_db = database, pident = "before")
  row <- function(id) result[result$ASVs == id, , drop = FALSE]
  expect_equal(row("agreement")$assignment_rule, "lca_agreement")
  expect_equal(row("below_species")$assignment_rule, "lca_agreement")
  expect_equal(row("below_species")$assessed_rank, "genus")
  expect_equal(row("conflict")$assignment_rule, "lca_conflict")
  expect_equal(row("conflict")$retained_hits, 2)
  expect_equal(row("rejected")$assignment_rule, "no_hits")
  expect_equal(row("rejected")$retained_hits, 0)
  expect_equal(row("unknown")$assignment_rule, "unresolved")
  expect_equal(row("unknown")$retained_hits, 1)
  expect_equal(row("unknown")$candidate_taxa, 0)
  expect_false(any(c("support_method", "qualifying_hits") %in% names(result)))
  expect_false(any(result$assignment_rule == "lca", na.rm = TRUE))
  saved <- biohelper:::.biohelper_read_assignment_csv(path, processed = TRUE)
  expect_equal(saved$retained_hits, result$retained_hits)
  expect_equal(saved$assignment_rule, result$assignment_rule)
})

test_that("every workflow method and assignment mode writes one method column", {
  for (method in c("fallback", "megablast", "blastn", "both")) {
    setup <- workflow_setup(ids = c("asv1", "asv2", "asv3"))
    setup$method <- method
    setup$addExtra <- FALSE
    testthat::local_mocked_bindings(
      .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
      .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
        ids <- biohelper:::.biohelper_query_ids(queries)
        if (task == "megablast") ids <- intersect(ids, c("asv1", "asv2"))
        taxa <- if (task == "megablast") ifelse(ids == "asv2", "9;11", "9") else ifelse(ids == "asv3", "9", "11")
        workflow_write_hits(workflow_hits(ids = ids, taxids = taxa,
          bitscore = if (task == "megablast") 200 else 190, subject = task), output)
      }
    )
    for (mode in c("conservative", "sensitive")) {
      setup$assignment_mode <- mode
      result <- do.call(blastn_taxo_assignment, setup)
      expect_equal(ncol(result), 31L)
      expect_false(any(c("support_method", "qualifying_hits") %in% names(result)))
      expect_true(all(is.na(result$assignment_method) | result$assignment_method %in% c("megablast", "blastn")))
      expect_false(any(result$assignment_rule == "lca", na.rm = TRUE))
      expect_identical(biohelper:::.biohelper_read_assignment_csv(
        file.path(setup$output_path, "blastn_taxo_assignment.csv")), result)
      methods <- if (method %in% c("both", "fallback")) c("megablast", "blastn") else method
      for (search in methods) {
        processed <- biohelper:::.biohelper_read_assignment_csv(
          file.path(setup$output_path, paste0(search, "_output_processed.csv")), processed = TRUE)
        expect_true("retained_hits" %in% names(processed))
        expect_false("qualifying_hits" %in% names(processed))
        expect_false(any(processed$assignment_rule == "lca", na.rm = TRUE))
      }
    }
  }
})

test_that("legacy final formatting recovers the representative source and diagnostic names", {
  old <- data.frame(asv = "a", genus = "Homo", species = "Homo sapiens", pident = 99,
    qcovs = 100, evalue = 1e-30, bitscore = 200, sseqid = "ref", staxid = "9",
    assignment_method = "consensus", support_method = "blastn", qualifying_hits = 3,
    assignment_rule = factor("lca"))
  original <- old
  converted <- biohelper:::.biohelper_format_blastn_taxo_assignment_output(old)
  expect_equal(converted$assignment_method, "blastn")
  expect_equal(converted$retained_hits, 3)
  expect_equal(converted$assignment_rule, "lca_agreement")
  expect_false(any(c("support_method", "qualifying_hits") %in% names(converted)))
  expect_identical(old, original)
  old$support_method <- NULL
  unknown <- biohelper:::.biohelper_format_blastn_taxo_assignment_output(old)
  expect_true(is.na(unknown$assignment_method))
  # A former best-hit source must not override the known alignment source.
  old$assignment_method <- "megablast"
  old$support_method <- "blastn"
  expect_equal(biohelper:::.biohelper_format_blastn_taxo_assignment_output(old)$assignment_method, "blastn")
  path <- tempfile(fileext = ".csv")
  converted$assignment_method <- "consensus"
  readr::write_csv(converted, path)
  expect_error(biohelper:::.biohelper_read_assignment_csv(path), "assignment_method must be")
  converted$assignment_method <- "blastn"
  converted$assignment_rule <- "lca"
  readr::write_csv(converted, path)
  expect_error(biohelper:::.biohelper_read_assignment_csv(path), "outdated assignment_rule")
})

test_that("previously adopted final-only checkpoints migrate without BLAST", {
  setup <- workflow_setup(ids = "asv1")
  setup$method <- "megablast"
  setup$addExtra <- FALSE
  dir.create(setup$output_path)
  file <- file.path(setup$output_path, "blastn_taxo_assignment.csv")
  readr::write_csv(data.frame(asv = "asv1", genus = "Homo", species = "Homo sapiens",
    pident = 99, qcovs = 100, evalue = 1e-30, bitscore = 200, sseqid = "ref", staxid = "9",
    assignment_method = "consensus", support_method = "blastn", qualifying_hits = 2,
    assignment_rule = "lca"), file)
  testthat::local_mocked_bindings(.biohelper_blast_executable = function(...) stop("No BLAST should be required"))
  expect_warning(current <- do.call(blastn_taxo_assignment, setup), "Original parameters")
  record_file <- file.path(setup$output_path, ".biohelper/stages/consensus.rds")
  record <- readRDS(record_file)
  old <- current
  old$support_method <- old$assignment_method
  old$assignment_method <- "consensus"
  old$qualifying_hits <- old$retained_hits
  old$retained_hits <- NULL
  old$assignment_rule <- "lca"
  readr::write_csv(old, record$base_output$path)
  readr::write_csv(old, file)
  record$signature$output_schema <- NULL
  record$key <- biohelper:::.biohelper_object_hash(record$signature)
  record$base_output <- biohelper:::.biohelper_file_fingerprint(record$base_output$path)
  record$output <- biohelper:::.biohelper_file_fingerprint(file)
  saveRDS(record, record_file)
  expect_warning(migrated <- do.call(blastn_taxo_assignment, setup), "Original parameters")
  expect_identical(migrated, current)
  expect_identical(do.call(blastn_taxo_assignment, setup), current)
  expect_equal(migrated$assignment_method, "blastn")
  expect_equal(migrated$assignment_rule, "lca_agreement")
  expect_equal(migrated$retained_hits, 2)
})

test_that("old processed labels are rebuilt while raw search checkpoints are reused", {
  setup <- workflow_setup()
  calls <- character()
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      calls <<- c(calls, task)
      workflow_write_hits(workflow_hits(), output)
    }
  )
  current <- do.call(blastn_taxo_assignment, setup)
  path <- file.path(setup$output_path, "megablast_output_processed.csv")
  old <- biohelper:::.biohelper_read_assignment_csv(path, processed = TRUE)
  old$qualifying_hits <- old$retained_hits
  old$retained_hits <- NULL
  old$assignment_rule <- "lca"
  readr::write_csv(old, path)
  unlink(file.path(setup$output_path, ".biohelper/stages/megablast_taxonomy.rds"))
  expect_identical(do.call(blastn_taxo_assignment, setup), current)
  expect_identical(calls, c("megablast", "blastn"))
  rebuilt <- biohelper:::.biohelper_read_assignment_csv(path, processed = TRUE)
  expect_equal(rebuilt$assignment_rule, "lca_agreement")
  expect_equal(rebuilt$retained_hits, 1)
})
