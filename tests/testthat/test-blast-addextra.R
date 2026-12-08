blast_extra_setup <- function(schema = "compact", method = "both") {
  setup <- workflow_setup(c("proto", "arch", "fungi", "green", "animal", "missing"))
  connection <- DBI::dbConnect(RSQLite::SQLite(), setup$taxonomy_db)
  on.exit(DBI::dbDisconnect(connection))
  nodes <- data.frame(id = 16:25, parent = c(2, 16, 17, 18, 2, 20, 21, 2, 23, 24),
    rank = c("clade", "phylum", "genus", "species", "phylum", "genus", "species",
             "clade", "genus", "species"))
  names <- data.frame(id = 16:25,
    name = c("Haptista", "Haptophyta", "Prymnesium", "Prymnesium parvum",
             "Glaucophyta", "Cyanophora", "Cyanophora paradoxa", "Aphelidea",
             "Aphelidium", "Aphelidium insulamus"), scientific = 1L)
  DBI::dbWriteTable(connection, "nodes", nodes, append = TRUE)
  DBI::dbWriteTable(connection, "names", names, append = TRUE)
  if (schema == "taxizedb") {
    nodes <- DBI::dbReadTable(connection, "nodes")
    names <- DBI::dbReadTable(connection, "names")
    names(nodes)[1:2] <- c("tax_id", "parent_tax_id")
    names(names)[1:2] <- c("tax_id", "name_txt")
    names$scientific <- NULL
    names$name_class <- "scientific name"
    DBI::dbWriteTable(connection, "nodes", nodes, overwrite = TRUE)
    DBI::dbWriteTable(connection, "names", names, overwrite = TRUE)
  }
  setup$method <- method
  setup
}

blast_extra_hits <- function() {
  workflow_hits(ids = c("proto", "arch", "fungi", "green", "animal"),
    taxids = c("19", "22", "25", "15", "9"), subject = c("p", "r", "f", "g", "a"))
}

test_that("BLAST addExtra fills the final CSV and table for every search method", {
  original_stage <- biohelper:::.biohelper_stage
  for (method in c("megablast", "blastn", "both")) {
    setup <- blast_extra_setup(method = method)
    searches <- character()
    completed <- character()
    testthat::local_mocked_bindings(
      .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
      .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
        searches <<- c(searches, task)
        workflow_write_hits(blast_extra_hits(), output)
      },
      .biohelper_stage = function(name, ...) {
        stage <- original_stage(name, ...)
        if (stage$status == "completed") completed <<- c(completed, name)
        stage
      }
    )
    setup$addExtra <- FALSE
    direct <- do.call(blastn_taxo_assignment, setup)
    setup$addExtra <- TRUE
    completed <- character()
    extra <- do.call(blastn_taxo_assignment, setup)
    expect_identical(completed, "consensus")
    expect_identical(extra$kingdom, c("Metazoa", "Archaeplastida (excl. Viridiplantae)",
      "Fungi", "Viridiplantae", NA_character_, "Protozoa"))
    expect_identical(extra[, names(extra) != "kingdom"], direct[, names(direct) != "kingdom"])
    saved <- as.data.frame(readr::read_csv(file.path(setup$output_path, "blastn_taxo_assignment.csv"),
      show_col_types = FALSE))
    expect_equal(saved, extra)
    provenance <- readRDS(file.path(setup$output_path, "blastn_taxo_assignment_provenance.rds"))
    expect_true(provenance$output_options$addExtra)
    expect_false("addExtra" %in% names(provenance$parameters))
    path <- file.path(setup$output_path, paste0(if (method == "blastn") "blastn" else "megablast", "_output_processed.csv"))
    lca <- workflow_taxonomy(readr::read_csv(path, show_col_types = FALSE))
    expect_true(is.na(lca$Kingdom[lca$ASV == "proto"]))
    setup$addExtra <- FALSE
    completed <- character()
    restored <- do.call(blastn_taxo_assignment, setup)
    expect_identical(restored, direct)
    expect_identical(completed, "consensus")
    setup$addExtra <- TRUE
    expect_identical(do.call(blastn_taxo_assignment, setup), extra)
    expect_identical(do.call(blastn_taxo_assignment, setup), extra)
    expect_identical(searches, if (method == "both") c("megablast", "blastn") else method)
  }
})

test_that("BLAST kingdom expansion agrees with shared rules for both database schemas", {
  compact <- blast_extra_setup()
  input <- data.frame(asv = c("p", "r", "f", "g", "n"), kingdom = NA_character_,
    genus = c("Prymnesium", "Cyanophora", "Aphelidium", "PlantGenus", NA),
    pident = c(99, 98, 97, 100, NA_real_))
  expected <- extra_taxo_assignment(input, compact$taxonomy_db)
  for (schema in c("compact", "taxizedb")) {
    setup <- blast_extra_setup(schema)
    checksum <- tools::md5sum(setup$taxonomy_db)
    database <- biohelper:::.biohelper_prepare_lca_db(FALSE, setup$taxonomy_db)
    result <- biohelper:::.biohelper_blast_extra_kingdoms(input, database)
    expect_identical(result, expected)
    expect_identical(tools::md5sum(setup$taxonomy_db), checksum)
  }
  setup <- blast_extra_setup("taxizedb", method = "megablast")
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      workflow_write_hits(blast_extra_hits(), output)
    }
  )
  result <- do.call(blastn_taxo_assignment, setup)
  expect_identical(result$kingdom, c("Metazoa", "Archaeplastida (excl. Viridiplantae)",
    "Fungi", "Viridiplantae", NA_character_, "Protozoa"))
})

test_that("extra groups use retained consensus names, not rejected or conflicting hits", {
  setup <- blast_extra_setup()
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      hits <- blast_extra_hits()
      hits$pident <- 70
      workflow_write_hits(hits, output)
    }
  )
  result <- do.call(blastn_taxo_assignment, setup)
  expect_true(all(is.na(result$kingdom)))
  setup <- blast_extra_setup()
  testthat::local_mocked_bindings(
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      hits <- workflow_hits(ids = "proto", taxids = if (task == "megablast") "19" else "22")
      workflow_write_hits(hits, output)
    }
  )
  result <- do.call(blastn_taxo_assignment, setup)
  expect_true(is.na(result$kingdom[result$asv == "proto"]))
  expect_true(is.na(result$phylum[result$asv == "proto"]))
  expect_identical(result$assignment_method[result$asv == "proto"], "consensus")
})

test_that("legacy final-only results support reversible addExtra without BLAST", {
  setup <- blast_extra_setup()
  dir.create(setup$output_path)
  source <- file.path(setup$output_path, "blastn_taxo_assingment.csv")
  readr::write_csv(data.frame(asv = "proto", domain = "Eukaryota", phylum = "Haptophyta"), source)
  checksum <- tools::md5sum(source)
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(...) stop("No BLAST executable needed for final-only adoption"),
    .biohelper_run_assignment_search = function(...) stop("No search should run")
  )
  expect_warning(extra <- do.call(blastn_taxo_assignment, setup), "Original parameters")
  expect_identical(extra$kingdom[extra$asv == "proto"], "Protozoa")
  expect_identical(do.call(blastn_taxo_assignment, setup), extra)
  setup$addExtra <- FALSE
  expect_warning(direct <- do.call(blastn_taxo_assignment, setup), "Original parameters")
  expect_true(all(is.na(direct$kingdom)))
  setup$addExtra <- TRUE
  expect_warning(restored <- do.call(blastn_taxo_assignment, setup), "Original parameters")
  expect_identical(restored, extra)
  expect_identical(tools::md5sum(source), checksum)
  metadata <- readRDS(file.path(setup$output_path, ".biohelper/stages/consensus.rds"))
  expect_true(file.exists(metadata$base_output$path))
  writeLines("corrupt", metadata$base_output$path)
  setup$addExtra <- FALSE
  expect_error(do.call(blastn_taxo_assignment, setup), "preserved legacy base table")
})

test_that("invalid addExtra flags fail early and FALSE bypasses kingdom expansion", {
  setup <- blast_extra_setup()
  for (flag in list(NA, "TRUE", 1, c(TRUE, FALSE), NULL)) {
    setup["addExtra"] <- list(flag)
    expect_error(do.call(blastn_taxo_assignment, setup), "`addExtra` must be TRUE or FALSE", fixed = TRUE)
  }
  expect_false(dir.exists(setup$output_path))
  setup$addExtra <- FALSE
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      workflow_write_hits(blast_extra_hits(), output)
    },
    .biohelper_blast_extra_kingdoms = function(...) stop("Expansion should be disabled")
  )
  result <- do.call(blastn_taxo_assignment, setup)
  expect_true(is.na(result$kingdom[result$asv == "proto"]))
})

test_that("previously adopted legacy checkpoints gain a reversible original table", {
  setup <- blast_extra_setup()
  setup$addExtra <- FALSE
  dir.create(setup$output_path)
  source <- file.path(setup$output_path, "blastn_taxo_assignment.csv")
  readr::write_csv(data.frame(asv = "proto", domain = "Eukaryota", phylum = "Haptophyta"), source)
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(...) stop("No BLAST should be needed")
  )
  expect_warning(direct <- do.call(blastn_taxo_assignment, setup), "Original parameters")
  metadata_path <- file.path(setup$output_path, ".biohelper/stages/consensus.rds")
  metadata <- readRDS(metadata_path)
  unlink(metadata$base_output$path)
  metadata$base_output <- NULL
  metadata$signature$output_options <- NULL
  metadata$key <- biohelper:::.biohelper_object_hash(metadata$signature)
  saveRDS(metadata, metadata_path)
  setup$addExtra <- TRUE
  expect_warning(extra <- do.call(blastn_taxo_assignment, setup), "Original parameters")
  expect_identical(extra$kingdom[extra$asv == "proto"], "Protozoa")
  setup$addExtra <- FALSE
  expect_warning(restored <- do.call(blastn_taxo_assignment, setup), "Original parameters")
  expect_identical(restored, direct)
})

test_that("empty and entirely unassigned results require no extra database lookup", {
  input <- data.frame(asv = "missing", kingdom = NA_character_, phylum = NA_character_,
    species = NA_character_, pident = NA_real_)
  expect_identical(biohelper:::.biohelper_blast_extra_kingdoms(input, taxonomy_db = "absent.sql"), input)
  expect_identical(biohelper:::.biohelper_blast_extra_kingdoms(input[0, ], taxonomy_db = "absent.sql"), input[0, ])
})
