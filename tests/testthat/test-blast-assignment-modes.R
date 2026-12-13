mode_database <- function(schema = "compact") {
  path <- workflow_database(schema)
  connection <- DBI::dbConnect(RSQLite::SQLite(), path)
  on.exit(DBI::dbDisconnect(connection))
  nodes <- data.frame(id = 16:17, parent = 8L, rank = "species")
  names <- data.frame(id = 16:17, name = c("Homo secundus", "Homo tertius"), scientific = 1L)
  if (schema == "taxizedb") {
    names(nodes)[1:2] <- c("tax_id", "parent_tax_id")
    names(names)[1:2] <- c("tax_id", "name_txt")
    names$scientific <- NULL
    names$name_class <- "scientific name"
  }
  DBI::dbAppendTable(connection, "nodes", nodes)
  DBI::dbAppendTable(connection, "names", names)
  path
}

mode_assign <- function(hits, mode = "sensitive", database = mode_database(), ...) {
  lcaPident(workflow_write_hits(hits), tempfile(), taxonomy_db = database,
            assignment_mode = mode, pident = "before", ...)
}

test_that("sensitive resolves a species conflict while conservative remains the default", {
  hits <- workflow_hits(ids = c("x", "x"), taxids = c("9", "16"), identity = c(99.9, 99.8),
                        bitscore = c(1000, 995), subject = c("A", "B"))
  database <- mode_database()
  default <- lcaPident(workflow_write_hits(hits), tempfile(), taxonomy_db = database, pident = "before")
  conservative <- mode_assign(hits, "conservative", database)
  sensitive <- mode_assign(hits, database = database)
  expect_identical(default, conservative)
  expect_true(is.na(workflow_taxonomy(default)$Species))
  expect_equal(workflow_taxonomy(sensitive)$Species, "Homo sapiens")
  expect_equal(workflow_taxonomy(sensitive)$Genus, "Homo")
  expect_equal(sensitive$conservative_taxonomy, conservative$conservative_taxonomy)
  expect_equal(default$assignment_rule, "lca_conflict")
  expect_equal(sensitive$assignment_rule, "best_hit")
  expect_equal(sensitive$assessed_rank, "species")
  expect_equal(sensitive$best_staxid, "9")
  expect_equal(sensitive$alternative_staxid, "16")
  expect_equal(sensitive$pident_gap, 0.1)
  expect_equal(sensitive$bitscore_gap, 5)
  expect_equal(sensitive$candidate_taxa, 2)
  expect_equal(sensitive$retained_hits, 2)
})

test_that("original broader LCA prevents cascading genus choices into species", {
  hits <- workflow_hits(ids = c("x", "x"), taxids = c("9", "11"), bitscore = c(1000, 995))
  result <- mode_assign(hits)
  taxonomy <- workflow_taxonomy(result)
  expect_equal(taxonomy$Genus, "Homo")
  expect_true(is.na(taxonomy$Species))
  expect_equal(result$assessed_rank, "genus")
  # A kingdom choice cannot unlock phylum/genus/species either.
  hits$staxids <- c("9", "15")
  result <- mode_assign(hits)
  taxonomy <- workflow_taxonomy(result)
  expect_equal(taxonomy$Kingdom, "Metazoa")
  expect_true(all(is.na(taxonomy[, c("Phylum", "Genus", "Species")])))
  expect_equal(result$assessed_rank, "kingdom")
})

test_that("opposing metric winners retain LCA while a single-metric tie can resolve", {
  hits <- workflow_hits(ids = c("x", "x"), taxids = c("9", "16"), subject = c("short", "full"),
                        bitscore = c(800, 1000), identity = c(100, 99.5), coverage = c(80, 100))
  result <- mode_assign(hits)
  expect_true(is.na(workflow_taxonomy(result)$Species))
  expect_equal(workflow_taxonomy(result)$Genus, "Homo")
  expect_equal(result$assignment_rule, "metric_conflict")
  expect_equal(result$alternative_sseqid, "short")
  expect_equal(result$best_sseqid, "full")
  expect_equal(result$pident_gap, -0.5)
  expect_equal(result$bitscore_gap, 200)
  hits$bitscore <- 1000
  result <- mode_assign(hits)
  expect_equal(workflow_taxonomy(result)$Species, "Homo sapiens")
  expect_equal(result$bitscore_gap, 0)
  hits$pident <- 99
  result <- mode_assign(hits)
  expect_true(is.na(workflow_taxonomy(result)$Species))
  expect_equal(result$assignment_rule, "tied")
  expect_equal(result$pident_gap, 0)
  hits$qcovs <- 100
  result <- mode_assign(hits)
  expect_true(is.na(workflow_taxonomy(result)$Species))
  expect_equal(result$assignment_rule, "tied")
})

test_that("thresholds, missing lineages and merged TaxIDs are respected", {
  hits <- workflow_hits(ids = c("x", "x"), taxids = c("9", "16"), identity = c(96.9, 97),
                        bitscore = c(1000, 995), subject = c("below", "at_threshold"))
  result <- mode_assign(hits)
  expect_equal(workflow_taxonomy(result)$Species, "Homo secundus")
  expect_equal(result$best_sseqid, "at_threshold")
  expect_true(is.na(result$alternative_taxon))
  hits$qcovhsp <- c(100, 79.9)
  result <- mode_assign(hits)
  expect_true(is.na(workflow_taxonomy(result)$Species))
  expect_equal(result$assessed_rank, "genus")
  expect_equal(result$retained_hits, 1)
  merged <- mode_assign(workflow_hits(taxids = "9;16"))
  expect_equal(merged$assignment_rule, "tied")
  expect_true(is.na(workflow_taxonomy(merged)$Species))
  expect_equal(merged$candidate_taxa, 2)
  expect_equal(merged$retained_hits, 1)
  unknown <- mode_assign(workflow_hits(ids = c("x", "x"), taxids = c("9999999", "9"),
    bitscore = c(1000, 995), subject = c("unknown", "known")))
  expect_equal(workflow_taxonomy(unknown)$Species, "Homo sapiens")
  expect_equal(unknown$sseqid, "known")
  expect_equal(unknown$best_sseqid, "known")
  # A genuinely missing broader rank remains missing and does not block species.
  database <- mode_database()
  connection <- DBI::dbConnect(RSQLite::SQLite(), database)
  DBI::dbExecute(connection, "UPDATE nodes SET rank='no rank' WHERE id=8")
  DBI::dbDisconnect(connection)
  result <- mode_assign(workflow_hits(taxids = "9"), database = database)
  expect_true(is.na(workflow_taxonomy(result)$Genus))
  expect_equal(workflow_taxonomy(result)$Species, "Homo sapiens")
})

test_that("diagnostics compare the strongest different taxon and survive permutations", {
  hits <- workflow_hits(ids = rep("x", 5), taxids = c("9", "9", "16", "17", "16"),
    bitscore = c(1000, 999, 995, 994, 990), subject = c("a", "a2", "b", "c", "b2"))
  database <- mode_database()
  first <- mode_assign(hits, database = database)
  expect_equal(first$alternative_sseqid, "b")
  expect_equal(first$alternative_taxon, "Homo secundus")
  expect_equal(first$bitscore_gap, 5)
  expect_equal(first$candidate_taxa, 3)
  for (indexes in list(5:1, c(3, 1, 5, 2, 4))) {
    shuffled <- mode_assign(hits[indexes, ], database = database)
    expect_identical(shuffled, first)
  }
  tied <- hits[1:3, ]
  tied$bitscore <- 1000
  a <- mode_assign(tied, database = database)
  b <- mode_assign(tied[3:1, ], database = database)
  expect_identical(a, b)
  expect_true(is.na(workflow_taxonomy(a)$Species))
})

test_that("sensitive requires before masking and enforces rank thresholds", {
  hits <- workflow_hits(identity = 90)
  database <- mode_database()
  file <- workflow_write_hits(hits)
  result <- lcaPident(file, tempfile(), taxonomy_db = database,
                     assignment_mode = "sensitive", pident = "before")
  expect_true(is.na(workflow_taxonomy(result)$Species))
  expect_true(is.na(workflow_taxonomy(result)$Genus))
  conservative <- lcaPident(file, tempfile(), taxonomy_db = database, pident = "before")
  expect_equal(result$conservative_taxonomy, conservative$conservative_taxonomy)
  for (masking in c("after", "no")) {
    expect_error(lcaPident("absent", tempfile(), assignment_mode = "sensitive", pident = masking),
                 'Sensitive mode requires pident = "before"', fixed = TRUE)
    setup <- workflow_setup()
    setup$assignment_mode <- "sensitive"
    setup$pident <- masking
    expect_error(do.call(blastn_taxo_assignment, setup),
                 'Sensitive mode requires pident = "before"', fixed = TRUE)
    expect_false(dir.exists(setup$output_path))
  }
  expect_error(lcaPident(file, tempfile(), taxonomy_db = database, assignment_mode = "sensitive"),
               'Sensitive mode requires pident = "before"', fixed = TRUE)
})

test_that("both database schemas, empty input and rejected hits retain typed diagnostics", {
  hits <- workflow_hits(ids = c("x", "x"), taxids = c("9", "16"), bitscore = c(1000, 995))
  a <- mode_assign(hits, database = mode_database())
  b <- mode_assign(hits, database = mode_database("taxizedb"))
  attr(a, "provenance") <- attr(b, "provenance") <- NULL
  expect_identical(a, b)
  empty <- mode_assign(hits[FALSE, ])
  expect_equal(nrow(empty), 0L)
  for (field in names(biohelper:::.biohelper_assignment_diagnostic_types())) {
    expect_type(empty[[field]], biohelper:::.biohelper_assignment_diagnostic_types()[[field]])
  }
  hits$sscinames <- c("uncultured organism", "environmental sample")
  rejected <- mode_assign(hits)
  expect_equal(rejected$assignment_rule, "no_hits")
  expect_equal(rejected$retained_hits, 0)
  expect_true(is.na(rejected$best_taxon))
})

test_that("workflow persists diagnostics and mode toggling reuses searches", {
  for (method in c("megablast", "blastn", "both")) {
    setup <- workflow_setup()
    setup$method <- method
    setup$taxonomy_db <- mode_database()
    setup$addExtra <- FALSE
    calls <- character()
    testthat::local_mocked_bindings(
      .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
      .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
        calls <<- c(calls, task)
        expect_match(options, "-max_target_seqs 20", fixed = TRUE)
        workflow_write_hits(workflow_hits(ids = c("asv1", "asv1"), taxids = c("9", "16"),
          bitscore = c(1000, 995), subject = c("A", "B")), output)
      }
    )
    conservative <- do.call(blastn_taxo_assignment, setup)
    expect_true(all(is.na(conservative$species)))
    setup$assignment_mode <- "sensitive"
    sensitive <- do.call(blastn_taxo_assignment, setup)
    expect_equal(sensitive$species, c("Homo sapiens", NA_character_))
    expect_false("assignment_mode" %in% names(sensitive))
    expect_equal(sensitive$assignment_rule, c("best_hit", "no_hits"))
    expect_equal(sensitive$alternative_sseqid, c("B", NA_character_))
    expect_match(readRDS(file.path(setup$output_path, "blastn_taxo_assignment_provenance.rds"))$stages$consensus$analysis$conservative_taxonomy[[1]], "Homo;NA$")
    expect_equal(sensitive$bitscore_gap[[1]], 5)
    expect_identical(do.call(blastn_taxo_assignment, setup), sensitive)
    expect_identical(biohelper:::.biohelper_read_assignment_csv(
      file.path(setup$output_path, "blastn_taxo_assignment.csv")), sensitive)
    setup$assignment_mode <- "conservative"
    expect_identical(do.call(blastn_taxo_assignment, setup), conservative)
    expect_equal(calls, if (method == "both") c("megablast", "blastn") else method)
    provenance <- readRDS(file.path(setup$output_path, "blastn_taxo_assignment_provenance.rds"))
    expect_equal(provenance$parameters$assignment_mode, "conservative")
  }
})

test_that("pooled sensitive evidence prevents cross-method cascading and resolves best-hit conflicts", {
  setup <- workflow_setup(ids = "asv1")
  setup$taxonomy_db <- mode_database()
  setup$assignment_mode <- "sensitive"
  setup$addExtra <- FALSE
  scenario <- "genus"
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      hits <- if (task == "megablast") workflow_hits(taxids = "9", bitscore = 1000, subject = "A") else if (scenario == "genus") {
        # This method's sensitive genus agrees with megablast, but its original
        # evidence conflicts at genus and must still veto a pooled species call.
        workflow_hits(ids = c("asv1", "asv1"), taxids = c("9", "11"), bitscore = c(995, 990), subject = c("A2", "B"))
      } else workflow_hits(taxids = "16", bitscore = 995, subject = "B")
      workflow_write_hits(hits, output)
    }
  )
  genus <- do.call(blastn_taxo_assignment, setup)
  expect_equal(genus$genus, "Homo")
  expect_true(is.na(genus$species))
  expect_equal(genus$assessed_rank, "genus")
  expect_equal(genus$retained_hits, 3)
  scenario <- "species"
  setup$output_path <- tempfile()
  species <- do.call(blastn_taxo_assignment, setup)
  expect_equal(species$species, "Homo sapiens")
  expect_equal(species$alternative_taxon, "Homo secundus")
  expect_equal(species$assignment_method, "megablast")
  expect_equal(species$assignment_rule, "best_hit")
})

test_that("old hit limits remain explicit and additional competing hits count", {
  setup <- workflow_setup(ids = "asv1")
  setup$taxonomy_db <- mode_database()
  setup$megablast_opts <- "-max_target_seqs 5"
  setup$blastn_opts <- "-max_target_seqs 5"
  setup$addExtra <- FALSE
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      taxa <- if (grepl("-max_target_seqs 5$", options)) rep("9", 5) else c(rep("9", 5), "16")
      workflow_write_hits(workflow_hits(ids = rep("asv1", length(taxa)), taxids = taxa,
        subject = paste0("r", seq_along(taxa))), output)
    }
  )
  five <- do.call(blastn_taxo_assignment, setup)
  expect_equal(five$species, "Homo sapiens")
  setup$megablast_opts <- setup$blastn_opts <- "-max_target_seqs 20"
  more <- do.call(blastn_taxo_assignment, setup)
  expect_true(is.na(more$species))
  expect_equal(more$alternative_taxon, "Homo secundus")
})

test_that("invalid modes fail early and legacy finals cannot masquerade as sensitive evidence", {
  setup <- workflow_setup(ids = "asv1")
  setup$assignment_mode <- "invalid"
  expect_error(do.call(blastn_taxo_assignment, setup), "arg.*should be")
  expect_false(dir.exists(setup$output_path))
  expect_error(lcaPident("absent", "absent", assignment_mode = "invalid"), "arg.*should be")
  dir.create(setup$output_path)
  readr::write_csv(data.frame(asv = "asv1", genus = "Homo", species = "Homo sapiens"),
    file.path(setup$output_path, "blastn_taxo_assignment.csv"))
  setup$assignment_mode <- "sensitive"
  calls <- 0L
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      calls <<- calls + 1L
      workflow_write_hits(workflow_hits(), output)
    }
  )
  result <- do.call(blastn_taxo_assignment, setup)
  expect_equal(calls, 2L)
  expect_false("assignment_mode" %in% names(result))
  expect_equal(result$staxid, "9")
})

test_that("normalisation preserves diagnostics and never looks up their taxon labels", {
  database <- ncbi_prunella_database()
  input <- data.frame(asv = "x", a = "Viridiplantae", b = "Prunella", assignment_mode = "sensitive",
    conservative_taxonomy = "conflicting;names;not;taxonomy", best_taxon = "Passeroidea",
    alternative_taxon = "Eukaryota", staxid = "99999", best_bitscore = 200, pident_gap = -0.5)
  result <- suppressWarnings(taxo_normalisation(input, database, addExtra = FALSE))
  expect_equal(result$family, "Lamiaceae")
  for (field in setdiff(names(input), c("asv", "a", "b"))) expect_identical(result[[field]], input[[field]])
})


test_that("a domain conflict is never resolved without a rank identity threshold", {
  database <- mode_database()
  connection <- DBI::dbConnect(RSQLite::SQLite(), database)
  DBI::dbAppendTable(connection, "nodes", data.frame(id = 18L, parent = 1L, rank = "domain"))
  DBI::dbAppendTable(connection, "names", data.frame(id = 18L, name = "Bacteria", scientific = 1L))
  DBI::dbDisconnect(connection)
  result <- mode_assign(workflow_hits(ids = c("x", "x"), taxids = c("9", "18"), bitscore = c(1000, 995)), database = database)
  expect_equal(result$assessed_rank, "domain")
  expect_equal(result$assignment_rule, "lca_conflict")
  expect_true(all(is.na(workflow_taxonomy(result)[, biohelper:::.biohelper_taxonomy_output_ranks()])))
})


test_that("outdated processed tables are rebuilt from retained raw evidence", {
  setup <- workflow_setup(ids = "asv1")
  setup$method <- "megablast"
  calls <- 0L
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      calls <<- calls + 1L
      workflow_write_hits(workflow_hits(), output)
    }
  )
  original <- do.call(blastn_taxo_assignment, setup)
  path <- file.path(setup$output_path, "megablast_output_processed.csv")
  old <- biohelper:::.biohelper_read_assignment_csv(path, processed = TRUE)
  old <- old[, !names(old) %in% names(biohelper:::.biohelper_assignment_diagnostic_types())]
  readr::write_csv(old, path)
  unlink(file.path(setup$output_path, ".biohelper/stages/megablast_taxonomy.rds"))
  expect_identical(do.call(blastn_taxo_assignment, setup), original)
  expect_equal(calls, 1L)
  processed <- biohelper:::.biohelper_read_assignment_csv(path, processed = TRUE)
  expect_equal(processed$assignment_mode, "conservative")
})


test_that("assignment method identifies the eligible candidate rather than an unrelated hit", {
  setup <- workflow_setup(ids = "asv1")
  setup$taxonomy_db <- mode_database()
  setup$assignment_mode <- "sensitive"
  setup$addExtra <- FALSE
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      hits <- if (task == "megablast") {
        workflow_hits(ids = c("asv1", "asv1"), taxids = c("999999", "16"), bitscore = c(1200, 995),
          subject = c("unknown", "B"), evalue = 0)
      } else workflow_hits(taxids = "9", bitscore = 1000, subject = "A", evalue = 1e-30)
      workflow_write_hits(hits, output)
    }
  )
  result <- do.call(blastn_taxo_assignment, setup)
  expect_equal(result$species, "Homo sapiens")
  expect_false("best_sseqid" %in% names(result))
  expect_equal(result$sseqid, "A")
  expect_equal(result$assignment_method, "blastn")
  expect_false("support_method" %in% names(result))
})


test_that("coverage differences cannot resolve tied species in either search configuration", {
  setup <- workflow_setup(ids = "asv1")
  setup$taxonomy_db <- mode_database()
  setup$assignment_mode <- "sensitive"
  setup$addExtra <- FALSE
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST 1"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      workflow_write_hits(workflow_hits(ids = c("asv1", "asv1"), taxids = c("9", "16"),
        bitscore = 1000, identity = 99, coverage = c(80, 100), subject = c("A", "B")), output)
    }
  )
  for (method in c("megablast", "blastn", "both")) {
    setup$method <- method
    setup$output_path <- tempfile()
    result <- do.call(blastn_taxo_assignment, setup)
    expect_true(is.na(result$species))
    expect_equal(result$genus, "Homo")
    expect_equal(result$assignment_rule, "tied")
    expect_equal(result$qcovhsp, 80)
    expect_equal(result$alternative_qcovs, 100)
  }
  # Repeated records of the same taxon keep reproducible diagnostics even when
  # their coverage differs, without using it to decide between taxa.
  hits <- workflow_hits(ids = c("x", "x", "x"), taxids = c("9", "9", "16"),
    bitscore = 1000, identity = 99, coverage = c(80, 90, 100), subject = c("A", "A", "B"))
  a <- mode_assign(hits, database = setup$taxonomy_db)
  b <- mode_assign(hits[3:1, ], database = setup$taxonomy_db)
  expect_identical(a, b)
})


test_that("metric conflicts show the actual opposing identity-first winner", {
  database <- mode_database()
  hits <- workflow_hits(ids = rep("x", 3), taxids = c("9", "16", "17"),
    identity = c(98, 98.5, 99), bitscore = c(1000, 995, 990), subject = c("score", "runner_up", "identity"))
  result <- mode_assign(hits, database = database)
  expect_equal(result$assignment_rule, "metric_conflict")
  expect_true(is.na(workflow_taxonomy(result)$Species))
  expect_equal(result$best_taxon, "Homo sapiens")
  expect_equal(result$alternative_taxon, "Homo tertius")
  expect_equal(result$alternative_sseqid, "identity")
  expect_equal(result$pident_gap, -1)
  expect_equal(result$bitscore_gap, 10)
  expect_equal(result$candidate_taxa, 3)
  for (indexes in list(3:1, c(2, 1, 3))) {
    expect_identical(mode_assign(hits[indexes, ], database = database), result)
  }
  conservative <- mode_assign(hits, "conservative", database)
  expect_equal(conservative$assignment_rule, "lca_conflict")
  expect_equal(conservative$alternative_sseqid, "runner_up")
  expect_equal(conservative$bitscore_gap, 5)
})

test_that("agreement compares taxa across references and ignores weaker ordering", {
  database <- mode_database()
  same_taxon <- workflow_hits(ids = rep("x", 3), taxids = c("9", "9", "16"),
    identity = c(99.9, 99, 99.5), bitscore = c(800, 1000, 900),
    subject = c("identity_leader", "score_leader", "competitor"))
  result <- mode_assign(same_taxon, database = database)
  expect_equal(result$assignment_rule, "best_hit")
  expect_equal(workflow_taxonomy(result)$Species, "Homo sapiens")
  expect_equal(result$best_sseqid, "score_leader")
  expect_equal(result$pident_gap, -0.5)
  expect_identical(mode_assign(same_taxon[3:1, ], database = database), result)

  weaker <- workflow_hits(ids = rep("x", 3), taxids = c("9", "16", "17"),
    identity = c(100, 99.5, 99), bitscore = c(1000, 800, 900))
  result <- mode_assign(weaker, database = database)
  expect_equal(result$assignment_rule, "best_hit")
  expect_equal(workflow_taxonomy(result)$Species, "Homo sapiens")
  expect_equal(result$alternative_taxon, "Homo tertius")

  for (identity in list(c(99, 99), c(99, 98))) {
    hits <- workflow_hits(ids = c("x", "x"), taxids = c("9", "16"),
      identity = identity, bitscore = if (identity[1] == identity[2]) c(1000, 990) else c(1000, 1000))
    expect_equal(mode_assign(hits, database = database)$assignment_rule, "best_hit")
  }
})

test_that("a tie in either complete ranking vetoes sensitive assignment", {
  database <- mode_database()
  hits <- workflow_hits(ids = rep("x", 3), taxids = c("9", "16", "17"),
    identity = c(98, 99, 99), bitscore = c(1000, 990, 990))
  result <- mode_assign(hits, database = database)
  expect_equal(result$assignment_rule, "tied")
  expect_true(is.na(workflow_taxonomy(result)$Species))
  expect_equal(result$conservative_taxonomy, mode_assign(hits, "conservative", database)$conservative_taxonomy)
  expect_identical(mode_assign(hits[3:1, ], database = database), result)
})

test_that("metric disagreement is assessed at the first conflict without cascading", {
  hits <- workflow_hits(ids = c("x", "x"), taxids = c("9", "11"),
    identity = c(99, 98), bitscore = c(990, 1000))
  result <- mode_assign(hits)
  expect_equal(result$assessed_rank, "genus")
  expect_equal(result$assignment_rule, "metric_conflict")
  tax <- workflow_taxonomy(result)
  expect_equal(tax$Family, "Hominidae")
  expect_true(is.na(tax$Genus))
  expect_true(is.na(tax$Species))
  hits$pident <- c(99, 96.9)
  hits$staxids <- c("9", "16")
  result <- mode_assign(hits)
  expect_equal(result$assignment_rule, "lca_agreement")
  expect_equal(workflow_taxonomy(result)$Species, "Homo sapiens")
})

test_that("workflow and direct pooling agree on metric conflicts and reuse searches", {
  setup <- workflow_setup(ids = "asv1")
  setup$taxonomy_db <- mode_database()
  setup$assignment_mode <- "sensitive"
  setup$addExtra <- FALSE
  calls <- character()
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      calls <<- c(calls, task)
      workflow_write_hits(workflow_hits(taxids = if (task == "megablast") "9" else "16",
        identity = if (task == "megablast") 98 else 99,
        bitscore = if (task == "megablast") 1000 else 990, subject = task), output)
    }
  )
  workflow <- do.call(blastn_taxo_assignment, setup)
  expect_equal(workflow$assignment_rule, "metric_conflict")
  expect_true(is.na(workflow$species))
  direct <- lcaPident(megablast_file = file.path(setup$output_path,"megablast_output.csv"),
    blastn_file = file.path(setup$output_path,"blastn_output.csv"), output_file = tempfile(),
    taxonomy_db = setup$taxonomy_db, pident = "before", assignment_mode = "sensitive")
  attr(direct,"provenance") <- NULL
  expect_identical(direct, workflow)
  # Simulate an old ranking policy in taxonomy-stage signatures: only those
  # stages and the dependent consensus must rebuild; raw searches are reused.
  for (method in c("megablast", "blastn")) {
    path <- file.path(setup$output_path,".biohelper/stages",paste0(method,"_taxonomy.rds"))
    record <- readRDS(path)
    record$signature$schema <- "lca_assignment_v4"
    record$key <- biohelper:::.biohelper_object_hash(record$signature)
    saveRDS(record,path)
  }
  expect_identical(do.call(blastn_taxo_assignment, setup), workflow)
  expect_identical(calls, c("megablast","blastn"))
})


test_that("sensitive legacy processed files cannot bypass the agreement rule", {
  setup <- workflow_setup(ids = "asv1")
  setup$method <- "megablast"
  setup$taxonomy_db <- mode_database()
  setup$assignment_mode <- "sensitive"
  setup$addExtra <- FALSE
  calls <- 0L
  testthat::local_mocked_bindings(
    .biohelper_blast_executable = function(path) list(path = path, version = "mock BLAST"),
    .biohelper_run_assignment_search = function(executable, queries, db, task, options, nthreads, output, log) {
      calls <<- calls + 1L
      workflow_write_hits(workflow_hits(ids = c("asv1", "asv1"), taxids = c("9", "16"),
        identity = c(98, 99), bitscore = c(1000, 990), subject = c("score", "identity")), output)
    }
  )
  expected <- do.call(blastn_taxo_assignment, setup)
  path <- file.path(setup$output_path,"megablast_output_processed.csv")
  old <- biohelper:::.biohelper_read_assignment_csv(path, processed = TRUE)
  old$taxonomy <- mode_assign(workflow_hits(), database = setup$taxonomy_db)$taxonomy
  old$assignment_rule <- "best_hit"
  readr::write_csv(old,path)
  unlink(file.path(setup$output_path,".biohelper/stages/megablast_taxonomy.rds"))
  rebuilt <- do.call(blastn_taxo_assignment, setup)
  expect_identical(rebuilt,expected)
  expect_equal(rebuilt$assignment_rule,"metric_conflict")
  expect_true(is.na(rebuilt$species))
  expect_equal(calls,1L)
  expect_equal(biohelper:::.biohelper_read_assignment_csv(path,processed=TRUE)$assignment_rule,"metric_conflict")
})
