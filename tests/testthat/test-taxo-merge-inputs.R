test_that("row-named SILVA inputs keep repeated taxonomy values as separate ASVs", {
  ids <- c("00000000000000000000000000000001", "00000000000000000000000000000002")
  silva <- data.frame(Kingdom = c("Bacteria", "Bacteria"), Phylum = c("Pseudomonadota", "Pseudomonadota"),
    row.names = ids)
  original <- silva
  observed <- NULL
  testthat::local_mocked_bindings(taxo_normalisation = function(obj, ...) {
    observed <<- obj
    obj
  })
  output <- taxo_merge(list(silva = silva), "unused", ranks = c("Kingdom", "Phylum"))
  expect_equal(output$feature_id, ids)
  expect_equal(output$kingdom, rep("Bacteria", 2L))
  expect_equal(output$phylum, rep("Pseudomonadota", 2L))
  expect_named(observed, c("feature_id", "kingdom", "phylum"))
  expect_identical(silva, original)
})

test_that("mixed row-named matrices and tables match explicit IDs in either normalisation mode", {
  database <- ncbi_prunella_database()
  ids <- c("bird", "plant")
  taxonomy <- data.frame(Kingdom = c("Metazoa", "Viridiplantae"),
    Genus = c("Prunella", "Prunella"), row.names = ids)
  explicit <- data.frame(asv = ids, taxonomy, row.names = NULL)
  late_id <- data.frame(Kingdom = taxonomy$Kingdom, ASV = ids, Genus = taxonomy$Genus)
  for (policy in c("first", "blast_check")) {
    common <- list(sqlFile = database, addExtra = FALSE, ambiguity = policy,
      blast_options = list(verbose = FALSE))
    result <- do.call(taxo_merge, c(list(df_list = list(silva = taxonomy,
      other = as.matrix(taxonomy), explicit = late_id)), common))
    expected <- do.call(taxo_merge, c(list(df_list = list(explicit, explicit, explicit)), common))
    expect_equal(result$feature_id, ids)
    expect_equal(result$family, c("Prunellidae", "Lamiaceae"))
    expect_equal(result[, names(result), drop = FALSE], expected[, names(expected), drop = FALSE], ignore_attr = TRUE)
    if (policy == "blast_check") {
      expect_named(attr(result, "normalisation"), c("silva", "other", "explicit"))
      expect_equal(nrow(attr(result, "normalisation")$silva$blast$diagnostics), 0L)
    }
  }
})

test_that("explicit ID aliases take precedence without using taxonomy labels as IDs", {
  for (alias in c("ASV", "otu", "MOTU", "ZOTU", "feature.id", "id", "qseqid")) {
    input <- data.frame(LevelOne = c("Bacteria", "Bacteria"),
      identifier = c("asv_a", "asv_b"), LevelTwo = c("A", "B"), row.names = c("other_a", "other_b"))
    names(input)[[2]] <- alias
    result <- biohelper:::.biohelper_merge_input_ids(input, "test")
    expect_equal(result$feature_id, c("asv_a", "asv_b"))
    expect_equal(result$levelone, c("Bacteria", "Bacteria"))
    expect_named(result, c("feature_id", "levelone", "leveltwo"))
  }
  explicit_numeric <- data.frame(Kingdom = c("Bacteria", "Bacteria"), row.names = c("1", "2"))
  expect_equal(biohelper:::.biohelper_merge_input_ids(explicit_numeric, "test")$feature_id, c("1", "2"))
})

test_that("row-named ASVs keep their own sequence evidence in the pooled search", {
  database <- ncbi_prunella_database()
  input <- data.frame(Kingdom = "Eukaryota", Genus = "Prunella", row.names = "bird")
  input <- rbind(input, input)
  rownames(input) <- c("bird", "plant")
  searches <- 0L
  testthat::local_mocked_bindings(.biohelper_blast_search = function(sequences, control) {
    searches <<- searches + 1L
    expect_setequal(names(sequences), c("bird", "plant"))
    expect_equal(unname(sequences[c("bird", "plant")]), c("ACGT", "TTTT"))
    data.frame(qseqid = rep(c("bird", "plant"), each = 2),
      sseqid = c("bird_a", "bird_b", "plant_a", "plant_b"),
      staxids = rep(c("175132", "39176"), each = 2),
      pident = 99, qcovhsp = 100, evalue = 1e-30, bitscore = 100)
  })
  result <- taxo_merge(list(silva = input, other = as.matrix(input)), database,
    addExtra = FALSE, ambiguity = "blast_check", sequences = c(bird = "ACGT", plant = "TTTT"),
    db = "nt", blast_options = list(min_taxa = 1L, verbose = FALSE))
  expect_equal(searches, 1L)
  expect_equal(result$feature_id, c("bird", "plant"))
  expect_equal(result$family, c("Prunellidae", "Lamiaceae"))
})

test_that("invalid identifiers fail before any input is looked up or searched", {
  lookups <- 0L
  testthat::local_mocked_bindings(
    taxo_normalisation = function(...) { lookups <<- lookups + 1L; stop("Unexpected lookup") },
    .biohelper_prepare_normalisation = function(...) { lookups <<- lookups + 1L; stop("Unexpected lookup") }
  )
  good <- data.frame(ASV = "asv_a", Kingdom = "Bacteria")
  no_ids <- data.frame(Kingdom = c("Bacteria", "Bacteria"))
  conflicting <- data.frame(ASV = c("asv_a", "asv_a"), Kingdom = c("Bacteria", "Eukaryota"))
  for (policy in c("first", "blast_check")) {
    expect_error(taxo_merge(list(good = good, silva = no_ids), "unused", ambiguity = policy),
      "#2 \\(silva\\).*no feature IDs found")
    expect_error(taxo_merge(list(good = good, silva = conflicting), "unused", ambiguity = policy),
      "#2 \\(silva\\).*conflicting duplicate feature IDs: asv_a")
  }
  expect_equal(lookups, 0L)
  missing <- data.frame(ASV = c("a", NA), Kingdom = "Bacteria")
  expect_error(biohelper:::.biohelper_merge_input_ids(missing, "test"), "non-missing")
  missing$ASV[[2]] <- "   "
  expect_error(biohelper:::.biohelper_merge_input_ids(missing, "test"), "non-empty")
  mismatched <- data.frame(asv = "a", feature_id = "b", Kingdom = "Bacteria")
  expect_error(biohelper:::.biohelper_merge_input_ids(mismatched, "test"), "identifier columns disagree")
  legacy <- data.frame(custom_label = "asv_a", Kingdom = "Bacteria")
  expect_error(biohelper:::.biohelper_merge_input_ids(legacy, "test"), "Rename a custom ID column")
})

test_that("identical duplicate ID rows collapse and redundant equal ID columns are safe", {
  input <- data.frame(ASV = c("a", "a", "b"), feature_id = c("a", "a", "b"),
    Kingdom = c("Bacteria", "Bacteria", "Bacteria"))
  result <- biohelper:::.biohelper_merge_input_ids(input, "test")
  expect_equal(result$feature_id, c("a", "b"))
  expect_named(result, c("feature_id", "kingdom"))
  expect_equal(result$kingdom, c("Bacteria", "Bacteria"))
  matrix_input <- matrix(c("Bacteria", "Eukaryota"), ncol = 1,
    dimnames = list(c("asv_a", "asv_a"), "Kingdom"))
  expect_error(biohelper:::.biohelper_merge_input_ids(matrix_input, "test"), "conflicting duplicate feature IDs: asv_a")
  matrix_input[,] <- "Bacteria"
  expect_equal(biohelper:::.biohelper_merge_input_ids(matrix_input, "test")$feature_id, "asv_a")
})
