# A small synthetic NCBI-style database for controlled descendant matching.
# These paths exercise the rules without downloading taxonomy or using APIs.
extra_kingdom_database <- function() {
  nodes <- data.frame(id = 1:2, parent = c(1L, 1L), rank = c("no rank", "domain"))
  names <- data.frame(id = 1:2, name = c("root", "Eukaryota"), scientific = 1L)
  add_path <- function(taxa, ranks) {
    parent <- 2L
    for (i in seq_along(taxa)) {
      id <- match(taxa[[i]], names$name)
      if (is.na(id)) {
        id <- nrow(nodes) + 1L
        nodes <<- rbind(nodes, data.frame(id = id, parent = parent, rank = ranks[[i]]))
        names <<- rbind(names, data.frame(id = id, name = taxa[[i]], scientific = 1L))
      }
      parent <- id
    }
  }
  add_path(c("Stramenopiles", "Ochrophyta", "Chrysophyceae", "Ochromonadales",
             "Ochromonadaceae", "Ochromonas", "Ochromonas danica"),
           c("clade", "phylum", "class", "order", "family", "genus", "species"))
  add_path(c("Haptista", "Haptophyta", "Prymnesiophyceae", "Prymnesiales",
             "Prymnesiaceae", "Prymnesium", "Prymnesium parvum"),
           c("clade", "phylum", "class", "order", "family", "genus", "species"))
  add_path(c("Cryptista", "Cryptophyceae", "Cryptomonadales", "Cryptomonadaceae",
             "Cryptomonas", "Cryptomonas ovata"),
           c("clade", "class", "order", "family", "genus", "species"))
  add_path(c("Rhodophyta", "Florideophyceae", "Ceramiales", "Rhodomelaceae",
             "Polysiphonia", "Polysiphonia stricta"),
           c("phylum", "class", "order", "family", "genus", "species"))
  add_path(c("Glaucophyta", "Glaucocystophyceae", "Cyanophorales", "Cyanophoraceae",
             "Cyanophora", "Cyanophora paradoxa"),
           c("phylum", "class", "order", "family", "genus", "species"))
  add_path(c("Rhodelphidia", "Rhodelphis", "Rhodelphis limneticus"),
           c("phylum", "genus", "species"))
  add_path(c("Picozoa", "Picomonadea", "Picomonas", "Picomonas judraskeda"),
           c("phylum", "class", "genus", "species"))
  add_path(c("Viridiplantae", "Chlorophyta", "Chlorophyceae", "Chloromonas",
             "Chloromonas rosae"), c("kingdom", "phylum", "class", "genus", "species"))
  add_path(c("Metamonada", "Fornicata", "Diplomonadida", "Hexamitidae",
             "Hexamita", "Hexamita inflata"),
           c("clade", "phylum", "order", "family", "genus", "species"))
  add_path(c("CRuMs", "Diphylleida", "Collodictyonidae", "Collodictyon",
             "Collodictyon triciliatum"), c("clade", "order", "family", "genus", "species"))
  add_path(c("Malawimonadidae", "Malawimonas", "Malawimonas jakobiformis"),
           c("family", "genus", "species"))
  add_path(c("Provora", "Nebulidia", "Nebulomonas", "Nebulomonas maris"),
           c("clade", "phylum", "genus", "species"))
  add_path(c("Provora", "Nibbleridia"), c("clade", "phylum"))
  add_path(c("Meteora", "Meteora sporadica"), c("genus", "species"))
  add_path(c("Aphelidea", "Aphelidium", "Aphelidium insulamus"),
           c("clade", "genus", "species"))
  database <- tempfile(fileext = ".sqlite")
  connection <- DBI::dbConnect(RSQLite::SQLite(), database)
  on.exit(DBI::dbDisconnect(connection))
  DBI::dbWriteTable(connection, "nodes", nodes)
  DBI::dbWriteTable(connection, "names", names)
  database
}

test_that("corrected and newly covered starting groups work with an older database", {
  testthat::local_mocked_bindings(
    getId = function(taxa, sqlFile, onlyScientific = TRUE) rep(NA_character_, length(taxa)),
    getDescendants = function(...) stop("No valid starting IDs to expand"),
    .package = "taxonomizr"
  )
  taxa <- c("Chrysophyceae", "Haptophyta", "Cryptophyceae", "Metamonada", "CRuMs",
            "Malawimonadida", "Nebulidia", "Meteora", "Rhodophyta", "Glaucophyta",
            "Rhodelphidia", "Picozoa", "Aphelidea", "Chlorophyta", "Unknown")
  input <- data.frame(kingdom = NA_character_, phylum = taxa)
  output <- extra_taxo_assignment(input, "older.sql")
  expect_identical(output$kingdom, c(
    rep("Protozoa", 8), rep("Archaeplastida (excl. Viridiplantae)", 4),
    "Fungi", NA_character_, NA_character_
  ))
})

test_that("NCBI descendant matching recognises corrected groups at lower ranks", {
  database <- extra_kingdom_database()
  input <- data.frame(
    kingdom = NA_character_,
    family = c("Prymnesiaceae", "Cryptomonadaceae", "Ochromonadaceae", NA, NA, NA),
    genus = c(NA, NA, NA, "Cyanophora", "Rhodelphis", "Picomonas")
  )
  output <- extra_taxo_assignment(input, database)
  expect_identical(output$kingdom, c(
    rep("Protozoa", 3), rep("Archaeplastida (excl. Viridiplantae)", 3)
  ))
  expect_identical(output[, -1], input[, -1])
})

test_that("species-only records cover added lineages and keep green algae unassigned", {
  database <- extra_kingdom_database()
  input <- data.frame(
    kingdom = NA_character_,
    species = c("Hexamita inflata", "Collodictyon triciliatum", "Malawimonas jakobiformis",
                "Nebulomonas maris", "Meteora sporadica", "Prymnesium parvum",
                "Cryptomonas ovata", "Ochromonas danica", "Polysiphonia stricta",
                "Cyanophora paradoxa", "Rhodelphis limneticus", "Picomonas judraskeda",
                "Aphelidium insulamus", "Chloromonas rosae", "Unrecognised species")
  )
  output <- extra_taxo_assignment(input, database)
  expect_identical(output$kingdom, c(
    rep("Protozoa", 8), rep("Archaeplastida (excl. Viridiplantae)", 4),
    "Fungi", NA_character_, NA_character_
  ))
})

test_that("existing kingdoms, identifiers, metadata and input objects are preserved", {
  input <- data.frame(
    feature_id = c("a", "b", "c", "Meteora", "d", "e"),
    kingdom = factor(c("ExistingKingdom", "Viridiplantae", "Metazoa", NA, "", NA)),
    phylum = c("Haptophyta", "Glaucophyta", "Nebulidia", NA, "Glaucophyta", "Unknown"),
    score = c(1L, 2L, 3L, 4L, 5L, 6L),
    note = c("", "", "", "Rhodelphidia", "", ""),
    row.names = paste0("row", 1:6)
  )
  original <- input
  output <- extra_taxo_assignment(input, extra_kingdom_database())
  expect_identical(output$kingdom, c(
    "ExistingKingdom", "Viridiplantae", "Metazoa", NA_character_,
    "Archaeplastida (excl. Viridiplantae)", NA_character_
  ))
  expect_identical(output[, names(output) != "kingdom"], input[, names(input) != "kingdom"])
  expect_identical(rownames(output), rownames(input))
  expect_identical(input, original)
})

test_that("matrix and phyloseq inputs retain feature order and count data", {
  input <- matrix(c(NA, NA, "Haptophyta", "Glaucophyta"), nrow = 2,
                  dimnames = list(c("asv_b", "asv_a"), c("kingdom", "phylum")))
  database <- extra_kingdom_database()
  output <- extra_taxo_assignment(input, database)
  expect_s3_class(output, "data.frame")
  expect_identical(rownames(output), rownames(input))
  expect_identical(output$kingdom, c("Protozoa", "Archaeplastida (excl. Viridiplantae)"))
  counts <- matrix(c(3L, 7L, 2L, 0L), nrow = 2,
                   dimnames = list(rownames(input), c("s1", "s2")))
  ps <- phyloseq::phyloseq(
    phyloseq::otu_table(counts, taxa_are_rows = TRUE), phyloseq::tax_table(input)
  )
  original <- ps
  result <- extra_taxo_assignment(ps, database)
  expect_s4_class(result, "phyloseq")
  expect_identical(phyloseq::otu_table(result), phyloseq::otu_table(ps))
  expect_identical(phyloseq::taxa_names(result), phyloseq::taxa_names(ps))
  expect_identical(as.character(phyloseq::tax_table(result)[, "kingdom"]), output$kingdom)
  expect_identical(ps, original)
})

test_that("addExtra applies the corrected rules through taxonomy normalisation", {
  database <- extra_kingdom_database()
  input <- data.frame(
    feature_id = c("glaucophyte", "cryptophyte", "metamonad", "green"),
    species = c("Cyanophora paradoxa", "Cryptomonas ovata", "Hexamita inflata", "Chloromonas rosae")
  )
  direct <- taxo_normalisation(input, database, addExtra = FALSE)
  extra <- taxo_normalisation(input, database)
  expect_identical(extra$feature_id, input$feature_id)
  expect_identical(extra$kingdom, c(
    "Archaeplastida (excl. Viridiplantae)", "Protozoa", "Protozoa", "Viridiplantae"
  ))
  expect_true(all(is.na(direct$kingdom[1:3])))
  expect_identical(extra[, names(extra) != "kingdom"], direct[, names(direct) != "kingdom"])
  reduced <- taxo_normalisation(input, database, ranks = "genus")
  expect_false("kingdom" %in% names(reduced))
})

test_that("absent and ambiguous seed IDs never enter descendant queries", {
  queried <- list()
  testthat::local_mocked_bindings(
    getId = function(taxa, sqlFile, onlyScientific = TRUE) {
      unname(c(Stramenopiles = "11", Meteora = "12,13")[taxa])
    },
    getDescendants = function(ids, sqlFile, desiredTaxa) {
      queried[[length(queried) + 1L]] <<- ids
      expect_identical(ids, "11")
      expect_identical(desiredTaxa, "class")
      "DescendantClass"
    },
    .package = "taxonomizr"
  )
  result <- extra_taxo_assignment(data.frame(kingdom = NA_character_, class = "DescendantClass"), "mock.sql")
  expect_identical(result$kingdom, "Protozoa")
  expect_length(queried, 1L)
})

test_that("empty, sparse and already assigned tables are safe", {
  testthat::local_mocked_bindings(
    getId = function(...) stop("No lookup should be needed"), .package = "taxonomizr"
  )
  empty <- data.frame(kingdom = character(), genus = character())
  expect_identical(extra_taxo_assignment(empty, "unused.sql"), empty)
  sparse <- data.frame(kingdom = c(NA_character_, ""), metadata = 1:2)
  expect_identical(extra_taxo_assignment(sparse, "unused.sql"), sparse)
  assigned <- data.frame(kingdom = factor("Metazoa"), phylum = "Chordata")
  expect_identical(extra_taxo_assignment(assigned, "unused.sql"), assigned)
})

test_that("missing kingdom columns are added and invalid inputs fail clearly", {
  input <- data.frame(genus = "Meteora", row.names = "asv1")
  output <- extra_taxo_assignment(input, extra_kingdom_database())
  expect_identical(output$kingdom, "Protozoa")
  expect_identical(rownames(output), "asv1")
  expect_false("kingdom" %in% names(input))
  expect_error(extra_taxo_assignment(list(), "unused.sql"), "data.frame, matrix or phyloseq")
  duplicate <- data.frame(a = NA_character_, b = "Meteora")
  names(duplicate) <- c("genus", "genus")
  expect_error(extra_taxo_assignment(duplicate, "unused.sql"), "must be unique")
  expect_error(extra_taxo_assignment(input, NA_character_), "one non-empty path")
  expect_error(extra_taxo_assignment(input, c("a", "b")), "one non-empty path")
  counts <- matrix(1L, dimnames = list("asv1", "s1"))
  ps <- phyloseq::phyloseq(
    phyloseq::otu_table(counts, taxa_are_rows = TRUE),
    phyloseq::sample_data(data.frame(site = "A", row.names = "s1"))
  )
  expect_error(extra_taxo_assignment(ps, "unused.sql"), "No taxonomy table")
})
