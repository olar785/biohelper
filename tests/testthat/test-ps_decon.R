make_ps_decon_fixture <- function(amplicon_type) {
  otu <- matrix(
    c(
      10, 4, 0,
      8, 0, 0,
      0, 3, 7
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(
      c("sample_1", "sample_2", "control_1"),
      c("asv_sample", "asv_shared", "asv_control")
    )
  )

  sample_df <- data.frame(
    sample_id = rownames(otu),
    amplicon_type = amplicon_type,
    row.names = rownames(otu),
    stringsAsFactors = FALSE
  )

  phyloseq::phyloseq(
    phyloseq::otu_table(otu, taxa_are_rows = FALSE),
    phyloseq::sample_data(sample_df)
  )
}

ps_decon_complete_output <- function(amplicon_type) {
  suppressMessages(
    suppressWarnings(
      capture.output(
        output <- ps_decon(
          make_ps_decon_fixture(amplicon_type),
          method = "complete_asv_removal"
        )
      )
    )
  )
  output
}

test_that("ps_decon treats amplicon_type case-insensitively", {
  lowercase <- ps_decon_complete_output(c("sample", "sample", "control"))
  capitalized <- ps_decon_complete_output(c("Sample", "Sample", "Control"))
  uppercase <- ps_decon_complete_output(c("SAMPLE", "SAMPLE", "CONTROL"))

  expect_equal(phyloseq::sample_names(capitalized), phyloseq::sample_names(lowercase))
  expect_equal(phyloseq::sample_names(uppercase), phyloseq::sample_names(lowercase))
  expect_equal(phyloseq::taxa_names(capitalized), phyloseq::taxa_names(lowercase))
  expect_equal(phyloseq::taxa_names(uppercase), phyloseq::taxa_names(lowercase))
  expect_equal(pstoveg_otu(capitalized), pstoveg_otu(lowercase))
  expect_equal(pstoveg_otu(uppercase), pstoveg_otu(lowercase))
})

make_ps_decon_max_fixture <- function(counts, taxa_are_rows = FALSE,
                                      with_components = FALSE) {
  metadata <- data.frame(
    sample_id = rownames(counts),
    amplicon_type = ifelse(grepl("^control", rownames(counts)), "control", "sample"),
    batch = seq_len(nrow(counts)),
    row.names = rownames(counts)
  )
  ps <- phyloseq::phyloseq(
    phyloseq::otu_table(if (taxa_are_rows) t(counts) else counts,
                        taxa_are_rows = taxa_are_rows),
    phyloseq::sample_data(metadata)
  )
  if (with_components) {
    taxonomy <- matrix(paste0("genus_", colnames(counts)), ncol = 1,
                       dimnames = list(colnames(counts), "Genus"))
    sequences <- Biostrings::DNAStringSet(
      stats::setNames(c("AAAA", "CCCC", "GGGG", "TTTT", "ACGT"),
                      colnames(counts))
    )
    tree <- structure(list(
      edge = cbind(rep(6L, 5), seq_len(5)),
      edge.length = rep(1, 5), tip.label = colnames(counts), Nnode = 1L
    ), class = "phylo")
    ps <- phyloseq::merge_phyloseq(ps, phyloseq::tax_table(taxonomy),
                                   sequences, tree)
  }
  ps
}

ps_decon_max_output <- function(ps) {
  invisible(capture.output(output <- ps_decon(ps, method = "max_v")))
  output
}

test_that("max_v aligns control maxima when some ASVs are absent from controls", {
  counts <- rbind(sample_1 = c(A = 100, B = 100, C = 100),
                  sample_2 = c(A = 100, B = 100, C = 100),
                  control_1 = c(A = 10, B = 0, C = 3))
  expected <- counts[1:2, , drop = FALSE]
  expected[, "A"] <- 90
  expected[, "C"] <- 97

  for (taxa_are_rows in c(FALSE, TRUE)) {
    input <- make_ps_decon_max_fixture(counts, taxa_are_rows)
    expect_no_warning(output <- ps_decon_max_output(input))
    actual <- pstoveg_otu(output)
    expect_equal(actual[rownames(expected), colnames(expected)], expected)
    expect_equal(sum(phyloseq::sample_sums(output)), 574)
    expect_equal(pstoveg_otu(input), counts)
  }
})

test_that("max_v uses per-ASV maxima across controls regardless of ordering", {
  counts <- rbind(sample_1 = c(A = 5, B = 100, C = 2, D = 0, E = 2),
                  sample_2 = c(A = 100, B = 100, C = 100, D = 0, E = 3),
                  sample_zeroed = c(A = 10, B = 0, C = 3, D = 0, E = 4),
                  sample_empty = c(A = 0, B = 0, C = 0, D = 0, E = 0),
                  control_1 = c(A = 10, B = 0, C = 1, D = 7, E = 9),
                  control_2 = c(A = 4, B = 0, C = 3, D = 2, E = 5))
  expected <- rbind(sample_1 = c(A = 0, B = 100, C = 0),
                    sample_2 = c(A = 90, B = 100, C = 97),
                    sample_zeroed = c(A = 0, B = 0, C = 0))
  for (taxa_are_rows in c(FALSE, TRUE)) {
    for (shuffle in c(FALSE, TRUE)) {
      ordered_counts <- if (shuffle) {
        counts[c(6, 3, 2, 5, 4, 1), c("E", "C", "B", "D", "A")]
      } else {
        counts
      }
      input <- make_ps_decon_max_fixture(ordered_counts, taxa_are_rows,
                                         with_components = TRUE)
      original <- input
      expect_no_warning(output <- ps_decon_max_output(input))
      expect_equal(pstoveg_otu(output)[rownames(expected), colnames(expected)],
                   expected)
      expect_setequal(phyloseq::sample_names(output), rownames(expected))
      expect_setequal(phyloseq::taxa_names(output), colnames(expected))
      expect_equal(phyloseq::taxa_are_rows(output), taxa_are_rows)
      expect_true(methods::validObject(output))

      # Compare every attached component against the same input pruned by IDs.
      retained <- phyloseq::prune_taxa(phyloseq::taxa_names(output),
        phyloseq::prune_samples(phyloseq::sample_names(output), input))
      expect_equal(phyloseq::sample_names(output), phyloseq::sample_names(retained))
      expect_equal(phyloseq::taxa_names(output), phyloseq::taxa_names(retained))
      expect_equal(phyloseq::sample_data(output), phyloseq::sample_data(retained))
      expect_equal(phyloseq::tax_table(output), phyloseq::tax_table(retained))
      expect_equal(phyloseq::refseq(output), phyloseq::refseq(retained))
      expect_equal(phyloseq::phy_tree(output), phyloseq::phy_tree(retained))
      expect_identical(input, original)
    }
  }
})
