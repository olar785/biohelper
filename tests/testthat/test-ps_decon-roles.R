# Distinct counts identify each library independently of its metadata wording.
make_decon_roles_fixture = function(taxa_are_rows = FALSE) {
  counts = rbind(
    z_blank = c(A = 5, B = 8, C = 9, D = 0, E = 0),
    a_sample = c(A = 400, B = 500, C = 0, D = 900, E = 50),
    b_negative = c(A = 8, B = 1, C = 7, D = 0, E = 0),
    c_sample = c(A = 900, B = 300, C = 0, D = 100, E = 60),
    y_control = c(A = 9, B = 8, C = 1, D = 0, E = 0),
    d_sample = c(A = 250, B = 600, C = 0, D = 700, E = 80),
    x_sediment = c(A = 4, B = 5, C = 8, D = 0, E = 0),
    w_blank = c(A = 6, B = 4, C = 2, D = 0, E = 0),
    v_control = c(A = 3, B = 7, C = 4, D = 0, E = 0))
  metadata = data.frame(sample_id = rownames(counts), row.names = rownames(counts))
  taxonomy = matrix(paste0("genus_", colnames(counts), "; label"), ncol = 1,
                    dimnames = list(colnames(counts), "Genus"))
  sequences = Biostrings::DNAStringSet(stats::setNames(
    c("AAAA", "CCCC", "GGGG", "TTTT", "ACGT"), colnames(counts)))
  tree = structure(list(edge = cbind(rep(6L, 5), seq_len(5)), edge.length = rep(1, 5),
                        tip.label = colnames(counts), Nnode = 1L), class = "phylo")
  metadata$amplicon_type = factor(c(" blank ", " Sample ", "negative sample", "SAMPLE",
    "control sample", "sample", "unspiked sediment control", "sequencing blank", "Negative Control"))
  metadata$batch = factor(c(NA, "A", NA, "B", NA, "B", NA, NA, NA), levels = c("B", "A"))
  phyloseq::phyloseq(
    phyloseq::otu_table(if (taxa_are_rows) t(counts) else counts, taxa_are_rows = taxa_are_rows),
    phyloseq::sample_data(metadata), phyloseq::tax_table(taxonomy), sequences, tree)
}

quiet_decon = function(...) {
  invisible(capture.output(output <- suppressMessages(ps_decon(...))))
  output
}

# A boundary mock lets tests inspect exactly what the external algorithm receives.
identity_decon_mock = function(data, numb.blanks, numb.ind, taxa, ...) {
  samples = data[, seq.int(numb.blanks + 2L, ncol(data)), drop = FALSE]
  blank = rowMeans(data[, seq.int(2L, numb.blanks + 1L), drop = FALSE])
  output = data.frame(OTU_ID = data$OTU_ID, blank, samples, check.names = FALSE)
  names(output)[2] = if (numb.blanks > 1L) "Mean.blank" else names(data)[2]
  list(decon.table = output)
}

testthat::test_that("microDecon receives controls first regardless of labels, orientation or order", {
  received = NULL
  testthat::local_mocked_bindings(decon = function(...) {
    received <<- list(...)
    identity_decon_mock(...)
  }, .package = "microDecon")
  expected_controls = c("z_blank", "b_negative", "y_control", "x_sediment", "w_blank", "v_control")
  expected_samples = c("a_sample", "c_sample", "d_sample")
  for (orientation in c(FALSE, TRUE)) {
    for (shuffled in c(FALSE, TRUE)) {
      ps = make_decon_roles_fixture(orientation)
      if (shuffled) {
        ps = phyloseq::prune_samples(rev(phyloseq::sample_names(ps)), ps)
        otu = methods::as(phyloseq::otu_table(ps), "matrix")
        otu = otu[rev(rownames(otu)), rev(colnames(otu))]
        phyloseq::otu_table(ps) = phyloseq::otu_table(otu, taxa_are_rows = orientation)
      }
      original = ps
      output = quiet_decon(ps, method = "microDecon", group = "batch", runs = 3, thresh = 0.6)
      # Factor levels B, A imply two B samples followed by the A sample.
      expected_order = c(sort(expected_controls), "c_sample", "d_sample", "a_sample")
      expected = pstoveg_otu(ps)[expected_order, sort(phyloseq::taxa_names(ps))]
      testthat::expect_equal(t(as.matrix(received$data[, -1])), unname(expected), ignore_attr = TRUE)
      testthat::expect_identical(received$numb.blanks, 6L)
      testthat::expect_equal(received$numb.ind, c(2, 1))
      testthat::expect_false(received$taxa)
      testthat::expect_equal(received$runs, 3)
      testthat::expect_equal(received$thresh, 0.6)
      testthat::expect_setequal(phyloseq::sample_names(output), expected_samples)
      testthat::expect_equal(pstoveg_otu(output)[expected_samples, c("A", "B", "D", "E")],
                             pstoveg_otu(ps)[expected_samples, c("A", "B", "D", "E")])
      retained = phyloseq::prune_taxa(phyloseq::taxa_names(output),
        phyloseq::prune_samples(expected_samples, ps))
      testthat::expect_equal(phyloseq::sample_data(output), phyloseq::sample_data(retained))
      testthat::expect_equal(phyloseq::tax_table(output), phyloseq::tax_table(retained))
      testthat::expect_equal(phyloseq::refseq(output), phyloseq::refseq(retained))
      testthat::expect_equal(phyloseq::phy_tree(output), phyloseq::phy_tree(retained))
      testthat::expect_identical(phyloseq::taxa_are_rows(output), orientation)
      testthat::expect_identical(ps, original)
    }
  }
})

testthat::test_that("control renaming cannot change results for any correction method", {
  testthat::local_mocked_bindings(decon = identity_decon_mock, .package = "microDecon")
  ps = make_decon_roles_fixture()
  renamed = ps
  metadata = data.frame(phyloseq::sample_data(renamed))
  controls = which(!tolower(trimws(as.character(metadata$amplicon_type))) %in% "sample")
  metadata$amplicon_type = as.character(metadata$amplicon_type)
  metadata$amplicon_type[controls] = c("negative control", "control sample", "blank",
    "negative sample", "zzz control", "aaa control")
  phyloseq::sample_data(renamed) = phyloseq::sample_data(metadata)
  for (method in c("microDecon", "max_v", "complete_asv_removal")) {
    testthat::expect_equal(pstoveg_otu(quiet_decon(ps, method = method)),
                           pstoveg_otu(quiet_decon(renamed, method = method)))
  }
})

testthat::test_that("explicit IDs override arbitrary roles and work without amplicon_type", {
  testthat::local_mocked_bindings(decon = identity_decon_mock, .package = "microDecon")
  ps = make_decon_roles_fixture()
  controls = c("z_blank", "b_negative", "y_control", "x_sediment", "w_blank", "v_control")
  metadata = data.frame(phyloseq::sample_data(ps))
  metadata$amplicon_type = NULL
  phyloseq::sample_data(ps) = phyloseq::sample_data(metadata)
  for (method in c("microDecon", "max_v", "complete_asv_removal")) {
    expected = quiet_decon(make_decon_roles_fixture(), method = method)
    actual = quiet_decon(ps, method = method, control_samples = rev(controls))
    testthat::expect_equal(pstoveg_otu(actual), pstoveg_otu(expected))
  }
  for (bad in list(character(), c("z_blank", "z_blank"), NA_character_, "", 1)) {
    testthat::expect_error(quiet_decon(ps, control_samples = bad), "control_samples must")
  }
  testthat::expect_error(quiet_decon(ps, control_samples = "absent"), "Unknown control_samples")
  testthat::expect_error(quiet_decon(ps, control_samples = phyloseq::sample_names(ps)), "At least one")
  testthat::expect_error(quiet_decon(ps), "amplicon_type.*missing")
})

testthat::test_that("ambiguous missing roles and missing sample groups fail clearly", {
  ps = make_decon_roles_fixture()
  for (role in c(NA_character_, "", "  ")) {
    metadata = data.frame(phyloseq::sample_data(ps))
    metadata$amplicon_type = as.character(metadata$amplicon_type)
    metadata$amplicon_type[1] = role
    altered = ps
    phyloseq::sample_data(altered) = phyloseq::sample_data(metadata)
    testthat::expect_error(quiet_decon(altered), "Missing or empty amplicon_type.*z_blank")
  }
  metadata = data.frame(phyloseq::sample_data(ps))
  metadata$amplicon_type = "biological sample"
  altered = ps
  phyloseq::sample_data(altered) = phyloseq::sample_data(metadata)
  testthat::expect_error(quiet_decon(altered), "exact label 'sample'")
  metadata$amplicon_type = "sample"
  phyloseq::sample_data(altered) = phyloseq::sample_data(metadata)
  testthat::expect_error(quiet_decon(altered), "At least one control")
  testthat::expect_error(quiet_decon(ps, method = "microDecon", group = "absent"), "group must")
  metadata = data.frame(phyloseq::sample_data(ps))
  metadata["a_sample", "batch"] = NA
  phyloseq::sample_data(altered) = phyloseq::sample_data(metadata)
  testthat::expect_error(quiet_decon(altered, method = "microDecon", group = "batch"),
                        "Missing group.*a_sample")
})

testthat::test_that("read-depth filtering precedes blank and group counts", {
  received = NULL
  testthat::local_mocked_bindings(decon = function(...) {
    received <<- list(...)
    identity_decon_mock(...)
  }, .package = "microDecon")
  ps = make_decon_roles_fixture()
  counts = pstoveg_otu(ps)
  counts[c("z_blank", "a_sample"), ] = 0
  counts[c("z_blank", "a_sample"), "A"] = 10
  phyloseq::otu_table(ps) = phyloseq::otu_table(counts, taxa_are_rows = FALSE)
  output = quiet_decon(ps, method = "microDecon", group = "batch")
  testthat::expect_equal(received$numb.blanks, 5)
  testthat::expect_equal(received$numb.ind, 2)
  testthat::expect_setequal(phyloseq::sample_names(output), c("c_sample", "d_sample"))
  testthat::expect_error(quiet_decon(ps, method = "microDecon", min_reads = 30), "No eligible control")
  testthat::expect_error(quiet_decon(ps, method = "microDecon", min_reads = -1), "min_reads must")
  counts = pstoveg_otu(ps)
  counts[c("a_sample", "c_sample", "d_sample"), ] = 1
  phyloseq::otu_table(ps) = phyloseq::otu_table(counts, taxa_are_rows = FALSE)
  testthat::expect_error(quiet_decon(ps, method = "microDecon"), "No eligible biological")
})

testthat::test_that("reserved library names and omitted ASVs round-trip safely", {
  testthat::local_mocked_bindings(decon = function(...) {
    result = identity_decon_mock(...)
    result$decon.table = result$decon.table[result$decon.table$OTU_ID != "A", , drop = FALSE]
    result
  }, .package = "microDecon")
  ps = make_decon_roles_fixture()
  ids = phyloseq::sample_names(ps)
  ids[ids == "a_sample"] = "OTU_ID"
  ids[ids == "c_sample"] = "Mean.blank"
  ids[ids == "d_sample"] = "sample; odd name"
  phyloseq::sample_names(ps) = ids
  original = ps
  output = quiet_decon(ps, method = "microDecon")
  testthat::expect_setequal(phyloseq::sample_names(output), c("OTU_ID", "Mean.blank", "sample; odd name"))
  testthat::expect_false("A" %in% phyloseq::taxa_names(output))
  metadata = data.frame(phyloseq::sample_data(output))
  testthat::expect_equal(metadata$sample_id, rownames(metadata))
  testthat::expect_true("original_sample_id" %in% names(metadata))
  testthat::expect_identical(ps, original)
})

testthat::test_that("unexpected returned IDs or counts cannot silently misalign results", {
  ps = make_decon_roles_fixture()
  for (problem in c("sample", "asv", "duplicate", "increase")) {
    testthat::local_mocked_bindings(decon = function(...) {
      result = identity_decon_mock(...)
      if (problem == "sample") names(result$decon.table)[3] = "unexpected"
      if (problem == "asv") result$decon.table$OTU_ID[1] = "unexpected"
      if (problem == "duplicate") result$decon.table$OTU_ID[1] = result$decon.table$OTU_ID[2]
      if (problem == "increase") result$decon.table[1, 3] = 1e9
      result
    }, .package = "microDecon")
    testthat::expect_error(quiet_decon(ps, method = "microDecon"),
      if (problem == "increase") "Invalid corrected counts" else "unexpected ASV or biological")
  }
})

testthat::test_that("the actual microDecon algorithm agrees with a directly ordered call", {
  ps = make_decon_roles_fixture()
  controls = sort(c("z_blank", "b_negative", "y_control", "x_sediment", "w_blank", "v_control"))
  samples = c("a_sample", "c_sample", "d_sample")
  counts = t(pstoveg_otu(ps)[c(controls, samples), sort(phyloseq::taxa_names(ps))])
  direct = data.frame(OTU_ID = rownames(counts), counts, check.names = FALSE)
  invisible(capture.output(reference <- suppressWarnings(microDecon::decon(direct,
    numb.blanks = 6, numb.ind = 3, taxa = FALSE))))
  output = quiet_decon(ps, method = "microDecon")
  expected = t(as.matrix(reference$decon.table[, samples, drop = FALSE]))
  colnames(expected) = reference$decon.table$OTU_ID
  expected = expected[, colSums(expected) > 0, drop = FALSE]
  testthat::expect_equal(pstoveg_otu(output)[samples, colnames(expected)], expected)
})


testthat::test_that("one control and one biological library retain dimensions and components", {
  testthat::local_mocked_bindings(decon = identity_decon_mock, .package = "microDecon")
  ps = phyloseq::prune_samples(c("z_blank", "a_sample"), make_decon_roles_fixture())
  output = quiet_decon(ps, method = "microDecon", group = "batch")
  testthat::expect_identical(phyloseq::sample_names(output), "a_sample")
  testthat::expect_equal(as.numeric(phyloseq::sample_sums(output)), 1850)
  # Explicit selection also works on phyloseq objects with no sample metadata.
  methods::slot(ps, "sam_data") = NULL
  output = quiet_decon(ps, method = "microDecon", control_samples = "z_blank")
  testthat::expect_identical(phyloseq::sample_names(output), "a_sample")
  testthat::expect_equal(as.character(phyloseq::sample_data(output)$sample_id), "a_sample")
})
