test_that("dependency metadata avoids the failing Bioconductor Git release resolver", {
  path <- getNamespaceInfo(asNamespace("biohelper"), "path")
  description <- remotes:::load_pkg_description(path)
  # New Bioconductor config fields can make older remotes return two releases.
  # Standard repository dependencies must still resolve without this Git path.
  testthat::local_mocked_bindings(
    bioconductor_release = function() c("r_universe_3.24", "3.24"),
    github_pat = function(...) NULL,
    .package = "remotes"
  )
  specs <- remotes:::split_extra_deps(description$remotes)
  expect_no_error(records <- lapply(specs, remotes:::parse_one_extra))
  expect_true(all(vapply(records, inherits, logical(1), "remote")))
  expect_true(remotes:::is_bioconductor(description))
  dependencies <- remotes:::local_package_deps(path)
  expect_true(all(c("phyloseq", "Biostrings") %in% dependencies))
})
