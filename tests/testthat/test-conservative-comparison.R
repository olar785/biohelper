comparison_database <- function() {
  path <- workflow_database()
  connection <- DBI::dbConnect(RSQLite::SQLite(),path)
  on.exit(DBI::dbDisconnect(connection))
  DBI::dbAppendTable(connection,"nodes",data.frame(id=16L,parent=8L,rank="species"))
  DBI::dbAppendTable(connection,"names",data.frame(id=16L,name="Homo secundus",scientific=1L))
  path
}

test_that("the adjacent flag compares actual taxonomy with the conservative baseline", {
  database <- comparison_database()
  hits <- rbind(
    workflow_hits(ids="agreement",taxids="9"),
    workflow_hits(ids=c("species","species"),taxids=c("9","16"),identity=c(99,98),bitscore=c(1000,990)),
    workflow_hits(ids=c("genus","genus"),taxids=c("9","11"),identity=c(99,98),bitscore=c(1000,990)),
    workflow_hits(ids=c("metric","metric"),taxids=c("9","16"),identity=c(98,99),bitscore=c(1000,990)),
    workflow_hits(ids=c("tie","tie"),taxids=c("9","16"),identity=99,bitscore=1000),
    workflow_hits(ids="filtered",coverage=79),
    workflow_hits(ids="unresolved",taxids="9999999"))
  file <- workflow_write_hits(hits)
  sensitive <- lcaPident(megablast_file=file,output_file=tempfile(),taxonomy_db=database,
    pident="before",assignment_mode="sensitive")
  conservative <- lcaPident(megablast_file=file,output_file=tempfile(),taxonomy_db=database,
    pident="before",assignment_mode="conservative")
  expect_equal(ncol(sensitive),33L)
  expect_equal(match("differs_from_conservative",names(sensitive)),match("conservative_taxonomy",names(sensitive))+1L)
  expect_type(sensitive$differs_from_conservative,"logical")
  expect_identical(sensitive$conservative_taxonomy,conservative$conservative_taxonomy)
  expect_identical(sensitive$differs_from_conservative,sensitive$asv %in% c("species","genus"))
  expect_true(all(!conservative$differs_from_conservative))
  expect_equal(sensitive$assignment_rule[sensitive$asv=="metric"],"metric_conflict")
  expect_equal(sensitive$assignment_rule[sensitive$asv=="tie"],"tied")
  expect_identical(unname(attr(sensitive,"provenance")$conservative_taxonomy),sensitive$conservative_taxonomy)
})

test_that("comparison flags survive CSV round trips and empty outputs", {
  database <- comparison_database()
  hits <- workflow_hits(ids=c("x","x"),taxids=c("9","16"),identity=c(99,98),bitscore=c(1000,990))
  file <- workflow_write_hits(hits)
  output <- tempfile()
  x <- lcaPident(blastn_file=file,output_file=output,taxonomy_db=database,pident="before",assignment_mode="sensitive")
  expect_true(x$differs_from_conservative)
  saved <- biohelper:::.biohelper_read_assignment_csv(output)
  attr(x,"provenance") <- NULL
  expect_identical(saved,x)
  saved$differs_from_conservative <- "unknown"
  readr::write_csv(saved,output)
  expect_error(biohelper:::.biohelper_read_assignment_csv(output),"Invalid logical assignment diagnostic")
  empty <- lcaPident(blastn_file=workflow_write_hits(hits[FALSE,]),output_file=tempfile(),taxonomy_db=database)
  expect_type(empty$differs_from_conservative,"logical")
  expect_length(empty$differs_from_conservative,0)
  legacy <- biohelper:::.biohelper_format_blastn_taxo_assignment_output(data.frame(asv="x",genus="Homo"))
  expect_true(is.na(legacy$conservative_taxonomy))
  expect_identical(legacy$differs_from_conservative,NA)
})

test_that("pooled comparison is computed before optional kingdom filling", {
  setup <- workflow_setup(ids=c("asv1","absent"))
  setup$method <- "both"
  connection <- DBI::dbConnect(RSQLite::SQLite(),setup$taxonomy_db)
  DBI::dbExecute(connection,"UPDATE nodes SET rank='no rank' WHERE id=3")
  DBI::dbDisconnect(connection)
  testthat::local_mocked_bindings(
    .biohelper_blast_executable=function(path) list(path=path,version="mock BLAST"),
    .biohelper_run_assignment_search=function(executable,queries,db,task,options,nthreads,output,log) {
      workflow_write_hits(workflow_hits(),output)
    },
    .biohelper_blast_extra_kingdoms=function(out,...) {
      out$kingdom[out$asv=="asv1"] <- "Filled kingdom"
      out
    })
  setup$addExtra <- FALSE
  before <- do.call(blastn_taxo_assignment,setup)
  setup$addExtra <- TRUE
  after <- do.call(blastn_taxo_assignment,setup)
  expect_true(all(!before$differs_from_conservative))
  expect_identical(after$differs_from_conservative,before$differs_from_conservative)
  expect_identical(after$conservative_taxonomy,before$conservative_taxonomy)
  expect_true(is.na(before$kingdom[before$asv=="asv1"]))
  expect_equal(after$kingdom[after$asv=="asv1"],"Filled kingdom")
  expect_false(after$differs_from_conservative[after$asv=="absent"])
})


test_that("conservative baselines use eight ranks while packed taxonomy stays compatible", {
  for (domain_rank in c("domain", "superkingdom")) {
    database <- comparison_database()
    connection <- DBI::dbConnect(RSQLite::SQLite(), database)
    DBI::dbExecute(connection, "UPDATE nodes SET rank=? WHERE id=2", params=list(domain_rank))
    DBI::dbDisconnect(connection)
    hits <- workflow_hits(ids=c("x", "x"), taxids=c("9", "16"),
      identity=c(99, 98), bitscore=c(1000, 990))
    file <- workflow_write_hits(hits)
    baseline <- "Eukaryota;Metazoa;Chordata;Mammalia;Primates;Hominidae;Homo;NA"
    for (mode in c("conservative", "sensitive")) {
      packed <- lcaPident(blast_file=file, output_file=tempfile(), taxonomy_db=database,
        pident="before", assignment_mode=mode)
      expect_identical(packed$conservative_taxonomy, baseline)
      expect_length(strsplit(packed$taxonomy, ";", fixed=TRUE)[[1]], 9L)
      expect_identical(packed$differs_from_conservative, mode == "sensitive")
      ranked <- lcaPident(megablast_file=file, output_file=tempfile(), taxonomy_db=database,
        pident="before", assignment_mode=mode)
      expect_identical(ranked$conservative_taxonomy, baseline)
      expect_identical(unname(attr(ranked, "provenance")$conservative_taxonomy), baseline)
    }
    # Genuine missing ranks retain their own positions after the slot is removed.
    connection <- DBI::dbConnect(RSQLite::SQLite(), database)
    DBI::dbExecute(connection, "UPDATE nodes SET rank='no rank' WHERE id IN (2,3)")
    DBI::dbDisconnect(connection)
    missing <- lcaPident(megablast_file=file, output_file=tempfile(), taxonomy_db=database,
      pident="before", assignment_mode="sensitive")
    expect_identical(missing$conservative_taxonomy,
      "NA;NA;Chordata;Mammalia;Primates;Hominidae;Homo;NA")
    expect_true(missing$differs_from_conservative)
  }
})
