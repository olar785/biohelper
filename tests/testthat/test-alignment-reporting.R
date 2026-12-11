reporting_database <- function() {
  path <- workflow_database()
  connection <- DBI::dbConnect(RSQLite::SQLite(), path)
  on.exit(DBI::dbDisconnect(connection))
  DBI::dbAppendTable(connection,"nodes",data.frame(id=16L,parent=8L,rank="species"))
  DBI::dbAppendTable(connection,"names",data.frame(id=16L,name="Homo secundus",scientific=1L))
  path
}

test_that("identity and coverage refer to the same alignment segment", {
  database <- workflow_database()
  hits <- workflow_hits(ids=rep("x",4),identity=c(99,99,84.98,82),
    bitscore=c(231,122,237,270),evalue=c(1e-56,1e-23,1e-57,1e-67),
    subject=c("split","split","eligible_order","below_order"))
  hits$qcovs <- c(85,85,99,100)
  hits$qcovhsp <- c(56,29,99,100)
  file <- workflow_write_hits(hits)
  for (mode in c("conservative","sensitive")) {
    out <- lcaPident(file,tempfile(),taxonomy_db=database,pident="before",assignment_mode=mode)
    tax <- workflow_taxonomy(out)
    expect_equal(tax$Order,"Primates")
    expect_true(is.na(tax$Family))
    expect_equal(out$retained_hits,2)
    expect_equal(out$sseqid,"eligible_order")
    expect_equal(out$pident,84.98)
    expect_equal(out$qcovhsp,99)
    expect_equal(out$qcovs,99)
    expect_equal(out$evalue,1e-57)
    expect_equal(attr(out,"provenance")$coverage_metric,"qcovhsp")
  }
})

test_that("conservative E-value selection is restricted to eligible supporting candidates", {
  database <- reporting_database()
  hits <- workflow_hits(ids=rep("x",3),taxids=c("9","9","16"),identity=c(90,99,98),
    bitscore=c(500,300,200),evalue=c(1e-90,1e-30,1e-40),subject=c("ineligible","A","B"))
  file <- workflow_write_hits(hits)
  co <- lcaPident(file,tempfile(),taxonomy_db=database,pident="before",assignment_mode="conservative")
  sens <- lcaPident(file,tempfile(),taxonomy_db=database,pident="before",assignment_mode="sensitive")
  expect_equal(workflow_taxonomy(co)$Genus,"Homo")
  expect_true(is.na(workflow_taxonomy(co)$Species))
  expect_equal(co$sseqid,"B")
  expect_equal(co$pident,98)
  expect_equal(co$bitscore,200)
  expect_equal(co$evalue,1e-40)
  expect_equal(co$best_taxon,"Homo secundus")
  expect_equal(co$alternative_taxon,"Homo sapiens")
  expect_equal(co$pident_gap,-1)
  expect_equal(co$bitscore_gap,-100)
  expect_equal(sens$sseqid,"A")
  expect_equal(sens$pident,99)
  expect_equal(sens$evalue,1e-30)
  expect_equal(workflow_taxonomy(sens)$Species,"Homo sapiens")
  for (mode in c("conservative","sensitive")) {
    a <- lcaPident(file,tempfile(),taxonomy_db=database,pident="before",assignment_mode=mode)
    b <- lcaPident(workflow_write_hits(hits[3:1,]),tempfile(),taxonomy_db=database,pident="before",assignment_mode=mode)
    expect_identical(a,b)
  }
})

test_that("compact rank tables retain one coherent record and keep baseline in provenance", {
  database <- reporting_database()
  a <- workflow_write_hits(workflow_hits(taxids="9",identity=99,subject="A",bitscore=300))
  b <- workflow_write_hits(workflow_hits(taxids="16",identity=98,subject="B",bitscore=200))
  output <- tempfile()
  x <- lcaPident(megablast_file=a,blastn_file=b,output_file=output,taxonomy_db=database,
    pident="before",assignment_mode="sensitive")
  expect_equal(ncol(x),31L)
  expect_false(any(c("assignment_mode","conservative_taxonomy","best_pident","best_qcovhsp", "best_qcovs","best_bitscore","best_sseqid","best_staxid") %in% names(x)))
  expect_true(all(c("best_taxon","qcovhsp","qcovs","alternative_qcovhsp","pident_gap") %in% names(x)))
  expect_equal(x$pident,99)
  expect_equal(x$bitscore,300)
  expect_equal(x$sseqid,"A")
  expect_equal(x$staxid,"9")
  expect_equal(x$assignment_method,"megablast")
  expect_equal(attr(x,"provenance")$parameters$assignment_mode,"sensitive")
  expect_match(attr(x,"provenance")$conservative_taxonomy[[1]],"Homo;NA$")
  saved <- biohelper:::.biohelper_read_assignment_csv(output)
  attr(x,"provenance") <- NULL
  expect_identical(x,saved)
})

test_that("pooled source attribution traces raw alignments instead of per-method representatives", {
  setup <- workflow_setup(ids="asv1")
  setup$addExtra <- FALSE
  testthat::local_mocked_bindings(
    .biohelper_blast_executable=function(path) list(path=path,version="mock BLAST"),
    .biohelper_run_assignment_search=function(executable,queries,db,task,options,nthreads,output,log) {
      hits <- if (task=="megablast") workflow_hits(ids=c("asv1","asv1"),taxids="9",
        identity=c(99,96),bitscore=c(300,500),evalue=c(1e-10,1e-50),subject=c("species_A","genus_C")) else
        workflow_hits(taxids="11",identity=99,bitscore=200,evalue=1e-20,subject="species_B")
      workflow_write_hits(hits,output)
    })
  x <- do.call(blastn_taxo_assignment,setup)
  per_method <- biohelper:::.biohelper_read_assignment_csv(file.path(setup$output_path,"megablast_output_processed.csv"),processed=TRUE)
  expect_equal(per_method$sseqid,"species_A")
  expect_equal(x$sseqid,"genus_C")
  expect_equal(x$pident,96)
  expect_equal(x$evalue,1e-50)
  expect_equal(x$assignment_method,"megablast")
  expect_equal(x$family,"Hominidae")
  expect_true(is.na(x$genus))
  direct <- lcaPident(megablast_file=file.path(setup$output_path,"megablast_output.csv"),
    blastn_file=file.path(setup$output_path,"blastn_output.csv"),output_file=tempfile(),
    taxonomy_db=setup$taxonomy_db,pident="before")
  attr(direct,"provenance") <- NULL
  expect_identical(direct,x)
})

test_that("normalisation preserves new and legacy diagnostic columns as metadata", {
  database <- ncbi_prunella_database()
  input <- data.frame(asv="x",a="Viridiplantae",b="Prunella",qcovhsp=99,
    alternative_qcovhsp=98,assignment_mode="sensitive",conservative_taxonomy="not;taxonomy",
    best_pident=97,best_taxon="Passeroidea")
  result <- suppressWarnings(taxo_normalisation(input,database,addExtra=FALSE))
  expect_equal(result$family,"Lamiaceae")
  for (field in setdiff(names(input),c("asv","a","b"))) expect_identical(result[[field]],input[[field]])
})
