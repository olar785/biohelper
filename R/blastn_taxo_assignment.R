#' Resumable BLAST taxonomy assignment with provenance
#'
#' @description
#' Run local megablast, blastn, a megablast-first fallback, or both searches,
#' then apply [lcaPident()]. Each search, each taxonomy table and the final
#' consensus has an independent, validated checkpoint. A failed downstream stage does not repeat
#' a completed BLAST search. Existing rank identity thresholds are retained.
#' Searches now request up to 20 references per query by default.
#'
#' @param blastapp_path Path to the BLAST+ `blastn` executable, or a command
#' resolvable on PATH. The executable and version are recorded.
#' @param method `"fallback"` (default), `"megablast"`, `"blastn"` or `"both"`.
#' fallback runs megablast for all queries, then blastn only for queries with ZERO
#' raw megablast hits. A returned hit prevents fallback even if it later fails
#' coverage, identity or name filtering, or its TaxID cannot be resolved locally.
#' Filtering failure, ambiguity and missing rank assignments do not trigger
#' another search. If every query has a raw megablast hit, blastn is not executed.
#' both runs both searches for all queries and pools raw hits before assignment
#' in BOTH conservative and sensitive modes. The default 20-reference limit
#' applies separately to each search. Repeated hits do not receive extra votes.
#' @param queries Query FASTA file with unique, non-empty feature IDs. Headers
#' are read up to their first whitespace. Every query is retained in the final
#' table, including queries without qualifying hits.
#' @param megablast_opts Additional BLAST option string. Default
#' `"-evalue 0.001 -max_target_seqs 20 -perc_identity 0.8"`. The previous hit limit was 5.
#' BLAST interprets `-perc_identity` in percent, not as a fraction. Controlled
#' input/output/task/thread flags and shell control characters are rejected.
#' @param blastn_opts Additional blastn options. Default
#' `"-evalue 0.001 -max_target_seqs 20 -perc_identity 0.7"`. The previous hit limit was 5.
#' @param db Formatted local BLAST database prefix or name resolvable through
#' BLASTDB. Reference identity records available database files, sizes and
#' modification times, avoiding full hashing of very large sequence databases.
#' @param output_path Output directory. Names and paths may contain spaces.
#' @param nthreads Positive integer number of BLAST threads.
#' @param minSim Species identity threshold (percent), default 97. This is not
#' an overall hit filter; see `pident` and [lcaPident()].
#' @param minCov Minimum individual-alignment `qcovhsp` coverage (percent), default 80.
#' @param update Logical, default FALSE. TRUE builds/validates a fresh local
#' taxonomy database once, before assignments, using HTTPS and a separate
#' biohelper cache. Internal LCA calls always receive update=FALSE. No download
#' occurs when FALSE. See Database handling below.
#' @param pident `"before"` (default), `"after"` or `"no"`: apply rank identity
#' thresholds before LCA, after LCA using the representative hit, or not at all
#' for conservative assignments. Sensitive mode requires pident="before" and
#' applies per-hit rank thresholds; after/no raise an informative error.
#' @param pgenus Genus identity threshold, default 95 percent.
#' @param pfamily Family identity threshold, default 87 percent.
#' @param porder Order identity threshold, default 83 percent.
#' @param pclass Class identity threshold, default 81 percent.
#' @param pphylum Phylum identity threshold, default 79 percent.
#' @param pkingdom Kingdom identity threshold, default 71 percent.
#' @param taxonly Retained for compatibility (including the historical string
#' `"TRUE"`). Representative statistics are now always retained in taxonomy
#' outputs; this argument does not remove them.
#' @param resume Logical, default TRUE. Reuse structurally valid, unchanged
#' completed stages. Missing, interrupted, corrupted or invalidated stages and
#' dependent stages are recalculated. Valid older files can be adopted with an
#' explicit warning that their original parameters/reference versions are unknown.
#' @param overwrite Logical, default FALSE. FALSE preserves superseded files
#' under `.biohelper/archive`, with checkpoint provenance when available.
#' TRUE allows them to be replaced after a valid replacement has completed.
#' This does not force rerunning a valid checkpoint when resume=TRUE.
#' @param addExtra Logical, default TRUE. After combining the BLAST/LCA
#' assignments, fill missing kingdoms using the same starting groups as
#' [extra_taxo_assignment()]. Possible added labels are `Protozoa`,
#' `Archaeplastida (excl. Viridiplantae)` and `Fungi`. Existing kingdoms,
#' other taxonomy ranks and alignment statistics are preserved. Matching uses
#' the retained consensus names and `taxonomy_db`, supporting both database
#' schemas below. FALSE retains the direct BLAST/LCA kingdom assignments.
#' @param taxonomy_db Optional local NCBI taxonomy SQLite file. Supports both
#' taxizedb names/nodes schemas and taxonomizr `accessionTaxa.sql` schemas.
#' Default NULL uses biohelper's managed cache if present, otherwise taxizedb's
#' existing local `NCBI.sql`. This is distinct from the BLAST sequence `db`.
#'
#' @param assignment_mode `"conservative"` (default) retains current LCA rules.
#' `"sensitive"` can resolve the first conflicting rank using the best qualifying
#' hit. Broader ranks must have no known conflict in the original evidence; this
#' choice cannot unlock finer ranks. Sensitive mode compares bitscore-then-identity
#' and identity-then-bitscore rankings, both descending, and assigns only when
#' both select the same unique taxon. Different unique winners retain LCA with
#' assignment_rule="metric_conflict"; a best scoring pair shared by different taxa
#' in either ranking retains LCA as tied. Coverage remains
#' an eligibility filter and diagnostic, and does not break taxonomic ties.
#' With method="both", both assignment modes and diagnostics assess pooled raw
#' evidence. Conservative retains pooled LCA; sensitive can resolve its first
#' conflicting rank. A per-method summary cannot hide a conflict from either
#' mode. Fallback uses one search's evidence per query, with no cross-search
#' pooling. See [lcaPident()] for details.
#'
#' @section Checkpoints and interruption:
#' Search outputs are `megablast_output.csv` and/or `blastn_output.csv`: despite
#' these legacy suffixes, raw BLAST files remain headerless 12-column TSV.
#' Processed tables are `megablast_output_processed.csv` and/or
#' `blastn_output_processed.csv`, written as genuine CSV. The final genuine CSV
#' is always `blastn_taxo_assignment.csv` (corrected spelling), independent of
#' method and assignment_mode.
#'
#' For fallback, `.biohelper/fallback_queries.fasta` preserves the selected input
#' records, including full headers and multiline sequences. The selected query
#' contents and distinct search scope enter the blastn checkpoint signature.
#' Changing assignment thresholds or mode does not change fallback routing.
#' An empty fallback scope produces a validated empty output/checkpoint without
#' invoking blastn. Switching fallback/both invalidates the blastn search scope;
#' the full-query megablast search remains reusable.
#'
#' Stage records are small RDS files under `.biohelper/stages`. They contain
#' completion status, input/output hashes, relevant parameters, software and
#' database identity, output validation and assignment summaries where available.
#' Temporary outputs are validated before publication. Atomic replacement and
#' hard-link preservation are used where supported; otherwise previous files
#' are preserved by renaming. Search stdout/stderr is retained in per-method logs.
#'
#' Rerun the same call after interruption. Changing LCA parameters invalidates
#' processed tables and consensus, not BLAST. Changing one method's search
#' options invalidates that search and its downstream results independently.
#' Changing assignment_mode recalculates taxonomy and consensus, reusing raw
#' searches. The new default hit limit changes the search signature; existing
#' searches with the old options are rerun unless those options are explicitly
#' supplied. A limit of 20 references still does not guarantee all competing
#' taxa are retrieved. Custom BLAST option strings are honoured.
#' Changing `addExtra` recalculates only the final table, reusing completed
#' searches and LCA assignments. The added groups appear in the returned table
#' and final CSV; method-specific processed files retain their direct LCA
#' assignments. Legacy final-only adoption preserves an unmodified base table
#' so this option can also be changed without rerunning BLAST.
#' Corrupt final output only requires merging again. Failed replacements retain
#' the checkpoint of the completed file still present at its original path.
#' A directory lock prevents concurrent runs writing the same outputs; stale
#' same-host locks are recovered automatically when their process no longer exists.
#' Cross-host/unverifiable locks require confirming the previous process stopped.
#'
#' The resume/overwrite combinations are:
#' \describe{
#' \item{TRUE / FALSE (default)}{Reuse valid checkpoints; preserve superseded files.}
#' \item{TRUE / TRUE}{Reuse valid checkpoints; discard superseded files only on successful replacement.}
#' \item{FALSE / FALSE}{Start fresh only if requested output files/checkpoints do not already exist.}
#' \item{FALSE / TRUE}{Explicit fresh run; rerun requested stages and replace superseded results safely.}
#' }
#' Archive directories can grow across parameter changes; old versions are not
#' automatically deleted. No duplicate copy of a current large raw file is made
#' solely for checkpointing.
#'
#' @section Legacy adoption:
#' File existence alone is not sufficient. Raw legacy files require valid records
#' with expected query IDs; an empty legacy file without a checkpoint is rerun,
#' because zero hits cannot be distinguished from interruption. Completed empty
#' outputs with valid checkpoints are reusable. Legacy processed files without
#' the new representative-hit columns are reprocessed from reusable raw BLAST.
#' Sensitive processed tables without checkpoint metadata are also rebuilt from
#' raw hits, because their original ranking policy cannot be verified.
#'
#' The old filename `blastn_taxo_assingment.csv` is detected and preserved. When
#' only a structurally valid final table exists, explicit non-fallback conservative
#' calls can migrate it without
#' rerunning BLAST. Fallback routing and sensitive mode require raw hit evidence
#' and never infer it
#' from an adopted final table. Unknown statistics/diagnostics remain NA; adoption is marked
#' unverified; old parameters cannot be inferred. When intermediates exist, they
#' are used to reconstruct the new statistics and the corrected final filename.
#'
#' @section Database handling:
#' Existing databases are validated read-only before taxonomy processing.
#' Missing files, permission problems, malformed schemas and SQL/ancestry failures
#' raise errors, rather than becoming silent missing assignments. Genuine missing
#' TaxIDs remain unresolved. Lookups use one read-only SQLite connection per LCA
#' call, batched unique TaxIDs and cached ancestor records; no online taxonomy
#' queries are used. Concurrent changes to a taxonomy database cause a retryable
#' failure instead of mixing database versions.
#'
#' update=TRUE downloads the official NCBI taxonomy ZIP via HTTPS into a staging
#' directory, builds compact names/nodes tables, and checks SQLite and parent/name
#' integrity before publishing. The old working cache is archived only after the
#' replacement passes. Installed taxizedb code and its shared database are not
#' modified. An explicitly supplied externally managed database is not replaced;
#' use taxonomy_db=NULL or a new path for an update. This compact cache intentionally
#' omits taxizedb's large hierarchy table and is consumed by biohelper's own reader.
#'
#' @section Consensus and representative statistics:
#' In fallback, each query uses only its megablast hits or its blastn fallback
#' hits. With both, raw hits are combined before applying either assignment mode.
#' Conservative checks pooled ranks broad to narrow and clears the first conflict
#' and finer ranks. Sensitive uses the same original pooled LCA as its broader-rank
#' guard. This replaces the historical both-method merge of separate summaries,
#' which could hide conflicts already truncated within one method. Method-specific
#' processed files are still retained; final diagnostics describe pooled evidence.
#'
#' Reported alignments must be eligible at assessed_rank and consistent with
#' the assigned lineage. Conservative mode selects the lowest E-value among
#' eligible candidates, followed by bitscore, identity, individual coverage and
#' subject ID. This does not determine the LCA taxonomy. Sensitive mode reports
#' its bitscore-first eligible candidate; its statistics do not come from an
#' unrelated lower-identity alignment. Both modes filter qcovhsp, not combined
#' reference coverage qcovs. All main alignment measurements and source labels
#' come from one raw alignment. See [lcaPident()] for diagnostics and exceptions.
#'
#' @return Invisibly returns the final data.frame and writes it as CSV, with
#' columns in this order: `asv`, `domain`, `kingdom`, `phylum`, `class`, `order`,
#' `family`, `genus`, `species`, `pident`, `qcovhsp`, `qcovs`, `evalue`, `assignment_method`,
#' followed by `bitscore`, `sseqid`, `staxid` and all assignment
#' diagnostics documented in [lcaPident()]. One row per query ASV, sorted by ID;
#' missing values are NA
#' (written as `NA`), with no row-name column. Alignment statistics are numeric.
#' phyloseq tax_table may coerce them to character alongside rank names.
#'
#' assignment_method is `megablast` or `blastn`, identifying the search supplying
#' the representative alignment statistics and identifiers; it is NA when the
#' source is unavailable. It never contains consensus. With pooled hits, this
#' source label does not attribute all taxonomic evidence to one search.
#' `assignment_rule` records agreement, LCA conflict, best-hit selection or a tie.
#' There is no support_method column.
#' ASVs without qualifying hits have missing taxonomy/statistics/provenance.
#'
#' `blastn_taxo_assignment_provenance.rds` records parameters, versions, database
#' identity, query/hit counts, stage records, unresolved TaxID counts and assignment
#' summaries. `parameters$assignment_mode` records the assignment mode. Diagnostics
#' are retained in processed files and the final CSV, including resumed results.
#' The compact rank table has 33 columns. conservative_taxonomy and the adjacent
#' logical differs_from_conservative retain the conservative comparison on the
#' same evidence. The baseline uses eight semicolon-separated ranks: domain,
#' kingdom, phylum, class, order, family, genus, species, without a superkingdom
#' slot. TRUE means assigned ranks differ before extra kingdom filling;
#' FALSE means identical, including both unassigned and conservative-mode rows.
#' Added kingdom labels do not create a difference. An unavailable comparison
#' in an unverified legacy result remains NA. Duplicate best_* alignment fields
#' and assignment_mode are omitted. Mode and baseline also remain in provenance. best_taxon, alternative_*
#' and gaps refer to assessed_rank; a candidate displayed for tied or
#' metric_conflict is not an assigned winner. Gaps are reported-candidate minus
#' alternative, not confidence estimates. Legacy final-only migrations retain
#' unknown unavailable alignment measurements as NA and remain unverified.
#'
#' @export
#' @examples
#' \dontrun{
#' arguments <- list(
#'   blastapp_path = "/tools/blastn", method = "fallback", queries = "ASVs.fasta",
#'   db = "/databases/nt", output_path = "blast_results", nthreads = 4,
#'   taxonomy_db = "accessionTaxa.sql", addExtra = TRUE
#' )
#' result <- do.call(blastn_taxo_assignment, arguments)
#' # After interruption, use the same call: completed stages are skipped.
#' result <- do.call(blastn_taxo_assignment, arguments)
#' # Revise taxonomy thresholds without repeating the searches.
#' arguments$minSim <- 98
#' revised <- do.call(blastn_taxo_assignment, arguments)
#' # Explicit fresh run, allowing replacement after outputs validate.
#' arguments$resume <- FALSE
#' arguments$overwrite <- TRUE
#' fresh <- do.call(blastn_taxo_assignment, arguments)
#' }
#'

blastn_taxo_assignment <- function(
    blastapp_path,
    method = "fallback",
    queries,
    megablast_opts = "-evalue 0.001 -max_target_seqs 20 -perc_identity 0.8",
    blastn_opts = "-evalue 0.001 -max_target_seqs 20 -perc_identity 0.7",
    db,
    output_path,
    nthreads,
    minSim = 97,
    minCov = 80,
    update = FALSE,
    pident = "before",
    pgenus = 95,
    pfamily = 87,
    porder = 83,
    pclass = 81,
    pphylum = 79,
    pkingdom = 71,
    taxonly = "TRUE",
    resume = TRUE,
    overwrite = FALSE,
    taxonomy_db = NULL,
    addExtra = TRUE,
    assignment_mode = "conservative"
) {
  if (!is.logical(addExtra) || length(addExtra) != 1L || is.na(addExtra)) {
    stop("`addExtra` must be TRUE or FALSE.", call. = FALSE)
  }
  assignment_mode <- match.arg(assignment_mode, c("conservative", "sensitive"))
  method <- match.arg(method, c("fallback", "megablast", "blastn", "both"))
  pident <- match.arg(pident, c("before", "after", "no"))
  if (assignment_mode == "sensitive" && pident != "before") {
    stop('Sensitive mode requires pident = "before" so every candidate meets its rank identity threshold.', call. = FALSE)
  }
  for (flag in list(resume, overwrite, update)) if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) stop("resume, overwrite and update must be TRUE or FALSE.", call. = FALSE)
  for (value in list(queries, db, output_path, blastapp_path)) if (!is.character(value) || length(value) != 1L || is.na(value) || !nzchar(value)) stop("Supply single paths/names for queries, db, output_path and blastapp_path.", call. = FALSE)
  if (!is.numeric(nthreads) || length(nthreads) != 1L || !is.finite(nthreads) || nthreads < 1 || nthreads != floor(nthreads)) stop("nthreads must be a positive integer.", call. = FALSE)
  nthreads <- as.integer(nthreads)
  for (value in list(minSim, minCov, pgenus, pfamily, porder, pclass, pphylum, pkingdom)) if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0 || value > 100) stop("Identity/coverage thresholds must be between 0 and 100.", call. = FALSE)
  if (!file.exists(queries)) stop("Query FASTA file does not exist: ", queries, call. = FALSE)
  ids <- .biohelper_query_ids(queries)
  dir.create(output_path, recursive = TRUE, showWarnings = FALSE)
  output_path <- normalizePath(output_path, mustWork = TRUE)
  if (file.access(output_path, 2L) != 0L) stop("Output directory is not writable: ", output_path, call. = FALSE)
  release_lock <- .biohelper_acquire_workflow_lock(output_path)
  on.exit(release_lock())
  checkpoints <- file.path(output_path, ".biohelper", "stages")
  methods <- if (method %in% c("both", "fallback")) c("megablast", "blastn") else method
  outputs <- stats::setNames(file.path(output_path, paste0(methods, "_output.csv")), methods)
  processed <- stats::setNames(file.path(output_path, paste0(methods, "_output_processed.csv")), methods)
  final_file <- file.path(output_path, "blastn_taxo_assignment.csv")
  legacy_file <- file.path(output_path, "blastn_taxo_assingment.csv")
  if (!resume && !overwrite && any(file.exists(c(outputs, processed, final_file, legacy_file)))) stop("Existing results found. Use resume=TRUE, a new output directory, or overwrite=TRUE for an explicit fresh run.", call. = FALSE)
  versions <- .biohelper_blast_versions()
  output_options <- .biohelper_extra_kingdom_signature(addExtra)
  transform_final <- function(out) {
    if (addExtra) .biohelper_blast_extra_kingdoms(out, taxonomy_db = taxonomy_db) else out
  }
  parameters <- list(minSim = minSim, minCov = minCov, pident = pident,
                     pgenus = pgenus, pfamily = pfamily, porder = porder,
                     pclass = pclass, pphylum = pphylum, pkingdom = pkingdom, taxonly = taxonly, assignment_mode = assignment_mode)
  options <- list(megablast = megablast_opts, blastn = blastn_opts)
  for (search in methods) .biohelper_validate_assignment_options(options[[search]])
  query_fingerprint <- .biohelper_file_fingerprint(queries)
  reference <- .biohelper_blast_db_identity(db)
  configuration <- list(output_schema = "blast_assignment_v9", method = method, queries = query_fingerprint, database = reference,
    options = options[methods], parameters = parameters, versions = versions, output_options = output_options,
    taxonomy = .biohelper_file_fingerprint(.biohelper_lca_db_path(taxonomy_db), content = FALSE))
  final_metadata_file <- file.path(checkpoints, "consensus.rds")
  final_metadata <- if (file.exists(final_metadata_file)) tryCatch(readRDS(final_metadata_file), error = function(e) NULL) else NULL
  if (resume && !update && isTRUE(final_metadata$adopted_final)) {
    if (identical(final_metadata$key, .biohelper_object_hash(configuration)) &&
        identical(final_metadata$output, .biohelper_file_fingerprint(final_file))) {
      out <- .biohelper_read_assignment_csv(final_file, ids = ids)
      message("Consensus merging: SKIPPED (adopted final; provenance unverified)")
      return(invisible(out))
    }
    previous_configuration <- final_metadata$signature
    previous_configuration$output_options <- NULL
    previous_configuration$output_schema <- NULL
    base_configuration <- configuration
    base_configuration$output_options <- NULL
    base_configuration$output_schema <- NULL
    if (!any(file.exists(c(outputs, processed))) &&
        identical(previous_configuration, base_configuration)) {
      if (!is.null(final_metadata$base_output)) {
        source <- final_metadata$base_output$path
        if (!identical(final_metadata$base_output, .biohelper_file_fingerprint(source))) {
          stop("The preserved legacy base table is missing or changed; restore it before changing addExtra.", call. = FALSE)
        }
      } else if (is.null(final_metadata$signature$output_options) &&
                 identical(final_metadata$output, .biohelper_file_fingerprint(final_file))) {
        # Before addExtra was supported, adopted finals contained direct taxonomy.
        source <- final_file
      } else {
        stop("No unmodified legacy base table is available to change addExtra safely.", call. = FALSE)
      }
      out <- .biohelper_adopt_legacy_final(source, final_file, ids, configuration,
        checkpoints, overwrite, transform = transform_final)
      if (!is.null(out)) return(invisible(out))
    }
  }
  # A final-only legacy analysis can be recovered without rerunning BLAST.
  # When intermediates exist, use them to recover the new alignment statistics.
  if (resume && !update && method != "fallback" && assignment_mode == "conservative" && is.null(final_metadata) && !any(file.exists(c(outputs, processed)))) {
    candidate <- if (file.exists(final_file)) final_file else legacy_file
    if (file.exists(candidate)) {
      out <- .biohelper_adopt_legacy_final(candidate, final_file, ids, configuration, checkpoints, overwrite, transform = transform_final)
      if (!is.null(out)) return(invisible(out))
    }
  }
  if (file.exists(legacy_file)) message("Legacy final filename detected; the new result will be written to blastn_taxo_assignment.csv. Legacy file is retained.")
  executable <- .biohelper_blast_executable(blastapp_path)
  stages <- list()
  raw <- list()
  search_ids <- stats::setNames(rep(list(ids), length(methods)), methods)
  for (search in methods) {
    search_queries <- queries
    search_fingerprint <- query_fingerprint
    fallback_search <- method == "fallback" && search == "blastn"
    if (fallback_search) {
      search_ids[[search]] <- setdiff(ids, raw$megablast$query_ids)
      search_queries <- .biohelper_write_fallback_queries(queries, search_ids[[search]],
        file.path(output_path, ".biohelper", "fallback_queries.fasta"))
      search_fingerprint <- .biohelper_file_fingerprint(search_queries)
      message("Fallback routing: ", length(search_ids[[search]]), " of ", length(ids), " queries have zero raw megablast hits.")
    }
    signature <- list(schema = if (fallback_search) "blast_fallback_search_v1" else "blast_search_v1",
      query = search_fingerprint, reference = reference,
      executable = executable, task = search, options = options[[search]], nthreads = nthreads)
    validate <- function(path) {
      x <- .biohelper_read_blast_stage(path, allow_empty = file.exists(file.path(checkpoints, paste0(search, "_search.rds"))))
      if (any(!x$qseqid %in% search_ids[[search]])) stop("BLAST output contains query IDs outside the requested search scope.", call. = FALSE)
      list(hit_count = nrow(x), query_count = length(unique(x$qseqid)), query_ids = sort(unique(x$qseqid)))
    }
    stage <- .biohelper_stage(paste0(search, "_search"), paste0(search, " search"), outputs[[search]], signature,
      run = function(path) {
        if (!length(search_ids[[search]])) {
          file.create(path)
          message("No fallback queries: blastn executable was not run.")
          return(list(execution = "skipped_empty_query_set", searched_query_count = 0L))
        }
        .biohelper_run_assignment_search(executable$path, search_queries, db, search, options[[search]], nthreads,
          path, file.path(output_path, paste0(search, "_search.log")))
      }, validate = validate,
      checkpoint_dir = checkpoints, resume = resume, overwrite = overwrite, adopt = !fallback_search)
    raw[[search]] <- stage$value
    stages[[paste0(search, "_search")]] <- stage$metadata
  }
  # One update/validation per invocation; downstream lcaPident calls never update.
  database <- .biohelper_prepare_lca_db(update, taxonomy_db)
  tables <- list()
  for (search in methods) {
    signature <- list(schema = "lca_assignment_v7", raw = stages[[paste0(search, "_search")]]$output,
      parameters = parameters, taxonomy = database[c("identity", "provenance")], versions = versions,
      raw_provenance_verified = stages[[paste0(search, "_search")]]$provenance_verified,
      raw_generation = stages[[paste0(search, "_search")]]$generation,
      implementation = .biohelper_implementation_hash(list(lcaPident, .biohelper_lca_lookup, .biohelper_representative_order,
        .biohelper_rank_assignment, .biohelper_lca_consensus, .biohelper_sensitive_order,
        .biohelper_assignment_diagnostic_types, .biohelper_empty_assignment_diagnostics, .biohelper_taxonomy_string)))
    stage <- .biohelper_stage(paste0(search, "_taxonomy"), paste0(search, " taxonomy"), processed[[search]], signature,
      run = function(path) {
        result <- do.call(lcaPident, c(list(blast_file = outputs[[search]], output_file = path,
          taxonomy_db = database$path, update = FALSE, verbose = TRUE), parameters))
        provenance <- attr(result, "provenance")
        if (!identical(provenance$database$identity, database$identity)) stop("Taxonomy database changed during this workflow; rerun to resume against one database version.", call. = FALSE)
        provenance
      }, validate = function(path) {
        result <- .biohelper_read_assignment_csv(path, processed = TRUE, ids = ids)
        if (!all(c("staxid", names(.biohelper_assignment_diagnostic_types())) %in% names(result)) ||
            !all(result$assignment_mode == assignment_mode)) stop("Processed table lacks matching assignment-mode diagnostics.", call. = FALSE)
        if (!identical(sort(result$ASVs), raw[[search]]$query_ids)) stop("Processed table is incomplete: ASV IDs differ from raw BLAST queries.", call. = FALSE)
        result
      },
      checkpoint_dir = checkpoints, resume = resume, overwrite = overwrite,
      adopt = assignment_mode == "conservative")
    tables[[search]] <- stage$value
    stages[[paste0(search, "_taxonomy")]] <- stage$metadata
  }
  signature <- list(schema = "blast_consensus_v9", method = method, output_options = output_options,
    taxonomy = if (addExtra) database[c("identity", "schema")] else NULL, inputs = lapply(methods, function(x) stages[[paste0(x, "_taxonomy")]]$output),
    input_generations = lapply(methods, function(x) stages[[paste0(x, "_taxonomy")]]$generation),
    queries = query_fingerprint, version = versions$biohelper,
    implementation = .biohelper_implementation_hash(list(.biohelper_merge_blast_taxonomy_tables,
      .biohelper_standardise_taxonomy_columns, .biohelper_format_blastn_taxo_assignment_output,
      .biohelper_finalize_blast_modes, .biohelper_alignment_sources,
      .biohelper_compact_assignment_diagnostic_types, .biohelper_assignment_diagnostic_types)))
  stage <- .biohelper_stage("consensus", "Consensus merging", final_file, signature,
    run = function(path) {
      merged <- .biohelper_finalize_blast_modes(tables, outputs, assignment_mode, parameters, database, output_path, pool = method == "both")
      out <- .biohelper_pad_assignments(.biohelper_format_blastn_taxo_assignment_output(merged), ids)
      missing <- is.na(out$assignment_rule)
      out$assignment_rule[missing] <- "no_hits"
      out$differs_from_conservative[missing] <- FALSE
      out$retained_hits[missing] <- 0
      out$candidate_taxa[missing] <- 0
      if (addExtra) out <- .biohelper_blast_extra_kingdoms(out, database = database)
      readr::write_csv(out, path, na = "NA")
      list(features = nrow(out), resolution = table(rowSums(!is.na(out[, tolower(.biohelper_taxonomy_output_ranks()), drop = FALSE]))),
           assignment_methods = table(out$assignment_method, useNA = "ifany"),
           assignment_rules = table(out$assignment_rule, useNA = "ifany"),
           conservative_taxonomy = stats::setNames(merged$conservative_taxonomy, merged$ASV))
    }, validate = function(path) .biohelper_read_assignment_csv(path, ids = ids), checkpoint_dir = checkpoints,
    resume = resume, overwrite = overwrite, adopt = FALSE)
  stages$consensus <- stage$metadata
  provenance <- list(complete = TRUE, created_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
    versions = versions, blast = executable, reference_database = reference,
    taxonomy_database = database[c("identity", "provenance")], parameters = parameters, output_options = output_options,
    searches = options[methods], search_strategy = list(method = method,
      fallback_trigger = if (method == "fallback") "zero_raw_megablast_hits" else NULL,
      fallback_query_ids = if (method == "fallback") search_ids$blastn else NULL,
      searched_query_counts = lapply(search_ids, length)),
    query_count = length(ids), hit_counts = lapply(raw, function(x) x$hit_count),
    input_provenance_verified = all(vapply(stages, function(x) isTRUE(x$provenance_verified), logical(1))), stages = stages)
  .biohelper_atomic_rds(provenance, file.path(output_path, "blastn_taxo_assignment_provenance.rds"))
  invisible(stage$value)
}
